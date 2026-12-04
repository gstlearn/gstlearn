/******************************************************************************/
/*                                                                            */
/*                            gstlearn C++ Library                            */
/*                                                                            */
/* Copyright (c) (2023) MINES Paris / ARMINES                                 */
/* Authors: gstlearn Team                                                     */
/* Website: https://gstlearn.org                                              */
/* License: BSD 3-clause                                                      */
/*                                                                            */
/******************************************************************************/
#include "Calculators/ACalcDbVarCreator.hpp"
#include "geoslib_define.h"
#include "geoslib_old_f.h"

#include "Anamorphosis/AAnam.hpp"
#include "Anamorphosis/AnamContinuous.hpp"
#include "Anamorphosis/AnamDiscreteDD.hpp"
#include "Anamorphosis/AnamDiscreteIR.hpp"
#include "Anamorphosis/AnamHermite.hpp"
#include "Anamorphosis/CalcAnamTransform.hpp"
#include "Basic/Law.hpp"
#include "Basic/VectorHelper.hpp"
#include "Db/Db.hpp"
#include "Polynomials/Hermite.hpp"
#include "Polynomials/MonteCarlo.hpp"

#include <cmath>

namespace gstlrn
{

  CalcAnamTransform::CalcAnamTransform(AAnam* anam)
    : ACalcDbVarCreator()
    , _colidsVar()
    , _colidsFac()
    , _colidsSel()
    , _flagVars(false)
    , _flagToFactors(false)
    , _flagDisjKrig(false)
    , _flagCondExp(false)
    , _flagUniCond(false)
    , _flagZToY(true)
    , _flagNormalScore(false)
    , _ifacs()
    , _colidsEst()
    , _colidsStd()
    , _nbsimu(0)
    , _flagOK(false)
    , _proba(TEST)
    , _anam(anam)
    , _selectivity(nullptr)
  {
  }

  CalcAnamTransform::~CalcAnamTransform() {}

  bool CalcAnamTransform::_hasAnam(bool flagAny, const EAnam& anamType) const
  {
    if (_anam == nullptr)
    {
      messerr("The argument 'anam' must be defined");
      return false;
    }
    if (!flagAny && anamType != _anam->getType())
    {
      messerr(
        "The argument 'anam' should be of type %s", anamType.getKey().data());
      return false;
    }
    return true;
  }

  bool CalcAnamTransform::_hasInputVarDefined(Id mode) const
  {
    // Check that the vector is not empty
    if (_colidsEst.empty())
    {
      messerr("'db' should contain an Estimate variable");
      return false;
    }

    // Check that the UID are valid
    for (Id i = 0; i < static_cast<Id>(_colidsEst.size()); i++)
      if (_colidsEst[i].empty())
      {
        messerr("An estimation variable is not correctly defined");
        return false;
      }

    // Check that the vector is not empty
    if (_colidsStd.empty())
    {
      if (mode == 0)
        messerr("'db' should contain an St.Dev of Estimation Error variable");
      else
        messerr("'db' should contain an Variance of Estimation Error variable");
      return false;
    }

    // Check that the UID are valid
    for (Id i = 0; i < static_cast<Id>(_colidsStd.size()); i++)
      if (_colidsStd[i].empty())
      {
        if (mode == 0)
          messerr("A St. Dev. variable is not correctly defined");
        else
          messerr("A Variance variable is not correctly defined");
        return false;
      }

    return true;
  }

  bool CalcAnamTransform::_hasSelectivity() const
  {
    Id ncuts = _selectivity->getNCuts();
    if (ncuts <= 0 && !_selectivity->isOnlyZDefined())
    {
      messerr("You must define some cutoff values");
      return false;
    }
    Id nvarout = _selectivity->getNVar();
    if (nvarout <= 0)
    {
      messerr("No recovery function is defined");
      return false;
    }
    return true;
  }

  bool CalcAnamTransform::_hasVariableNumber(bool equal1) const
  {
    auto number = getDb()->getNLoc(ELoc::Z);
    if (!equal1)
    {
      if (number <= 0)
      {
        messerr("The argument 'db'  must have some variable(s) defined");
        return false;
      }
    }
    else
    {
      if (number != 1)
      {
        messerr("The argument 'db'  must have a single variable defined");
        return false;
      }
    }
    return true;
  }

  bool CalcAnamTransform::_check()
  {
    if (!ACalcDbVarCreator::_check()) return false;

    if (!hasDb()) return false;
    if (!_hasAnam()) return false;
    if (!_hasVariableNumber()) return false;

    if (_flagVars)
    {
      auto* anamC = dynamic_cast<AnamContinuous*>(_anam);
      if (anamC == nullptr)
      {
        messerr("The argument 'anam'  must be of type AnamContinuous");
        return false;
      }
      return true;
    }

    if (_flagToFactors)
    {
      if (!_hasVariableNumber(true)) return false;
      Id nmax = _anam->getNFactor();
      auto nfact = _getNfact();
      for (Id ifac = 0; ifac < nfact; ifac++)
        if (_ifacs[ifac] < 1 || _ifacs[ifac] > nmax)
        {
          messerr(
            "Error in the rank of the factor(%d): it should lie in [1,%d]",
            _ifacs[ifac], nmax);
          return false;
        }
      return true;
    }

    if (_flagDisjKrig)
    {
      if (!_hasAnam(false, EAnam::HERMITIAN)) return false;
      if (!_hasInputVarDefined()) return false;
      if (!_hasSelectivity()) return false;
      return true;
    }

    if (_flagCondExp)
    {
      if (!_hasAnam(false, EAnam::HERMITIAN)) return false;
      if (!_hasInputVarDefined()) return false;
      if (!_hasSelectivity()) return false;
      return true;
    }

    if (_flagUniCond)
    {
      if (!_hasAnam(false, EAnam::HERMITIAN)) return false;
      if (!_hasInputVarDefined(1)) return false;
      if (!_hasSelectivity()) return false;
      if (_selectivity->isUsed(ESelectivity::Z))
      {
        messerr("The recovery option 'Z' is not available in this function");
        return false;
      }
      return true;
    }

    messerr("No Transformation option has been defined");
    return false;
  }

  bool CalcAnamTransform::_preprocess()
  {
    if (!ACalcDbVarCreator::_preprocess()) return false;

    if (_flagVars)
    {
      auto nvar = _getNVar();
      // Add the output variable(s) (with the same number of 'versions' as the first input variable(s))
      Id nversion = getDb()->getNVersions(RoleID(ERole::Z, 0));
      _colidsVar =
        getDb()->addEmptyColumns(VectorString(), 0., 0, nvar, nversion);
      return (!_colidsVar.empty());
    }

    if (_flagToFactors)
    {
      auto nfact = _getNfact();
      _colidsFac = getDb()->addEmptyColumns(VectorString(), 0., 0, nfact);
      return (!_colidsFac.empty());
    }

    if (_flagDisjKrig)
    {
      auto nvarout = _getNSel();
      _colidsSel = getDb()->addEmptyColumns(VectorString(), TEST, 0, nvarout);
      return (!_colidsSel.empty());
    }

    if (_flagCondExp)
    {
      auto nvarout = _getNSel();
      _colidsSel = getDb()->addEmptyColumns(VectorString(), TEST, 0, nvarout);
      return (!_colidsSel.empty());
    }

    if (_flagUniCond)
    {
      auto nvarout = _getNSel();
      _colidsSel = getDb()->addEmptyColumns(VectorString(), TEST, 0, nvarout);
      return (!_colidsSel.empty());
    }

    return false;
  }

  bool CalcAnamTransform::_postprocess()
  {
    /* Free the temporary variables */
    _cleanVariableDb(2);

    if (_flagVars)
    {
      _renameVariable(_colidsVar, ELoc::Z, String(), 1);
      return true;
    }

    if (_flagToFactors)
    {
      auto nfact = _getNfact();
      _renameVariable(_colidsFac, ELoc::Z, String(), nfact);
      return true;
    }

    if (_flagDisjKrig)
    {
      auto nsel = _getNSel();
      for (Id i = 0; i < nsel; i++)
        _renameVariable(
          {_colidsSel[i]}, ELoc::UNDEFINED, _selectivity->getVariableName(i));
      return true;
    }

    if (_flagCondExp)
    {
      auto nsel = _getNSel();
      for (Id i = 0; i < nsel; i++)
        _renameVariable(
          {_colidsSel[i]}, ELoc::Z, _selectivity->getVariableName(i), 1);
      return true;
    }

    if (_flagUniCond)
    {
      auto nsel = _getNSel();
      for (Id i = 0; i < nsel; i++)
        _renameVariable(
          {_colidsSel[i]}, ELoc::Z, _selectivity->getVariableName(i), 1);
      return true;
    }

    return true;
  }

  void CalcAnamTransform::_rollback()
  {
    _cleanVariableDb(1);
  }

  bool CalcAnamTransform::_run()
  {
    if (_flagVars)
    {
      if (_flagZToY)
      {

        // Transform from Raw to Gaussian
        if (_flagNormalScore)
        {
          // Transform using Normal Score
          if (_ZToYByNormalScore()) return true;
        }
        else
        {

          // Transform using Hermite expansion
          if (_ZToYByHermite()) return true;
        }
      }
      else
      {

        // Transform from Gaussian to Raw
        if (_YToZByHermite()) return true;
      }
      return false;
    }

    if (_flagToFactors)
    {
      return _ZToFactors();
    }

    if (_flagDisjKrig)
    {
      return _FactorsToSelectivity();
    }

    if (_flagCondExp)
    {
      return (!_conditionalExpectation(
        getDb(), _anam, _selectivity, _colidsSel, _colidsEst[0], _colidsStd[0],
        _flagOK, _proba, _nbsimu));
    }

    if (_flagUniCond)
    {
      auto* anam_hermite = dynamic_cast<AnamHermite*>(_anam);
      return (!_uniformConditioning(
        getDb(), anam_hermite, _selectivity, _colidsSel, _colidsEst[0],
        _colidsStd[0]));
    }

    return false;
  }

  bool CalcAnamTransform::_ZToYByNormalScore()
  {
    auto nech = getDb()->getNSample();
    auto nvar = _getNVar();

    // Reading the optional weight

    VectorDouble wt;
    if (getDb()->hasLocator(ELoc::W))
      wt = getDb()->getColumn(ERole::W);
    else
      wt.resize(nech, 1.);

    // Loop on the variables

    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      auto roleid = RoleID(ERole::Z, ivar);
      auto nversion = getDb()->getNVersions(roleid);
      for (Id ivers = 0; ivers < nversion; ivers++)
      {
        VectorDouble data =
          getDb()->getColumn(ColID(roleid, ivers), false, true);
        VectorDouble vec = VH::normalScore(data, wt);
        if (!vec.empty())
        {
          getDb()->setColumn(_colidsVar[ivar].setVersion(ivers), vec, false);
        }
      }
    }
    return true;
  }

  bool CalcAnamTransform::_ZToYByHermite()
  {
    Id nvar = _getNVar();
    const auto* anamC = dynamic_cast<const AnamContinuous*>(getAnam());

    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      auto roleid = RoleID(ERole::Z, ivar);
      auto nversion = getDb()->getNVersions(roleid);
      for (Id ivers = 0; ivers < nversion; ivers++)
      {
        VectorDouble z = getDb()->getColumn(ColID(roleid, ivers), true, true);
        if (z.size() <= 0) continue;
        VectorDouble y = anamC->rawToGaussianVector(z);
        getDb()->setColumn(_colidsVar[ivar].setVersion(ivers), y, true);
      }
    }
    return true;
  }

  bool CalcAnamTransform::_YToZByHermite()
  {
    Id nvar = _getNVar();
    const auto* anamC = dynamic_cast<const AnamContinuous*>(getAnam());

    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      auto roleid = RoleID(ERole::Z, ivar);
      auto nversion = getDb()->getNVersions(roleid);
      for (Id ivers = 0; ivers < nversion; ivers++)
      {
        VectorDouble y = getDb()->getColumn(ColID(roleid, ivers), true, true);
        if (y.size() <= 0) continue;
        VectorDouble z = anamC->gaussianToRawVector(y);
        getDb()->setColumn(_colidsVar[ivar].setVersion(ivers), z, true);
      }
    }
    return true;
  }

  bool CalcAnamTransform::_ZToFactors()
  {
    auto nfact = _getNfact();

    for (Id iech = 0; iech < getDb()->getNSample(); iech++)
    {
      if (!getDb()->isActive(iech)) continue;
      double zval = getDb()->getValue(RoleID(ERole::Z, 0), iech);
      if (FFFF(zval)) continue;
      VectorDouble factors = _anam->z2factor(zval, _ifacs);
      if (factors.empty()) continue;
      for (Id ifac = 0; ifac < nfact; ifac++)
        getDb()->setValue(_colidsFac[ifac], iech, factors[ifac]);
    }
    return true;
  }

  bool CalcAnamTransform::_FactorsToSelectivity()
  {
    auto* anam_hermite = dynamic_cast<AnamHermite*>(_anam);
    auto* anam_discrete_DD = dynamic_cast<AnamDiscreteDD*>(_anam);
    auto* anam_discrete_IR = dynamic_cast<AnamDiscreteIR*>(_anam);

    /* Dispatch according to the type of Anamorphosis */

    switch (_anam->getType().toEnum())
    {
      case EAnam::E_HERMITIAN:
        anam_hermite->factor2Selectivity(
          getDb(), _selectivity, _colidsEst, _colidsStd, _colidsSel);
        return true;

      case EAnam::E_DISCRETE_DD:
        anam_discrete_DD->factor2Selectivity(
          getDb(), _selectivity, _colidsEst, _colidsStd, _colidsSel);
        return true;

      case EAnam::E_DISCRETE_IR:
        anam_discrete_IR->factor2Selectivity(
          getDb(), _selectivity, _colidsEst, _colidsStd, _colidsSel);
        return true;

      default:
        messerr("This method is not programmed yet for this anamorphosis");
        return false;
    }
  }

  /*****************************************************************************/
  /*!
   **  Calculate the recoveries (z,T,Q,m,B) starting from the factors
   **
   ** \return  Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  anam         Point anamorphosis
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  name_est     Array of variable names for factor estimation
   ** \param[in]  name_std     Array of variable names for factor St. Dev.
   ** \param[in]  namconv      Naming convention
   **
   *****************************************************************************/
  Id DisjunctiveKriging(
    Db* db,
    AAnam* anam,
    Selectivity* selectivity,
    const VectorString& name_est,
    const VectorString& name_std,
    const NamingConvention& namconv)
  {
    CalcAnamTransform transfo(anam);
    transfo.setDb(db);
    transfo.setSelectivity(selectivity);
    transfo.setColIDsEst(db->getColIDs(name_est));
    transfo.setColIDsStd(db->getColIDs(name_std));
    transfo.setFlagDisjKrig(true);
    transfo.setNamingConvention(namconv);

    // Run the calculator
    Id error = (transfo.run()) ? 0 : 1;
    return error;
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Conditional Expectation
   **
   ** \return  Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  anam         Point anamorphosis
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  name_est     Name of the Kriging estimate
   ** \param[in]  name_std     Name of the Kriging St. deviation
   ** \param[in]  flag_OK      1 if kriging has ben performed in Ordinary Kriging
   ** \param[in]  proba        Probability
   ** \param[in]  nbsimu       Number of Simulation outcomes
   ** \param[in]  namconv      Naming convention
   **
   *****************************************************************************/
  Id ConditionalExpectation(
    Db* db,
    AAnam* anam,
    Selectivity* selectivity,
    const String& name_est,
    const String& name_std,
    bool flag_OK,
    double proba,
    Id nbsimu,
    const NamingConvention& namconv)
  {
    CalcAnamTransform transfo(anam);
    transfo.setDb(db);
    transfo.setSelectivity(selectivity);
    transfo.setColIDsEst(db->getColIDs(name_est));
    transfo.setColIDsStd(db->getColIDs(name_std));
    transfo.setFlagCondExp(true);
    transfo.setFlagOk(flag_OK);
    transfo.setNbsimu(nbsimu);
    transfo.setProba(proba);
    transfo.setNamingConvention(namconv);

    // Run the calculator
    Id error = (transfo.run()) ? 0 : 1;
    return error;
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Uniform Conditioning
   **
   ** \return  Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  anam         Point anamorphosis
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  name_est     Name of the Kriging estimate
   ** \param[in]  name_varz    Name of the Variance of Kriging estimate
   ** \param[in]  namconv      Naming Convention
   **
   ** \remark We need the variance of Estimation Error... even if it will be
   ** \remark temporarily stored in a member names iptrStd.
   **
   *****************************************************************************/
  Id UniformConditioning(
    Db* db,
    AAnam* anam,
    Selectivity* selectivity,
    const String& name_est,
    const String& name_varz,
    const NamingConvention& namconv)
  {
    CalcAnamTransform transfo(anam);
    transfo.setDb(db);
    transfo.setSelectivity(selectivity);
    transfo.setColIDsEst(db->getColIDs(name_est));
    transfo.setColIDsStd(db->getColIDs(name_varz));
    transfo.setFlagUniCond(true);
    transfo.setNamingConvention(namconv);

    // Run the calculator
    Id error = (transfo.run()) ? 0 : 1;
    return error;
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Conditional Expectation
   **
   ** \return  Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  anam         Anamorphosis structure
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  colids0      Column identifier of the pointer for storage
   ** \param[in]  colidEst     Column identifier of the Kriging estimate
   ** \param[in]  colidStd     Column identifier of the Kriging St. deviation
   ** \param[in]  flag_OK      1 if kriging has ben performed in Ordinary Kriging
   ** \param[in]  proba        Probability
   ** \param[in]  nbsimu       Number of Simulation outcomes
   **
   *****************************************************************************/
  Id CalcAnamTransform::_conditionalExpectation(
    Db* db,
    AAnam* anam,
    const Selectivity* selectivity,
    const ColIDs& colids0,
    const ColID& colidEst,
    const ColID& colidStd,
    bool flag_OK,
    double proba,
    Id nbsimu)
  {
    auto* anam_hermite = dynamic_cast<AnamHermite*>(anam);

    /* Analyzing the codes */

    const auto& ycuts = anam_hermite->rawToTransformVec(selectivity->getZcut());
    Id need_T = selectivity->isNeededT();

    /* Computing the estimation */

    if (selectivity->isUsed(ESelectivity::Z))
    {
      if (_ceZ(
            db, anam_hermite, selectivity, colids0, colidEst, colidStd, nbsimu,
            flag_OK))
        return 1;
    }

    /* Compute Conditional Expectation for Tonnage */

    if (selectivity->isUsed(ESelectivity::T))
    {
      if (_ceT(
            1, db, selectivity, colids0, colidEst, colidStd, ycuts, nbsimu,
            flag_OK))
        return 1;
    }

    /* Compute Conditional Expectation for Metal Quantity */

    if (selectivity->isUsed(ESelectivity::Q))
    {
      if (_ceQ(
            db, anam_hermite, selectivity, colids0, colidEst, colidStd, ycuts,
            nbsimu, flag_OK))
        return 1;
    }

    /* Compute Conditional Expectation for Conventional Benefit */

    if (selectivity->isUsed(ESelectivity::B))
    {
      if (_ceB(db, selectivity, colids0, ycuts)) return 1;
    }

    /* Compute Conditional Expectation for Average recoveable grade */

    if (selectivity->isUsed(ESelectivity::M))
    {
      if (_ceM(db, selectivity, colids0)) return 1;
    }

    /* Compute Conditional Expectation for Tonnage */

    if (selectivity->isUsed(ESelectivity::PROP) && need_T)
    {
      if (_ceT(
            2, db, selectivity, colids0, colidEst, colidStd, ycuts, nbsimu,
            flag_OK))
        return 1;
    }

    /* Compute Conditional Expectation for Quantile */

    if (selectivity->isUsed(ESelectivity::QUANT))
    {
      if (_ceQuant(
            db, anam_hermite, selectivity, colids0, colidEst, colidStd, proba,
            flag_OK))
        return 1;
    }

    if (!selectivity->isUsed(ESelectivity::T))
    {
      for (Id i = 0, n = selectivity->getNQTEst(ESelectivity::T); i < n; i++)
      {
        db->deleteColumn(selectivity->getAddressQTEst(ESelectivity::T, i));
      }
    }
    if (!selectivity->isUsed(ESelectivity::Q))
    {
      for (Id i = 0, n = selectivity->getNQTEst(ESelectivity::Q); i < n; i++)
      {
        db->deleteColumn(selectivity->getAddressQTEst(ESelectivity::Q, i));
      }
    }
    return 0;
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Uniform Conditioning
   **
   ** \return  Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  anam         Block Hermite anamorphosis
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  colids0      Column IDs for storage
   ** \param[in]  colidEst     Column ID of the variable containing Kriging estimate
   ** \param[in]  colidStd     Column ID of the variable containing Variance of Kriging
   *estimate
   **
   *****************************************************************************/
  Id CalcAnamTransform::_uniformConditioning(
    Db* db,
    AnamHermite* anam,
    Selectivity* selectivity,
    const ColIDs& colids0,
    const ColID& colidEst,
    const ColID& colidStd)
  {
    //  anam->setFlagBound(1);
    Id nbpoly = anam->getNbPoly();
    Id ncuts = selectivity->getNCuts();

    /* Core allocation */

    VectorVectorDouble phi_b_zc(ncuts);

    /* Memorize the punctual Hermite polynomials */

    VectorDouble psi_hn = anam->getPsiHns();

    /* Add variables for storage */

    ColID colid_sV = db->addOneColumn("sV", TEST);
    if (colid_sV.empty()) return 1;
    ColID colid_yV = db->addOneColumn("yV", TEST);
    if (colid_yV.empty()) return 1;

    // Calculate the change of support coefficient

    double r_coef = anam->getRCoef();

    /* Transform zcuts into gaussian equivalent */

    const auto& ycuts = anam->rawToTransformVec(selectivity->getZcut());

    /* Fill the array phi_b_zc */

    for (Id icut = 0; icut < ncuts; icut++)
    {
      VectorDouble hn = hermitePolynomials(ycuts[icut], 1., nbpoly);
      phi_b_zc[icut] = hermiteCoefMetal(ycuts[icut], hn);
    }

    /* Computing S and Y on panels */

    double vv_min = MAXIMUM_BIG;
    double zv_min = MAXIMUM_BIG;
    double vv_max = MINIMUM_BIG;
    double zv_max = MINIMUM_BIG;
    double sv_min = MAXIMUM_BIG;
    double yv_min = MAXIMUM_BIG;
    double sv_max = MINIMUM_BIG;
    double yv_max = MINIMUM_BIG;

    for (Id iech = 0; iech < db->getNSample(); iech++)
    {
      if (!db->isActive(iech)) continue;
      anam->setPsiHns(psi_hn);
      anam->calculateMeanAndVariance();
      double zvstar = db->getValue(colidEst, iech);
      double varv = db->getValue(colidStd, iech);
      if (anamPointToBlock(anam, 0, varv, TEST, TEST)) continue;
      db->setValue(colid_sV, iech, anam->getRCoef());
      db->setValue(colid_yV, iech, anam->rawToTransformValue(zvstar));

      if (varv < vv_min) vv_min = varv;
      if (varv > vv_max) vv_max = varv;
      if (zvstar < zv_min) zv_min = zvstar;
      if (zvstar > zv_max) zv_max = zvstar;
    }

    /* Loop on the panels to compute the grade-tonnage functions */

    for (Id iech = 0; iech < db->getNSample(); iech++)
    {
      if (!db->isActive(iech)) continue;
      double sv = db->getValue(colid_sV, iech);
      double yv = db->getValue(colid_yV, iech);

      /* Loop on the cutoffs */

      for (Id icut = 0; icut < ncuts; icut++)
      {
        double yc = ycuts[icut];
        double ore =
          1.
          - law_cdf_gaussian(
            (yc - yv * sv / r_coef) / sqrt(1. - (sv / r_coef) * (sv / r_coef)));
        VectorDouble hn = hermitePolynomials(yv, 1., nbpoly);
        for (Id ih = 0; ih < nbpoly; ih++)
          hn[ih] *= pow(sv / r_coef, static_cast<double>(ih));
        double metal = hn.innerProduct(phi_b_zc[icut]);

        if (sv < sv_min) sv_min = sv;
        if (sv > sv_max) sv_max = sv;
        if (yv < yv_min) yv_min = yv;
        if (yv > yv_max) yv_max = yv;

        /* Storing the grade-tonnage functions */

        selectivity->setTest(icut, ore);
        selectivity->setQest(icut, metal);
      }
      selectivity->calculateBenefitAndGrade();
      selectivity->storeInDb(db, iech, colids0, TEST, TEST);
    }

    db->deleteColumn(colid_sV);
    db->deleteColumn(colid_yV);
    return 0;
  }

  /*****************************************************************************/
  /*!
   **  Correct the estimation and st. deviation of estimation if KO
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  iech         Rank of the sample
   ** \param[in]  colidEst     Column identifier of the Kriging estimate
   ** \param[in]  colidStd     Column identifier of the St, Deviation of Kriging estimate
   ** \param[in]  flag_OK      true when used in Ordinary Kriging
   **
   ** \param[out] krigest      Kriging estimation
   ** \param[out] krigstd      Standard deviation of the estimation error
   **
   ** \remarks In SK: krigstd returns the standard deviation of the estimation
   *error
   ** \remarks In OK: krigstd reads the square root of the estimation variance
   ** \remarks and returns the standard deviation
   **
   *****************************************************************************/
  void CalcAnamTransform::_correctForOK(
    Db* db,
    Id iech,
    const ColID& colidEst,
    const ColID& colidStd,
    bool flag_OK,
    double* krigest,
    double* krigstd)
  {
    DECLARE_UNUSED(flag_OK);
    *krigest = db->getValue(colidEst, iech);
    *krigstd = db->getValue(colidStd, iech);

    //  if (flag_OK)
    //  {
    //    double var2 = 1. - (*krigstd) * (*krigstd);
    //    double stdv = sqrt(var2);
    //    *krigstd  = stdv;
    //  }
  }

  /*****************************************************************************/
  /*!
   **  Prepare the vectors of estimation and st. dev.
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  colidEst     Column identifier of the Kriging estimate
   ** \param[in]  colidStd     Column identifier of the St, Deviation of Kriging estimate
   ** \param[in]  flag_OK      1 if kriging is performed with OK
   **
   ** \param[out] krigest      Vector of estamations
   ** \param[out] krigstd      Vector of standard deviation
   **
   *****************************************************************************/
  void CalcAnamTransform::_getVectorsForCE(
    Db* db,
    const ColID& colidEst,
    const ColID& colidStd,
    bool flag_OK,
    VectorDouble& krigest,
    VectorDouble& krigstd)
  {
    Id nech = db->getNSample();
    krigest.resize(nech);
    krigstd.resize(nech);
    for (Id iech = 0; iech < nech; iech++)
    {
      if (!db->isActive(iech)) continue;
      _correctForOK(
        db, iech, colidEst, colidStd, flag_OK, &krigest[iech], &krigstd[iech]);
    }
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Conditional value and variance in the Gaussian Model
   **
   ** \return Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  anam         Anamorphosis Hermite
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  colids0      Column IDs for the selectivity
   ** \param[in]  colidEst     Column identifier of the Kriging estimate
   ** \param[in]  colidStd     Column identifier of the St, Deviation of Kriging estimate
   ** \param[in]  nbsimu       Number of Monte Carlo simulations (0: Hermite)
   ** \param[in]  flag_OK      1 if kriging is performed with OK
   **
   *****************************************************************************/
  Id CalcAnamTransform::_ceZ(
    Db* db,
    const AnamHermite* anam,
    const Selectivity* selectivity,
    const ColIDs& colids0,
    const ColID& colidEst,
    const ColID& colidStd,
    Id nbsimu,
    bool flag_OK)
  {
    VectorDouble krigest, krigstd, valest, valstd;

    _getVectorsForCE(db, colidEst, colidStd, flag_OK, krigest, krigstd);

    if (nbsimu <= 0)
    {
      valest = hermiteCondExp(krigest, krigstd, anam->getPsiHns());
      valstd = hermiteCondStd(krigest, krigstd, anam->getPsiHns());
    }
    else
    {
      valest = MCCondExp(krigest, krigstd, anam->getPsiHns(), nbsimu);
      valstd = MCCondStd(krigest, krigstd, anam->getPsiHns(), nbsimu);
    }

    Id iptrEst = selectivity->getAddressQTEst(ESelectivity::Z);
    Id iptrStd = selectivity->getAddressQTStd(ESelectivity::Z);
    for (Id iech = 0; iech < db->getNSample(); iech++)
    {
      if (!db->isActive(iech)) continue;
      if (selectivity->isUsedEst(ESelectivity::Z))
        db->setValue(colids0[iptrEst], iech, valest[iech]);
      if (selectivity->isUsedStD(ESelectivity::Z))
        db->setValue(colids0[iptrStd], iech, valstd[iech]);
    }
    return (0);
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Tonnage by Conditional Expectation
   **
   ** \return Error return code
   **
   ** \param[in]  mode         1 for T (Proba. above); 2 for Proba. below
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  colids0      Column IDs for the selectivity
   ** \param[in]  colidEst     Rank of the Kriging estimate
   ** \param[in]  colidStd     Rank of the St, Deviation of Kriging estimate
   ** \param[in]  ycuts        Vector of Gaussian cutoffs
   ** \param[in]  nbsimu       Number of Monte Carlo simulations (0: Hermite)
   ** \param[in]  flag_OK      1 if kriging is performed with OK
   **
   *****************************************************************************/
  Id CalcAnamTransform::_ceT(
    Id mode,
    Db* db,
    const Selectivity* selectivity,
    const ColIDs& colids0,
    const ColID& colidEst,
    const ColID& colidStd,
    const VectorDouble& ycuts,
    Id nbsimu,
    bool flag_OK)
  {
    VectorDouble krigest, krigstd, valest, valstd;

    /* Loop on the samples */

    for (Id icut = 0; icut < selectivity->getNCuts(); icut++)
    {
      _getVectorsForCE(db, colidEst, colidStd, flag_OK, krigest, krigstd);

      if (nbsimu <= 0)
      {
        valest = hermiteIndicator(ycuts[icut], krigest, krigstd);
        valstd = hermiteIndicatorStd(ycuts[icut], krigest, krigstd);
      }
      else
      {
        valest = MCIndicator(ycuts[icut], krigest, krigstd, nbsimu);
        valstd = MCIndicatorStd(ycuts[icut], krigest, krigstd, nbsimu);
      }

      Id iptrEst = selectivity->getAddressQTEst(ESelectivity::T, icut);
      Id iptrStd = selectivity->getAddressQTStd(ESelectivity::T, icut);
      Id iptrProba = selectivity->getAddressQTEst(ESelectivity::PROP, icut);
      for (Id iech = 0; iech < db->getNSample(); iech++)
      {
        if (!db->isActive(iech)) continue;
        if (mode == 1)
        {
          if (selectivity->isUsedEst(ESelectivity::T))
            db->setValue(colids0[iptrEst], iech, valest[iech]);
          if (selectivity->isUsedStD(ESelectivity::T))
            db->setValue(colids0[iptrStd], iech, valstd[iech]);
        }
        else
        {
          if (selectivity->isUsedEst(ESelectivity::PROP))
            db->setValue(colids0[iptrProba], iech, 1. - valest[iech]);
        }
      }
    }
    return (0);
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Quantile by Conditional Expectation
   **
   ** \return Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  anam         Hermite anamorphosis
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  colids0      Column identifiers of the storage columns
   ** \param[in]  colidEst     Column identifier of the Kriging estimate
   ** \param[in]  colidStd     Column identifier of the Kriging St, Deviation
   ** \param[in]  proba        Probability threshold
   ** \param[in]  flag_OK      1 if kriging is performed with OK
   **
   *****************************************************************************/
  Id CalcAnamTransform::_ceQuant(
    Db* db,
    const AnamHermite* anam,
    const Selectivity* selectivity,
    const ColIDs& colids0,
    const ColID& colidEst,
    const ColID& colidStd,
    double proba,
    bool flag_OK)
  {
    double krigest, krigstd;

    Id iptrQuant = selectivity->getAddressQTEst(ESelectivity::QUANT);

    for (Id iech = 0; iech < db->getNSample(); iech++)
    {
      if (!db->isActive(iech)) continue;
      _correctForOK(db, iech, colidEst, colidStd, flag_OK, &krigest, &krigstd);
      double y = krigest + krigstd * law_invcdf_gaussian(proba);
      db->setValue(colids0[iptrQuant], iech, anam->transformToRawValue(y));
    }
    return (0);
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Metal Quantity by Conditional Expectation
   **
   ** \return Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  anam         Hermite anamorphosis
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  colids0      Starting storage address
   ** \param[in]  colidEst     Rank of the Kriging estimate
   ** \param[in]  colidStd     Rank of the St, Deviation of Kriging estimate
   ** \param[in]  ycuts        Array of the requested cutoffs (gaussian scale)
   ** \param[in]  nbsimu       Number of Monte Carlo simulations (0: Hermite)
   ** \param[in]  flag_OK      1 if kriging is performed with OK
   **
   *****************************************************************************/
  Id CalcAnamTransform::_ceQ(
    Db* db,
    const AnamHermite* anam,
    const Selectivity* selectivity,
    const ColIDs& colids0,
    const ColID& colidEst,
    const ColID& colidStd,
    const VectorDouble& ycuts,
    Id nbsimu,
    bool flag_OK)
  {
    VectorDouble krigest, krigstd, valest, valstd;

    /* Loop on the cutoffs */

    for (Id icut = 0; icut < selectivity->getNCuts(); icut++)
    {
      _getVectorsForCE(db, colidEst, colidStd, flag_OK, krigest, krigstd);

      if (nbsimu <= 0)
      {
        valest = hermiteMetal(ycuts[icut], krigest, krigstd, anam->getPsiHns());
        valstd =
          hermiteMetalStd(ycuts[icut], krigest, krigstd, anam->getPsiHns());
      }
      else
      {
        valest =
          MCMetal(ycuts[icut], krigest, krigstd, anam->getPsiHns(), nbsimu);
        valstd =
          MCMetalStd(ycuts[icut], krigest, krigstd, anam->getPsiHns(), nbsimu);
      }

      Id iptrEst = selectivity->getAddressQTEst(ESelectivity::Q, icut);
      Id iptrStd = selectivity->getAddressQTStd(ESelectivity::Q, icut);
      for (Id iech = 0; iech < db->getNSample(); iech++)
      {
        if (!db->isActive(iech)) continue;
        if (selectivity->isUsedEst(ESelectivity::Q))
          db->setValue(colids0[iptrEst], iech, valest[iech]);
        if (selectivity->isUsedStD(ESelectivity::Q))
          db->setValue(colids0[iptrStd], iech, valstd[iech]);
      }
    }
    return (0);
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Conventional Benefit by Conditional Expectation
   **
   ** \return Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  colids0      Column IDs for storage
   ** \param[in]  ycuts        Array of the requested cutoffs
   **
   *****************************************************************************/
  Id CalcAnamTransform::_ceB(
    Db* db,
    const Selectivity* selectivity,
    const ColIDs& colids0,
    const VectorDouble& ycuts)
  {
    double t, q;

    /* Loop on the cutoffs */

    for (Id icut = 0; icut < selectivity->getNCuts(); icut++)
    {
      Id iptrT = selectivity->getAddressQTEst(ESelectivity::T, icut);
      Id iptrQ = selectivity->getAddressQTEst(ESelectivity::Q, icut);
      Id iptrB = selectivity->getAddressQTEst(ESelectivity::B, icut);

      /* Loop on the samples */

      for (Id iech = 0; iech < db->getNSample(); iech++)
      {
        if (!db->isActive(iech)) continue;

        t = db->getValue(colids0[iptrT], iech);
        q = db->getValue(colids0[iptrQ], iech);
        db->setValue(colids0[iptrB], iech, q - t * ycuts[icut]);
      }
    }
    return (0);
  }

  /*****************************************************************************/
  /*!
   **  Calculate the Average Grade by Conditional Expectation
   **
   ** \return Error return code
   **
   ** \param[in]  db           Db structure containing the factors (Z-locators)
   ** \param[in]  selectivity  Selectivity structure
   ** \param[in]  colids0      Column IDs for storage
   **
   *****************************************************************************/
  Id CalcAnamTransform::_ceM(
    Db* db,
    const Selectivity* selectivity,
    const ColIDs& colids0)
  {
    double t, q;

    /* Loop on the cutoffs */

    for (Id icut = 0; icut < selectivity->getNCuts(); icut++)
    {
      Id iptrT = selectivity->getAddressQTEst(ESelectivity::T, icut);
      Id iptrQ = selectivity->getAddressQTEst(ESelectivity::Q, icut);
      Id iptrM = selectivity->getAddressQTEst(ESelectivity::M, icut);

      /* Loop on the samples */

      for (Id iech = 0; iech < db->getNSample(); iech++)
      {
        if (!db->isActive(iech)) continue;

        t = db->getValue(colids0[iptrT], iech);
        q = db->getValue(colids0[iptrQ], iech);
        db->setValue(colids0[iptrM], iech, (t > EPSILON3) ? q / t : TEST);
      }
    }
    return (0);
  }

  /*****************************************************************************/
  /*!
   **  Transform a point anamorphosis into a block anamorphosis
   **
   ** \return  Error return code
   **
   ** \param[in]  anam        Point anamorphosis -> Block anamorphosis [out]
   ** \param[in]  verbose     Verbose option
   ** \param[in]  cvv         Block variance
   ** \param[in]  coeff       Coefficient of change of support
   ** \param[in]  mu          Additional coefficient for Discrete case
   **
   ** \remark If 'coeff' is provided, it is used directly ('cvv' is ignored)
   ** \remark Otherwise, it is derived from 'cvv'
   **
   *****************************************************************************/
  Id anamPointToBlock(
    AAnam* anam,
    Id verbose,
    double cvv,
    double coeff,
    double mu)
  {
    if (anam == nullptr) return (1);
    double r_coef = 0.;
    AnamHermite* anam_hermite = dynamic_cast<AnamHermite*>(anam);
    AnamDiscreteDD* anam_discrete_DD = dynamic_cast<AnamDiscreteDD*>(anam);
    AnamDiscreteIR* anam_discrete_IR = dynamic_cast<AnamDiscreteIR*>(anam);

    /* Preliminary check */

    if (!FFFF(coeff) && (coeff < 0 || coeff > 1.))
    {
      messerr(
        "Change of support coefficient (%lf) must lie between 0 and 1.", coeff);
      return 1;
    }

    /* Dispatch according to the anamorphosis type */

    switch (anam->getType().toEnum())
    {
      case EAnam::E_HERMITIAN:

        if (FFFF(coeff))
        {
          r_coef = sqrt(anam->invertVariance(cvv));
          if (verbose)
          {
            mestitle(1, "Calculation of the Change of Support Coefficient");
            message("Average Block covariance      = %lf\n", cvv);
            message(
              "Change of support coefficient = %lf\n",
              anam_hermite->getRCoef());
          }
        }
        else
          r_coef = coeff;
        break;

      case EAnam::E_DISCRETE_DD:
        anam_discrete_DD->setMu(mu);
        if (FFFF(coeff))
        {
          r_coef = sqrt(anam->invertVariance(cvv));
          if (verbose)
          {
            mestitle(1, "Calculation of the Change of Support Coefficient");
            message(
              "Point Variance                = %lf\n",
              anam_discrete_DD->getVariance());
            message("Average Block covariance      = %lf\n", cvv);
            message(
              "Coefficient mu                = %lf\n",
              anam_discrete_DD->getMu());
            message(
              "Change of support coefficient = %lf\n",
              anam_discrete_DD->getSCoef());
          }
        }
        else
          r_coef = coeff;
        break;

      case EAnam::E_DISCRETE_IR:
        if (FFFF(coeff))
        {
          r_coef = sqrt(anam->invertVariance(cvv));
          if (verbose)
          {
            mestitle(1, "Calculation of the Change of Support Coefficient");
            message("Average Block covariance      = %lf\n", cvv);
            message(
              "Change of support coefficient = %lf\n",
              anam_discrete_IR->getRCoef());
          }
        }
        else
          r_coef = coeff;
        break;

      default:
        messerr("The change of support is not defined for this Anamorphosis");
        return 1;
    }

    /* Update the Point Anamorphosis into Block Anamorphosis */

    anam->updatePointToBlock(r_coef);

    return 0;
  }
} // namespace gstlrn
