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
#include "Stats/Classical.hpp"
#include "Basic/AStringable.hpp"
#include "Basic/String.hpp"
#include "Basic/Utilities.hpp"
#include "Basic/VectorHelper.hpp"
#include "Db/Db.hpp"
#include "Db/DbGrid.hpp"
#include "Enum/EOperator.hpp"
#include "Enum/EStatOption.hpp"
#include "Matrix/EigenVectors.hpp"
#include "Matrix/MatrixFactory.hpp"
#include "Matrix/MatrixSymmetric.hpp"
#include "Matrix/Table.hpp"
#include "Model/Model.hpp"
#include "Polygon/Polygons.hpp"
#include "Space/SpaceRN.hpp"
#include "Space/SpaceTarget.hpp"
#include "Variogram/Vario.hpp"
#include "geoslib_define.h"

#include <cmath>
#include <cstring>

namespace gstlrn
{
  /****************************************************************************/
  /*!
   **  Check the operator name
   **
   ** \return  1 if the operator is valid; 0 otherwise
   **
   ** \param[in]  oper A EStatOption item
   ** \param[in]  flag_multi  1 if multivariate operator is authorized
   ** \param[in]  flag_indic  1 if indicator ("plus","minus","zero") is authorized
   ** \param[in]  flag_sum    1 if sum of variable is authorized
   ** \param[in]  flag_median 1 if median is authorized
   ** \param[in]  flag_qt     1 if QT ("ore","metal") is authorized
   **
   ** \remarks If an error occurred, the message is printed
   **
   *****************************************************************************/
  bool _operStatisticsCheck(
    const EStatOption& oper,
    Id flag_multi,
    Id flag_indic,
    Id flag_sum,
    Id flag_median,
    Id flag_qt)
  {
    bool valid;

    /* Initializations */

    valid = false;

    /* Monovariate check */

    if (oper == EStatOption::NUM) valid = true;
    if (oper == EStatOption::MEAN) valid = true;
    if (oper == EStatOption::VAR) valid = true;
    if (oper == EStatOption::CORR) valid = true;
    if (oper == EStatOption::STDV) valid = true;
    if (oper == EStatOption::MINI) valid = true;
    if (oper == EStatOption::MAXI) valid = true;
    if (flag_sum)
    {
      if (oper == EStatOption::SUM) valid = true;
    }
    if (flag_median)
    {
      if (oper == EStatOption::MEDIAN) valid = true;
    }

    /* Multivariate check */

    if (flag_multi)
    {
      if (oper == EStatOption::MEAN2) valid = true;
      if (oper == EStatOption::VAR2) valid = true;
      if (oper == EStatOption::STDV2) valid = true;
      if (flag_sum)
      {
        if (oper == EStatOption::SUM2) valid = true;
      }
    }

    /* Indicator check */

    if (flag_indic)
    {
      if (oper == EStatOption::PLUS) valid = true;
      if (oper == EStatOption::MOINS) valid = true;
      if (oper == EStatOption::ZERO) valid = true;
    }

    /* QT variables check */

    if (flag_qt)
    {
      if (oper == EStatOption::ORE) valid = true;
      if (oper == EStatOption::METAL) valid = true;
    }

    if (!valid) messerr("Invalid operator");

    return (valid);
  }

  /****************************************************************************/
  /*!
   **  Update the proportions
   **
   ** \param[in]  dbin       Db for the input grid
   ** \param[in]  indg       Array of grid indices
   ** \param[in]  nfacies    Number of facies
   **
   ** \param[out] prop       Array of proportions
   **
   *****************************************************************************/
  void _updateProportions(
    DbGrid* dbin,
    VectorInt& indg,
    Id nfacies,
    VectorDouble& prop)
  {
    Id rank = dbin->getGrid().indiceToRank(indg);
    Id ifac = static_cast<Id>(dbin->getValue(RoleID(ERole::Z, 0), rank));
    if (ifac < 1 || ifac > nfacies) return;
    prop[ifac - 1] += 1.;
  }

  /****************************************************************************/
  /*!
   **  Update the transitions
   **
   ** \param[in]  dbin       DbGrid for the input grid
   ** \param[in]  pos        Rank of the montee axis
   ** \param[in]  indg       Array of grid indices
   ** \param[in]  nfacies    Number of facies
   ** \param[in]  orient     Orientation
   **
   ** \param[out] trans      Array of transitions
   **
   *****************************************************************************/
  void _updateTransition(
    DbGrid* dbin,
    Id pos,
    VectorInt& indg,
    Id nfacies,
    Id orient,
    VectorDouble& trans)
  {
    Id jpos = indg[pos] + orient;
    if (jpos <= 0 || jpos >= dbin->getNX(pos)) return;
    Id ifac1 = static_cast<Id>(
      dbin->getValue(RoleID(ERole::Z, 0), dbin->getGrid().indiceToRank(indg)));
    indg[pos] += orient;
    Id ifac2 = static_cast<Id>(
      dbin->getValue(RoleID(ERole::Z, 0), dbin->getGrid().indiceToRank(indg)));
    indg[pos] -= orient;

    if (ifac1 < 1 || ifac1 > nfacies || ifac2 < 1 || ifac2 > nfacies) return;
    trans[(ifac1 - 1) * nfacies + (ifac2 - 1)] += 1.;
  }

  /****************************************************************************/
  /*!
   **  Scale the proportions and store the proportions
   **
   ** \param[in]  dbout      Db for the output grid
   ** \param[in]  colids     Column IDs for writing
   ** \param[in]  iech       Rank of the target sample
   ** \param[in]  nitem      Number of items
   ** \param[in]  tab        Array of cumulative statistics
   **
   *****************************************************************************/
  void _scaleAndAffect(
    Db* dbout,
    const ColIDs& colids,
    Id iech,
    Id nitem,
    VectorDouble& tab)
  {
    double value;

    double total = 0.;
    for (Id ifac = 0; ifac < nitem; ifac++) total += tab[ifac];

    for (Id ifac = 0; ifac < nitem; ifac++)
    {
      if (total <= 0.)
        value = TEST;
      else
        value = tab[ifac] / total;
      dbout->setValue(colids[ifac], iech, value);
    }
  }

  /****************************************************************************/
  /*!
   **  Check the operator name is mentioned within a list
   **
   ** \return  true if the operator is mentioned; false otherwise
   **
   ** \param[in]  opers Array of operators
   ** \param[in]  refe  Reference operator
   **
   ** \remarks If the array 'opers' if empty, any name is considered as valid
   **
   *****************************************************************************/
  bool
    _operExists(const std::vector<EStatOption>& opers, const EStatOption& refe)
  {
    Id noper = static_cast<Id>(opers.size());
    if (noper == 0) return true;
    for (Id i = 0; i < noper; i++)
    {
      if (opers[i] == refe) return true;
    }
    return false;
  }

  /****************************************************************************/
  /*!
   **  Copy the multivariate into monovariate statistics (before printout)
   **
   ** \param[in]  ncol  Dimension of the (square) matrix
   ** \param[in,out]  tab   Array to be refactored
   **
   *****************************************************************************/
  void _refactor(Id ncol, VectorDouble& tab)
  {
    Id ix, iy;

    for (ix = 0; ix < ncol; ix++)
      for (iy = 0; iy < ncol; iy++) tab[ix * ncol + iy] = tab[iy * ncol + iy];
  }

  /****************************************************************************/
  /*!
   **  Copy the multivariate or monovariate statistics into the returned array
   **
   ** \param[in]  nx    First dimension of the matrix
   ** \param[in]  ny    First dimension of the matrix
   ** \param[in]  tabin Array to be refactored
   **
   ** \param[out]  tabout Array to be refactored
   **
   *****************************************************************************/
  void
    _copyResults(Id nx, Id ny, const VectorDouble& tabin, VectorDouble& tabout)
  {
    Id ix, iy, lec;

    for (ix = lec = 0; ix < nx; ix++)
      for (iy = 0; iy < ny; iy++, lec++) tabout[lec] = tabin[lec];
  }

  /****************************************************************************/
  /*!
   **  Calculate the indices of the cell neighboring a target cell
   **
   ** \param[in]  ndim   Space dimension
   ** \param[in]  radius Neighborhood radius
   ** \param[in]  rank0  Rank of the neighbor
   ** \param[in]  indg0  Array of indices of the target cell
   **
   ** \param[out] indg   Array of indices of the neighboring cell
   **
   *****************************************************************************/
  void _neighboringCell(
    Id ndim,
    Id radius,
    Id rank0,
    const VectorInt& indg0,
    VectorInt& indg)
  {
    Id nei1d, value, divid, count, reste, ratio, idim;

    /* Initializations */

    nei1d = 2 * radius + 1;
    count = static_cast<Id>(pow(nei1d, static_cast<double>(ndim)));
    value = rank0;

    /* Loop on the space dimensions */

    divid = count;
    for (Id jdim = 0; jdim < ndim; jdim++)
    {
      idim = ndim - jdim - 1;
      divid /= nei1d;
      ratio = value / divid;
      reste = value - ratio * divid;
      value = reste;
      indg[idim] = indg0[idim] + ratio - radius;
    }
  }

  /****************************************************************************/
  /*!
   **  Calculate the quantile which corresponds to a given probability
   **
   ** \return  Quantile value
   **
   ** \param[in]  tab   Array of outcomes per sample
   ** \param[in]  ntab  Number of active values
   ** \param[in]  proba Probability value (between 0 and 1)
   **
   *****************************************************************************/
  double _getQuantile(VectorDouble& tab, Id ntab, double proba)
  {
    Id rank;
    double p1, p2, v1, v2, value;

    if (FFFF(proba)) return (TEST);

    VH::sortInPlace(tab, true, ntab);
    rank = static_cast<Id>(proba * static_cast<double>(ntab));
    v1 = tab[rank];

    if (rank < ntab - 1)
    {
      v2 = tab[rank + 1];
      p1 = static_cast<double>(rank) / static_cast<double>(ntab);
      p2 = static_cast<double>(1 + rank) / static_cast<double>(ntab);
      value = v1 + (proba - p1) * (v2 - v1) / (p2 - p1);
    }
    else
    {
      value = v1;
    }
    return (value);
  }

  VectorString statOptionToName(const std::vector<EStatOption>& opers)
  {
    VectorString names;
    for (Id i = 0; i < static_cast<Id>(opers.size()); i++)
    {
      const EStatOption& oper = opers[i];
      names.push_back(String{oper.getKey()});
    }
    return names;
  }

  std::vector<EStatOption> KeysToStatOptions(const VectorString& opers)
  {
    std::vector<EStatOption> options;

    for (Id i = 0; i < static_cast<Id>(opers.size()); i++)
    {
      EStatOption opt = EStatOption::fromKey(opers[i]);
      if (opt != EStatOption::UNDEFINED) options.push_back(opt);
    }
    return options;
  }

  /**
   * \copydoc STATS_2
   *
   * Store several statistics calculated on a set of variables of a Db and store them
   * in this same Db in variables already created.
   * These functions should not be used in Target Language.
   */
  void dbStatisticsVariables(
    Db* db,
    const VectorString& names,
    const std::vector<EStatOption>& opers,
    const ColIDs& colidsOut,
    double proba,
    double vmin,
    double vmax)
  {
    Id noper = static_cast<Id>(opers.size());
    if (noper <= 0) return;
    if (names.empty()) return;
    auto colidsIn = db->resolveMultID(names);
    if (colidsIn.empty()) return;
    Id ncol = static_cast<Id>(colidsIn.size());
    auto ntot = db->getSumNVersions(colidsIn);
    if (ntot <= 0) return;

    /* Loop on the samples */

    VectorDouble local(ntot);
    for (Id iech = 0; iech < db->getNSample(); iech++)
    {
      if (!db->isActive(iech)) continue;

      /* Loop on the variables */

      Id neff = 0;
      Id nperc = 0;
      double mean = 0.;
      double var = 0.;
      double stdv = 0.;
      double sum = 0.;
      double metal = 0.;
      double mini = MAXIMUM_BIG;
      double maxi = MINIMUM_BIG;
      for (Id icol = 0; icol < ncol; icol++)
      {
        auto nversion = db->getNVersions(colidsIn[icol]);
        for (Id version = 0; version < nversion; version++)
        {
          double value = db->getValue(colidsIn[icol].setVersion(version), iech);
          if (FFFF(value)) continue;

          local[neff] = value;
          neff++;
          mean += value;
          sum += value;
          var += value * value;
          if (value < mini) mini = value;
          if (value > maxi) maxi = value;
          if (!FFFF(vmin) && value < vmin) continue;
          if (!FFFF(vmax) && value > vmax) continue;
          metal += value;
          nperc++;
        }
      }

      // Normalization

      if (neff > 0)
      {
        mean /= neff;
        var = var / neff - mean * mean;
        stdv = (var >= 0) ? sqrt(var) : 0.;
      }

      /* Set the return array */

      for (Id i = 0; i < noper; i++)
      {
        double tab = TEST;
        if (neff > 0)
        {
          if (opers[i] == EStatOption::NUM)
            tab = static_cast<double>(neff);
          else if (opers[i] == EStatOption::MEAN)
            tab = mean;
          else if (opers[i] == EStatOption::VAR)
            tab = var;
          else if (opers[i] == EStatOption::STDV)
            tab = stdv;
          else if (opers[i] == EStatOption::MINI)
            tab = mini;
          else if (opers[i] == EStatOption::MAXI)
            tab = maxi;
          else if (opers[i] == EStatOption::SUM)
            tab = sum;
          else if (opers[i] == EStatOption::PROP || opers[i] == EStatOption::T)
            tab = static_cast<double>(nperc) / static_cast<double>(neff);
          else if (opers[i] == EStatOption::QUANT)
            tab = _getQuantile(local, neff, proba);
          else if (opers[i] == EStatOption::Q)
            tab = metal / static_cast<double>(neff);
          else if (opers[i] == EStatOption::M)
            tab = (nperc > 0) ? metal / static_cast<double>(nperc) : TEST;
          else if (opers[i] == EStatOption::B)
            tab =
              (!FFFF(vmin)) ? (metal - vmin) / static_cast<double>(neff) : TEST;
          else
            return;
        }
        db->setValue(colidsOut[i], iech, tab);
      }
    }
  }

  /**
   * \copydoc STATS_0
   *
   * @param opers      List of the operator ranks
   * @param flagIso    Restrain statistics to isotopic samples
   * @param proba      Probability value (between 0 and 1)
   * @param vmin       Minimum threshold
   * @param vmax       Maximum threshold
   *
   * @return A Table containing the results
   */
  Table dbStatisticsMono(
    const Db* db,
    const VectorString& names,
    const std::vector<EStatOption>& opers,
    bool flagIso,
    double proba,
    double vmin,
    double vmax,
    const String& title)
  {
    Table table;

    Id noper = static_cast<Id>(opers.size());
    if (noper <= 0) return table;
    if (names.empty()) return table;
    auto colids = db->resolveMultID(names);
    if (colids.empty()) return table;
    Id ncol = static_cast<Id>(colids.size());
    auto ntot = db->getSumNVersions(colids);
    if (ntot <= 0) return table;
    Id nech = db->getNSample();

    // Find the Isotopic samples (conditional to 'flagIso')

    VectorDouble tab;
    VectorDouble local(nech, 0.);
    VectorBool accept(nech, true);
    for (Id iech = 0; iech < nech; iech++)
    {
      accept[iech] = false;
      if (!db->isActive(iech)) continue;
      accept[iech] = true;
      Id nundef = 0;
      for (Id icol = 0; icol < ncol; icol++)
      {
        auto nversion = db->getNVersions(colids[icol]);
        for (Id version = 0; version < nversion && nundef <= 0; version++)
        {
          double value = db->getValue(colids[icol].setVersion(version), iech);
          if (FFFF(value)) nundef++;
        }
      }
      if (flagIso && nundef > 0) accept[iech] = false;
    }

    // Loop on the attributes
    auto nrow = 0;
    for (Id icol = 0; icol < ncol; icol++)
    {
      // Loop on the versions of the attribute
      auto nversion = db->getNVersions(colids[icol]);
      for (Id version = 0; version < nversion; version++)
      {
        nrow++;
        Id neff = 0;
        Id nperc = 0;
        double mean = 0.;
        double var = 0.;
        double stdv = 0.;
        double sum = 0.;
        double metal = 0.;
        double mini = MAXIMUM_BIG;
        double maxi = MINIMUM_BIG;
        double median = TEST;
        VectorDouble valmed;

        // Loop on the samples
        for (Id iech = 0; iech < nech; iech++)
        {
          if (!accept[iech]) continue;
          double value = db->getValue(colids[icol].setVersion(version), iech);
          // Skip TEST values (this test is necessary when flagIso is set to FALSE)
          if (FFFF(value)) continue;

          local[neff] = value;
          neff++;
          mean += value;
          sum += value;
          var += value * value;
          if (value < mini) mini = value;
          if (value > maxi) maxi = value;
          if (!FFFF(vmin) && value < vmin) continue;
          if (!FFFF(vmax) && value > vmax) continue;
          metal += value;
          valmed.push_back(value);
          nperc++;
        }

        // Normalization

        if (neff > 0)
        {
          mean /= neff;
          var = var / neff - mean * mean;
          stdv = (var >= 0) ? sqrt(var) : 0.;
          VH::sortInPlace(valmed);
          if (isOdd(neff))
            median = valmed[neff / 2];
          else
          {
            median = 0.5 * (valmed[neff / 2] + valmed[neff / 2 - 1]);
          }
        }

        // Constitute the array to be printed

        for (Id i = 0; i < noper; i++)
        {
          if (neff > 0)
          {
            if (opers[i] == EStatOption::TOTAL)
              tab.push_back(static_cast<double>(nech));
            else if (opers[i] == EStatOption::NUM)
              tab.push_back(static_cast<double>(neff));
            else if (opers[i] == EStatOption::MEAN)
              tab.push_back(mean);
            else if (opers[i] == EStatOption::VAR)
              tab.push_back(var);
            else if (opers[i] == EStatOption::STDV)
              tab.push_back(stdv);
            else if (opers[i] == EStatOption::MINI)
              tab.push_back(mini);
            else if (opers[i] == EStatOption::MAXI)
              tab.push_back(maxi);
            else if (opers[i] == EStatOption::SUM)
              tab.push_back(sum);
            else if (opers[i] == EStatOption::PROP
                     || opers[i] == EStatOption::T)
              tab.push_back(
                static_cast<double>(nperc) / static_cast<double>(neff));
            else if (opers[i] == EStatOption::QUANT)
              tab.push_back(_getQuantile(local, neff, proba));
            else if (opers[i] == EStatOption::Q)
              tab.push_back(metal / static_cast<double>(neff));
            else if (opers[i] == EStatOption::M)
              tab.push_back(
                (nperc > 0) ? metal / static_cast<double>(nperc) : TEST);
            else if (opers[i] == EStatOption::B)
              tab.push_back(
                (!FFFF(vmin)) ? (metal - vmin) / static_cast<double>(neff)
                              : TEST);
            else if (opers[i] == EStatOption::MEDIAN)
              tab.push_back(median);
            else
            {
              messerr(
                "The operator %s is not calculated yet", opers[i].getKey());
              return table;
            }
          }
          else
          {
            if (opers[i] == EStatOption::NUM)
              tab.push_back(static_cast<double>(neff));
            else if (opers[i] == EStatOption::MEAN
                     || opers[i] == EStatOption::VAR
                     || opers[i] == EStatOption::STDV
                     || opers[i] == EStatOption::MINI
                     || opers[i] == EStatOption::MAXI
                     || opers[i] == EStatOption::SUM
                     || opers[i] == EStatOption::PROP
                     || opers[i] == EStatOption::QUANT
                     || opers[i] == EStatOption::T || opers[i] == EStatOption::Q
                     || opers[i] == EStatOption::M || opers[i] == EStatOption::B
                     || opers[i] == EStatOption::MEDIAN)
              tab.push_back(TEST);
            else
            {
              messerr(
                "The operator %s is not calculated yet", opers[i].getKey());
              return table;
            }
          }
        }
      }
    }

    if (title.empty())
      table.setSkipTitle(true);
    else
      table.setTitle(title);
    table.setSkipDescription(true);
    table.resetFromVD(nrow, noper, tab, false);

    for (Id icol = 0, irow = 0; icol < ncol; icol++)
    {
      auto nversion = db->getNVersions(colids[icol]);
      for (Id version = 0; version < nversion; version++, irow++)
        table.setRowName(
          irow, db->getName(colids[icol].setVersion(version), true));
    }
    for (Id icol = 0; icol < noper; icol++)
    {
      table.setColumnName(icol, String{opers[icol].getDescr()});
      if (opers[icol] == EStatOption::NUM || opers[icol] == EStatOption::TOTAL)
        table.setColumnIdType(icol, true);
    }

    return table;
  }

  Table dbStatisticsCategoryMono(
    const Db* db,
    const VectorString& names,
    const String& title,
    Id maxNClass)
  {
    Table table;

    if (names.empty()) return table;
    auto colids = db->resolveMultID(names);
    if (colids.empty()) return table;
    Id ncol = static_cast<Id>(colids.size());
    auto ntot = db->getSumNVersions(colids);
    if (ntot <= 0) return table;
    Id nech = db->getNSample();
    std::stringstream sstr;

    // Loop on the columns

    Id nmask, ntest, nout;
    VectorDouble tab, wgt;
    VectorString rowNames;
    VectorDouble tabval;
    for (Id icol = 0; icol < ncol; icol++)
    {
      auto nversion = db->getNVersions(colids[icol]);
      for (Id version = 0; version < nversion; version++)
      {
        tab = db->getColumn(colids[icol].setVersion(version), true, true);
        wgt = db->getWeights(true);
        StatResults stats = ut_statistics(
          static_cast<Id>(tab.size()), tab.data(), NULL, wgt.data());

        auto nameRadix = db->getName(colids[icol].setVersion(version), true);

        if (stats.nvalid <= 0) continue;
        {
          double vmin = floor(stats.mini - 0.5);
          double vmax = ceil(stats.maxi + 0.5);
          Id nclass = MIN(maxNClass, static_cast<Id>(vmax - vmin) + 1);
          VectorInt classe(nclass);
          ut_classify(
            static_cast<Id>(tab.size()), tab.data(), NULL, nclass, vmin, 1.,
            &nmask, &ntest, &nout, classe.data());

          for (Id iclass = 0; iclass < nclass; iclass++)
          {
            if (classe[iclass] <= 0) continue;
            double vlow = vmin + iclass;
            double vhigh = vmin + iclass + 1;
            rowNames.push_back(nameRadix);

            tabval.push_back(vlow);
            tabval.push_back(vhigh);
            tabval.push_back(nech);
            tabval.push_back(static_cast<double>(classe[iclass]));
            tabval.push_back(100. * classe[iclass] / stats.nvalid);
          }
        }
      }
    }

    // Title for the Table and set the column names

    auto ncolTable = 5;
    if (title.empty())
      table.setSkipTitle(true);
    else
      table.setTitle(title);
    auto nrow = static_cast<Id>(rowNames.size());
    table.resetFromVD(nrow, ncolTable, tabval, false);
    table.setSkipDescription(true);

    table.setColumnName(0, "Lower");
    table.setColumnName(1, "Upper");
    table.setColumnName(2, "NTotal");
    table.setColumnName(3, "NbClass");
    table.setColumnName(4, "Nb(%)");

    for (Id irow = 0; irow < nrow; irow++)
      table.setRowName(irow, rowNames[irow]);

    return table;
  }

  /****************************************************************************/
  /*!
   **  Considering that the Unique variable is a Facies (positive integer)
   **  returns the vector of proportions

   ** \return  The vector of proportions per Facies
   **
   ** \param[in]  db         Db structure
   **
   *****************************************************************************/
  VectorDouble dbStatisticsFacies(Db* db)
  {
    VectorDouble props;

    if (db->getNLoc(ELoc::Z) != 1)
    {
      messerr(
        "This function requires the number of variables (%d) to be equal to "
        "1",
        db->getNLoc(ELoc::Z));
      return props;
    }
    Id nech = db->getNSample();
    Id nfac = db->getNFacies();

    // Calculate the proportions

    props.resize(nfac, 0.);
    Id neff = 0;
    for (Id iech = 0; iech < nech; iech++)
    {
      if (!db->isActiveAndDefined(iech, 0)) continue;
      Id ifac = static_cast<Id>(db->getValue(RoleID(ERole::Z, 0), iech));
      if (ifac <= 0) continue;
      props[ifac - 1] += 1.;
      neff++;
    }

    // Normalization

    if (neff > 0)
    {
      for (Id ifac = 0; ifac < nfac; ifac++)
        props[ifac] /= static_cast<double>(neff);
    }
    return props;
  }

  /****************************************************************************/
  /*!
   **  Considering that the Unique variable is an Indicator (0 or 1)
   **  returns the proportion of 1
   **
   ** \return  The vector of proportions per Facies
   **
   ** \param[in]  db         Db structure
   **
   *****************************************************************************/
  double dbStatisticsIndicator(Db* db)
  {
    if (db->getNLoc(ELoc::Z) != 1)
    {
      messerr(
        "This function requires the number of variables (%d) to be equal to "
        "1",
        db->getNLoc(ELoc::Z));
      return TEST;
    }

    // Calculate the proportions

    double prop = 0.;
    Id neff = 0;
    for (Id iech = 0; iech < db->getNSample(); iech++)
    {
      if (!db->isActiveAndDefined(iech, 0)) continue;
      Id ifac = static_cast<Id>(db->getValue(RoleID(ERole::Z, 0), iech));
      if (ifac == 1) prop += 1.;
      neff++;
    }

    // Normalization

    if (neff > 0) prop = prop / neff;
    return prop;
  }

  /**
   * \copydoc STATS_0
   *
   * @param flagIso    Restrain statistics to isotopic samples
   *
   * @return A Table containing the correlation matrix
   */
  Table dbStatisticsCorrel(
    const Db* db,
    const VectorString& names,
    bool flagIso,
    const String& title)
  {
    Table table;

    auto colids = db->resolveMultID(names);
    if (colids.empty()) return table;
    Id ncol = static_cast<Id>(colids.size());
    auto ntot = db->getSumNVersions(colids);
    if (ntot <= 0) return table;

    /* Core allocation */

    VectorDouble data(ntot, 0.);
    VectorDouble mean(ntot, 0.);
    VectorDouble var(ntot, 0.);
    VectorDouble num(ntot, 0.);
    VectorDouble cov(ntot * ntot, 0.);

    /* Loop on the samples */

    Id numiso = 0;
    Id ijtot = 0;
    for (Id iech = 0, nech = db->getNSample(); iech < nech; iech++)
    {
      if (!db->isActive(iech)) continue;

      /* Look for isotopic sample */

      Id nundef = 0;
      for (Id icol = 0, itot = 0; icol < ncol; icol++)
      {
        auto nversion = db->getNVersions(colids[icol]);
        for (Id version = 0; version < nversion; version++, itot++)
        {
          data[itot] = db->getValue(colids[icol].setVersion(version), iech);
          if (FFFF(data[itot])) nundef++;
        }
      }
      if (flagIso && nundef > 0) continue;

      /* Calculate the 1-point statistics */

      for (Id itot = 0; itot < ntot; itot++)
      {
        if (FFFF(data[itot])) continue;
        num[itot] += 1.;
        mean[itot] += data[itot];
        var[itot] += data[itot] * data[itot];
      }
      if (nundef > 0) continue;

      numiso++;
      for (Id itot = ijtot = 0; itot < ntot; itot++)
        for (Id jtot = 0; jtot < ntot; jtot++, ijtot++)
          cov[ijtot] += data[itot] * data[jtot];
    }

    /* Normalization */

    for (Id itot = 0; itot < ntot; itot++)
    {
      if (num[itot] > 0)
      {
        mean[itot] /= num[itot];
        var[itot] /= num[itot];
        var[itot] -= mean[itot] * mean[itot];
        if (var[itot] <= 0) var[itot] = 0.;
      }
    }
    if (numiso > 0)
    {
      for (Id itot = ijtot = 0; itot < ntot; itot++)
        for (Id jtot = 0; jtot < ntot; jtot++, ijtot++)
        {
          cov[ijtot] /= numiso;
          cov[ijtot] -= mean[itot] * mean[jtot];
          cov[ijtot] /= sqrt(var[itot] * var[jtot]);
        }
    }

    // Store the results in the symmetric square matrix

    if (title.empty())
      table.setSkipTitle(true);
    else
      table.setTitle(title);
    table.setSkipDescription(true);
    table.resetFromVD(ntot, ntot, cov, false);

    for (Id icol = 0, irow = 0; icol < ncol; icol++)
    {
      auto nversion = db->getNVersions(colids[icol]);
      for (Id version = 0; version < nversion; version++, irow++)
      {
        table.setRowName(
          irow, db->getName(colids[icol].setVersion(version), true));
        table.setColumnName(
          irow, db->getName(colids[icol].setVersion(version), true));
      }
    }

    return table;
  }

  /**
   * @brief Calculate the variance-covariance matrix on the isotopic data set
   * from the Z-locator variables
   *
   * @param db Target Data Base
   */
  MatrixSymmetric dbVarianceMatrix(const Db* db)
  {
    Id nvar = db->getNLoc(ELoc::Z);
    VectorDouble data(nvar, 0.);
    VectorDouble mean(nvar, 0.);
    MatrixSymmetric mat(nvar);

    /* Loop on the samples */

    Id numiso = 0;
    for (Id iech = 0; iech < db->getNSample(); iech++)
    {
      if (!db->isActive(iech)) continue;

      /* Look for isotopic sample */

      Id nundef = 0;
      for (Id ivar = 0; ivar < nvar; ivar++)
      {
        data[ivar] = db->getValue(RoleID(ERole::Z, ivar), iech);
        if (FFFF(data[ivar])) nundef++;
      }
      if (nundef > 0) continue;

      // Update the 1-point statistics
      for (Id ivar = 0; ivar < nvar; ivar++) mean[ivar] += data[ivar];

      // Update the variance-covariance matrix
      for (Id ivar = 0; ivar < nvar; ivar++)
        for (Id jvar = 0; jvar <= ivar; jvar++)
          mat.updValue(ivar, jvar, EOperator::ADD, data[ivar] * data[jvar]);
      numiso++;
    }
    if (numiso <= 0) return mat;

    /* Normalization */

    for (Id ivar = 0; ivar < nvar; ivar++) mean[ivar] /= numiso;

    for (Id ivar = 0; ivar < nvar; ivar++)
      for (Id jvar = 0; jvar <= ivar; jvar++)
      {
        double value = mat.getValue(ivar, jvar);
        value = value / numiso - mean[ivar] * mean[jvar];
        mat.setValue(ivar, jvar, value);
      }

    return mat;
  }

  /****************************************************************************/
  /*!
   **  Calculates the "montee" from a grid into a 1-D grid
   **
   ** \return  Error return code
   **
   ** \param[in]  dbin       Db for the input grid
   ** \param[in]  dbout      Db for the output grid
   ** \param[in]  pos        Rank of the montee axis (starting from 0)
   ** \param[in]  nfacies    Number of facies
   ** \param[in]  radius     Radius of the neighborhood
   **
   *****************************************************************************/
  Id statisticsProportion(
    DbGrid* dbin,
    DbGrid* dbout,
    Id pos,
    Id nfacies,
    Id radius)
  {
    Id ndim = dbin->getNDim();
    if (ndim != 2 && ndim != 3)
    {
      messerr("This function is limited to 2-D or 3-D input grids");
      return 1;
    }
    if (pos < 0 || pos >= ndim)
    {
      messerr(
        "The rank of the 'montee' axis should lie between 1 and %d", ndim);
      return 1;
    }
    if (dbin->getNX(pos) != dbout->getNX(0)
        || dbin->getX0(pos) != dbout->getX0(0)
        || dbin->getDX(pos) != dbout->getDX(0))
    {
      messerr("The 1-D output grid does not match input grid");
      return 1;
    }
    if (!dbin->isNVarComparedTo(1)) return 1;

    /* Core allocation */

    Id ngrid = dbin->getNX(pos);
    VectorDouble prop(nfacies, 0.);
    VectorInt indg(ndim);

    /* Create the new variables in the output file */

    auto colids = dbout->addEmptyColumns(VectorString(), TEST, 0, nfacies);
    if (colids.empty()) return 1;

    /* Loop on the elements of the output grid */

    for (Id iech = 0; iech < ngrid; iech++)
    {
      for (Id ifac = 0; ifac < nfacies; ifac++) prop[ifac] = 0.;

      if (ndim == 2)
      {
        Id aux1 = (pos + 1) % ndim;
        for (Id ishift = -radius; ishift <= radius; ishift++)
        {
          indg[pos] = iech + ishift;
          if (indg[pos] < 0 || indg[pos] >= ngrid) continue;
          for (Id i1 = 0; i1 < dbin->getNX(aux1); i1++)
          {
            indg[aux1] = i1;
            _updateProportions(dbin, indg, nfacies, prop);
          }
          _scaleAndAffect(dbout, colids, iech, nfacies, prop);
        }
      }
      else
      {
        Id bux1 = (pos + 1) % ndim;
        Id bux2 = (pos + 2) % ndim;
        Id aux1 = MIN(bux1, bux2);
        Id aux2 = MAX(bux1, bux2);
        for (Id ishift = -radius; ishift <= radius; ishift++)
        {
          indg[pos] = iech + ishift;
          if (indg[pos] < 0 || indg[pos] >= ngrid) continue;
          for (Id i1 = 0; i1 < dbin->getNX(aux1); i1++)
            for (Id i2 = 0; i2 < dbin->getNX(aux2); i2++)
            {
              indg[aux1] = i1;
              indg[aux2] = i2;
              _updateProportions(dbin, indg, nfacies, prop);
            }
          _scaleAndAffect(dbout, colids, iech, nfacies, prop);
        }
      }
    }
    return 0;
  }

  /****************************************************************************/
  /*!
   **  Calculates the transition from a grid into a 1-D grid
   **
   ** \return  Error return code
   **
   ** \param[in]  dbin       Db for the input grid
   ** \param[in]  dbout      Db for the output grid
   ** \param[in]  pos        Rank of the montee axis (starting from 0)
   ** \param[in]  nfacies    Number of facies
   ** \param[in]  radius     Radius of the neighborhood
   ** \param[in]  orient     Orientation (+1 or -1)
   **
   *****************************************************************************/
  Id statisticsTransition(
    DbGrid* dbin,
    DbGrid* dbout,
    Id pos,
    Id nfacies,
    Id radius,
    Id orient)
  {
    Id ndim = dbin->getNDim();
    if (ndim != 2 && ndim != 3)
    {
      messerr("This function is limited to 2-D or 3-D input grids");
      return 1;
    }
    if (pos < 0 || pos >= ndim)
    {
      messerr(
        "The rank of the 'montee' axis should lie between 1 and %d", ndim);
      return 1;
    }
    if (dbin->getNX(pos) != dbout->getNX(0)
        || dbin->getX0(pos) != dbout->getX0(0)
        || dbin->getDX(pos) != dbout->getDX(0))
    {
      messerr("The 1-D output grid does not match input grid");
      return 1;
    }
    if (!dbin->isNVarComparedTo(1)) return 1;

    /* Core allocation */

    Id ngrid = dbin->getNX(pos);
    Id nitem = nfacies * nfacies;
    VectorDouble trans(nitem, 0.);
    VectorInt indg(ndim);

    /* Create the new variables in the output file */

    auto colids =
      dbout->addEmptyColumns(VectorString(), TEST, 0, nfacies * nfacies);
    if (colids.empty()) return 1;

    /* Loop on the elements of the output grid */

    for (Id iech = 0; iech < ngrid; iech++)
    {
      indg[pos] = iech;
      for (Id item = 0; item < nitem; item++) trans[item] = 0.;

      if (ndim == 2)
      {
        Id aux1 = (pos + 1) % ndim;
        for (Id ishift = -radius; ishift <= radius; ishift++)
        {
          indg[pos] = iech + ishift;
          if (indg[pos] < 0 || indg[pos] >= ngrid) continue;
          for (Id i1 = 0; i1 < dbin->getNX(aux1); i1++)
          {
            indg[aux1] = i1;
            _updateTransition(dbin, pos, indg, nfacies, orient, trans);
          }
          _scaleAndAffect(dbout, colids, iech, nitem, trans);
        }
      }
      else
      {
        Id bux1 = (pos + 1) % ndim;
        Id bux2 = (pos + 2) % ndim;
        Id aux1 = MIN(bux1, bux2);
        Id aux2 = MAX(bux1, bux2);
        for (Id ishift = -radius; ishift <= radius; ishift++)
        {
          indg[pos] = iech + ishift;
          if (indg[pos] < 0 || indg[pos] >= ngrid) continue;
          for (Id i1 = 0; i1 < dbin->getNX(aux1); i1++)
            for (Id i2 = 0; i2 < dbin->getNX(aux2); i2++)
            {
              indg[aux1] = i1;
              indg[aux2] = i2;
              _updateTransition(dbin, pos, indg, nfacies, orient, trans);
            }
          _scaleAndAffect(dbout, colids, iech, nitem, trans);
        }
      }
    }
    return 0;
  }

  /****************************************************************************/
  /*!
   **  Constitute the name of the row
   **
   ** \param[in]  radix       Radix for the different variables (optional)
   ** \param[in]  ncol        Number of variables
   ** \param[in]  icol        Rank of the variable
   ** \param[in]  name        Variables name
   ** \param[in]  string      String array
   **
   *****************************************************************************/
  void _getRowname(
    const String& radix,
    Id ncol,
    Id icol,
    const String& name,
    String& string)
  {
    if (!radix.empty())
      (void)gslSPrintf(string, "%s-%d", radix.c_str(), icol + 1);
    else if (!name.empty())
      (void)gslSPrintf(string, "%s", name.c_str());
    else if (ncol > 1)
      (void)gslSPrintf(string, "Variable-%d", icol + 1);
    else
      (void)gslSPrintf(string, "Variable");
  }

  /**
   * \copydoc STATS_0
   *
   * @param opers      List of the operator ranks
   * @param flagIso    Restrain statistics to isotopic samples
   * @param flagCorrel Print the correlation matrix
   * @param radix      Radix given to the printout
   */
  void dbStatisticsPrint(
    const Db* db,
    const VectorString& names,
    const std::vector<EStatOption>& opers,
    bool flagIso,
    bool flagCorrel,
    const String& title,
    const String& radix)
  {
    String string;
    auto colids = db->resolveMultID(names);
    if (colids.empty()) return;
    Id ncol = static_cast<Id>(colids.size());
    auto ntot = db->getSumNVersions(colids);
    if (ntot <= 0) return;

    /* Preliminary checks */

    if (flagCorrel && ntot <= 1)
      messerr("Correlation matrix will not be printed for a single variable");

    /* Core allocation */

    VectorDouble data(ntot, 0.);
    VectorDouble mean(ntot, 0.);
    VectorDouble mini(ntot, MAXIMUM_BIG);
    VectorDouble maxi(ntot, MINIMUM_BIG);
    VectorDouble var(ntot, 0.);
    VectorDouble num(ntot, 0.);
    VectorDouble cov;
    if (flagCorrel) cov.resize(ntot * ntot, 0.);

    /* Loop on the samples */

    Id numiso = 0;
    Id ijtot = 0;
    for (Id iech = 0, nech = db->getNSample(); iech < nech; iech++)
    {
      if (!db->isActive(iech)) continue;

      /* Look for isotopic sample */

      Id nundef = 0;
      for (Id icol = 0, itot = 0; icol < ncol; icol++)
      {
        auto nversion = db->getNVersions(colids[icol]);
        for (Id version = 0; version < nversion; version++, itot++)
        {
          data[itot] = db->getValue(colids[icol].setVersion(version), iech);
          if (FFFF(data[itot])) nundef++;
        }
      }
      if (flagIso && nundef > 0) continue;

      /* Calculate the 1-point statistics */

      for (Id itot = 0; itot < ntot; itot++)
      {
        if (FFFF(data[itot])) continue;
        num[itot] += 1.;
        mean[itot] += data[itot];
        var[itot] += data[itot] * data[itot];
        if (data[itot] < mini[itot]) mini[itot] = data[itot];
        if (data[itot] > maxi[itot]) maxi[itot] = data[itot];
      }
      if (nundef > 0) continue;

      numiso++;
      if (flagCorrel)
        for (Id itot = ijtot = 0; itot < ncol; itot++)
          for (Id jtot = 0; jtot < ncol; jtot++, ijtot++)
            cov[ijtot] += data[itot] * data[jtot];
    }

    /* Normalization */

    for (Id itot = 0; itot < ntot; itot++)
    {
      if (num[itot] > 0)
      {
        mean[itot] /= num[itot];
        var[itot] /= num[itot];
        var[itot] -= mean[itot] * mean[itot];
        if (var[itot] <= 0) var[itot] = 0.;
      }
    }
    if (numiso > 0 && flagCorrel)
    {
      for (Id itot = ijtot = 0; itot < ncol; itot++)
        for (Id jtot = 0; jtot < ncol; jtot++, ijtot++)
        {
          cov[ijtot] /= numiso;
          cov[ijtot] -= mean[itot] * mean[jtot];
          cov[ijtot] /= sqrt(var[itot] * var[jtot]);
        }
    }

    /************/
    /* Printout */
    /************/

    if (!title.empty()) mestitle(1, title.c_str());

    /* Calculate the maximum size of the variable */

    Id taille = 0;
    for (Id icol = 0, itot = 0; icol < ncol; icol++)
    {
      auto nversion = db->getNVersions(colids[icol]);
      for (Id version = 0; version < nversion; version++, itot++)
      {
        _getRowname(
          radix, ncol, icol,
          db->getName(colids[icol].setVersion(version), true), string);
        taille = MAX(taille, static_cast<Id>(string.size()));
      }
    }

    /* Print the header of the monovariate statistics */

    message("%s", _toStrRowHeader({" "}, 0, taille).c_str());
    if (_operExists(opers, EStatOption::NUM)) printElement("Number");
    if (_operExists(opers, EStatOption::MINI)) printElement("Minimum");
    if (_operExists(opers, EStatOption::MAXI)) printElement("Maximum");
    if (_operExists(opers, EStatOption::MEAN)) printElement("Mean");
    if (_operExists(opers, EStatOption::STDV)) printElement("St. Dev.");
    if (_operExists(opers, EStatOption::VAR)) printElement("Variance");
    message("\n");

    /* Print the monovariate statistics */

    for (Id icol = 0, itot = 0; icol < ncol; icol++)
    {
      auto nversion = db->getNVersions(colids[icol]);
      for (Id version = 0; version < nversion; version++, itot++)
      {
        _getRowname(
          radix, ncol, icol,
          db->getName(colids[icol].setVersion(version), true), string);
        message("%s", _toStrRowHeader({string}, 0, taille).c_str());

        if (_operExists(opers, EStatOption::NUM))
          printElement(static_cast<Id>(num[itot]));
        if (num[itot] > 0)
        {
          if (_operExists(opers, EStatOption::MINI)) printElement(mini[itot]);
          if (_operExists(opers, EStatOption::MAXI)) printElement(maxi[itot]);
          if (_operExists(opers, EStatOption::MEAN)) printElement(mean[itot]);
          if (_operExists(opers, EStatOption::STDV))
            printElement(sqrt(var[itot]));
          if (_operExists(opers, EStatOption::VAR)) printElement(var[itot]);
        }
        else
        {
          if (_operExists(opers, EStatOption::MINI)) printElement(STRING_NA);
          if (_operExists(opers, EStatOption::MAXI)) printElement(STRING_NA);
          if (_operExists(opers, EStatOption::MEAN)) printElement(STRING_NA);
          if (_operExists(opers, EStatOption::STDV)) printElement(STRING_NA);
          if (_operExists(opers, EStatOption::VAR)) printElement(STRING_NA);
        }
        message("\n");
      }
    }

    /* Print the correlation matrix  and count of isotopic samples */

    if (ncol > 1 && numiso > 0 && flagCorrel)
    {
      message("Number of isotopic active samples = %d\n", numiso);
      printMatrix(cov, ncol, ncol, "Correlation matrix", 0, 1);
      message("\n");
    }
  }

  /**
   * Sphering procedure
   * @param X Input Data vector
   * @return The Sphering matrix (or nullptr if problem)
   *
   * @remark When performing the (forward) sphering, you must perform the following operation
   * @remark        X <- prodMatMat(X, S)
   */
  MatrixSquare* sphering(const AMatrix* X)
  {
    if (X->empty()) return nullptr;
    Id nech = X->getNRows();
    Id nvar = X->getNCols();

    AMatrix* TX = X->transpose();
    AMatrix* prod = MatrixFactory::prodMatMat(TX, X);
    auto* prodsym = dynamic_cast<MatrixSymmetric*>(prod);
    if (prodsym == nullptr) return nullptr;

    prodsym->prodCst(1. / static_cast<double>(nech));
    auto eigenvectors = EigenVectors(*prodsym);
    const auto& eigen_values = eigenvectors.getEigenValues();
    MatrixSquare* S = eigenvectors.getEigenVectors().clone();

    // Invert the sign of the second Eigen vector (for compatibility with R output)
    for (Id ivar = 0; ivar < nvar; ivar++)
      for (Id jvar = 0; jvar < nvar; jvar++)
      {
        double signe = (jvar < nvar - 1) ? 1 : -1;
        S->setValue(
          ivar, jvar,
          signe * S->getValue(ivar, jvar) / sqrt(eigen_values[jvar]));
      }

    delete TX;
    delete prod;

    return S;
  }

  /**
   * \copydoc STATS_1
   *
   * @return Vector of results
   *
   */
  VectorDouble dbStatisticsPerCell(
    Db* db,
    DbGrid* dbgrid,
    const EStatOption& oper,
    const String& name1,
    const String& name2,
    const VectorDouble& cuts)
  {
    VectorDouble result;
    ColID colid1 = db->resolveColID(name1);
    ColID colid2;
    if (!name2.empty()) colid2 = db->resolveColID(name2);
    if (colid2.empty()) colid2 = colid1;
    double z1 = 0.;
    double z2 = 0.;
    Id nxyz = dbgrid->getNSample();
    Id ncut = static_cast<Id>(cuts.size());
    Id ndim = dbgrid->getNDim();

    bool flag1 = false;
    bool flag2 = false;
    bool flag_denorm = false;
    bool flag_q = false;
    bool flag_t = false;
    bool flag_s1 = false;
    bool flag_s2 = false;
    bool flag_v1 = false;
    bool flag_v2 = false;
    bool flag_v12 = false;
    bool flag_mini = false;
    bool flag_maxi = false;

    /* Check the operator validity */

    if (!_operStatisticsCheck(oper, 1, 0, 1, 0, 1)) return VectorDouble();

    /* Set the relevant flags */

    if (oper == EStatOption::NUM)
      flag1 = 1;
    else if (oper == EStatOption::MEAN)
      flag1 = flag_s1 = 1;
    else if (oper == EStatOption::SUM)
      flag1 = flag_s1 = flag_denorm = 1;
    else if (oper == EStatOption::STDV || oper == EStatOption::VAR)
      flag1 = flag_s1 = flag_v1 = 1;
    else if (oper == EStatOption::MEAN2)
      flag2 = flag_s2 = 1;
    else if (oper == EStatOption::SUM2)
      flag2 = flag_s2 = flag_denorm = 1;
    else if (oper == EStatOption::STDV2 || oper == EStatOption::VAR2)
      flag2 = flag_s2 = flag_v2 = 1;
    else if (oper == EStatOption::COV)
      flag2 = flag_s1 = flag_s2 = flag_v12 = 1;
    else if (oper == EStatOption::CORR)
      flag2 = flag_s1 = flag_s2 = flag_v1 = flag_v2 = flag_v12 = 1;
    else if (oper == EStatOption::MINI)
      flag1 = flag_mini = 1;
    else if (oper == EStatOption::MAXI)
      flag1 = flag_maxi = 1;
    else if (oper == EStatOption::ORE)
      flag1 = flag_t = 1;
    else if (oper == EStatOption::METAL)
      flag1 = flag_q = 1;
    else
      return (1);

    /* Core allocation */

    VectorDouble coor(ndim);
    VectorInt indg(ndim);
    VectorDouble nn(nxyz, 0.);
    VectorDouble s1;
    VectorDouble s2;
    VectorDouble v1;
    VectorDouble v2;
    VectorDouble v12;
    VectorDouble mini;
    VectorDouble maxi;
    VectorDouble cutval;
    if (flag_s1) s1.resize(nxyz, 0.);
    if (flag_s2) s2.resize(nxyz, 0.);
    if (flag_v1) v1.resize(nxyz, 0.);
    if (flag_v2) v2.resize(nxyz, 0.);
    if (flag_v12) v12.resize(nxyz, 0.);
    if (flag_mini) mini.resize(nxyz, TEST);
    if (flag_maxi) maxi.resize(nxyz, TEST);
    if (flag_t || flag_q)
    {
      if (ncut <= 0)
      {
        messerr("For this calculation, 'cuts' must be provided");
        return VectorDouble();
      }
      cutval.resize(nxyz * ncut, 0.);
    }

    /* Loop on the samples */

    for (Id iech = 0; iech < db->getNSample(); iech++)
    {
      if (!db->isActive(iech)) continue;

      /* Check the variable(s) */

      if (flag1)
      {
        z1 = db->getValue(colid1, iech);
        if (FFFF(z1)) continue;
      }
      if (flag2)
      {
        z2 = db->getValue(colid2, iech);
        if (FFFF(z2)) continue;
      }

      /* Check the location of the data in the grid */

      db->getCoordinatesInPlace(coor, iech);
      Id iad = dbgrid->getGrid().coordinateToRank(coor);
      if (iad < 0 || iad >= nxyz) continue;
      nn[iad]++;
      if (flag_s1) s1[iad] += z1;
      if (flag_s2) s2[iad] += z2;
      if (flag_v1) v1[iad] += z1 * z1;
      if (flag_v2) v2[iad] += z2 * z2;
      if (flag_v12) v12[iad] += z1 * z2;
      if (flag_mini)
      {
        if (FFFF(mini[iad]) || z1 < mini[iad]) mini[iad] = z1;
      }
      if (flag_maxi)
      {
        if (FFFF(maxi[iad]) || z1 > maxi[iad]) maxi[iad] = z1;
      }
      if (flag_t)
      {
        for (Id icut = 0; icut < ncut; icut++)
          if (z1 >= cuts[icut]) cutval[icut + iech * ncut] += 1.;
      }
      if (flag_q)
      {
        for (Id icut = 0; icut < ncut; icut++)
          if (z1 >= cuts[icut]) cutval[icut + iech * ncut] += z1;
      }
    }

    /* Normalization */

    for (Id i = 0; i < nxyz; i++)
    {
      double ratio = nn[i];
      if (ratio <= 0)
      {
        if (flag_s1) s1[i] = TEST;
        if (flag_s2) s2[i] = TEST;
        if (flag_v1) v1[i] = TEST;
        if (flag_v2) v2[i] = TEST;
        if (flag_v12) v12[i] = TEST;
        if (flag_mini) mini[i] = TEST;
        if (flag_maxi) maxi[i] = TEST;
        if (flag_t || flag_q)
          for (Id icut = 0; icut < ncut; icut++) cutval[icut + i * ncut] = TEST;
      }
      else
      {
        if (flag_s1) s1[i] /= ratio;
        if (flag_s2) s2[i] /= ratio;
        if (flag_v1)
        {
          v1[i] = v1[i] / ratio - s1[i] * s1[i];
          v1[i] = (v1[i] < 0.) ? 0. : sqrt(v1[i]);
        }
        if (flag_v2)
        {
          v2[i] = v2[i] / ratio - s2[i] * s2[i];
          v2[i] = (v2[i] < 0.) ? 0. : sqrt(v2[i]);
        }
        if (flag_v12)
        {
          v12[i] = v12[i] / ratio - s1[i] * s2[i];
        }
        if (flag_denorm)
        {
          if (flag_s1) s1[i] *= ratio;
          if (flag_s2) s2[i] *= ratio;
        }
        if (flag_t || flag_q)
        {
          for (Id icut = 0; icut < ncut; icut++)
            cutval[icut + i * ncut] /= ratio;
        }
      }
    }

    /* Dispatch according to the type of result expected */

    result.resize(nxyz * MAX(1, ncut), 0.);
    for (Id i = 0; i < nxyz; i++)
    {
      if (oper == EStatOption::NUM)
        result[i] = nn[i];
      else if (oper == EStatOption::MEAN || oper == EStatOption::SUM)
        result[i] = s1[i];
      else if (oper == EStatOption::STDV)
        result[i] = v1[i];
      else if (oper == EStatOption::VAR)
        result[i] = v1[i] * v1[i];
      else if (oper == EStatOption::MEAN2 || oper == EStatOption::SUM2)
        result[i] = s2[i];
      else if (oper == EStatOption::STDV2)
        result[i] = v2[i];
      else if (oper == EStatOption::VAR2)
        result[i] = v2[i] * v2[i];
      else if (oper == EStatOption::COV)
        result[i] = v12[i];
      else if (oper == EStatOption::CORR)
      {
        if (v1[i] > 0. && v2[i] > 0.) result[i] = v12[i] / (v1[i] * v2[i]);
      }
      else if (oper == EStatOption::MINI)
        result[i] = mini[i];
      else if (oper == EStatOption::MAXI)
        result[i] = maxi[i];
      else if (oper == EStatOption::ORE)
        for (Id icut = 0; icut < ncut; icut++)
          result[i + icut * nxyz] = cutval[icut + i * ncut];
      else if (oper == EStatOption::METAL)
        for (Id icut = 0; icut < ncut; icut++)
          result[i + icut * nxyz] = cutval[icut + i * ncut];
      else
        return VectorDouble();
    }

    return result;
  }

  /**
   * \copydoc STATS_0
   *
   * @param oper       Operator
   * @param flagMono   When True, statistics by variable; otherwise, statistics by pair of variables
   *
   * @return A Table containing the results
   */
  Table dbStatisticsMulti(
    Db* db,
    const VectorString& names,
    const EStatOption& oper,
    bool flagMono,
    const String& title)
  {
    VectorDouble result;

    /* Initializations */

    auto colids = db->resolveMultID(names);
    Id ncol = static_cast<Id>(colids.size());
    Id nech = db->getNSample();
    Id ncol2 = ncol * ncol;

    /* Check the validity of the operator */

    if (!_operStatisticsCheck(oper, 0, 1, 0, 0, 0)) return Table();

    /* Core allocation */

    if (flagMono)
      result.resize(ncol);
    else
      result.resize(ncol2);

    VectorDouble num(ncol2, 0.);
    VectorDouble m1(ncol2, 0.);
    VectorDouble m2(ncol2, 0.);
    VectorDouble v1(ncol2, 0.);
    VectorDouble v2(ncol2, 0.);
    VectorDouble v12(ncol2, 0.);
    VectorDouble mini(ncol2, 0.);
    VectorDouble maxi(ncol2, 0.);
    VectorDouble plus(ncol2, 0.);
    VectorDouble moins(ncol2, 0.);
    VectorDouble zero(ncol2, 0.);

    /* Initializations */

    for (Id i = 0; i < ncol * ncol; i++)
    {
      num[i] = m1[i] = m2[i] = v1[i] = v2[i] = v12[i] = 0.;
      plus[i] = moins[i] = zero[i] = 0;
      mini[i] = MAXIMUM_BIG;
      maxi[i] = MINIMUM_BIG;
    }

    /* Loop on the samples */

    for (Id iech = 0; iech < nech; iech++)
    {
      if (!db->isActive(iech)) continue;
      double weight = db->getWeight(iech);

      /* Loop on the first variable */

      for (Id icol1 = 0; icol1 < ncol; icol1++)
      {
        double val1 = db->getValue(colids[icol1], iech);
        if (FFFF(val1)) continue;

        /* Loop on the second variable */

        for (Id icol2 = 0; icol2 < ncol; icol2++)
        {
          double val2 = db->getValue(colids[icol2], iech);
          if (FFFF(val2)) continue;

          /* Update statistics */

          Id iad = icol1 * ncol + icol2;
          num[iad] += weight;
          m1[iad] += weight * val1;
          m2[iad] += weight * val2;
          v1[iad] += weight * val1 * val1;
          v2[iad] += weight * val2 * val2;
          v12[iad] += weight * val1 * val2;
          if (val1 < mini[iad]) mini[iad] = val1;
          if (val1 > maxi[iad]) maxi[iad] = val1;
          if (val1 > 0) plus[iad] += 1;
          if (val1 < 0) moins[iad] += 1;
          if (val1 == 0) zero[iad] += 1;
        }
      }
    }

    /* Normalization */

    for (Id icol1 = 0; icol1 < ncol; icol1++)
      for (Id icol2 = 0; icol2 < ncol; icol2++)
      {
        Id iad = icol1 * ncol + icol2;
        if (num[iad] <= 0)
        {
          m1[iad] = TEST;
          m2[iad] = TEST;
          v1[iad] = TEST;
          m2[iad] = TEST;
          v12[iad] = TEST;
          mini[iad] = TEST;
          maxi[iad] = TEST;
          plus[iad] = TEST;
          moins[iad] = TEST;
          zero[iad] = TEST;
        }
        else
        {
          m1[iad] /= num[iad];
          m2[iad] /= num[iad];
          v1[iad] = v1[iad] / num[iad] - m1[iad] * m1[iad];
          v2[iad] = v2[iad] / num[iad] - m2[iad] * m2[iad];
          v12[iad] = v12[iad] / num[iad] - m1[iad] * m2[iad];

          if (oper == EStatOption::STDV)
          {
            v12[iad] = (v12[iad] > 0) ? sqrt(v12[iad]) : 0.;
          }
          if (oper == EStatOption::CORR)
          {
            v12[iad] = (v1[iad] > 0 && v2[iad] > 0)
                       ? v12[iad] / sqrt(v1[iad] * v2[iad])
                       : 0.;
          }
        }
      }

    /* Printout */

    Id nx = 0;
    Id ny = 0;
    if (flagMono)
    {
      nx = 1;
      ny = ncol;
      _refactor(ncol, num);
      _refactor(ncol, m1);
      _refactor(ncol, v1);
      _refactor(ncol, v12);
      _refactor(ncol, mini);
      _refactor(ncol, maxi);
      _refactor(ncol, plus);
      _refactor(ncol, moins);
      _refactor(ncol, zero);
    }
    else
    {
      nx = ncol;
      ny = ncol;
    }

    /* Set the return array */

    if (oper == EStatOption::NUM)
      _copyResults(nx, ny, num, result);
    else if (oper == EStatOption::MEAN)
      _copyResults(nx, ny, m1, result);
    else if (oper == EStatOption::VAR || oper == EStatOption::CORR
             || oper == EStatOption::STDV)
      _copyResults(nx, ny, v12, result);
    else if (oper == EStatOption::MINI)
      _copyResults(nx, ny, mini, result);
    else if (oper == EStatOption::MAXI)
      _copyResults(nx, ny, maxi, result);
    else if (oper == EStatOption::PLUS)
      _copyResults(nx, ny, plus, result);
    else if (oper == EStatOption::MOINS)
      _copyResults(nx, ny, moins, result);
    else if (oper == EStatOption::ZERO)
      _copyResults(nx, ny, zero, result);
    else
      messageAbort("This error should never happen");

    // Load the results in a Table

    Table table;
    if (title.empty())
      table.setTitle(String{oper.getDescr()});
    else
      table.setTitle(concatenateStrings(":", title, String{oper.getDescr()}));
    table.setSkipDescription(true);

    if (flagMono)
    {
      table.resetFromVD(ncol, 1, result, false);
    }
    else
    {
      table.resetFromVD(ncol, ncol, result, false);
      for (Id icol = 0; icol < ncol; icol++)
        table.setColumnName(icol, db->getName(colids[icol]));
    }
    for (Id irow = 0; irow < ncol; irow++)
      table.setRowName(irow, db->getName(colids[irow]));

    return table;
  }

  /****************************************************************************/
  /*!
   **  Calculates the monovariate statistics within cells of a grid
   **
   ** \return  Error return code
   **
   ** \param[in]  db     Db for the points
   ** \param[in]  dbgrid Db for the grid
   ** \param[in]  colidsIn  Vector of target variable Columns
   ** \param[in]  colidsOut Vector of target variable Columns
   ** \param[in]  oper   A EStatOption item
   ** \param[in]  radius Neighborhood radius
   **
   *****************************************************************************/
  Id dbStatisticsInGridTool(
    Db* db,
    DbGrid* dbgrid,
    const ColIDs& colidsIn,
    const ColIDs& colidsOut,
    const EStatOption& oper,
    Id radius)
  {
    ColID colid_iptm(-1);
    ColID colid_iptn(-1);
    Id nxyz = dbgrid->getNSample();
    Id ndim = dbgrid->getNDim();
    Id nuid = static_cast<Id>(colidsIn.size());
    Id count =
      static_cast<Id>(pow(2. * radius + 1., static_cast<double>(ndim)));

    /* Check the validity of the requested function */

    if (!_operStatisticsCheck(oper, 0, 1, 0, 1, 0)) return 1;

    /* Create the attributes */

    if (oper == EStatOption::MEAN || oper == EStatOption::VAR
        || oper == EStatOption::STDV)
      colid_iptn = dbgrid->addOneColumn();
    if (oper == EStatOption::VAR || oper == EStatOption::STDV)
      colid_iptm = dbgrid->addOneColumn();

    /* Core allocation */

    VectorDouble coor(ndim);
    VectorInt indg0(ndim);
    VectorInt indg(ndim);
    VectorDouble medtab;
    if (oper == EStatOption::MEDIAN) medtab.resize(ndim);

    /* Loop on the variables */

    for (Id iuid = 0; iuid < nuid; iuid++)
    {
      /* Loop on the samples */

      Id nmed = 0;
      for (Id iech = 0; iech < db->getNSample(); iech++)
      {

        /* Read a sample */

        if (!db->isActive(iech)) continue;
        db->getCoordinatesInPlace(coor, iech);
        if (dbgrid->getGrid().coordinateToIndicesInPlace(coor, indg0, true))
          continue;
        double value = db->getValue(colidsIn[iuid], iech);
        if (FFFF(value)) continue;

        /* Loop on the neighboring cells */

        for (Id ic = 0; ic < count; ic++)
        {
          _neighboringCell(ndim, radius, ic, indg0, indg);
          Id iad = dbgrid->getGrid().indiceToRank(indg);
          if (iad < 0 || iad >= nxyz) continue;

          if (oper == EStatOption::NUM)
          {
            dbgrid->updValue(colidsOut[iuid], iad, EOperator::ADD, 1.);
          }
          else if (oper == EStatOption::MEAN)
          {
            dbgrid->updValue(colid_iptn, iad, EOperator::ADD, 1.);
            dbgrid->updValue(colidsOut[iuid], iad, EOperator::ADD, value);
          }
          else if (oper == EStatOption::VAR || oper == EStatOption::STDV)
          {
            dbgrid->updValue(colid_iptn, iad, EOperator::ADD, 1.);
            dbgrid->updValue(colid_iptm, iad, EOperator::ADD, value);
            dbgrid->updValue(
              colidsOut[iuid], iad, EOperator::ADD, value * value);
          }
          else if (oper == EStatOption::MINI)
          {
            if (value < dbgrid->getValue(colidsOut[iuid], iad))
              dbgrid->setValue(colidsOut[iuid], iad, value);
          }
          else if (oper == EStatOption::MAXI)
          {
            if (value > dbgrid->getValue(colidsOut[iuid], iad))
              dbgrid->setValue(colidsOut[iuid], iad, value);
          }
          else if (oper == EStatOption::MEDIAN)
          {
            medtab[nmed++] = value;
          }
          else if (oper == EStatOption::PLUS)
          {
            if (value > 0.)
              dbgrid->updValue(colidsOut[iuid], iad, EOperator::ADD, 1.);
          }
          else if (oper == EStatOption::MOINS)
          {
            if (value < 0.)
              dbgrid->updValue(colidsOut[iuid], iad, EOperator::ADD, 1.);
          }
          else if (oper == EStatOption::ZERO)
          {
            if (value == 0.)
              dbgrid->updValue(colidsOut[iuid], iad, EOperator::ADD, 1.);
          }
          else
          {
            value = 0.;
          }
        }
      }

      /* Normalization */

      if (oper == EStatOption::MEAN)
      {
        for (Id i = 0; i < nxyz; i++)
        {
          double ratio = dbgrid->getValue(colid_iptn, i);
          if (ratio <= 0.)
            dbgrid->setValue(colidsOut[iuid], i, TEST);
          else
            dbgrid->updValue(colidsOut[iuid], i, EOperator::DIVIDE, ratio);
        }
      }
      else if (oper == EStatOption::VAR || oper == EStatOption::STDV)
      {
        for (Id i = 0; i < nxyz; i++)
        {
          double ratio = dbgrid->getValue(colid_iptn, i);
          if (ratio <= 0.)
            dbgrid->setValue(colidsOut[iuid], i, TEST);
          else
          {
            double mean = dbgrid->getValue(colid_iptm, i) / ratio;
            double value =
              dbgrid->getValue(colidsOut[iuid], i) / ratio - mean * mean;
            if (value < 0) value = 0.;
            if (oper == EStatOption::VAR)
              dbgrid->setValue(colidsOut[iuid], i, value);
            else
              dbgrid->setValue(colidsOut[iuid], i, sqrt(value));
          }
        }
      }
      else if (oper == EStatOption::MEDIAN)
      {
        for (Id i = 0; i < nxyz; i++)
        {
          double value = (nmed > 0) ? medtab[nmed / 2] : TEST;
          dbgrid->setValue(colidsOut[iuid], i, value);
        }
      }
      else if (oper == EStatOption::MINI)
      {
        for (Id i = 0; i < nxyz; i++)
        {
          double value = dbgrid->getValue(colidsOut[iuid], i);
          if (value == MAXIMUM_BIG) dbgrid->setValue(colidsOut[iuid], i, TEST);
        }
      }
      else if (oper == EStatOption::MAXI)
      {
        for (Id i = 0; i < nxyz; i++)
        {
          double value = dbgrid->getValue(colidsOut[iuid], i);
          if (value == MINIMUM_BIG) dbgrid->setValue(colidsOut[iuid], i, TEST);
        }
      }
    }

    /* Delete auxiliary attributes for local calculations */

    if ((oper == EStatOption::MEAN || oper == EStatOption::VAR
         || oper == EStatOption::STDV)
        && !colid_iptn.empty())
      dbgrid->deleteColumn(colid_iptn);
    if ((oper == EStatOption::VAR || oper == EStatOption::STDV)
        && !colid_iptm.empty())
      dbgrid->deleteColumn(colid_iptm);

    return 0;
  }

  /****************************************************************************/
  /*!
   **  Evaluate the correlation
   **     Correl(Z1(x) , Z2(x))
   **
   ** \return  Array of the indices of pairs of samples (or VectorVectorInt())
   **
   ** \param[in]  db1          Db descriptor (first variable)
   ** \param[in]  db2          Db descriptor (second variable for flag.same=T)
   ** \param[in]  name1        Name of the first variable
   ** \param[in]  name2        Name of the second variable
   ** \param[in]  flagFrom1    Start numbering of indices from 1 if True
   ** \param[in]  verbose      Verbose flag
   ** \param[in]  version1     Version of the first variable (default = 0)
   ** \param[in]  version2     Version of the second variable (default = 0)
   **
   ** \remarks The two input Db must match exactly (same number of samples with
   ** \remarks same set of coordinates and same optional selection)
   **
   ** \remarks The returned Vector of Vector of integer 'indices' contain
   ** \remarks the set of indices of the pairs of samples.
   ** \remarks Its contents is i1,j1,i2,j2,...
   ** \remarks The indices are numbered starting from 0
   **
   *****************************************************************************/
  VectorVectorInt correlationPairs(
    Db* db1,
    Db* db2,
    const String& name1,
    const String& name2,
    bool flagFrom1,
    bool verbose,
    Id version1,
    Id version2)
  {
    VectorVectorInt indices;

    /* Initializations */

    if (db1 == nullptr) return indices;
    if (db2 == nullptr) return indices;
    if (db1->getNDim() != db2->getNDim()
        || db1->getNSample(true) != db2->getNSample(true))
    {
      messerr("The two input 'db' are not compatible");
      return indices;
    }

    Id nech = db1->getNSample();
    Id ndim = db1->getNDim();
    Id shift = (flagFrom1) ? 1 : 0;
    auto space = SpaceRN::create(ndim);
    SpaceTarget T1(space);
    SpaceTarget T2(space);

    /* Regular correlation */

    indices.resize(2);
    Id nb = 0;
    for (Id iech = 0; iech < nech; iech++)
    {
      if (!db1->isActive(iech)) continue;
      double val1 = db1->getValue({name1, version1}, iech);
      if (FFFF(val1)) continue;
      double val2 = db2->getValue({name2, version2}, iech);
      if (FFFF(val2)) continue;

      indices[0].push_back(iech + shift);
      indices[1].push_back(iech + shift);
      nb++;
    }

    /* Messages */

    if (nb <= 0)
    {
      messerr("No sample found where all variables are defined");
      return indices;
    }
    if (verbose)
    {
      message("Total number of samples = %d\n", nech);
      message("Number of samples defined = %d\n", nb);
    }
    return indices;
  }

  /****************************************************************************/
  /*!
   **  Evaluate the shifted correlation calculated as follows:
   **     Correl(Z1(x) , Z2(x+h))
   **
   ** \return  Vector of indices (or VectorVectorInt())
   **
   ** \param[in]  db           Db descriptor
   ** \param[in]  name1        Name of the first variable
   ** \param[in]  name2        Name of the second variable
   ** \param[in]  varioparam   pointer to a VarioParam structure
   ** \param[in]  ilag         Rank of the lag of interest
   ** \param[in]  idir         Rank of the direction of interest (within VarioParam)
   ** \param[in]  verbose      Verbose flag
   ** \param[in]  version1     Version of the first variable (default = 0)
   ** \param[in]  version2     Version of the second variable (default = 0)
   **
   ** \remarks The returned Vector of Vector of integer 'indices' contain
   ** \remarks the set of indices of the pairs of samples.
   ** \remarks Its contents is i1,j1,i2,j2,...
   ** \remarks The indices are numbered starting from 1
   **
   *****************************************************************************/
  VectorVectorInt hscatterPairs(
    Db* db,
    const String& name1,
    const String& name2,
    VarioParam* varioparam,
    Id ilag,
    Id idir,
    bool verbose,
    Id version1,
    Id version2)
  {
    VectorVectorInt indices;
    double dist = 0.;

    // Preliminary checks

    if (db == nullptr) return indices;
    if (varioparam == nullptr) return indices;
    if (idir < 0 || idir >= varioparam->getNDir()) return indices;

    /* Initializations */

    const DirParam dirparam = varioparam->getDirParam(idir);
    Id nech = db->getNSample();
    Id ndim = db->getNDim();
    auto space = SpaceRN::create(ndim);
    SpaceTarget T1(space);
    SpaceTarget T2(space);
    indices.resize(2);

    // Creating a local Vario structure from VarioParam (in order to constitute the BiTargetCheck list)

    Vario* vario = Vario::create(*varioparam);
    vario->setDb(db);
    if (vario->prepare()) return 1;

    // Local variables to speed up calculations
    bool hasSel = db->hasLocator(ELoc::SEL);

    Id nb = 0;
    for (Id iech = 0; iech < nech - 1; iech++)
    {
      if (hasSel && !db->isActive(iech)) continue;
      double val1 = db->getValue({name1, version1}, iech);
      if (FFFF(val1)) continue;
      db->getSampleAsSTInPlace(iech, T1);

      for (Id jech = iech + 1; jech < nech; jech++)
      {
        if (hasSel && !db->isActive(jech)) continue;
        double val2 = db->getValue({name2, version2}, jech);
        if (FFFF(val2)) continue;
        db->getSampleAsSTInPlace(jech, T2);

        // Reject the point as soon as one BiTargetChecker is not correct
        if (!vario->keepPair(0, T1, T2, &dist)) continue;

        /* Get the rank of the lag */

        auto ipasloc = dirparam.getLagRank(dist);
        if (isNA(ipasloc)) continue;
        if (ilag != ipasloc) continue;

        /* Point update */

        indices[0].push_back(iech);
        indices[1].push_back(jech);
        nb++;
      }
    }

    /* Messages */

    if (nb <= 0)
    {
      messerr("No sample found where all variables are defined");
    }
    else
    {
      if (verbose)
      {
        message("Total number of samples = %d\n", nech);
        message("Number of pairs used for translated correlation = %d\n", nb);
      }
    }
    return indices;
  }

  /****************************************************************************/
  /*!
   **  Identify samples from scatter plot when included within a polygon
   **
   ** \return  Error return code
   **
   ** \param[in]  db1          Db descriptor (first variable)
   ** \param[in]  db2          Db descriptor (second variable for flag.same=T)
   ** \param[in]  colid1       Rank of the first column
   ** \param[in]  colid2       Rank of the second column
   ** \param[in]  polygon      Polygons structure
   **
   ** \remarks The two input Db must match exactly (same number of samples with
   ** \remarks same set of coordinates and same optional selection)
   **
   *****************************************************************************/
  Id correlationIdentify(
    Db* db1,
    Db* db2,
    const ColID& colid1,
    const ColID& colid2,
    Polygons* polygon)
  {
    if (db1 == nullptr) return (1);
    if (db2 == nullptr) return (1);
    Id nech = db1->getNSample();
    Id number = 0;

    /* Correlation */

    for (Id iech = 0; iech < nech; iech++)
    {
      if (!db1->isActive(iech)) continue;
      double val1 = db1->getValue(colid1, iech);
      if (FFFF(val1)) continue;
      double val2 = db2->getValue(colid2, iech);
      if (FFFF(val2)) continue;

      /* Check of the sample belongs to the polygon */

      VectorDouble coor(3, TEST);
      coor[0] = val1;
      coor[1] = val2;
      if (!polygon->inside(coor, false)) continue;

      /* Print the reference of the sample */

      if (number == 0) mestitle(0, "Samples selected from scatter plot");
      message(
        "Sample #%d - Variable #1=%lf - Variable #2=%lf\n", iech + 1, val1,
        val2);
      number++;
    }

    return (0);
  }

  /****************************************************************************/
  /*!
   **  Evaluate the experimental conditional expectation
   **
   ** \param[in]  db1           Db descriptor (for target variable)
   ** \param[in]  db2           Db descriptor (for auxiliary variables)
   ** \param[in]  colid1        Rank of the target variable
   ** \param[in]  colid2        Rank of the explanatory variable
   ** \param[in]  mini          Minimum value for the explanaroty variable
   ** \param[in]  maxi          Maximum value for the explanaroty variable
   ** \param[in]  nclass        Number of classes
   ** \param[in]  verbose       Verbose flag
   **
   *****************************************************************************/
  VectorVectorDouble condexp(
    Db* db1,
    Db* db2,
    const ColID& colid1,
    const ColID& colid2,
    double mini,
    double maxi,
    Id nclass,
    bool verbose)
  {
    VectorVectorDouble xycond(2);
    xycond[0].resize(nclass);
    xycond[1].resize(nclass);
    VectorInt ncond(nclass, 0);

    /* Loop on the samples */

    for (Id iech = 0; iech < db1->getNSample(); iech++)
    {
      if (!db1->isActive(iech)) continue;
      double val1 = db1->getValue(colid1, iech);
      if (FFFF(val1)) continue;
      double val2 = db2->getValue(colid2, iech);
      if (FFFF(val2)) continue;
      if (val2 < mini || val2 > maxi) continue;

      Id rank = static_cast<Id>((nclass - 1.) * (val2 - mini) / (maxi - mini));

      xycond[0][rank] += val1;
      xycond[1][rank] += val2;
      ncond[rank]++;
    }

    /* Normation */

    for (Id iclass = 0; iclass < nclass; iclass++)
    {
      if (ncond[iclass] <= 0)
      {
        xycond[0][iclass] = TEST;
        xycond[1][iclass] = TEST;
      }
      else
      {
        xycond[0][iclass] /= ncond[iclass];
        xycond[1][iclass] /= ncond[iclass];
      }
    }

    /* Optional printout */

    if (verbose)
    {
      message("Experimental Conditional Expectation\n");
      for (Id iclass = 0; iclass < nclass; iclass++)
      {
        if (ncond[iclass] > 0)
          message(
            "Class %2d : V1=%lf V2=%lf\n", iclass + 1, xycond[0][iclass],
            xycond[1][iclass]);
      }
    }
    return xycond;
  }

  std::map<Id, Id> contingencyTable(const VectorInt& values)
  {
    std::map<Id, Id> table;
    for (Id i = 0, size = static_cast<Id>(values.size()); i < size; i++)
      table[values[i]]++;
    return table;
  }

  std::map<Id, std::map<Id, Id>>
    contingencyTable2(const VectorInt& values, const VectorInt& bins)
  {
    std::map<Id, std::map<Id, Id>> table;
    if (static_cast<Id>(values.size()) != static_cast<Id>(bins.size()))
    {
      messerr("Arguments 'values' and 'bins' should have the same dimension");
      return table;
    }
    for (Id i = 0, size = static_cast<Id>(values.size()); i < size; i++)
      table[values[i]][bins[i]]++;
    return table;
  }

} // namespace gstlrn
