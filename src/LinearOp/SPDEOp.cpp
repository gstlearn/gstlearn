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
#include "LinearOp/SPDEOp.hpp"
#include "Basic/Law.hpp"
#include "Basic/VectorHelper.hpp"
#include "Basic/VectorNumT.hpp"
#include "LinearOp/ASimulable.hpp"
#include "LinearOp/IPrecisionOp.hpp"
#include "LinearOp/IProj.hpp"
#include "LinearOp/InvNuggetOp.hpp"
#include "LinearOp/PrecisionOpMulti.hpp"
#include "Matrix/MatrixDense.hpp"
#include "Polynomials/Chebychev.hpp"
#include "geoslib_define.h"

namespace gstlrn
{
  ASPDEOp::ASPDEOp(
    const IPrecisionOp* const popKriging,
    const IProj* const projInKriging,
    const ASimulable* invNoise,
    const IPrecisionOp* const popSimu,
    const IProj* const projInSimu,
    APreconditioner* precond)
    : _QKriging(popKriging)
    , _projInKriging(projInKriging)
    , _invNoise(invNoise)
    , _QSimu(popSimu == nullptr ? popKriging : popSimu)
    , _projInSimu(projInSimu == nullptr ? projInKriging : projInSimu)
    , _solver(nullptr)
    , _precond(precond)
    , _verbose(false)
    , _simCondGibbsInProgress(false)
    , _ndat(0)
  {
    if (_projInKriging == nullptr) return;
    if (_invNoise == nullptr) return;
    if (_QKriging == nullptr) return;
    _ndat = _projInKriging->getNPoint();
  }

  ASPDEOp::~ASPDEOp()
  {
    delete _solver;
  }

  Id ASPDEOp::getSize() const
  {
    return _QKriging->getSize();
  }

  Id ASPDEOp::getSizeSimu() const
  {
    return _QSimu->getSize();
  }

  void ASPDEOp::_prepare(bool w1, bool w2) const
  {
    if (w1) _workdat1.resize(_getNDat());
    if (w2) _workdat2.resize(_getNDat());
  }

  double ASPDEOp::loglikelihood(
    const VectorDouble& Z,
    Id nmc,
    Id seed,
    bool verbose,
    bool flagCholesky) const
  {
    Id size = static_cast<Id>(Z.size());
    double logdet = computeTotalLogDet(nmc, seed);
    double quad = computeQuadratic(Z);
    double loglike = TEST;
    if (!FFFF(logdet) && !FFFF(quad))
      loglike = -0.5 * (logdet + quad + size * log(2. * GV_PI));

    if (verbose)
    {
      message("Likelihood calculation:\n");
      message("Nb. active samples = %d\n", size);
      message("Nb. Monte-Carlo    = %d\n", nmc);
      message("Cholesky           = %d\n", flagCholesky);
      message("Log-Determinant    = %lf\n", logdet);
      message("Quadratic term     = %lf\n", quad);
      message("Log-likelihood     = %lf\n", loglike);
    }
    return loglike;
  }

  /*****************************************************************************/
  /*!
  **  Evaluate the product (by the SPDEOp) :
  **  'outv' = (_Q + _Proj' * _invNoise * Proj) * 'inv'
  **
  ** \param[in]  inv     Array of input values
  **
  ** \param[out] outv    Array of output values
  **
  *****************************************************************************/
  // Id ASPDEOp::_addToDest(const constvect inv, vect outv) const
  // {
  //   _prepare();

  //   vect w1s(_workdat1);
  //   vect w2s(_workdat2);
  //   _projKriging->mesh2point(inv, w1s);
  //   _invNoise->evalDirect(w1s, w2s);
  //   _projKriging->addPoint2mesh(w2s, outv);
  //   return _QKriging->addToDest(inv, outv);
  // }

  Id ASPDEOp::_addToDest(const constvect inv, vect outv) const
  {
    Id status = _QKriging->addToDest(
      inv, outv); // TODO: find why outv is set to zero in multistructure case
    if (status) return status;
    _addProjOp(inv, outv);
    return status;
  }

  void ASPDEOp::_addProjOp(const constvect inv, vect out) const
  {
    _prepare();

    vect w1s(_workdat1);
    vect w2s(_workdat2);
    _projInKriging->mesh2point(inv, w1s);
    _invNoise->evalDirect(w1s, w2s);
    _projInKriging->addPoint2mesh(w2s, out);
  }

  void ASPDEOp::_projOp(constvect inv, vect out) const
  {
    std::fill(out.begin(), out.end(), 0.);
    _addProjOp(inv, out);
  }

  void ASPDEOp::_simCond(const constvect data, vect outvK, vect outvS) const
  {
    // Resize if necessary.
    _prepare(true, false);
    _work1.resize(getSizeSimu());

    // Non conditional simulation on Simulation mesh
    VH::simulateGaussianInPlace(_work1);
    _QSimu->evalSimulate(_work1, outvS);

    // Simulation at data locations (projection + noise)
    _projInSimu->mesh2point(outvS, _workdat1); // Projection on data locations
    _work1.resize(_getNDat());
    VH::simulateGaussianInPlace(_work1);
    _invNoise->addSimulateToDest(_work1, _workdat1); // Add noise

    // compute residual _work1 = data - outv
    VH::subtractInPlace(_workdat1, data, _work1);

    // _simCondGibbs() reuses some intermediate results. _workdat1 is reused
    // in _kriging() so copy it elsewhere first.
    if (_simCondGibbsInProgress)
    {
      _work2 = _workdat1;
    }

    // Co-Kriging of the residual on the Kriging mesh
    _solver->setTolerance(1e-5);
    _kriging(_work1, outvK);
  }

  void ASPDEOp::_simCondGibbs(
    const constvect data,
    const constvect gibbsLowerBound,
    const constvect gibbsUpperBound,
    vect outvK,
    vect outvS,
    Id nIter,
    bool useCache) const
  {
    const InvNuggetOp* invNoise = dynamic_cast<const InvNuggetOp*>(_invNoise);

    if (invNoise == nullptr)
    {
      messerr("SPDE Gibbs not available for this noise.");
      return;
    }

    const MatrixSparse* invNoiseMatrix = invNoise->getInvNuggetMatrix();

    if (!useCache || _workGibbsData.empty())
    {
      _workGibbsData.reserve(data.size());
      _workGibbsData.assign(data.begin(), data.end());
    }

    _simCondGibbsInProgress = true; // notify _simCond() to keep intermediate
    for (Id i_gibbs = 0; i_gibbs < nIter; ++i_gibbs)
    {
      _simCond(_workGibbsData.asConstVect(), outvK, outvS);
      VectorDouble means = _work2 + _work1;

      for (Id i_data = 0; i_data < _getNDat(); ++i_data)
      {
        double lower_bound = gibbsLowerBound[i_data];
        double upper_bound = gibbsUpperBound[i_data];

        // If lower_bound == upper_bound don't use Gibbs
        if (lower_bound == upper_bound) continue;

        const double invNoiseSqrt =
          std::sqrt(invNoiseMatrix->getValue(i_data, i_data));

        const double mean = means[i_data];
        lower_bound = FFFF(lower_bound) ? lower_bound
                                        : (-mean + lower_bound) * invNoiseSqrt;
        upper_bound = FFFF(upper_bound) ? upper_bound
                                        : (-mean + upper_bound) * invNoiseSqrt;
        const double noise =
          law_gaussian_between_bounds(lower_bound, upper_bound);

        _workGibbsData[i_data] = mean + noise / invNoiseSqrt;
      }
    }
    _simCondGibbsInProgress = false;

    _simCond(_workGibbsData.asConstVect(), outvK, outvS);
  }

  void ASPDEOp::_simNonCond(vect outv) const
  {
    // Resize if necessary
    _work1.resize(getSizeSimu());

    // Non conditional simulation on mesh
    VH::simulateGaussianInPlace(_work1);
    _QSimu->evalSimulate(_work1, outv);
  }

  VectorDouble
    ASPDEOp::kriging(const VectorDouble& dat, const IProj* proj) const
  {
    constvect datm(dat.data(), dat.size());
    VectorDouble outMeshK(getSize());
    vect outvs(outMeshK);
    Id err = _kriging(datm, outvs);
    if (err) return VectorDouble();

    // Project the result on the output mesh (optional)
    if (proj == nullptr) return outMeshK;
    VectorDouble result(proj->getNPoint());
    proj->mesh2point(outvs, result);
    return result;
  }

  Id ASPDEOp::centerDataByDriftMat(
    VectorDouble& Z,
    const MatrixDense& driftMat,
    const VectorDouble& driftCoeffs)
  {
    auto nrows = driftMat.getNRows();
    auto ncols = driftMat.getNCols();
    if (nrows != static_cast<Id>(Z.size()))
    {
      messerr(
        "Error in number of Rows of drift matrix (%d) and size of data vector "
        "(%d)",
        nrows, Z.size());
      return 1;
    }
    if (ncols != static_cast<Id>(driftCoeffs.size()))
    {
      messerr(
        "Error in number of Columns of drift matrix (%d) and size of drift "
        "coefficients (%d)",
        ncols, driftCoeffs.size());
      return 1;
    }

    // Center the data set
    for (Id i = 0; i < nrows; i++)
    {
      double sum = 0.;
      for (Id j = 0; j < ncols; j++)
      {
        sum += driftCoeffs[j] * driftMat.getValue(i, j);
      }
      Z[i] -= sum;
    }
    return 0;
  }

  Id ASPDEOp::centerDataByMeanVec(VectorDouble& Z, const VectorDouble& meanVec)
  {
    if (static_cast<Id>(Z.size()) != static_cast<Id>(meanVec.size()))
    {
      messerr(
        "Error in size of data vector (%d) and size of mean vector (%d)",
        Z.size(), meanVec.size());
      return 1;
    }

    // Center the data set
    for (Id i = 0, nrows = static_cast<Id>(Z.size()); i < nrows; i++)
      Z[i] -= meanVec[i];
    return 0;
  }

  VectorDouble ASPDEOp::simNonCond(const IProj* proj) const
  {
    VectorDouble outMeshS(getSizeSimu());
    vect outMeshSv(outMeshS);
    _simNonCond(outMeshSv);

    // Project the result on the output mesh (optional)
    if (proj == nullptr) return outMeshS;
    VectorDouble result(proj->getNPoint());
    proj->mesh2point(outMeshSv, result);
    return result;
  }

  VectorDouble ASPDEOp::simCond(
    const VectorDouble& dat,
    const IProj* projK,
    const IProj* projS) const
  {
    constvect datv(dat.data(), dat.size());
    VectorDouble outMeshK(getSize());
    vect outMeshKv(outMeshK);
    VectorDouble outMeshS(getSizeSimu());
    vect outMeshSv(outMeshS);

    // Perform the conditional simulation
    _simCond(datv, outMeshKv, outMeshSv);

    // Project the result on the output mesh (optional)
    if (projK == nullptr || projS == nullptr)
    {
      VH::addInPlace(outMeshSv, outMeshKv);
      return outMeshK;
    }
    VectorDouble result(projS->getNPoint());
    projK->mesh2point(outMeshKv, result);
    projS->addMesh2point(outMeshSv, result);
    return result;
  }

  /**
   * @brief Conditional simulation that allow for inequality constraints defined by 'gibbsLowerBound'
   * and 'gibbsUpperBound'.
   * Inequality are only defined when gibbsLowerBound[i_data] != gibbsLowerBound[i_data].
   *
   * @param dat Vector of Data
   * @param gibbsLowerBound Vector of lower bound for inequalities
   * @param gibbsUpperBound Vector of upper bound for inequalities
   * @param projK Projection Matrix used for Kriging
   * @param projS Projection matrix used for Simulations
   * @param nIter Number of Monte-Carlo simulations
   * @param useCache a boolean TRUE means use the previous conditional simulations as initial Data
   * @return VectorDouble
   */
  VectorDouble ASPDEOp::simCondGibbs(
    const VectorDouble& dat,
    const VectorDouble& gibbsLowerBound,
    const VectorDouble& gibbsUpperBound,
    const IProj* projK,
    const IProj* projS,
    const Id nIter,
    bool useCache) const
  {
    constvect datv(dat.data(), dat.size());
    constvect gibbsLowerBoundv(gibbsLowerBound.data(), gibbsLowerBound.size());
    constvect gibbsUpperBoundv(gibbsUpperBound.data(), gibbsUpperBound.size());
    VectorDouble outMeshK(getSize());
    vect outMeshKv(outMeshK);
    VectorDouble outMeshS(getSizeSimu());
    vect outMeshSv(outMeshS);

    // Perform the conditional simulation
    _simCondGibbs(
      datv, gibbsLowerBoundv, gibbsUpperBoundv, outMeshKv, outMeshSv, nIter,
      useCache);

    // Project the result on the output mesh (optional)
    if (projK == nullptr || projS == nullptr)
    {
      VH::addInPlace(outMeshSv, outMeshKv);
      return outMeshK;
    }
    VectorDouble result(projS->getNPoint());
    projK->mesh2point(outMeshKv, result);
    projS->addMesh2point(outMeshSv, result);
    return result;
  }

  /**
   * @brief Computing Standard deviation of the estimation error using MonteCarlo
   * on conditional simulations
   *
   * @param dat Vector of Data
   * @param nMC  Number of Monte-Carlo simulations
   * @param seed Random seed for the Monte-Carlo simulations
   * @param projK Projection Matrix used for Kriging
   * @param projS Projection matrix used for Simulations
   * @return VectorDouble
   */
  VectorDouble ASPDEOp::stdev(
    const VectorDouble& dat,
    Id nMC,
    Id seed,
    const IProj* projK,
    const IProj* projS) const
  {
    auto memo = law_get_random_seed();
    law_set_random_seed(seed);

    // Standard Deviation using Monte-Carlo simulations
    Id nout = projS->getNPoint();
    VectorDouble temp_mean(nout, 0.);
    VectorDouble temp_mean2(nout, 0.);

    for (Id iMC = 0; iMC < nMC; iMC++)
    {
      VectorDouble temp = simCond(dat, projK, projS);
      temp_mean += temp;
      VH::addSquareInPlace(temp_mean2, temp);
    }
    VH::mean1AndMean2ToStdev(temp_mean, temp_mean2, temp_mean, nMC);

    law_set_random_seed(memo);

    return temp_mean;
  }

  /**
   * @brief Clear Gibbs cache
   */
  void ASPDEOp::clearGibbsCache() const
  {
    _workGibbsData.clear();
  }

  VectorDouble ASPDEOp::krigingWithGuess(
    const VectorDouble& dat,
    const VectorDouble& guess) const
  {
    constvect datv(dat.data(), dat.size());
    constvect guessv(guess.data(), guess.size());

    VectorDouble outv(getSize());
    vect outvs(outv);
    Id err = krigingWithGuess(datv, guessv, outvs);
    if (err) return VectorDouble();
    return outv;
  }

  Id ASPDEOp::_kriging(const constvect inv, vect out) const
  {
    _buildRhs(inv);
    Id status = _solve(_rhs, out);
    return status;
  }

  Id ASPDEOp::krigingWithGuess(
    const constvect inv,
    const constvect guess,
    vect out) const
  {
    _buildRhs(inv);
    return _solveWithGuess(_rhs, guess, out);
  }

  Id ASPDEOp::_solve(const constvect in, vect out) const
  {
    _solver->solve(in, out);
    return 0;
  }

  VectorDouble ASPDEOp::evalInverse(const VectorDouble& vecin)
  {
    constvect inv(vecin.data(), vecin.size());
    VectorDouble out(getSize());
    vect outv(out);
    Id err = _solve(inv, outv);
    if (err) return VectorDouble();
    return out;
  }

  Id ASPDEOp::_solveWithGuess(
    const constvect in,
    const constvect guess,
    vect out) const
  {
    _solver->solveWithGuess(in, guess, out);
    return 0;
  }

  Id ASPDEOp::_buildRhs(const constvect inv) const
  {
    _prepare(true, false);

    _rhs.resize(getSize());
    vect w1(_workdat1);
    _invNoise->evalDirect(inv, w1);
    _projInKriging->point2mesh(_workdat1, _rhs);
    return 0;
  }

  void ASPDEOp::evalInvCov(const constvect inv, vect result) const
  {
    _prepare(false, true);

    // InvNoise - InvNoise * Proj' * (Q + Proj * InvNoise * Proj')^-1 * Proj * InvNoise

    _rhs.resize(getSize());
    _work1.resize(getSize());
    _work2.resize(_getNDat());

    _invNoise->evalDirect(inv, result);
    _projInKriging->point2mesh(result, _rhs);
    _solve(_rhs, _work1);
    _projInKriging->mesh2point(_work1, _workdat2);
    _invNoise->evalDirect(_workdat2, _work1);
    VectorHelper::subtractInPlace(_work1, result, result);
  }

  VectorDouble ASPDEOp::computeDriftCoeffs(
    const VectorDouble& Z,
    const MatrixDense& driftMat,
    bool verbose) const
  {
    _prepare(true, false);

    Id xsize = (driftMat.getNCols());
    VectorDouble XtInvSigmaZ(xsize);
    MatrixSymmetric XtInvSigmaX(xsize);
    VectorDouble result(xsize);

    vect w1s(_workdat1);
    for (Id i = 0; i < xsize; i++)
    {
      auto xm = driftMat.getViewOnColumn(i);
      evalInvCov(xm, w1s);

      constvect ym(Z.data(), Z.size());
      constvect wd1(_workdat1.data(), _workdat1.size());
      XtInvSigmaZ[i] = VH::innerProductCV(ym, wd1);

      for (Id j = i; j < xsize; j++)
      {
        constvect xmj = driftMat.getViewOnColumn(j);
        double prod = VH::innerProductCV(xmj, w1s);
        XtInvSigmaX.setValue(i, j, prod);
      }
    }

    XtInvSigmaX.solve(XtInvSigmaZ, result);

    // Optional printout
    if (verbose) toStrVector("Drift coefficients", result);

    return result;
  }

  double ASPDEOp::getMaxEigenValProj() const
  {
    _work2.resize(getSize());
    _work1.resize(getSize());
    std::fill(_work2.begin(), _work2.end(), 1.);
    _projOp(_work2, _work1);
    return _work1.maximum();
  }

  VectorDouble ASPDEOp::getRangeEigenVal(Id ndiscr) const
  {
    std::pair<double, double> ranges = _computeRangeEigenVal(ndiscr);
    VectorDouble result(2);
    result[0] = ranges.first;
    result[1] = ranges.second;
    return result;
  }

  std::pair<double, double> ASPDEOp::_computeRangeEigenVal(Id ndiscr) const
  {
    std::pair<double, double> result = _QKriging->rangeEigenVal(ndiscr);
    result.second += getMaxEigenValProj();
    return result;
  }

  void ASPDEOp::_preparePoly(Chebychev& logPoly, Id ndiscr) const
  {
    std::pair<double, double> ranges = _computeRangeEigenVal(ndiscr);
    double a = ranges.first;
    double b = ranges.second;
    logPoly.setA(a);
    logPoly.setB(b);
    logPoly.setNcMax(1500);
    logPoly.fit(
      [](double val) { return log(val); }, a, b, 2 * EPSILON4 / (a + b));
  }

  double ASPDEOp::computeLogDetOp(Id nbsimu) const
  {
    Chebychev logPoly;
    _preparePoly(logPoly);
    _work1.resize(getSize());
    _work2.resize(getSize());
    double val = 0.;
    for (Id i = 0; i < nbsimu; i++)
    {
      VH::simulateGaussianInPlace(_work1);
      std::fill(_work2.begin(), _work2.end(), 0.);
      logPoly.addEvalOp(this, _work1, _work2);
      val += _work1.innerProduct(_work2);
    }
    return val / nbsimu;
  }

  double ASPDEOp::computeQuadratic(const VectorDouble& x) const
  {
    _work1.resize(_getNDat());
    vect w1s(_work1);
    constvect xm(x);
    evalInvCov(xm, w1s);
    return VH::innerProductCV(w1s, xm);
  }

  double ASPDEOp::computeLogDetQ(Id nMC) const
  {
    return _QKriging->computeLogDet(nMC);
  }

  double ASPDEOp::computeLogDetInvNoise() const
  {
    return _invNoise->computeLogDet();
  }

  // We use the fact that log|Sigma| = log |Q + A^t diag^(-1) (sigma) A|- log|Q| + log|Noise|
  double ASPDEOp::computeTotalLogDet(Id nMC, Id seed) const
  {
    auto memo = law_get_random_seed();

    law_set_random_seed(seed);
    double a1 = computeLogDetOp(nMC);
    double a2 = computeLogDetQ(nMC);
    double a3 = computeLogDetInvNoise();
    law_set_random_seed(memo);
    if (_verbose)
    {
      message("LogDet of Q + ADA': %lf\n", a1);
      message("LogDet of Q: %lf\n", a2);
      message("LogDet of InvNoise: %lf\n", a3);
    }
    double result = TEST;
    if (!FFFF(a1) && !FFFF(a2) && !FFFF(a3))
      result = a1 - a2 - a3; // -a3 since a3 is log|invNoise|
    return result;
  }
} // namespace gstlrn
