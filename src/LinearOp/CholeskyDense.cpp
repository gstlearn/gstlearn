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
#include "LinearOp/CholeskyDense.hpp"
#include "Basic/OptCustom.hpp"
#include "Matrix/MatrixDense.hpp"
#include "Matrix/MatrixSymmetric.hpp"
#include "geoslib_define.h"
#include <Eigen/src/Core/Matrix.h>
#include <cmath>
#include <iostream>
#include <vector>

#define TRI(i) (((i) * ((i) + 1)) / 2)
#define SQ(i, j, neq) ((j) * neq + (i))
#define _TL(i, j) _tl[SQ(i, j, neq) - TRI(j)] /* for i >= j */
#define _XL(i, j) _xl[SQ(i, j, neq) - TRI(j)] /* for i >= j */
#define _LAPACK_FACTOR(i, j)                                                   \
  _lapackFactor[SQ(i, j, neq) - TRI(j)] /* for i >= j */

namespace gstlrn
{
#ifdef GSTLEARN_HAS_LAPACK
  extern "C"
  {
    void dpotrf_(
      const char* uplo,
      const int* n,
      double* a,
      const int* lda,
      int* info);
    void dpotrs_(
      const char* uplo,
      const int* n,
      const int* nrhs,
      const double* a,
      const int* lda,
      double* b,
      const int* ldb,
      int* info);
    void dtrmv_(
      const char* uplo,
      const char* trans,
      const char* diag,
      const int* n,
      const double* a,
      const int* lda,
      double* x,
      const int* incx);
    void dtrtrs_(
      const char* uplo,
      const char* trans,
      const char* diag,
      const int* n,
      const int* nrhs,
      const double* a,
      const int* lda,
      double* b,
      const int* ldb,
      int* info);
  }

#endif

  namespace
  {

    bool canUseLapack()
    {
#ifdef GSTLEARN_HAS_LAPACK
      return OptCustom::query("useLapack", 1);
#endif
      return false;
    }

#ifdef GSTLEARN_HAS_LAPACK
    // Factorize a symmetric positive-definite matrix in place using LAPACK.
    bool
      factorLapack(const Eigen::MatrixXd& a, int n, std::vector<double>& factor)
    {
      if (n <= 0 || a.cols() != n) return false;

      factor.resize(static_cast<std::size_t>(n) * n);
      Eigen::Map<Eigen::MatrixXd, Eigen::Unaligned> factorMap(
        factor.data(), n, n);
      factorMap = a;

      const char uplo = 'L';
      const int lda = n;
      int info = 0;
      dpotrf_(&uplo, &n, factor.data(), &lda, &info);
      return info == 0;
    }

    // Solve L * L^T * X = B in place using LAPACK.
    bool solvePotrsLapack(
      const std::vector<double>& factor,
      int n,
      int nrhs,
      double* rhs,
      int ldb)
    {
      if (static_cast<int>(factor.size()) < n * n) return false;
      const char uplo = 'L';
      const int lda = n;
      int info = 0;
      dpotrs_(&uplo, &n, &nrhs, factor.data(), &lda, rhs, &ldb, &info);
      return info == 0;
    }

    // Multiply a vector by L or L^T into a temporary buffer using BLAS.
    void applyTriangularMulLapack(
      const std::vector<double>& factor,
      int n,
      char trans,
      const constvect vecin,
      vect vecout)
    {
      std::vector<double> work(vecin.begin(), vecin.end());
      const char uplo = 'L';
      const char diag = 'N';
      const int lda = n;
      const int incx = 1;
      dtrmv_(&uplo, &trans, &diag, &n, factor.data(), &lda, work.data(), &incx);
      for (int i = 0; i < n; ++i) vecout[i] += work[i];
    }

    // Solve L * y = x or L^T * y = x into a temporary buffer using LAPACK.
    bool applyTriangularSolveLapack(
      const std::vector<double>& factor,
      int n,
      char trans,
      const constvect vecin,
      vect vecout)
    {
      std::vector<double> rhs(vecin.begin(), vecin.end());
      const char uplo = 'L';
      const char diag = 'N';
      const int lda = n;
      const int nrhs = 1;
      const int ldb = n;
      int info = 0;
      dtrtrs_(
        &uplo, &trans, &diag, &n, &nrhs, factor.data(), &lda, rhs.data(), &ldb,
        &info);
      if (info != 0) return false;
      for (int i = 0; i < n; ++i) vecout[i] += rhs[i];
      return true;
    }

    // Compute 2 * sum(log(diag(L))) from the LAPACK factor.
    double logDetLapack(const std::vector<double>& factor, Id n)
    {
      double det = 0.0;
      for (Id i = 0; i < n; ++i)
      {
        det += std::log(factor[(static_cast<std::size_t>(i) * n) + i]);
      }
      return 2.0 * det;
    }
#endif

    // Eigen LLT fallback helpers.
    void
      factorEigen(const Eigen::MatrixXd& a, Eigen::LLT<Eigen::MatrixXd>& factor)
    {
      factor = a.llt();
    }

    void solveMatEigen(
      const Eigen::LLT<Eigen::MatrixXd>& factor,
      const MatrixDense& rhs,
      MatrixDense& res)
    {
      res.eigenMat() = factor.solve(rhs.eigenMat());
    }

    void addSolveVecEigen(
      const Eigen::LLT<Eigen::MatrixXd>& factor,
      const constvect vecin,
      vect vecout)
    {
      Eigen::Map<const Eigen::VectorXd> bm(vecin.data(), vecin.size());
      Eigen::Map<Eigen::VectorXd> xm(vecout.data(), vecout.size());
      xm += factor.solve(bm);
    }

    void addLXEigen(
      const Eigen::LLT<Eigen::MatrixXd>& factor,
      const constvect vecin,
      vect vecout)
    {
      Eigen::Map<const Eigen::VectorXd> mvecin(vecin.data(), vecin.size());
      Eigen::Map<Eigen::VectorXd> mvecout(vecout.data(), vecout.size());
      mvecout.noalias() += factor.matrixL() * mvecin;
    }

    void addLtXEigen(
      const Eigen::LLT<Eigen::MatrixXd>& factor,
      const constvect vecin,
      vect vecout)
    {
      Eigen::Map<const Eigen::VectorXd> mvecin(vecin.data(), vecin.size());
      Eigen::Map<Eigen::VectorXd> mvecout(vecout.data(), vecout.size());
      mvecout.noalias() += factor.matrixL().transpose() * mvecin;
    }

    void addInvLXEigen(
      const Eigen::LLT<Eigen::MatrixXd>& factor,
      const constvect vecin,
      vect vecout)
    {
      Eigen::Map<const Eigen::VectorXd> mvecin(vecin.data(), vecin.size());
      Eigen::Map<Eigen::VectorXd> mvecout(vecout.data(), vecout.size());
      mvecout.noalias() += factor.matrixL().solve(mvecin);
    }

    void addInvLtXEigen(
      const Eigen::LLT<Eigen::MatrixXd>& factor,
      const constvect vecin,
      vect vecout)
    {
      Eigen::Map<const Eigen::VectorXd> mvecin(vecin.data(), vecin.size());
      Eigen::Map<Eigen::VectorXd> mvecout(vecout.data(), vecout.size());
      mvecout.noalias() += factor.matrixL().transpose().solve(mvecin);
    }

    double logDetEigen(const Eigen::LLT<Eigen::MatrixXd>& factor)
    {
      auto diag = factor.matrixLLT().diagonal();
      double det = 0.0;
      for (Id i = 0; i < factor.rows(); i++) det += std::log(diag[i]);
      return 2.0 * det;
    }
  } // namespace

  CholeskyDense::CholeskyDense(const MatrixSymmetric& mat)
    : ACholesky(mat)
    , _tl()
    , _xl()
    , _factor()
  {
    (void)_prepare(mat);
  }

  CholeskyDense::CholeskyDense(const CholeskyDense& m)
    : ACholesky(m)
    , _tl(m._tl)
    , _xl(m._xl)
    , _factor(m._factor)
#ifdef GSTLEARN_HAS_LAPACK
    , _lapackFactor(m._lapackFactor)
    , _lapackReady(m._lapackReady)
#endif
  {
    _empty = m._empty;
  }

  CholeskyDense& CholeskyDense::operator=(const CholeskyDense& m)
  {
    if (this != &m)
    {
      ACholesky::operator=(m);
      _tl = m._tl;
      _xl = m._xl;
      _factor = m._factor;
#ifdef GSTLEARN_HAS_LAPACK
      _lapackFactor = m._lapackFactor;
      _lapackReady = m._lapackReady;
#endif
      _empty = m._empty;
    }
    return *this;
  }

  CholeskyDense::CholeskyDense(CholeskyDense&& m) noexcept
    : ACholesky(std::move(m))
    , _tl(std::move(m._tl))
    , _xl(std::move(m._xl))
    , _factor(std::move(m._factor))
#ifdef GSTLEARN_HAS_LAPACK
    , _lapackFactor(std::move(m._lapackFactor))
    , _lapackReady(m._lapackReady)
#endif
  {
    _empty = m._empty;
#ifdef GSTLEARN_HAS_LAPACK
    m._lapackReady = false;
#endif
    m._empty = true;
  }

  CholeskyDense& CholeskyDense::operator=(CholeskyDense&& m) noexcept
  {
    if (this != &m)
    {
      ACholesky::operator=(std::move(m));
      _tl = std::move(m._tl);
      _xl = std::move(m._xl);
      _factor = std::move(m._factor);
#ifdef GSTLEARN_HAS_LAPACK
      _lapackFactor = std::move(m._lapackFactor);
      _lapackReady = m._lapackReady;
      m._lapackReady = false;
#endif
      _empty = m._empty;
      m._empty = true;
    }
    return *this;
  }

  CholeskyDense::~CholeskyDense()
  {
    _clear();
  }

  void CholeskyDense::clear()
  {
    _clear();
  }

  void CholeskyDense::_clear()
  {
    _empty = true;
    _tl.clear();
    _xl.clear();
#ifdef GSTLEARN_HAS_LAPACK
    _lapackFactor.clear();
    _lapackReady = false;
#endif
  }

  bool CholeskyDense::empty() const
  {
    return _empty;
  }

  Id CholeskyDense::_prepare(const MatrixSymmetric& mat) const
  {
    const auto& a = mat.eigenMat();

#ifdef GSTLEARN_HAS_LAPACK
    _lapackReady = false;
    const int n = static_cast<int>(a.rows());
    if (canUseLapack() && factorLapack(a, n, _lapackFactor))
    {
      _lapackReady = true;
      _setReady();
      return 0;
    }
#endif

    factorEigen(a, _factor);
    _setReady();
    return 0;
  }

  Id CholeskyDense::setMatrix(const MatrixSymmetric& mat)
  {
    _size = mat.getNRows();
    return _prepare(mat);
  }

  MatrixDense CholeskyDense::inverse() const
  {
    if (!isReady()) return MatrixDense();
    MatrixDense res(_size, _size);
    inverseInPlace(res);
    return res;
  }

  void CholeskyDense::inverseInPlace(MatrixDense& mat) const
  {
    if (!isReady()) return;

    auto dst = mat.eigenMat();
    const int n = static_cast<int>(_size);
    dst.setIdentity();

    if (canUseLapack() && dst.rows() == n && dst.cols() == n)
    {
#ifdef GSTLEARN_HAS_LAPACK
      if (solvePotrsLapack(_lapackFactor, n, n, dst.data(), n)) return;
#endif
    }

    dst = _factor.solve(dst);
  }

  void CholeskyDense::solveMatInPlace(const MatrixDense& mat, MatrixDense& res)
    const
  {
    if (!isReady())
    {
      messerr(
        "CholeskyDense::solveMatInPlace: Cholesky factorization is not ready");
      return;
    }
    const int n = static_cast<int>(_size);
    res.reset(mat.getNRows(), mat.getNCols());
    res.eigenMat() = mat.eigenMat();

    if (canUseLapack() && res.eigenMat().rows() == n)
    {
#ifdef GSTLEARN_HAS_LAPACK
      const int nrhs = static_cast<int>(res.eigenMat().cols());
      if (solvePotrsLapack(_lapackFactor, n, nrhs, res.eigenMat().data(), n))
      {
        return;
      }
#endif
    }

    solveMatEigen(_factor, mat, res);
  }

  Id CholeskyDense::addSolveX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

    if (canUseLapack() && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
#ifdef GSTLEARN_HAS_LAPACK
      std::vector<double> rhs(vecin.begin(), vecin.end());
      if (solvePotrsLapack(_lapackFactor, n, 1, rhs.data(), n))
      {
        for (int i = 0; i < n; ++i) vecout[i] += rhs[i];
        return 0;
      }
#endif
    }

    addSolveVecEigen(_factor, vecin, vecout);
    return 0;
  }

  Id CholeskyDense::addLX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

    if (canUseLapack() && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
#ifdef GSTLEARN_HAS_LAPACK
      applyTriangularMulLapack(_lapackFactor, n, 'N', vecin, vecout);
      return 0;
#endif
    }

    addLXEigen(_factor, vecin, vecout);
    return 0;
  }

  Id CholeskyDense::addLtX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

    if (canUseLapack() && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
#ifdef GSTLEARN_HAS_LAPACK
      applyTriangularMulLapack(_lapackFactor, n, 'T', vecin, vecout);
      return 0;
#endif
    }

    addLtXEigen(_factor, vecin, vecout);
    return 0;
  }

  Id CholeskyDense::addInvLX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

    if (canUseLapack() && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
#ifdef GSTLEARN_HAS_LAPACK
      if (applyTriangularSolveLapack(_lapackFactor, n, 'N', vecin, vecout))
      {
        return 0;
      }
#endif
    }

    addInvLXEigen(_factor, vecin, vecout);
    return 0;
  }

  Id CholeskyDense::addInvLtX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

    if (canUseLapack() && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
#ifdef GSTLEARN_HAS_LAPACK
      if (applyTriangularSolveLapack(_lapackFactor, n, 'T', vecin, vecout))
      {
        return 0;
      }
#endif
    }

    addInvLtXEigen(_factor, vecin, vecout);
    return 0;
  }

  Id CholeskyDense::_getTriangleSize() const
  {
    Id neq = _size;
    return neq * (neq + 1) / 2;
  }

  double CholeskyDense::computeLogDeterminant() const
  {
    if (!isReady()) return TEST;

    if (canUseLapack())
    {
#ifdef GSTLEARN_HAS_LAPACK
      return logDetLapack(_lapackFactor, _size);
#endif
    }

    return logDetEigen(_factor);
  }

  VectorDouble CholeskyDense::getLowerTriangle() const
  {
    if (_computeTL()) return VectorDouble();
    return _tl;
  }

  double CholeskyDense::getLowerTriangle(Id i, Id j) const
  {
    if (_computeTL()) return TEST;
    Id neq = _size;
    return (i >= j) ? _TL(i, j) : 0.;
  }

  VectorDouble CholeskyDense::getUpperTriangleInverse() const
  {
    if (_computeXL()) return VectorDouble();
    return _xl;
  }

  double CholeskyDense::getUpperTriangleInverse(Id i, Id j) const
  {
    if (_computeXL()) return TEST;
    Id neq = _size;
    return (i >= j) ? _XL(i, j) : 0.;
  }

  Id CholeskyDense::_computeTL() const
  {
    if (!_tl.empty()) return 0;
    if (!isReady()) return 1;
    Id neq = _size;
    _tl.resize(_getTriangleSize());

    if (canUseLapack())
    {
#ifdef GSTLEARN_HAS_LAPACK
      for (Id ip = 0; ip < neq; ip++)
        for (Id jp = 0; jp <= ip; jp++)
          _TL(ip, jp) =
            _lapackFactor[(static_cast<std::size_t>(jp) * neq) + ip];
      return 0;
#endif
    }

    Eigen::MatrixXd mymat = _factor.matrixL();
    for (Id ip = 0; ip < neq; ip++)
      for (Id jp = 0; jp <= ip; jp++) _TL(ip, jp) = mymat(ip, jp);
    return 0;
  }

  Id CholeskyDense::_computeXL() const
  {
    if (!_xl.empty()) return 0;
    if (!isReady()) return 1;
    if (_computeTL()) return 1;

    Id neq = _size;
    _xl.resize(_getTriangleSize());

    for (Id i = 0; i < neq; i++)
    {
      for (Id j = 0; j < i; j++)
      {
        double sum = 0.;
        for (Id l = j; l < i; l++) sum += _TL(i, l) * _XL(l, j);
        _XL(i, j) = -sum / _TL(i, i);
      }
      _XL(i, i) = 1. / _TL(i, i);
    }
    return 0;
  }

  void CholeskyDense::matProductInPlace(
    Id mode,
    const MatrixDense& a,
    MatrixDense& x)
  {
    if (_computeTL()) return;
    auto n1 = a.getNRows();
    auto n2 = a.getNCols();
    x.reset(n1, n2);

    Id neq;
    Id nrhs;
    double val = 0.;
    if (mode == 0)
    {
      neq = n1;
      nrhs = n2;
      for (Id irhs = 0; irhs < nrhs; irhs++)
        for (Id i = 0; i < neq; i++)
        {
          val = 0.;
          for (Id j = i; j < neq; j++) val += _TL(j, i) * a.getValue(j, irhs);
          x.setValue(i, irhs, val);
        }
    }
    else if (mode == 1)
    {
      neq = n1;
      nrhs = n2;
      for (Id irhs = 0; irhs < nrhs; irhs++)
        for (Id i = 0; i < neq; i++)
        {
          val = 0.;
          for (Id j = 0; j <= i; j++) val += _TL(i, j) * a.getValue(j, irhs);
          x.setValue(i, irhs, val);
        }
    }
    else if (mode == 2)
    {
      nrhs = n1;
      neq = n2;
      for (Id irhs = 0; irhs < nrhs; irhs++)
        for (Id i = 0; i < neq; i++)
        {
          val = 0.;
          for (Id j = 0; j <= i; j++) val += a.getValue(irhs, j) * _TL(i, j);
          x.setValue(irhs, i, val);
        }
    }
    else if (mode == 3)
    {
      nrhs = n1;
      neq = n2;
      for (Id irhs = 0; irhs < nrhs; irhs++)
        for (Id i = 0; i < neq; i++)
        {
          val = 0.;
          for (Id j = i; j < neq; j++) val += a.getValue(irhs, j) * _TL(j, i);
          x.setValue(irhs, i, val);
        }
    }
    else if (mode == 4)
    {
      nrhs = n1;
      neq = n2;
      for (Id irhs = 0; irhs < nrhs; irhs++)
        for (Id i = 0; i < neq; i++)
        {
          val = 0.;
          for (Id j = 0; j <= i; j++) val += a.getValue(irhs, j) * _TL(i, j);
          x.setValue(irhs, i, val);
        }
    }
    else if (mode == 5)
    {
      nrhs = n1;
      neq = n2;
      for (Id irhs = 0; irhs < nrhs; irhs++)
        for (Id i = 0; i < neq; i++)
        {
          val = 0.;
          for (Id j = i; j < neq; j++) val += a.getValue(irhs, j) * _TL(j, i);
          x.setValue(irhs, i, val);
        }
    }
  }

  void CholeskyDense::normMatInPlace(
    Id mode,
    Id neq,
    const MatrixSymmetric& a,
    MatrixSymmetric& b)
  {
    if (_computeTL()) return;
    b.resize(neq, neq);
    double vala;

    for (Id i = 0; i < neq; i++)
      for (Id j = 0; j < neq; j++)
      {
        double val = 0.;
        if (mode == 0)
        {
          for (Id l = 0; l <= j; l++)
            for (Id k = 0; k <= i; k++)
            {
              if (!a.empty())
                vala = a.getValue(k, l);
              else
                vala = static_cast<double>(k == l);
              val += _TL(i, k) * vala * _TL(j, l);
            }
        }
        else
        {
          for (Id l = j; l < neq; l++)
            for (Id k = i; k < neq; k++)
            {
              if (!a.empty())
                vala = a.getValue(k, l);
              else
                vala = static_cast<double>(k == l);
              val += _TL(k, i) * vala * _TL(l, j);
            }
        }
        b.setValue(i, j, val);
      }
  }
} // namespace gstlrn
