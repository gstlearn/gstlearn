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
#include "Matrix/MatrixDense.hpp"
#include "Matrix/MatrixSymmetric.hpp"
#include "geoslib_define.h"
#include <Eigen/src/Core/Matrix.h>
#include <cmath>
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
    const int n = static_cast<int>(a.rows());

#ifdef GSTLEARN_HAS_LAPACK
    _lapackReady = false;
    if (n > 0 && a.cols() == n)
    {
      // Copy into a mutable column-major buffer because dpotrf_ factors in place.
      _lapackFactor.resize(static_cast<std::size_t>(n) * n);
      Eigen::Map<Eigen::MatrixXd, Eigen::Unaligned> factorMap(
        _lapackFactor.data(), n, n);
      factorMap = a;

      const char uplo = 'L';
      const int lda = n;
      int info = 0;
      dpotrf_(&uplo, &n, _lapackFactor.data(), &lda, &info);
      if (info == 0)
      {
        _lapackReady = true;
        _setReady();
        return 0;
      }
    }
#endif

    // Fallback to Eigen LLT when LAPACK is disabled or factorization fails.
    _factor = a.llt();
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

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady && dst.rows() == n && dst.cols() == n
        && static_cast<int>(_lapackFactor.size()) >= n * n)
    {
      const char uplo = 'L';
      const int lda = n;
      const int nrhs = n;
      const int ldb = n;
      int info = 0;
      dpotrs_(
        &uplo, &n, &nrhs, _lapackFactor.data(), &lda, dst.data(), &ldb, &info);
      if (info == 0) return;
    }
#endif

    dst = _factor.solve(dst);
  }

  void CholeskyDense::solveMatInPlace(const MatrixDense& mat, MatrixDense& res)
    const
  {
    if (!isReady())
    {
      std::cout << "not ready" << std::endl;
      return;
    }
    const int n = static_cast<int>(_size);
    res.reset(mat.getNRows(), mat.getNCols());
    res.eigenMat() = mat.eigenMat();

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady && res.eigenMat().rows() == n
        && static_cast<int>(_lapackFactor.size()) >= n * n)
    {
      const char uplo = 'L';
      const int lda = n;
      const int nrhs = static_cast<int>(res.eigenMat().cols());
      const int ldb = n;
      int info = 0;
      dpotrs_(
        &uplo, &n, &nrhs, _lapackFactor.data(), &lda, res.eigenMat().data(),
        &ldb, &info);
      if (info == 0) return;
    }
#endif

    res.eigenMat() = _factor.solve(mat.eigenMat());
  }

  Id CholeskyDense::addSolveX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
      std::vector<double> rhs(vecin.begin(), vecin.end());
      const char uplo = 'L';
      const int lda = n;
      const int nrhs = 1;
      const int ldb = n;
      int info = 0;
      dpotrs_(
        &uplo, &n, &nrhs, _lapackFactor.data(), &lda, rhs.data(), &ldb, &info);
      if (info == 0)
      {
        for (int i = 0; i < n; ++i) vecout[i] += rhs[i];
        return 0;
      }
    }
#endif

    Eigen::Map<const Eigen::VectorXd> bm(vecin.data(), vecin.size());
    Eigen::Map<Eigen::VectorXd> xm(vecout.data(), vecout.size());
    xm += _factor.solve(bm);
    return 0;
  }

  Id CholeskyDense::addLX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
      std::vector<double> work(vecin.begin(), vecin.end());
      const char uplo = 'L';
      const char trans = 'N';
      const char diag = 'N';
      const int lda = n;
      const int incx = 1;
      dtrmv_(
        &uplo, &trans, &diag, &n, _lapackFactor.data(), &lda, work.data(),
        &incx);
      for (int i = 0; i < n; ++i) vecout[i] += work[i];
      return 0;
    }
#endif

    Eigen::Map<const Eigen::VectorXd> mvecin(vecin.data(), vecin.size());
    Eigen::Map<Eigen::VectorXd> mvecout(vecout.data(), vecout.size());
    mvecout.noalias() += _factor.matrixL() * mvecin;
    return 0;
  }

  Id CholeskyDense::addLtX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
      std::vector<double> work(vecin.begin(), vecin.end());
      const char uplo = 'L';
      const char trans = 'T';
      const char diag = 'N';
      const int lda = n;
      const int incx = 1;
      dtrmv_(
        &uplo, &trans, &diag, &n, _lapackFactor.data(), &lda, work.data(),
        &incx);
      for (int i = 0; i < n; ++i) vecout[i] += work[i];
      return 0;
    }
#endif

    Eigen::Map<const Eigen::VectorXd> mvecin(vecin.data(), vecin.size());
    Eigen::Map<Eigen::VectorXd> mvecout(vecout.data(), vecout.size());
    mvecout.noalias() += _factor.matrixL().transpose() * mvecin;
    return 0;
  }

  Id CholeskyDense::addInvLX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
      std::vector<double> rhs(vecin.begin(), vecin.end());
      const char uplo = 'L';
      const char trans = 'N';
      const char diag = 'N';
      const int lda = n;
      const int nrhs = 1;
      const int ldb = n;
      int info = 0;
      dtrtrs_(
        &uplo, &trans, &diag, &n, &nrhs, _lapackFactor.data(), &lda, rhs.data(),
        &ldb, &info);
      if (info == 0)
      {
        for (int i = 0; i < n; ++i) vecout[i] += rhs[i];
        return 0;
      }
    }
#endif

    Eigen::Map<const Eigen::VectorXd> mvecin(vecin.data(), vecin.size());
    Eigen::Map<Eigen::VectorXd> mvecout(vecout.data(), vecout.size());
    mvecout.noalias() += _factor.matrixL().solve(mvecin);
    return 0;
  }

  Id CholeskyDense::addInvLtX(const constvect vecin, vect vecout) const
  {
    if (!isReady()) return 1;
    const int n = static_cast<int>(_size);

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady && static_cast<int>(vecin.size()) == n
        && static_cast<int>(vecout.size()) == n)
    {
      std::vector<double> rhs(vecin.begin(), vecin.end());
      const char uplo = 'L';
      const char trans = 'T';
      const char diag = 'N';
      const int lda = n;
      const int nrhs = 1;
      const int ldb = n;
      int info = 0;
      dtrtrs_(
        &uplo, &trans, &diag, &n, &nrhs, _lapackFactor.data(), &lda, rhs.data(),
        &ldb, &info);
      if (info == 0)
      {
        for (int i = 0; i < n; ++i) vecout[i] += rhs[i];
        return 0;
      }
    }
#endif

    Eigen::Map<const Eigen::VectorXd> mvecin(vecin.data(), vecin.size());
    Eigen::Map<Eigen::VectorXd> mvecout(vecout.data(), vecout.size());
    mvecout.noalias() += _factor.matrixL().transpose().solve(mvecin);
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
    double det = 0.0;

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady)
    {
      const Id n = _size;
      for (Id i = 0; i < n; ++i)
      {
        det += std::log(_lapackFactor[static_cast<std::size_t>(i) * n + i]);
      }
      return 2.0 * det;
    }
#endif

    auto diag = _factor.matrixLLT().diagonal();
    for (Id i = 0; i < _factor.rows(); i++) det += std::log(diag[i]);
    return 2.0 * det;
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

#ifdef GSTLEARN_HAS_LAPACK
    if (_lapackReady)
    {
      for (Id ip = 0; ip < neq; ip++)
        for (Id jp = 0; jp <= ip; jp++)
          _TL(ip, jp) = _lapackFactor[static_cast<std::size_t>(jp) * neq + ip];
      return 0;
    }
#endif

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
