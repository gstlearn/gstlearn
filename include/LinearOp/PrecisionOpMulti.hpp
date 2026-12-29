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
#pragma once

#include "Basic/AStringFormat.hpp"
#include "LinearOp/IPrecisionOp.hpp"
#include "Matrix/MatrixDense.hpp"
#include "Matrix/MatrixSymmetric.hpp"
#include "gstlearn_export.hpp"

#include "Basic/AStringable.hpp"
#include "Basic/VectorNumT.hpp"
#include "Basic/VectorT.hpp"
#include "LinearOp/CholeskyDense.hpp"
#include "LinearOp/PrecisionOp.hpp"
#include "Mesh/VectorMeshes.hpp"
#include "Model/Model.hpp"
#include <vector>

#define IND(i, j, nvar) j* nvar + i - (j * (j + 1)) / 2

namespace gstlrn
{
  class CholeskyDense;
  class Model;
  class AStringable;
  class AStringFormat;
  class ASimulable;

  // This class is dedicated to the multivariate Model.
  // It creates a vector of precision operators (matrix-free).
  class GSTLEARN_EXPORT PrecisionOpMulti: public AStringable,
                                          virtual public IPrecisionOp
  {
  public:
    PrecisionOpMulti(
      Model* model = nullptr,
      const VectorMeshes& meshes = VectorMeshes(),
      bool stencil = false,
      bool buildOp = true);
    PrecisionOpMulti(
      std::vector<PrecisionOp*> pops,
      Model* model,
      const VectorMeshes& meshes);
    PrecisionOpMulti(const PrecisionOpMulti& m) = delete;
    PrecisionOpMulti& operator=(const PrecisionOpMulti& m) = delete;
    virtual ~PrecisionOpMulti() = default;

    /// AStringable Interface
    String
      toString(const AStringFormat& strfmt = AStringFormat()) const override;

    Id getSize() const override;

    double computeLogDet(Id nMC = 1) const override;
    std::pair<double, double> rangeEigenVal(Id ndiscr = 100) const override;

    Id getNCov() const;
    PrecisionOp& getPrecision(Id idx) const;

  protected:
#ifndef SWIG
    Id _addToDest(const constvect vecin, vect vecout) const override;
    Id _addSimulateToDest(const constvect vecin, vect vecout) const override;
#endif

    void buildQop(bool stencil = false);
    Id size(Id imesh) const;

    Id _getCovInd(Id i) const { return _covList[i]; }

    Id _getNVar() const;
    Id _getNMesh() const;

  private:
    bool _checkReady() const;
    virtual void _buildQop(bool stencil = false);
    bool _isValidModel(Model* model);
    bool _isValidMeshes(const VectorMeshes& meshes);

    bool _isNoStat(Id istruct) const { return _isNoStatForVariance[istruct]; }

    bool _matchModelAndMeshes() const;

    Id _buildGlobalMatricesStationary(Id icov);
    Id _buildLocalMatricesNoStat(Id icov);
    Id _buildMatrices();
    void _computeSize();

  protected:
    std::vector<std::reference_wrapper<PrecisionOp>> _pops;
    std::vector<std::unique_ptr<PrecisionOp>> _storedPops;
    VectorBool _isNoStatForVariance;
    std::vector<MatrixSymmetric> _sills;
    std::vector<std::vector<MatrixSymmetric>>
      _localSills; // Local Sills for non-stationary covariances
    std::vector<VectorVectorDouble> _invCholSillsNoStat;
    std::vector<VectorVectorDouble> _cholSillsNoStat;
    std::vector<CholeskyDense> _invCholSillsStat; // Stationary Sills
    std::vector<CholeskyDense> _cholSillsStat; // Cholesky of the Sills

    Model* _model; // Not to be deleted. TODO : make it const
    VectorMeshes _meshes; // Not to be deleted
    Id _size;

  private:
    bool _isValid;
    VectorInt _covList;
    VectorInt _nmeshList;
    bool _allStat;
    bool _ready;

    mutable VectorVectorDouble _works;
    mutable VectorDouble _workTot;
  };
} // namespace gstlrn
