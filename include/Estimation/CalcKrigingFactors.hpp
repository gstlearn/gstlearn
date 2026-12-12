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

#include "gstlearn_export.hpp"

#include "geoslib_define.h"

#include "Calculators/ACalcInterpolator.hpp"

namespace gstlrn
{

  class Db;
  class DbGrid;
  class KrigingSystem;
  class Model;

  class GSTLEARN_EXPORT CalcKrigingFactors: public ACalcInterpolator
  {
  public:
    CalcKrigingFactors(bool flag_est = true, bool flag_std = true);
    CalcKrigingFactors(const CalcKrigingFactors& r) = delete;
    CalcKrigingFactors& operator=(const CalcKrigingFactors& r) = delete;
    virtual ~CalcKrigingFactors();

    void setColIDsFactors(const ColIDs& colidsFactors)
    {
      _colidsFactors = colidsFactors;
    }

  private:
    bool _check() override;
    bool _preprocess() override;
    bool _run() override;
    bool _postprocess() override;
    void _rollback() override;

    Id _getNFactors() const;
    void _storeResultsForExport(const KrigingSystem& ksys);
    bool _hasChangeSupport() const;

  private:
    bool _flagEst;
    bool _flagStd;

    VectorString _nameCoord;

    ColIDs _colidsEst;
    ColIDs _colidsStd;

    ColIDs _colidsFactors;

    Model* _modelLocal;
  };

} // namespace gstlrn
