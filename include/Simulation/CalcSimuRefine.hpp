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

#include "Arrays/Array3D.hpp"
#include "Simulation/ACalcSimulation.hpp"
#include "Simulation/SimuRefineParam.hpp"

namespace gstlrn
{
  class Db;
  class DbGrid;

  class GSTLEARN_EXPORT CalcSimuRefine: public ACalcSimulation
  {
  public:
    CalcSimuRefine(Id nbsimu = 0, Id seed = 4324324);
    CalcSimuRefine(const CalcSimuRefine& r) = delete;
    CalcSimuRefine& operator=(const CalcSimuRefine& r) = delete;
    virtual ~CalcSimuRefine();

    const SimuRefineParam& getParam() const { return _param; }

    void setParam(const SimuRefineParam& param) { _param = param; }

    DbGrid* getResultingGrid() const { return _dbres->clone(); }

  private:
    bool _check() override;
    bool _preprocess() override;
    bool _run() override;

    void _dim_1_to_2(DbGrid* db);
    void _dim_2_to_1(DbGrid* db);
    Id _kriging_define();
    void _neigh_simfine(Id type, Id rank, Id idx, Id idy, Id idz);
    void _merge_data(
      DbGrid* db1,
      const ColID& colid1,
      DbGrid* db2,
      const ColID& colid2);
    double _read(
      DbGrid* db,
      const ColID& colid,
      Id ix0,
      Id iy0,
      Id iz0,
      Id idx,
      Id idy,
      Id idz);
    static void _write(
      DbGrid* db,
      const ColID& colid,
      Id ix0,
      Id iy0,
      Id iz0,
      double value);
    void _truncate_result(
      DbGrid* db2,
      const ColID& colid2,
      DbGrid* db1,
      const ColID& colid1);
    Id _kriging_solve(Id type, Id rank, Id nb, bool verbose = false);
    void _simulate_nodes(DbGrid* db, const ColID& colid);
    void _simulate_target(
      DbGrid* db,
      Id type,
      const ColID& colid,
      Id ix0,
      Id iy0,
      Id iz0);
    Id _simulateCalculate();

  private:
    SimuRefineParam _param;
    VectorInt _nx1;
    VectorDouble _dx1;
    VectorDouble _x01;
    VectorInt _nx2;
    VectorDouble _dx2;
    VectorDouble _x02;

    DbGrid* _dbres; // Resulting Grid
    Array3D<Id, 3, 2, 5> _IXYZ;
    Array3D<double, 3, 2, 5> _XYZN;
    Array3D<double, 2, 2, 5> _WGT;
    double _STDV[2][2];
  };

} // namespace gstlrn
