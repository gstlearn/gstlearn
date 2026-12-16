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

#include "Basic/NamingConvention.hpp"
#include "Calculators/ACalculator.hpp"
#include "Db/Db.hpp"
#include "Db/DbGrid.hpp"

namespace gstlrn
{
  class ELoc;

  class GSTLEARN_EXPORT ACalcDbToDb: public ACalculator
  {
  public:
    ACalcDbToDb(bool mustShareSameSpaceDimension = true, bool verbose = false);
    ACalcDbToDb(const ACalcDbToDb& r) = delete;
    ACalcDbToDb& operator=(const ACalcDbToDb& r) = delete;
    virtual ~ACalcDbToDb();

    void setDbin(Db* dbin) { _dbin = dbin; }

    void setDbout(Db* dbout) { _dbout = dbout; }

    void setNamingConvention(const NamingConvention& namconv)
    {
      _namconv = namconv;
    }

    void setMustShareSpaceDimension(bool mustShareSpaceDimension)
    {
      _mustShareSpaceDimension = mustShareSpaceDimension;
    }

    Db* getDbin() const { return _dbin; }

    Db* getDbout() const { return _dbout; }

    DbGrid* getGridin() const;
    DbGrid* getGridout() const;

    const NamingConvention& getNamingConvention() const { return _namconv; }

    bool hasDbin(bool verbose = true) const;
    bool hasDbout(bool verbose = true) const;
    bool isGridIn(bool verbose = true) const;
    bool isGridOut(bool verbose = true) const;

  protected:
    bool _check() override;
    bool _preprocess() override;

    Id _getNDim() const { return _ndim; }

    Id _getNVar() const { return _nvar; }

    bool _setNdim(Id ndim, bool flagForce = false);
    bool _setNvar(Id nvar, bool flagForce = false);

    ColIDs _addVariableDb(
      Id whichDb,
      Id status,
      const ELoc& locatorType,
      Id locatorIndex = 0,
      Id number = 1,
      Id nversion = 1,
      double valinit = 0.);
    ColID _addOneVariableDb(
      Id whichDb,
      Id status,
      const ELoc& locatorType,
      Id locatorIndex = 0,
      Id nversion = 1,
      double valinit = 0.);
    void _renameVariable(
      Id whichDb,
      const ColIDs& colids,
      const VectorString& names,
      const ELoc& locatorType,
      const String& qualifier,
      Id count = 1,
      bool flagSetLocator = true,
      Id locatorShift = 0);
    void _storeInVariableList(Id whichDb, Id status, const ColIDs& colids);
    Id _expandInformation(Id mode, const ELoc& locatorType) const;
    void _cleanVariableDb(Id status);
    Db* _whichDb(Id whichDb);

  private:
    bool _checkSpaceDimension();
    bool _checkVariableNumber();

  private:
    bool _mustShareSpaceDimension;
    Db* _dbin;
    Db* _dbout;
    NamingConvention _namconv;
    ColIDs _listVariablePermDbIn;
    ColIDs _listVariablePermDbOut;
    ColIDs _listVariableTempDbIn;
    ColIDs _listVariableTempDbOut;
    Id _ndim;
    Id _nvar;
  };
} // namespace gstlrn
