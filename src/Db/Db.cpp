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
#include "Db/Db.hpp"
#include "Basic/AException.hpp"
#include "Basic/AStringable.hpp"
#include "Basic/CSVformat.hpp"
#include "Basic/GlobalEnvironment.hpp"
#include "Basic/Law.hpp"
#include "Basic/Limits.hpp"
#include "Basic/Message.hpp"
#include "Basic/NamingConvention.hpp"
#include "Basic/SerializeHDF5.hpp"
#include "Basic/String.hpp"
#include "Basic/Utilities.hpp"
#include "Basic/VectorHelper.hpp"
#include "Basic/VectorNumT.hpp"
#include "Core/CSV.hpp"
#include "DataBase/RoleID.hpp"
#include "Db/DbGrid.hpp"
#include "Db/DbStringFormat.hpp"
#include "Enum/EStatOption.hpp"
#include "Geometry/GeometryHelper.hpp"
#include "Matrix/MatrixDense.hpp"
#include "Matrix/Table.hpp"
#include "Model/ModelGeneric.hpp"
#include "Polygon/Polygons.hpp"
#include "Space/SpacePoint.hpp"
#include "Space/SpaceTarget.hpp"
#include "Stats/Classical.hpp"
#include "geoslib_define.h"
#include "geoslib_old_f.h"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <vector>

namespace gstlrn
{
  static String UIDString = "TempVar";

  // Default value for the Style used for Variable encoding
  bool Db::Old_Style_status = false;

  /**
   * @brief Activate or deactivate the old naming convention.
   *
   * @param status If true, activate the old naming convention.
   * @param verbose If true, print a message to the console when switching to TRUE
   */
  void Db::setOldStyle(bool status, bool verbose)
  {
    if (verbose && status && !Old_Style_status)
    {
      message(
        "Db::setOldStyle: Activating the Old Style for Storing multi-version "
        "variables in Db\n");
      message("This feature is deprecated and will be abandoned soon\n");
    }
    Old_Style_status = status;
  }

  bool Db::isOldStyle()
  {
    return Old_Style_status;
  }

  Db::Db()
    : AStringable()
    , ASerializable()
    , _nsamples(0)
    , _data()
  {
    _clear();
  }

  Id Db::resetFromSamples(
    Id nech,
    const ELoadBy& order,
    const VectorDouble& tab,
    const VectorString& names,
    const VectorString& locatorNames,
    bool flagAddSampleRank)
  {
    _clear();
    Id ncol = (tab.empty()) ? 0 : static_cast<Id>(tab.size() / nech);
    if (flagAddSampleRank) ncol += 1;
    Id shift = (flagAddSampleRank) ? 1 : 0;
    _nsamples = nech;
    resetDims(ncol, nech);

    // Load data (if defined)

    if (flagAddSampleRank) _createRank(0);
    _loadData(tab, names, locatorNames, order, shift);

    return 0;
  }

  /**
   * Creating a Db by reading a CSV file
   *
   * @param filename   Name of the CSV file
   * @param verbose    Verbose flag
   * @param csvfmt     Description of the CSV format
   * @param ncol_max   Maximum number of columns
   * @param nrow_max   Maximum number of rows
   * @param flagAddSampleRank True if the sample "rank" variable must be generated
   */
  Id Db::resetFromCSV(
    const String& filename,
    bool verbose,
    const CSVformat& csvfmt,
    Id ncol_max,
    Id nrow_max,
    bool flagAddSampleRank)
  {
    _clear();
    VectorString names;
    VectorDouble tab;
    Id ncol, nrow;

    /* Reading the CSV file */

    if (csv_table_read(
          filename, csvfmt, verbose, ncol_max, nrow_max, &ncol, &nrow, names,
          tab)
        != 0)
    {
      messerr("Problem when reading CSV file");
      return 1;
    }

    ncol = (tab.empty()) ? 0 : static_cast<Id>(tab.size() / nrow);
    if (flagAddSampleRank) ncol += 1;
    Id shift = (flagAddSampleRank) ? 1 : 0;
    _nsamples = nrow;
    resetDims(ncol, nrow);

    // Load data (if defined)

    if (flagAddSampleRank) _createRank(0);
    _loadData(tab, names, VectorString(), ELoadBy::SAMPLE, shift);

    // Set the names
    _defineDefaultNames(shift, names);

    // Locators: Try to guess them from the Names
    _defineDefaultLocatorsByNames(shift, names);

    return 0;
  }

  /**
   * Create a Db generating samples randomly
   *
   * @param nech    Number of samples to be generated
   * @param coormin Vector giving the smallest values of the coordinates
   * @param coormax Vector giving the largest values for the coordinates
   * @param ndim    Space dimension (used if 'coormin' and 'coormax' are empty)
   * @param extend  Extension of the bounding box (if positive)
   * @param seed    Seed for the random number generator
   * @param flagAddSampleRank True if the Sample "rank" variable must be generated
   */
  Id Db::resetFromBox(
    Id nech,
    const VectorDouble& coormin,
    const VectorDouble& coormax,
    Id ndim,
    double extend,
    Id seed,
    bool flagAddSampleRank)
  {
    _clear();
    if (!coormin.empty()) ndim = static_cast<Id>(coormin.size());
    if (!coormax.empty()) ndim = MIN(ndim, static_cast<Id>(coormax.size()));
    auto ncol = (flagAddSampleRank) ? ndim + 1 : ndim;
    _nsamples = nech;
    resetDims(ncol, nech);

    // Generate the sample number

    Id shift = (flagAddSampleRank) ? 1 : 0;

    // Generate the coordinates
    law_set_random_seed(seed);
    VectorDouble tab(ndim * nech);
    Id ecr = 0;
    for (Id idim = 0; idim < ndim; idim++)
    {
      double mini = (coormin.empty()) ? 0. : coormin[idim];
      if (extend > 0.) mini -= extend;
      double maxi = (coormax.empty()) ? 1. : coormax[idim];
      if (extend > 0.) maxi += extend;
      message(
        "idim=%d coormin=%lf mini=%lf coormax=%lf maxi=%lf\n", idim,
        coormin[idim], mini, coormax[idim], maxi);
      for (Id iech = 0; iech < nech; iech++)
        tab[ecr++] = law_uniform(mini, maxi);
    }

    // Load the coordinates
    VectorString names = generateMultipleNames("x", ndim);
    if (flagAddSampleRank) _createRank(0);
    _loadData(tab, names, VectorString(), ELoadBy::COLUMN, shift);

    Id jcol = 0;
    if (flagAddSampleRank) jcol++;
    setLocatorsByUIDRange(ndim, jcol, ELoc::X);

    return 0;
  }

  /**
   * Create a Db from a single sample whose coordinates are provided in 'tab'
   * @param tab Array containing the coordinates of the single sample
   * @param flagAddSampleRank True if the Sample "rank" variable must be generated
   */
  Id Db::resetFromOnePoint(const VectorDouble& tab, bool flagAddSampleRank)
  {
    _clear();

    Id ndim = static_cast<Id>(tab.size());
    auto ncol = (flagAddSampleRank) ? ndim + 1 : ndim;
    Id shift = (flagAddSampleRank) ? 1 : 0;
    _nsamples = 1;
    resetDims(ncol, 1);

    // Generate the sample number
    if (flagAddSampleRank) _createRank(0);

    // Load the coordinates
    VectorString names = generateMultipleNames("x", ndim);
    VectorDouble tabloc = tab;
    if (tabloc.empty()) tabloc.resize(ndim, 0.);
    _loadData(tabloc, names, VectorString(), ELoadBy::SAMPLE, shift);

    Id jcol = 0;
    if (flagAddSampleRank) jcol++;
    setLocatorsByUIDRange(ndim, jcol, ELoc::X);

    return 0;
  }

  /**
   * Check if the argument 'idim' is a valid Space index (0-based)
   */
  bool Db::isDimensionIndexValid(Id idim) const
  {
    return checkArg("Space Dimension", idim, getNDim());
  }

  /**
   * Check if the argument 'iuid' is a valid Unique Column Identifier Index
   */
  bool Db::isUIDValid(Id iuid) const
  {
    Id icol = _data.getColumnIndex(_data.fromUID(iuid));
    return icol >= 0;
  }

  /**
   * Check if the argument 'icol' is a valid Column index (0-based)
   */
  bool Db::isColIdxValid(Id icol) const
  {
    return checkArg("Column Index", icol, getNColumn());
  }

  /**
   * Check if the argument 'iech' is a valid Sample index
   */
  bool Db::isSampleIndexValid(Id iech) const
  {
    return checkArg("Sample Index", iech, getNSamples());
  }

  /**
   * Check if the argument 'iechs' are valid Sample indices
   */
  bool Db::isSampleIndicesValid(const VectorInt& iechs, bool useSel) const
  {
    for (Id i = 0; i < static_cast<Id>(iechs.size()); i++)
    {
      Id iech = iechs[i];
      if (!checkArg("Sample Index", iech, getNSample(useSel))) return false;
    }
    return true;
  }

  /**
   * Check if the arguments 'locatorType' and 'locatorIndex' are valid
   */
  bool Db::isLocatorIndexValid(const ELoc& locatorType, Id locatorIndex) const
  {
    auto nrole = _data.getNRoles(toERole(locatorType));
    return checkArg("Locator Index", locatorIndex, nrole);
  }

  Id Db::_findUIDInLocator(const ELoc& locatorType, Id iuid) const
  {
    auto colids = _data.getColIDs(toERole(locatorType));
    for (const auto& colID: colids)
    {
      if (getUID(colID.getICol()) == iuid) return colID.getIndex();
    }
    return -1;
  }

  Id Db::_findColumnInLocator(const ELoc& locatorType, Id icol) const
  {
    auto iuid = getUID(icol);
    return _findUIDInLocator(locatorType, iuid);
  }

  /**
   * Find the locator characteristics of a given Column
   * @param colid       ColID describing the target Column
   * @param ret_locatorType Locator type
   * @param ret_locatorIndex Locator index (starting from 0)
   * @param ret_mult   Resulting Locator multiplicity (1: unique; 0: multiple)
   * @return true if the target variable has a locator assigned and false otherwise
   */
  bool Db::getLocator(
    const ColID& colid,
    ELoc* ret_locatorType,
    Id* ret_locatorIndex,
    Id* ret_mult) const
  {
    ColID colid_copy = colid;
    auto roleid = _data.getRoleID(std::move(colid_copy));
    if (roleid.isDefined())
    {
      *ret_locatorType = toELoc(roleid.getRole());
      *ret_locatorIndex = roleid.getIndex();
      *ret_mult = roleid.isUnique();
      return true;
    }
    *ret_locatorType = ELoc::UNDEFINED;
    *ret_locatorIndex = -1;
    *ret_mult = 0;
    return false;
  }

  /**
   * Check if a variable (specified by its name) matches the required locator
   * @param name         Name of the target Variable
   * @param locatorType  Characteristics of the required Locator Type
   * @param locatorIndex Index of the required Locator (or -1)
   * @return
   */
  bool Db::hasLocatorDefined(
    const String& name,
    const ELoc& locatorType,
    Id locatorIndex) const
  {
    VectorInt iuids = _ids(name, true);
    if (iuids.empty()) return false;
    auto icol = getColumnIndex(fromUID(iuids[0]));
    if (icol < 0) return false;
    ELoc ret_locatorType;
    Id ret_locatorIndex;
    Id ret_mult;
    getLocator(icol, &ret_locatorType, &ret_locatorIndex, &ret_mult);
    if (ret_locatorType != locatorType) return false;
    if (locatorIndex >= 0 && ret_locatorIndex != locatorIndex) return false;
    return true;
  }

  VectorString Db::getLocators(bool anyLocator, const ELoc& locatorType) const
  {
    VectorString retval;
    ELoc type;
    Id item;

    for (Id icol = 0; icol < getNColumn(); icol++)
    {
      if (!anyLocator)
      {
        Id mult;
        (void)getLocator(icol, &type, &item, &mult);
        if (type != locatorType) continue;
      }
      String string = _getLocatorNameByColIdx(icol);
      retval.push_back(string);
    }
    return retval;
  }

  VectorString Db::expandNameList(const VectorString& names) const
  {
    return expandList(_data.getNames(), names);
  }

  VectorString Db::expandNameList(const String& names) const
  {
    return expandList(_data.getNames(), names);
  }

  VectorInt Db::_ids(const String& name, bool flagOne, bool verbose) const
  {
    VectorString exp_names = expandNameList(name);
    VectorInt iuids = _getUIDsBasic(exp_names);
    if (!_isCountValid(iuids, flagOne, verbose)) return VectorInt();
    return iuids;
  }

  VectorInt
    Db::_ids(const VectorString& names, bool flagOne, bool verbose) const
  {
    VectorString exp_names = expandNameList(names);
    VectorInt iuids = _getUIDsBasic(exp_names);
    if (!_isCountValid(iuids, flagOne, verbose)) return VectorInt();
    return iuids;
  }

  VectorInt Db::_ids(const ELoc& locatorType, bool flagOne, bool verbose) const
  {
    VectorString exp_names = getNames(toERole(locatorType));
    VectorInt iuids = _getUIDsBasic(exp_names);
    if (!_isCountValid(iuids, flagOne, verbose)) return VectorInt();
    return iuids;
  }

  VectorInt Db::_ids(const VectorInt& iuids, bool flagOne, bool verbose) const
  {
    if (!_isCountValid(iuids, flagOne, verbose)) return VectorInt();
    return iuids;
  }

  /**
   * Set the dimension of the whole Data Base (number of columns and number of samples).
   * @param ncol Number of columns (= variables)
   * @param nech Number of samples
   * @param nversions Number of versions for each column (see remark)
   *
   * @remark The 'nversions' is the defined when resetting the dimensions
   * taking into account that some variables may have multiple versions.
   * If not provided, all the variables will be considered as having a single version.
   */
  void Db::resetDims(Id ncol, Id nech, const VectorInt& nversions)
  {
    _setNSamples(nech);

    /* The variable pointers */
    auto it = ELoc::getIterator();
    while (it.hasNext())
    {
      if (*it != ELoc::UNDEFINED) clearLocators(*it);
      it.toNext();
    }

    /* Main array */

    if (nech * ncol > 0)
    {
      auto colNames = generateMultipleNames(UIDString, ncol);
      for (Id icol = 0; icol < ncol; ++icol)
      {
        auto nversion =
          (icol < static_cast<Id>(nversions.size())) ? nversions[icol] : 1;
        _data.addColumnEmpty<VectorDouble>(
          colNames[icol], nech, nversion, RoleID(), getNA<double>());
      }
    }
  }

  /**
   * Set the values of a series of samples
   * @param iechs List of sample indices
   * @param iuid Index of the UID
   * @param values List of values to be written
   * @remarks: for efficiency purpose, no check is performed on the sample ranks
   */
  void
    Db::setArrayVec(const VectorInt& iechs, Id iuid, const VectorDouble& values)
  {
    auto icol = getColumnIndex(fromUID(iuid));
    if (!isColIdxValid(icol)) return;
    for (Id i = 0, n = static_cast<Id>(iechs.size()); i < n; i++)
      _data.setValue(icol, iechs[i], values[i]);
  }

  /**
   * @brief Returns the value of the target variable at the target sample
   *
   * @param colid Column descriptor
   * @param iech Sample index
   * @param verbose Verbose flag
   * @return double
   *
   * @note: If the variable does not exist, this method returns TEST.
   */
  double Db::getValue(const ColID& colid, Id iech, bool verbose) const
  {
    if (!isSampleIndexValid(iech)) return (TEST);
    ColID colid_copy = colid;
    return _data.getValue<double>(std::move(colid_copy), iech, verbose)
      .value_or(TEST);
  }

  void Db::setValue(const ColID& colid, Id iech, double value)
  {
    if (!isSampleIndexValid(iech)) return;
    ColID colid_copy = colid;
    _data.setValue(std::move(colid_copy), iech, value);
  }

  void Db::updValue(
    const ColID& colid,
    Id iech,
    const EOperator& oper,
    double value)
  {
    if (!isSampleIndexValid(iech)) return;
    ColID colid_copy = colid;
    double oldval = *_data.getValue<double>(std::move(colid_copy), iech);
    double newval = modifyOperator(oper, oldval, value);
    _data.setValue(std::move(colid_copy), iech, newval);
  }

  Id Db::getSumNVersions(const VectorInt& iuids) const
  {
    Id niuid = static_cast<Id>(iuids.size());
    auto ncol = 0;
    for (Id iuid = 0; iuid < niuid; iuid++)
    {
      auto nversion = getNVersions(fromUID(iuids[iuid]));
      ncol += nversion;
    }
    return ncol;
  }

  Id Db::getNVersions(const ColID& colid) const
  {
    ColID colid_copy = colid;
    return _data.getNVersions(std::move(colid_copy));
  }

  /**
   * Get the values of a series of samples
   * @param iechs List of sample indices
   * @param iuid Index of the UID
   * @param values List of values to be written
   * @remarks: for efficiency purpose, no check is performed on the sample ranks
   */
  void
    Db::getArrayVec(const VectorInt& iechs, Id iuid, VectorDouble& values) const
  {
    auto icol = getColumnIndex(fromUID(iuid));
    if (!isColIdxValid(icol)) return;
    for (Id i = 0, n = static_cast<Id>(iechs.size()); i < n; i++)
    {
      values[i] = *_data.getValue<double>(icol, iechs[i]);
    }
  }

  VectorDouble Db::getArrayVecByUID(Id iuid, bool useSel) const
  {
    auto nech = getNSample();
    VectorDouble sel, tab;
    if (!isUIDValid(iuid)) return tab;

    tab.resize(nech);
    if (useSel) sel = getSelections();

    Id ecr = 0;
    for (Id iech = 0; iech < nech; iech++)
    {
      if (useSel && !sel.empty() && isZero(sel[iech])) continue;
      tab[ecr] = getValue(iuid, iech);
      ecr++;
    }
    tab.resize(ecr);
    return tab;
  }

  void Db::getArrayBySampleInPlace(VectorDouble& vals, Id iech) const
  {
    VectorInt uids = getUIDsDefined();
    vals.resize(uids.size());
    for (Id iuid = 0; iuid < static_cast<Id>(uids.size()); iuid++)
      vals[iuid] = getValue(fromUID(uids[iuid]), iech);
  }

  void Db::setArrayBySample(Id iech, const VectorDouble& vec)
  {
    VectorInt uids = getUIDsDefined();
    if (static_cast<Id>(uids.size()) != static_cast<Id>(vec.size()))
    {
      messerr(
        "Dimension of 'vec'(%d) does not match number of columns(%)",
        static_cast<Id>(vec.size()), static_cast<Id>(uids.size()));
      return;
    }
    for (Id iuid = 0; iuid < static_cast<Id>(uids.size()); iuid++)
      setValue(fromUID(uids[iuid]), iech, vec[iuid]);
  }

  VectorDouble Db::getSampleCoordinates(Id iech) const
  {
    VectorDouble coor(getNDim());
    getCoordinatesInPlace(coor, iech);
    return coor;
  }

  VectorDouble
    Db::getSamplesOneCoordinate(const VectorInt& iechs, Id idim) const
  {
    Id nech = iechs.size();
    VectorDouble coor(nech);
    for (Id i = 0; i < nech; i++) coor[i] = getCoordinate(iechs[i], idim);
    return coor;
  }

  Id Db::getSampleClosestTo(const VectorDouble& coor, bool useSel) const
  {
    Id closest = -1;
    double distmin = MAXIMUM_BIG;
    SpacePoint P(getNDim(), -1);
    for (Id iech = 0, nech = getNSample(); iech < nech; iech++)
    {
      if (useSel && !isActive(iech)) continue;
      getSampleAsSPInPlace(P, iech);
      double dist = P.getDistance(coor);
      if (dist < distmin)
      {
        distmin = dist;
        closest = iech;
      }
    }
    return closest;
  }

  /**
   * @brief In the SpacePoint 'P', define the sample Index and coordinates
   *
   * @param P SpacePoint reference (output)
   * @param iabs Index of the sample
   *
   * @warning Space characteristics (type and dimension) are not checked
   */
  void Db::getSampleAsSPInPlace(SpacePoint& P, Id iabs) const
  {
    P.setIech(iabs);
    // Next line is unsafe: it directly loads the coordinates extracted from the Db
    // into the VectorDouble 'coord' of the Space Point 'P'
    // Dimensions should match!!!
    getCoordinatesInPlace(P.getCoordsUnprotected(), iabs);
  }

  VectorVectorDouble
    Db::getIncrements(const VectorInt& iechs, const VectorInt& jechs) const
  {
    VectorVectorDouble tab;
    auto ndim = getNDim();
    // TODO[space]: Use default space
    SpacePoint P1(ndim, -1);
    SpacePoint P2(ndim, -1);

    Id number = static_cast<Id>(iechs.size());
    if (static_cast<Id>(jechs.size()) != number)
    {
      messerr(
        "Arguments 'iechs'(%d) and 'jechs'(%d) should share the same "
        "dimension",
        static_cast<Id>(iechs.size()), static_cast<Id>(jechs.size()));
      return tab;
    }

    // Dimension the output vector
    tab.resize(ndim);
    for (Id idim = 0; idim < ndim; idim++) tab[idim].resize(number);

    VectorDouble vec;
    for (Id ip = 0; ip < number; ip++)
    {
      getSampleAsSPInPlace(P1, iechs[ip]);
      getSampleAsSPInPlace(P2, jechs[ip]);
      vec.clear();
      vec.resize(ndim);
      P2.getIncrementInPlace(vec, P1);

      for (Id idim = 0; idim < ndim; idim++) tab[idim][ip] = vec[idim];
    }
    return tab;
  }

  /**
   * Load a Space Target with all possible contents gathered from Db
   * @param iech Index of the target sample
   * @param P    Space Target (used to store information)
   */
  void Db::getSampleAsSTInPlace(Id iech, SpaceTarget& P) const
  {
    // Load the coordinates
    getSampleAsSPInPlace(P, iech);

    // Load the code (optional)
    if (P.checkCode())
    {
      if (hasLocator(ELoc::C))
      {
        P.setCode(getValue(ERole::C, iech));
      }
    }

    // Load the Date (optional)
    if (P.checkDate())
    {
      if (hasLocator(ELoc::DATE))
      {
        P.setCode(getValue(ERole::DATE, iech));
      }
    }
  }

  void Db::getSamplesAsSP(
    std::vector<SpacePoint>& pvec,
    const std::shared_ptr<const ASpace>& space,
    bool useSel) const
  {
    pvec.clear();
    SpacePoint p(space);
    for (Id iabs = 0, nech = getNSample(); iabs < nech; iabs++)
    {
      if (isActive(iabs))
      {
        getSampleAsSPInPlace(p, iabs);
      }
      else
      {
        if (useSel) continue;
        p.setIech(iabs);
        p.setFFFF();
      }
      pvec.push_back(p);
    }
  }

  void Db::getSamplesFromNbghAsSP(
    std::vector<SpacePoint>& pvec,
    const std::shared_ptr<const ASpace>& space,
    const VectorInt& nbgh) const
  {
    Id nbsize = static_cast<Id>(nbgh.size());

    // If pvec already exist, check the space dimension (only on the first element)
    if (pvec.empty() || pvec.front().getSpace().get() != space.get())
    {
      pvec.clear();
      SpacePoint p(space);
      pvec.assign(nbsize, p);
    }
    else
    {
      pvec.resize(nbsize);
    }

    for (Id irel = 0; irel < nbsize; irel++)
      getSampleAsSPInPlace(pvec[irel], nbgh[irel]);
  }

  VectorDouble Db::getSampleLocators(const ELoc& locatorType, Id iech) const
  {
    VectorDouble vec;
    auto number = getNLoc(locatorType);
    if (number <= 0) return vec;
    vec.resize(number);
    for (Id i = 0; i < number; i++)
      vec[i] = getValue(RoleID(toERole(locatorType), i), iech);
    return vec;
  }

  /**
   * Return the coordinate of a sample along one Space Dimension
   * @param iech Index of the sample
   * @param idim Index of the Space Dimension
   * @param flag_rotate Use the rotation (only for Grid)
   * @return
   */
  double Db::getCoordinate(Id iech, Id idim, bool flag_rotate) const
  {
    DECLARE_UNUSED(flag_rotate);
    if (idim >= getNDim()) return TEST;
    return getValue(RoleID(ERole::X, idim), iech);
  }

  /**
   * @brief Update the vector of coordinates (optimized manner)
   * No check is done with respect to the dimension of the returned vector
   *
   * @param coor Returned vector of coordinates (should be dimensionned beforehand)
   * @param iech Index of the target
   * @param flag_rotate True if Grid rotation must be taken into account
   */
  void Db::getCoordinatesInPlace(VectorDouble& coor, Id iech, bool flag_rotate)
    const
  {
    DECLARE_UNUSED(flag_rotate);
    Id nsize = static_cast<Id>(coor.size());
    Id ndim = MIN(nsize, getNDim());
    for (Id idim = 0; idim < ndim; idim++)
    {
      auto icol = getColumnIndex(RoleID(ERole::X, idim));
      if (icol < 0) continue;
      coor[idim] = *_data.getValue<double>(icol, iech);
    }
  }

  /**
   * Returns the 1-D distance between samples 'iech' and 'jech' along the Space Dimension 'idim'
   * @param iech Index of the first sample
   * @param jech Index of the second sample
   * @param idim Index of the Space Dimension
   * @return 1-D distance (or TEST if one of the coordinates is undefined)
   */
  double Db::getDistance1D(Id iech, Id jech, Id idim) const
  {
    double delta = getIncrement1D(iech, jech, idim);
    return (FFFF(delta)) ? TEST : ABS(delta);
  }

  /**
   * Returns the 1-D increment from sample 'jech' to sample 'iech' along the Space Dimension 'idim'
   * @param iech Index of the first sample
   * @param jech Index of the second sample
   * @param idim Index of the Space Dimension
   * @return 1-D (signed) increment (or TEST if one of the coordinates is undefined)
   */
  double Db::getIncrement1D(Id iech, Id jech, Id idim) const
  {
    double v1 = getCoordinate(iech, idim);
    if (FFFF(v1)) return TEST;
    double v2 = getCoordinate(jech, idim);
    if (FFFF(v2)) return TEST;
    return v1 - v2;
  }

  double Db::getDistance(Id iech, Id jech) const
  {
    auto ndim = getNDim();
    VectorDouble dd(ndim);
    if (getDistanceVecInPlace(iech, jech, dd) != 0) return TEST;
    double dist = 0.;
    for (Id idim = 0; idim < ndim; idim++)
    {
      double delta = dd[idim];
      dist += delta * delta;
    }
    return sqrt(dist);
  }

  /**
   * Calculate the distance vector in place
   * @param iech Index of the first sample
   * @param jech Index of the second sample (from db2 if db2 provided)
   * @param dd   Vector for distances (It must be dimensioned to getNDim())
   * @param db2  Second Db if different from current one (or nullptr)
   * @return
   */
  // TODO to be corrected to use SpaceDistance
  Id
    Db::getDistanceVecInPlace(Id iech, Id jech, VectorDouble& dd, const Db* db2)
      const
  {
    auto ndim = getNDim();
    VectorDouble v1(ndim);
    VectorDouble v2(ndim);

    getCoordinatesInPlace(v1, iech);
    if (db2 == nullptr)
      getCoordinatesInPlace(v2, jech);
    else
      db2->getCoordinatesInPlace(v2, jech);
    for (Id idim = 0; idim < ndim; idim++) dd[idim] = v1[idim] - v2[idim];
    return 0;
  }

  /**
   * Constitute a Vector of Vector of coordinates for all (active) samples
   * - the first dimension is the space dimension
   * - the second dimension is the number of (active) samples
   * @param useSel
   * @return
   */
  VectorVectorDouble Db::getAllCoordinates(bool useSel) const
  {
    VectorVectorDouble result;
    for (Id idim = 0, ndim = getNDim(); idim < ndim; idim++)
    {
      VectorDouble local = getVecCoordinate(idim, useSel);
      result.push_back(local);
    }
    return result;
  }

  /**
   * Constitute a Matrix of coordinates for all (active) samples
   * - one row per sample
   * - one column by Space Dimension
   * @param box 2D bounding box to filter the samples (can be empty)
   * @return Dense matrix with selected coordinates
   */
  MatrixDense Db::getAllCoordinatesMat(const MatrixDense& box) const
  {
    auto nech = getNSample(true);
    auto ndim = getNDim();

    VectorInt ranks;
    getSampleRanksPerVariable(ranks);

    // Suppress some data due to bounds
    Id nechValid = 0;
    if (!box.empty())
    {
      for (Id jech = 0; jech < nech; jech++)
      {
        Id iech = ranks[jech];
        VectorDouble coors = getSampleCoordinates(iech);

        bool flagIn = true;
        for (Id idim = 0; idim < ndim && flagIn; idim++)
        {
          double coor = coors[idim];
          if (coor < box.getValue(0, idim)) flagIn = false;
          if (coor > box.getValue(1, idim)) flagIn = false;
        }
        if (flagIn)
          nechValid++;
        else
          ranks[jech] = -1;
      }
    }
    else
    {
      nechValid = nech;
    }

    MatrixDense mat(nechValid, ndim);

    Id kech = 0;
    for (Id jech = 0; jech < nech; jech++)
    {
      Id iech = ranks[jech];
      if (iech < 0) continue;
      mat.setRow(kech++, getSampleCoordinates(iech));
    }

    return mat;
  }

  void Db::setCoordinate(Id iech, Id idim, double value)
  {
    if (!isSampleIndexValid(iech)) return;
    auto icol = getColumnIndex(RoleID(ERole::X, idim));
    if (!isColIdxValid(icol)) return;

    _data.setValue(icol, iech, value);
  }

  void Db::setCoordinates(Id idim, const VectorDouble& coor, bool useSel)
  {
    auto icol = getColumnIndex(RoleID(ERole::X, idim));
    if (!isColIdxValid(icol)) return;
    setColumn(icol, coor, useSel);
  }

  void Db::setSampleCoordinates(Id iech, const VectorDouble& coor)
  {
    auto ndim = getNDim();
    Id size = static_cast<Id>(coor.size());
    if (ndim != size)
    {
      messerr(
        "Argument 'coor' (%d) should have dimension ndim (%d)", size, ndim);
      messerr("Nothing is done");
      return;
    }
    for (Id idim = 0; idim < ndim; idim++)
      setCoordinate(iech, idim, coor[idim]);
  }

  /**
   * @brief Very specific method to get the pointer to the contents of a given Column specified by the ColID mechanism.
   * This method is intended for internal use only and should be used with caution.
   *
   * @param colid Column descriptor
   * @return const double*
   */
  const double* Db::getColumnPtrUnprotected(const ColID& colid) const
  {
    auto icol = getColumnIndex(colid);
    if (!isColIdxValid(icol)) return nullptr;
    return _data.getColumn<VectorDouble>(icol).data();
  }

  bool Db::hasLocator(const ELoc& locatorType) const
  {
    if (locatorType.isEqual(ELoc::UNDEFINED)) return false;
    auto nrole = _data.getNRoles(toERole(locatorType));
    return nrole > 0;
  }

  void Db::_clear(void)
  {
    _data.removeAllRoles();
  }

  Id Db::_getAddress(Id iech, Id icol) const
  {
    return ((iech) + getNSamples() * icol);
  }

  String Db::_summaryLocators(void) const
  {
    std::stringstream sstr;

    sstr << toStrTitle(1, "List of Roles");
    sstr << _data.summaryRoles();
    return sstr.str();
  }

  void Db::clearLocators(const ELoc& locatorType)
  {
    auto role = toERole(locatorType);
    _data.clearRole(role);
  }

  Id Db::_getNextLocator(const ELoc& locatorType) const
  {
    auto number = getNLoc(locatorType);
    messerr(
      "Db::_getNextLocator: Selecting next locator for %s: %d (will be "
      "removed "
      "soon!)",
      std::string(locatorType.getKey()).c_str(), number);
    return number;
  }

  /**
   * Setting the locator for a set of variables designated by their names
   * @param multid       Multi-Column descriptor
   * @param locatorType  Locator type
   * @param locatorIndex Starting locator Index
   * @param cleanSameLocator When TRUE, clean variables with same locator beforehand
   *
   */

  void Db::setLocators(
    const MultID& multid,
    const ELoc& locatorType,
    Id locatorIndex,
    bool cleanSameLocator)
  {
    auto colids = _data.getColumnIndices(multid);
    auto ncol = static_cast<Id>(colids.size());

    if (cleanSameLocator) clearLocators(locatorType);

    if (locatorIndex < 0) locatorIndex = _getNextLocator(locatorType);

    for (Id i = 0; i < ncol; i++)
      setLocator(colids[i], locatorType, locatorIndex + i);
  }

  void Db::clearLocator(const String& name)
  {
    VectorInt iuids = _ids(name, false);
    if (iuids.empty()) return;

    for (Id i = 0; i < static_cast<Id>(iuids.size()); i++)
      setLocator(fromUID(iuids[i]), ELoc::UNDEFINED, -1);
  }

  /**
   * Setting the locator for a variable designated by its UID
   * @param colid         Column descriptor
   * @param locatorType   Type of locator
   * @param locatorIndex  Index in the Locator
   * @param cleanSameLocator When TRUE, clean variables with same locator beforehand
   */
  void Db::setLocator(
    const ColID& colid,
    const ELoc& locatorType,
    Id locatorIndex,
    bool cleanSameLocator)
  {
    if (locatorType.isDifferent(ELoc::UNDEFINED))
    {
      // Optional clean
      if (cleanSameLocator) clearLocators(locatorType);

      if (locatorIndex < 0) locatorIndex = _getNextLocator(locatorType);
    }

    ColID colid_copy = colid;
    auto role = toERole(locatorType);
    _data.setRoleID(std::move(colid_copy), RoleID(role, locatorIndex));
  }

  String Db::_getLocatorNameByColIdx(Id icol) const
  {
    ELoc locatorType;
    Id locatorIndex;
    Id mult;
    (void)getLocator(icol, &locatorType, &locatorIndex, &mult);
    return getLocatorName(locatorType, locatorIndex);
  }

  /**
   * Set the Locators for a set of variables identified by their UID
   * @param number        Number of variables to be set
   * @param iuid          Index of the first UID
   * @param locatorType   Type of the Locator
   * @param locatorIndex  Index of the first Locator
   * @param cleanSameLocator When TRUE, clean variables with same locator beforehand
   */
  void Db::setLocatorsByUIDRange(
    Id number,
    Id iuid,
    const ELoc& locatorType,
    Id locatorIndex,
    bool cleanSameLocator)
  {
    if (cleanSameLocator) clearLocators(locatorType);

    if (locatorIndex < 0) locatorIndex = _getNextLocator(locatorType);

    for (Id i = 0; i < number; i++)
      setLocator(fromUID(iuid + i), locatorType, locatorIndex + i);
  }

  VectorDouble Db::_expandUseSel(
    const VectorDouble& tabin,
    Id ivar,
    Id nversion,
    bool useSel) const
  {
    Id nechtot = getNSample();

    // If useSel is not used, the data for a given 'ivar' is contiguous.
    // We can extract the exact slice without looping, using iterators.
    if (!useSel || getNLoc(ELoc::SEL) == 0)
    {
      Id blockSize = nversion * nechtot;
      auto startIt = tabin.begin() + ivar * blockSize;
      auto endIt = startIt + blockSize;

      // Returns a sub-vector copy of the contiguous block for this ivar
      return VectorDouble(startIt, endIt);
    }

    // If useSel is active, filtering sample by sample is required
    VectorDouble tabout(nechtot * nversion);
    VectorDouble sel = getSelections();
    Id lec = ivar * (nversion * nechtot); // Start reading from the ivar block
    Id ecr = 0;

    for (Id version = 0; version < nversion; version++)
    {
      for (Id iech = 0; iech < nechtot; iech++)
      {
        tabout[ecr++] = (isOne(sel[iech])) ? tabin[lec++] : TEST;
      }
    }

    return tabout;
  }

  /**
   * Create a new variable in a Db and initialize its contents
   * @param name      Name of the new variable
   * @param valinit   Value to be used for variable initialization
   * @param tab       Vector of values to be used for variable initialization
   * @param roleType  Generic Role assigned to new variables
   * @param roleIndex Role index (starting from 0)
   * @param nversion  Number of versions for the new variables (default is 1)
   * @param useSel    True if the Selection must be taken into account when using 'tab'
   * @param flagRandom If true, the variable is initialized with random values
   * @param seed      Seed value (used only when 'flagRandom' is true)
   * @param nechInit  Number of samples (used only if the Db is initially empty)
   * @return The corresponding ColID
   *
   * @remark Naming:
   * @remark If 'name' is not provided, the default name is set to "tempVar"
   * @remark unless a 'role' is defined (then the default name is constructed from this role)
   *
   * @remark Filling:
   * @remark If 'tab' is provided, its values are used for initialization.
   * @remark Otherwise, if 'flagRandom' is true, the variable is initialized with random values
   * @remark Otherwise, the variable is initialized with the value 'valinit'
   * @remark Note that when 'tab' is provided and 'useSel' is true, 'tab' is a compressed version (through selection)
   *
   * @remark The random values are generated using a normal distribution with mean 0 and standard deviation 1
   */
  ColID Db::addOneColumn(
    const String& name,
    double valinit,
    const VectorDouble& tab,
    const ERole& roleType,
    Id roleIndex,
    Id nversion,
    bool useSel,
    bool flagRandom,
    Id seed,
    Id nechInit)
  {
    auto sizeTab = static_cast<Id>(tab.size());

    // Check the number of version(s)
    if (nversion <= 0) nversion = 1;

    // Check the number of samples
    auto nech = getNSample(useSel);
    if (nech <= 0)
    {
      // It does not make sense to consider any selection in an empty 'Db'
      useSel = false;
      if (!tab.empty())
        nech = sizeTab / nversion;
      else
        nech = nechInit;
      if (nech <= 0)
      {
        messerr("Db::addOneColumn: You wish to add a Column to an empty Db");
        messerr(
          "You must provide either a non-empty 'tab' or a positive "
          "'nechInit'");
        return ColID();
      }
      _setNSamples(nech);
    }

    // Naming
    String varName = name;
    if (varName.empty())
    {
      varName = "tempVar";
      if (roleType != ELoc::UNDEFINED)
        varName = getLocatorName(toELoc(roleType), roleIndex);
    }

    // Check the Role (if defined)
    auto roleid = RoleID(roleType, roleIndex);

    // Filling
    if (!tab.empty())
    {
      if (sizeTab != nech * nversion)
      {
        messerr(
          "Db::addOneColumn: 'tab' is provided but its dimension (%d) does not "
          "match number of "
          "samples (%d) x number of versions (%d)",
          sizeTab, nech, nversion);
        return ColID();
      }
      VectorDouble tabCopy = _expandUseSel(tab, 0, nversion, useSel);
      _data.addColumn(varName, std::move(tabCopy), roleid, nversion);
    }
    else if (flagRandom)
    {
      law_set_random_seed(seed);
      VectorDouble tabrnd = VH::simulateGaussian(nech);
      _data.addColumn(varName, std::move(tabrnd), roleid, nversion);
    }
    else
    {
      _data.addColumnEmpty<VectorDouble>(
        varName, nech, nversion, roleid, valinit);
    }

    // Construct the returned ColID
    auto colid = ColID(_data.getNColumns() - 1);
    colid._setUID(_data.getUniqueIndexCounter() - 1);
    colid._setName(varName);
    return colid;
  }

  /**
   * Create several new variables in a Db and initialize their contents
   * @param names     Vector of names of the new variables
   * @param valinit   Value to be used for variable initialization
   * @param tab       Vector of values to be used for variable initialization
   * @param roleType  Generic Role assigned to new variables
   * @param nversion  Number of versions for the new variables (default is 1)
   * @param useSel    True if the Selection must be taken into account when using 'tab'
   * @param flagRandom If true, the variable is initialized with random values
   * @param seed      Seed value (used only when 'flagRandom' is true)
   * @param nechInit  Number of samples (used only if the Db is initially empty)
   * @param nvarInit  Number of variables (used only if the Db is initially empty)
   * @return The corresponding vector of ColID (named ColIDs)
   *
   * @remark Naming:
   * @remark If 'names' is not provided, the default name is set to "tempVar"
   * @remark If the dimension of 'names' does not match the number of variables (as given by 'tab' or by 'nvarInit'), the first element of 'names' if used to generate a list of names (by appending a suffix)
   *
   * @remark Filling:
   * @remark If 'tab' is provided, its values are used for initialization.
   * @remark Otherwise, if 'flagRandom' is true, the variable is initialized with random values
   * @remark Otherwise, the variable is initialized with the value 'valinit'
   * @remark Note that when 'tab' is provided and 'useSel' is true, 'tab' is a compressed version (through selection)
   *
   * @remark The random values are generated using a normal distribution with mean 0 and standard deviation 1
   */
  ColIDs Db::addMultiColumns(
    const VectorString& names,
    double valinit,
    const VectorDouble& tab,
    const ERole& roleType,
    Id nversion,
    bool useSel,
    bool flagRandom,
    Id seed,
    Id nechInit,
    Id nvarInit)
  {
    ColIDs colids;
    auto sizeTab = static_cast<Id>(tab.size());
    auto nech = getNSample(useSel);
    VectorString varNames = names;
    Id nvar = static_cast<Id>(varNames.size());

    // Check the number of version(s)
    if (nversion <= 0) nversion = 1;

    if (nech <= 0)
    {
      // Case of an empty Db

      if (sizeTab <= 0)
      {
        // Case where "tab" is not provided

        if (nechInit <= 0)
        {
          messerr(
            "Db::addMultiColumns: You wish to add Columns to an empty Db");
          messerr(
            "You must provide either a non-empty 'tab' or a positive "
            "'nechInit'");
          return colids;
        }
        nech = nechInit;
      }
      else
      {
        // Case where "tab" is provided

        if (nechInit > 0)
        {
          // Case where "nechInit" is provided

          if (!isMultiple(sizeTab, nechInit * nversion))
          {
            messerr(
              "Db::addMultiColumns: You wish to add Columns to an empty Db");
            messerr(
              "You provided a 'tab' but its dimension (%d) "
              "is not compatible with 'nechInit'' (%d) x number of "
              "versions (%d)",
              sizeTab, nechInit, nversion);
            return colids;
          }
          nech = nechInit;
        }
        else
        {
          // Case where "nechInit" is not provided

          if (nvar <= 0)
          {
            // Case where "names" is not provided

            nech = sizeTab;
            nvar = 1;
            varNames = {"TempVar"};
          }
          else
          {
            // Case where "names" is provided

            if (!isMultiple(sizeTab, nvar * nversion))
            {
              messerr(
                "Db::addMultiColumns: You wish to add Columns to an empty Db");
              messerr(
                "You provided a 'tab' but its dimension (%d) "
                "is not compatible with the number of variables (%d) x number "
                "of versions (%d)",
                sizeTab, nvar, nversion);
              return colids;
            }
            nech = sizeTab / (nvar * nversion);
          }
        }
      }

      // Final assignments on the Number of samples
      useSel = false;
      if (nech <= 0)
      {
        messerr("Db::addMultiColumn: The number of samples must be positive");
        return colids;
      }
      _setNSamples(nech);
    }
    else
    {
      // Case of a non-empty Db; we known 'nech' at this stage

      if (sizeTab > 0)
      {
        // Case where "tab" is provided

        if (nvar > 0)
        {
          // Case where "names" is provided: check the consistency
          if (!isMultiple(sizeTab, nech * nversion))
          {
            messerr(
              "Db::addMultiColumn: 'tab' is provided but its dimension (%d) "
              "is not compatible with the number of samples (%d) x number of "
              "versions (%d)",
              sizeTab, nech, nversion);
            return colids;
          }
        }
      }
    }

    // Expand the variable names to the variable count (if necessary)
    if (nvar <= 0)
    {
      varNames = {"TempVar"};
      nvar = 1;
    }
    nvar = sizeTab / (nech * nversion);
    if (nvar <= 0) nvar = nvarInit;
    if (nvar != static_cast<Id>(varNames.size()))
    {
      varNames = generateMultipleNames(varNames[0], nvar);
    }

    // Filling
    auto firstColumnIndex = _data.getNColumns();
    auto firstUID = _data.getUniqueIndexCounter();
    if (!tab.empty())
    {
      if (sizeTab != nech * nvar * nversion)
      {
        messerr(
          "Db::addMultiColumn: 'tab' is provided but its dimension (%d) does "
          "not match number of variables (%d) x number of samples (%d) x "
          "number of versions (%d)",
          sizeTab, nech, nvar, nversion);
        return colids;
      }
      for (Id ivar = 0; ivar < nvar; ivar++)
      {
        auto roleid = RoleID(roleType, ivar);
        VectorDouble tabCopy = _expandUseSel(tab, ivar, nversion, useSel);
        _data.addColumn(varNames[ivar], std::move(tabCopy), roleid, nversion);
      }
    }
    else if (flagRandom)
    {
      law_set_random_seed(seed);
      for (Id ivar = 0; ivar < nvar; ivar++)
      {
        auto roleid = RoleID(roleType, ivar);
        VectorDouble tabrnd = VH::simulateGaussian(nech);
        _data.addColumn(varNames[ivar], std::move(tabrnd), roleid, nversion);
      }
    }
    else
    {
      for (Id ivar = 0; ivar < nvar; ivar++)
      {
        auto roleid = RoleID(roleType, ivar);
        _data.addColumnEmpty<VectorDouble>(
          varNames[ivar], nech, nversion, roleid, valinit);
      }
    }

    // Construct the returned ColIDs

    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      auto colid = ColID(firstColumnIndex + ivar);
      colid._setName(varNames[ivar]);
      colid._setUID(firstUID + ivar);
      colids.push_back(colid);
    }
    return colids;
  }

  // Short cut for calling addMultiColumns with empty contents
  // It is just meant to specify the number of samples and variables
  ColIDs Db::addEmptyColumns(
    const VectorString& names,
    double valinit,
    Id nechInit,
    Id nvarInit,
    Id nversion)
  {
    return addMultiColumns(
      names, valinit, VectorDouble(), ERole::UNDEFINED, nversion, false, false,
      0, nechInit, nvarInit);
  }

  /**
   * @brief Set the values of a (numerical) column in the Db.
   * Note that if the comlumn does not exist, it is created beforehand.
   *
   * @param colid Column descriptor
   * @param tab Input array of values
   * @param useSel True if the Selection must be taken into account
   */
  void Db::setColumn(const ColID& colid, const VectorDouble& tab, bool useSel)
  {
    auto nech = getNSample(useSel);
    auto count = static_cast<Id>(tab.size());
    if (nech > 0 && count > 0 && nech != count)
    {
      messerr(
        "Dimensions of 'tabs'(%d) does not match the number of samples (%d)",
        count, nech);
      messerr("Operation is cancelled");
      return;
    }

    if (!hasColumn(colid))
      (void)
        addOneColumn(colid.getName(), 0., tab, ERole::UNDEFINED, 0, 1, useSel);
    else
    {
      if (!hasValidVersion(colid)) return;
      _setColumnOldStyle(colid, tab.data(), useSel);
    }
  }

  void
    Db::_setColumnOldStyle(const ColID& colid, const double* tab, bool useSel)
  {
    VectorDouble sel;
    if (useSel) sel = getSelections();

    Id lec = 0;
    for (Id iech = 0; iech < getNSample(); iech++)
    {
      bool defined = true;
      if (useSel && !sel.empty()) defined = (isOne(sel[iech]));

      double value = TEST;
      if (defined)
        value = tab[lec++];
      else
      {
        value = TEST;
        if (!useSel) lec++;
      }
      setValue(colid, iech, value);
    }
  }

  void
    Db::setColumns(const MultID& multid, const VectorDouble& tabs, bool useSel)
  {
    auto colids = _data.getColumnIndices(multid);
    Id ncol = static_cast<Id>(colids.size());
    if (ncol <= 0) return;

    auto nech = getNSample(useSel);
    if (ncol * nech != static_cast<Id>(tabs.size()))
    {
      messerr(
        "Dimensions of 'icols'(%d), 'nech'(%d) and 'tabs'(%d) are "
        "inconsistent",
        ncol, nech, static_cast<Id>(tabs.size()));
      return;
    }

    Id lec = 0;
    VectorDouble tabloc(nech);
    for (Id i = 0; i < ncol; i++)
    {
      Id icol = colids[i].getICol();
      for (Id j = 0; j < getNSample(useSel); j++) tabloc[j] = tabs[lec++];
      setColumn(icol, tabloc, useSel);
    }
  }

  /**
   * @brief Duplicate a column from the input variable specified by 'iuid_in'
   * and a possible version index 'versionIn'
   * to the output variable specified by 'iuid_out' and a possible version index 'versionOut'.
   *
   * @param iuid_in
   * @param iuid_out
   * @param versionIn
   * @param versionOut
   */
  void Db::duplicateColumnByUID(
    Id iuid_in,
    Id iuid_out,
    Id versionIn,
    Id versionOut)
  {
    if (!isUIDValid(iuid_in)) return;
    if (!isUIDValid(iuid_out)) return;
    auto colidIn = ColID(fromUID(iuid_in, versionIn));
    auto colidOut = ColID(fromUID(iuid_out, versionOut));
    for (Id iech = 0; iech < getNSample(); iech++)
      setValue(colidOut, iech, getValue(colidIn, iech));
  }

  void Db::extractAllVersions(
    const String& name,
    const ELoc& locatorType,
    bool cleanSameLocator,
    bool deleteInitialColumn)
  {
    // Check the number of versions attached to the input variable
    auto nversions = getNVersions(name);
    if (nversions <= 1) return;

    if (locatorType.isDifferent(ELoc::UNDEFINED) && cleanSameLocator)
      clearLocators(locatorType);

    // Extract all versions as separate variables
    for (Id version = 0; version < nversions; version++)
    {
      auto nameOut = NamingConvention::getNameEncoded(
        name, nullptr, 0, -1, version + 1, nversions);
      extractVersion(name, nameOut, version, locatorType, version);
    }

    // Delete the initial column (optional)
    if (deleteInitialColumn) deleteColumn(name);
  }

  void Db::extractVersion(
    const String& nameIn,
    const String& nameOut,
    Id versionIn,
    const ELoc& locatorType,
    Id locatorIndex,
    bool cleanSameLocator)
  {
    auto colid_in = getColID(nameIn);
    if (colid_in.empty()) return;
    auto colid_out = addOneColumn(nameOut);
    if (colid_out.empty()) return;

    if (cleanSameLocator) clearLocators(locatorType);
    duplicateColumnByUID(colid_in.getUID(), colid_out.getUID(), versionIn);

    setLocator(colid_out, locatorType, locatorIndex);
  }

  void Db::deleteColumn(const ColID& colid)
  {
    if (!hasColumn(colid)) return;
    ColID colid_copy = colid;
    _data.deleteColumn(std::move(colid_copy));
  }

  void Db::deleteColumns(const MultID& multid)
  {
    auto colids = _data.getColumnIndices(multid);
    auto ncol = static_cast<Id>(colids.size());

    // Columns MUST be deleted in reverse order:
    // The initial number (of the column to be deleted) is stored in 'colid'
    // but the total number of Columns is decreasing as the deletion is performed.
    for (Id i = ncol - 1; i >= 0; i--)
    {
      deleteColumn(colids[i]);
    }
  }

  void Db::deleteColumnsByUIDRange(Id i_del, Id n_del)
  {
    if (i_del <= 0) return;
    for (Id i = n_del - 1; i >= 0; i--) deleteColumn(_data.fromUID(i_del + i));
  }

  /**
   * Add the contents of the 'tab' as a Selection
   * @param name Name given to the newly created Selection variable
   * @param tab Input array (optional)
   * @param combine How to combine with an already existing selection (see combineSelection() for details)
   * @return Descriptor of the newly created Column within the Data Base
   * @remark The Selection is set to True if tab is not zero and to False otherwise.
   * @remark If the dimension of 'tab' does not match the number of samples in the Db
   * @remark the action is cancelled (a message is issued)
   */
  ColID Db::addSelection(
    const String& name,
    const VectorDouble& tab,
    const String& combine)
  {
    auto nech = getNSample();
    VectorDouble sel(nech, 1.);

    if (!tab.empty())
    {
      if (nech != static_cast<Id>(tab.size()))
      {
        messerr(
          "Dimension of 'tab' (%d) does not match the number of samples (%d)",
          static_cast<Id>(tab.size()), nech);
        messerr("Action is cancelled");
        return ColID();
      }

      // Convert the input array into a selection (0 or 1)
      for (Id iech = 0; iech < nech; iech++)
      {
        sel[iech] = (!isZero(tab[iech])) ? 1. : 0.;
      }
    }

    // Combine with previously existing selection (if any)
    _combineSelection(sel, combine);

    return addOneColumn(name, 0., sel, ERole::SEL);
  }

  /**
   * @brief Create a selection by testing a target variable against 'lower' and 'upper'
   *
   * @param name  Name given to the newly created selection
   * @param varname Name of the target variable
   * @param lower Lower bound (included) or TEST for no lower bound
   * @param upper Upper bound (included) or TEST for no upper bound
   * @param combine How to combine with an already existing selection (see _combineSelection() for details)
   * @return Id
   */
  ColID Db::addSelectionByVariable(
    const String& name,
    const String& varname,
    double lower,
    double upper,
    const String& combine)
  {
    VectorDouble var = getColumn(varname, false);
    if (var.empty())
    {
      messerr("The variable '%s' does not exist", varname.c_str());
      return ColID();
    }

    auto nech = getNSample(false);
    VectorDouble sel(nech);
    for (Id iech = 0; iech < nech; iech++)
    {
      double value = var[iech];
      double answer = 1;
      if (FFFF(value))
      {
        answer = 0;
      }
      else
      {
        if (!FFFF(lower) && value < lower) answer = 0;
        if (!FFFF(upper) && value > upper) answer = 0;
      }
      sel[iech] = answer;
    }

    // Combine with previously existing selection (if any)
    _combineSelection(sel, combine);

    return addOneColumn(name, 0., sel, ERole::SEL);
  }

  /**
   * Create a selection around the only defined values of the target variable
   * @param name    Name of the newly created selection
   * @param testvar Name of the target variable
   * @param limits  Limits defining the Definition Domain to be tested (optional)
   * @param combine How to combine with an already existing selection (see combineSelection() for details)
   * @return The Column descriptor of the newly created selection variable within the Db
   */
  ColID Db::addSelectionByLimit(
    const String& name,
    const String& testvar,
    const Limits& limits,
    const String& combine)
  {
    auto nech = getNSample();
    VectorDouble sel(nech);

    for (Id iech = 0; iech < getNSample(); iech++)
    {
      double value = getValue(testvar, iech);
      double answer = 1;
      if (FFFF(value))
      {
        answer = 0;
      }
      else if (!limits.empty())
      {
        if (!limits.isInside(value)) answer = 0;
      }
      sel[iech] = answer;
    }

    // Combine with previously existing selection (if any)
    _combineSelection(sel, combine);

    return addOneColumn(name, 0., sel, ERole::SEL);
  }

  /**
   * Add a Selection by considering the input 'ranks' vector which give the ranks
   * of the active samples (starting from 0)
   * @param name    Name given to the newly created Selection variable
   * @param ranks   Vector of ranks of active samples
   * @param combine How to combine with an already existing selection (see combineSelection() for details)
   * @return
   */
  ColID Db::addSelectionByRanks(
    const String& name,
    const VectorInt& ranks,
    const String& combine)
  {
    auto nech = getNSample();
    VectorDouble sel(nech, 0.);

    for (Id i = 0; i < static_cast<Id>(ranks.size()); i++) sel[ranks[i]] = 1.;

    // Combine with previously existing selection (if any)
    _combineSelection(sel, combine);

    return addOneColumn(name, 0., sel, ERole::SEL);
  }

  /**
   * Create a Selection based on a proportion of active samples
   * @param name   Name of the newly created selection
   * @param prop   Proportion of active samples (between 0 and 1)
   * @param seed   Seed for the random number generator
   * @param combine How to combine with an already existing selection (see combineSelection() for details)
   * @return
   */
  ColID Db::addSelectionRandom(
    const String& name,
    double prop,
    Id seed,
    const String& combine)
  {
    VectorInt ranks = VH::sampleRanks(getNSample(false), prop, -1, seed, 1);
    return addSelectionByRanks(name, ranks, combine);
  }

  /**
   * Create a Selection based on the Convex Hull of the active samples of 'Db'
   * @param db       Data Base providing the (active) samples
   * @param dilate   The convex hull can be dilated: this gives the radius
   * @param verbose  Verbose option
   * @param namconv  Naming Convention
   * @return
   */
  Id Db::buildSelectionFromConvexHull(
    Db* db,
    double dilate,
    bool verbose,
    const NamingConvention& namconv)
  {
    if (db == nullptr)
    {
      messerr("You must define a valid Db");
      return 1;
    }

    return db_selhull(db, this, dilate, verbose, namconv);
  }

  /**
   * Add samples to the Data Base
   * @param nadd    Number of samples to be added
   * @param valinit Default value given to the added samples
   * @return Index of the first newly added sample (or -1 if adding samples is not authorized)
   */
  Id Db::addSamples(Id nadd, double valinit)
  {
    if (!mayChangeSampleNumber())
    {
      messerr(
        "This type of Data Base does not allow modifying the Count of "
        "Samples");
      return -1;
    }
    Id nech = getNSamples();
    if (nadd <= 0) return (-1);

    /* Copy the array */

    _data.addSamples(nadd, valinit);

    _setNSamples(nech + nadd);
    return (nech);
  }

  Id Db::deleteSamples(const VectorInt& e_dels)
  {
    if (e_dels.empty()) return 0;

    Id nech = getNSamples();

    // Reverse order of the samples in order to start by the furthest one.
    VectorInt v = VH::sort(e_dels, false);

    auto ndel = v.size();
    for (size_t i = 0; i < ndel; i++)
      if (deleteSample(v[i]) != 0) return 1;

    _setNSamples(nech - ndel);
    return 0;
  }

  Id Db::deleteVersion(const String& name, Id version)
  {
    _data.deleteVersion(name, version);
    return 0;
  }

  void Db::resizeSamples(Id nnew)
  {
    if (!mayChangeSampleNumber())
    {
      messerr(
        "This type of Data Base does not allow modifying the Count of "
        "Samples");
      return;
    }
    Id nech = getNSamples();
    if (nnew <= 0) return;

    if (nnew > nech)
    {
      // More samples
      addSamples(nnew - nech, TEST);
    }
    else
    {
      // Less samples
      for (Id iech = nech - 1; iech >= nnew; iech--) deleteSample(iech);
    }
  }

  /**
   * Deleting a sample
   * @param e_del Index of the sample to be deleted
   * @return 0 if successfull or -1 if sample deletion is not authorized
   */
  Id Db::deleteSample(Id e_del)
  {
    if (!mayChangeSampleNumber())
    {
      messerr(
        "This type of Data Base does not allow modifying the Count of "
        "Samples");
      return 1;
    }

    auto nech = getNSamples();
    if (!isSampleIndexValid(e_del)) return 1;

    /* Copy the array */

    _data.deleteSample(e_del);

    _setNSamples(nech - 1);
    return 0;
  }

  /**
   * Returns the extreme coordinates for the target space dimension
   *
   */
  VectorDouble Db::getExtrema(Id idim, bool useSel) const
  {
    VectorDouble ext;
    if (!isDimensionIndexValid(idim)) return ext;
    VectorDouble coor = getVecCoordinate(idim, useSel);
    ext.push_back(coor.minimum());
    ext.push_back(coor.maximum());
    return ext;
  }

  /**
   * Returns the extreme coordinates for all space dimensions
   *
   */
  VectorVectorDouble Db::getExtremas(bool useSel) const
  {
    VectorVectorDouble exts;
    for (Id idim = 0; idim < getNDim(); idim++)
      exts.push_back(getExtrema(idim, useSel));
    return exts;
  }

  VectorDouble Db::getExtends(bool useSel) const
  {
    VectorDouble ext;
    for (Id idim = 0; idim < getNDim(); idim++)
    {
      VectorDouble coor = getVecCoordinate(idim, useSel);
      ext.push_back(coor.maximum() - coor.minimum());
    }
    return ext;
  }

  /**
   * Returns the minimum coordinates for all space dimensions
   *
   */
  VectorDouble Db::getCoorMinimum(bool useSel) const
  {
    VectorDouble ext;
    for (Id idim = 0; idim < getNDim(); idim++)
    {
      VectorDouble coor = getVecCoordinate(idim, useSel);
      ext.push_back(coor.minimum());
    }
    return ext;
  }

  /**
   * Returns the maximum coordinates for all space dimensions
   *
   */
  VectorDouble Db::getCoorMaximum(bool useSel) const
  {
    VectorDouble ext;
    for (Id idim = 0; idim < getNDim(); idim++)
    {
      VectorDouble coor = getVecCoordinate(idim, useSel);
      ext.push_back(coor.maximum());
    }
    return ext;
  }

  /**
   * Returns the coordinates of the center of the (active) samples
   *
   */
  VectorDouble Db::getCenters(bool useSel) const
  {
    auto ndim = getNDim();
    VectorDouble center(ndim);
    for (Id idim = 0; idim < ndim; idim++)
      center[idim] = getCenter(idim, useSel);
    return center;
  }

  /**
   * Returns the center of the (active) samples for the target space dimension
   *
   */
  double Db::getCenter(Id idim, bool useSel) const
  {
    if (!isDimensionIndexValid(idim)) return TEST;
    VectorDouble coor = getVecCoordinate(idim, useSel);
    double mini = coor.minimum();
    double maxi = coor.maximum();
    return ((mini + maxi) / 2.);
  }

  /**
   * Returns the extension (distance between minimum and maximum) for the target space dimension
   *
   */
  double Db::getExtension(Id idim, bool useSel) const
  {
    if (!isDimensionIndexValid(idim)) return 0.;
    VectorDouble coor = getVecCoordinate(idim, useSel);
    double mini = coor.minimum();
    double maxi = coor.maximum();
    return maxi - mini;
  }

  /**
   * Returns the diagonal of the rectangle containing all (active) samples and parallel to main axes
   *
   */
  double Db::getExtensionDiagonal(bool useSel) const
  {
    auto ndim = getNDim();
    double total = 0.;
    for (Id idim = 0; idim < ndim; idim++)
    {
      double delta = getExtension(idim, useSel);
      total += delta * delta;
    }
    return sqrt(total);
  }

  /**
   * Returns the extensions (distance between minimum and maximum) for all space dimensions
   *
   */
  void Db::getExtensionInPlace(
    VectorDouble& mini,
    VectorDouble& maxi,
    bool flagPreserve,
    bool useSel) const
  {
    auto ndim = getNDim();
    if (ndim != static_cast<Id>(mini.size())) mini.resize(ndim, TEST);
    if (ndim != static_cast<Id>(maxi.size())) maxi.resize(ndim, TEST);

    // If flagPreserve is false, the output arguments are reset beforehand
    if (!flagPreserve)
    {
      for (Id idim = 0; idim < ndim; idim++)
      {
        mini[idim] = maxi[idim] = TEST;
      }
    }

    /* Loop on the space dimension */

    for (Id idim = 0; idim < getNDim(); idim++)
    {
      VectorDouble coor = getVecCoordinate(idim, useSel);
      double vmin = coor.minimum();
      double vmax = coor.maximum();
      if (FFFF(mini[idim]) || vmin < mini[idim]) mini[idim] = vmin;
      if (FFFF(maxi[idim]) || vmax > maxi[idim]) maxi[idim] = vmax;
    }
  }

  /**
   * Return a Unit calculated for a Db (in a given Space dimension)
   * @param idim Index of the Space dimension
   * @return
   *
   * @remarks This unit is defined as 1/1000 of the extension in the given space dimension
   */
  double Db::getUnit(Id idim) const
  {
    double delta = getExtension(idim);
    return delta / 1000.;
  }

  /**
   * Identify the list of names. These names are searched in the following order:
   * - within the list of input variable names (possibly expanded)
   * - within the names of the locators
   * @param names Names to be be identified
   * @return List of variable names
   */
  VectorString Db::identifyNames(const VectorString& names) const
  {
    VectorString ret_names;
    VectorString namloc;
    ELoc locatorType;
    Id locatorIndex, mult;

    // Constitute the list of the locator names
    VectorString locnames;
    for (Id j = 0; j < getNColumn(); j++)
    {
      if (!getLocator(j, &locatorType, &locatorIndex, &mult)) continue;
      String local = getLocatorName(locatorType, locatorIndex);
      locnames.push_back(local);
    }

    for (Id i = 0; i < static_cast<Id>(names.size()); i++)
    {
      // Look within the list of names
      namloc = getNames(names[i]);
      if (!namloc.empty())
      {
        for (Id j = 0; j < static_cast<Id>(namloc.size()); j++)
          ret_names.push_back(namloc[j]);
        continue;
      }

      // Look within the list of locators
      namloc = expandList(locnames, names[i]);
      if (!namloc.empty())
      {
        for (Id j = 0; j < static_cast<Id>(namloc.size()); j++)
        {
          if (locatorIdentify(namloc[j], &locatorType, &locatorIndex, &mult)
              != 0)
            continue;
          String local = getName(RoleID(toERole(locatorType), locatorIndex));
          ret_names.push_back(local);
        }
        continue;
      }
    }
    return ret_names;
  }

  /**
   * Returns the minimum of the target variable
   */
  double Db::getMinimum(const String& name, bool useSel) const
  {
    VectorInt iuids = _ids(name, true);
    if (iuids.empty()) return TEST;
    VectorDouble tab = getColumn(fromUID(iuids[0]), useSel);
    return tab.minimum();
  }

  /**
   * Returns the maximum of the target variable
   */
  double Db::getMaximum(const String& name, bool useSel) const
  {
    VectorInt iuids = _ids(name, true);
    if (iuids.empty()) return TEST;
    VectorDouble tab = getColumn(fromUID(iuids[0]), useSel);
    return tab.maximum();
  }

  /**
   * Returns a vector containing the minimum and maximum of the target variable
   */
  VectorDouble Db::getRange(const String& name, bool useSel) const
  {
    VectorDouble range(2);
    range[0] = getMinimum(name, useSel);
    range[1] = getMaximum(name, useSel);
    return range;
  }

  /**
   * Returns the mean of the target variable
   */
  double Db::getMean(const String& name, bool useSel) const
  {
    VectorInt iuids = _ids(name, true);
    if (iuids.empty()) return TEST;
    VectorDouble tab = getColumn(fromUID(iuids[0]), useSel);
    return tab.mean();
  }

  /**
   * Returns the variance of the target variable
   */
  double Db::getVariance(const String& name, bool useSel) const
  {
    VectorInt iuids = _ids(name, true);
    if (iuids.empty()) return TEST;
    VectorDouble tab = getColumn(fromUID(iuids[0]), useSel);
    return tab.variance();
  }

  /**
   * Returns the standard deviation (square root of the variance) of the target variable
   */
  double Db::getStdv(const String& name, bool useSel) const
  {
    VectorInt iuids = _ids(name, true);
    if (iuids.empty()) return TEST;
    VectorDouble tab = getColumn(fromUID(iuids[0]), useSel);
    return tab.stdv();
  }

  /**
   * Returns the correlation coefficient between two target variables
   */
  double
    Db::getCorrelation(const String& name1, const String& name2, bool useSel)
      const
  {
    VectorInt iuids;
    iuids = _ids(name1, true);
    if (iuids.empty()) return TEST;
    VectorDouble tab1 = getColumn(fromUID(iuids[0]), useSel);
    iuids = _ids(name2, true);
    if (iuids.empty()) return TEST;
    VectorDouble tab2 = getColumn(fromUID(iuids[0]), useSel);
    return tab1.correlation(tab2);
  }

  Id Db::getNDim() const
  {
    return _data.getNRoles(ERole::X);
  }

  bool Db::hasSameDimension(const Db* dbaux) const
  {
    bool retOK = dbaux->getNDim() == getNDim();
    if (!retOK)
      messerr("The two Data bases should have the same Space Dimension");
    return retOK;
  }

  /**
   * @brief Given two Dbs, check that they have same Space Dimension
   * The first or the second Db must be undefined
   * When both are undefined, FALSE if returned
   *
   * @param db1 First Db
   * @param db2 Second Db
   * @param model Model
   * @param ndim Common space dimension
   * @return true or false
   */
  bool haveSameNDim(
    const Db* db1,
    const Db* db2,
    const ModelGeneric* model,
    Id* ndim)
  {
    *ndim = 0;

    // Db1 is defined
    if (db1 != nullptr)
    {
      Id ndimDb1 = db1->getNDim();
      if (*ndim > 0 && *ndim != ndimDb1)
      {
        messerr(
          "Db1 (%d) should share common Space Dimension (%d)", ndimDb1, *ndim);
        return false;
      }
      *ndim = ndimDb1;
    }

    // Db2 is defined
    if (db2 != nullptr)
    {
      Id ndimDb2 = db2->getNDim();
      if (*ndim > 0 && *ndim != ndimDb2)
      {
        messerr(
          "Db2 (%d) should share common Space Dimension (%d)", ndimDb2, *ndim);
        return false;
      }
      *ndim = ndimDb2;
    }

    // Model is defined
    if (model != nullptr)
    {
      Id ndimModel = static_cast<Id>(model->getNDim());
      if (*ndim > 0 && *ndim != ndimModel)
      {
        messerr(
          "Model (%d) should share common Space Dimension (%d)", ndimModel,
          *ndim);
        return false;
      }
      *ndim = ndimModel;
    }
    return true;
  }

  /**
   * @brief Given two Dbs, check that they have same Variable Number (locator Z)
   * The first or the second Db must be undefined
   * When both are undefined, FALSE if returned
   * When both are defined, return the Maximum value
   * When Model is defined, check that the previous value is equal to the one defined by Model
   *
   * @param db1 First Db
   * @param db2 Second Db
   * @param model Model
   * @param nvar Common number of variables
   * @return true or false
   */
  bool haveCompatibleNVar(
    const Db* db1,
    const Db* db2,
    const ModelGeneric* model,
    Id* nvar)
  {
    *nvar = 0;

    // Db1 is defined
    if (db1 != nullptr)
    {
      Id nvarDb1 = db1->getNLoc(ELoc::Z);
      if (*nvar > 0 && nvarDb1 < *nvar)
      {
        messerr("Db1 (%d) should have at least %d variables", nvarDb1, *nvar);
        return false;
      }
      *nvar = nvarDb1;
    }

    // Db2 is defined
    if (db2 != nullptr)
    {
      Id nvarDb2 = db2->getNLoc(ELoc::Z);
      if (*nvar > 0 && nvarDb2 < *nvar)
      {
        messerr("Db2 (%d) should have at least %d variables", nvarDb2, *nvar);
        return false;
      }
      *nvar = nvarDb2;
    }

    // Model is defined
    if (model != nullptr)
    {
      Id nvarModel = model->getNVar();
      if (*nvar > 0 && nvarModel != *nvar)
      {
        messerr(
          "Model (%d) should have a consistent number of variables (%d)",
          nvarModel, *nvar);
        return false;
      }
      *nvar = nvarModel;
    }
    return true;
  }

  /**
   * Check if the Space Dimension of 'dbaux' is larger (or equal) than the one of 'this'
   * @param dbaux    Second Db
   * @return
   */
  bool Db::hasLargerDimension(const Db* dbaux) const
  {
    bool retOK = dbaux->getNDim() >= getNDim();
    if (!retOK)
    {
      messerr(
        "The Space Dimension of the Secondary Data base (%d)",
        dbaux->getNDim());
      messerr(
        "should be larger than the Space Dimension of the Current Data Base "
        "(%d)",
        getNDim());
    }
    return retOK;
  }

  /**
   * @brief Initialize the contents of one or several columns with the Db
   * with either a constant value or a value drawn at random (persample)
   *
   * @param ncol
   * @param nversion
   * @param icol0
   * @param flagCst
   * @param valinit
   */
  void Db::_columnInit(
    Id ncol,
    Id nversion,
    Id icol0,
    bool flagCst,
    double valinit)
  {
    auto nech = getNSamples();
    double value;
    for (Id icol = 0; icol < ncol; icol++)
    {
      for (Id iv = 0; iv < nversion; iv++)
      {
        auto colid = ColID(icol0 + icol, iv);
        if (!GlobalEnvironment::getEnv()->isDomainReference()
            || !hasLocator(ELoc::DOM))
        {
          for (Id iech = 0; iech < nech; iech++)
            _data.setValue(
              std::move(colid), iech, flagCst ? valinit : law_gaussian());
        }
        else
        {
          for (Id iech = 0; iech < nech; iech++)
          {
            value = getValue(ERole::DOM, iech);
            if (GlobalEnvironment::getEnv()->matchDomainReference(value))
              _data.setValue(std::move(colid), iech, value);
            else
              _data.setValue(std::move(colid), iech, TEST);
          }
        }
      }
    }
  }

  void
    Db::switchLocator(const ELoc& locatorType_in, const ELoc& locatorType_out)
  {
    Id n_in = _data.getNRoles(toERole(locatorType_in));
    Id n_out = _data.getNRoles(toERole(locatorType_out));

    /* Move the gradient components into additional variables */
    for (Id i_in = 0; i_in < n_in; i_in++)
    {
      // p_out.setLocatorByIndex(n_out + i_in, p_in.getLocatorByIndex(i_in));

      // Correction for the Temporary Locator
      auto icol = getColumnIndex(RoleID(toERole(locatorType_in), i_in));
      auto role = toERole(locatorType_out);
      _data.setRoleID(icol, RoleID(role, n_out + i_in));
    }
    // p_in.clear();
  }

  VectorDouble Db::getValues(
    const MultID& multid,
    const VectorInt& iechs,
    bool bySample,
    Id nitemmax) const
  {
    VectorDouble vec;

    auto colids = _data.getColumnIndices(multid);
    if (colids.empty()) return vec;
    auto ncol = static_cast<Id>(colids.size());
    if (ncol <= 0) return vec;

    auto nech = static_cast<Id>(iechs.size());
    if (nech <= 0) return vec;

    Id nitem = (nitemmax > 0) ? MIN(nitemmax, ncol) : ncol;
    if (bySample)
    {
      for (Id j = 0; j < nech; j++)
        for (Id i = 0; i < nitem; i++)
        {
          Id iech = iechs[j];
          if (!isSampleIndexValid(iech)) return VectorDouble();
          vec.push_back(getValue(colids[i], iech));
        }
    }
    else
    {
      for (Id i = 0; i < nitem; i++)
        for (Id j = 0; j < nech; j++)
        {
          Id iech = iechs[j];
          if (!isSampleIndexValid(iech)) return VectorDouble();
          vec.push_back(getValue(colids[i], iech));
        }
    }
    return vec;
  }

  void Db::setValues(
    const MultID& multid,
    const VectorInt& iechs,
    const VectorDouble& values,
    bool bySample)
  {
    VectorDouble vec;

    auto colids = _data.getColumnIndices(multid);
    if (colids.empty()) return;
    auto ncol = static_cast<Id>(colids.size());
    auto nech = static_cast<Id>(iechs.size());
    if (nech <= 0) return;

    if ((ncol * nech) != static_cast<Id>(values.size()))
    {
      messerr(
        "Dimensions of 'icols'(%d), 'iechs'(%d) and 'values'(%d) are "
        "inconsistent",
        ncol, static_cast<Id>(iechs.size()), static_cast<Id>(values.size()));
      return;
    }

    Id lec = 0;
    if (bySample)
    {
      for (Id j = 0; j < nech; j++)
        for (Id i = 0; i < ncol; i++)
        {
          if (!isSampleIndexValid(iechs[j])) return;
          _data.setValue(std::move(colids[i]), iechs[j], values[lec++]);
        }
    }
    else
    {
      for (Id i = 0; i < ncol; i++)
        for (Id j = 0; j < nech; j++)
        {
          if (!isSampleIndexValid(iechs[j])) return;
          _data.setValue(std::move(colids[i]), iechs[j], values[lec++]);
        }
    }
  }

  /**
   * Returns the number of fields corresponding to the target locator present in the Db
   *
   * @return Number of fields
   */
  Id Db::getNLoc(const ELoc& locatorType) const
  {
    if (locatorType.isEqual(ELoc::UNDEFINED)) return 0;
    return _data.getNRoles(toERole(locatorType));
  }

  /**
   * Checks the number of variables in 'this' compared to the required 'nvar'
   * - compare=0: they should be equal
   * - compare<0: 'this' should contain less (or equal) than 'nvar'
   * - compare>0: 'this' should contain more (or equal) than 'nvar'
   */
  bool Db::isNVarComparedTo(Id nvar, Id compare) const
  {
    if (compare == 0)
    {
      if (getNLoc(ELoc::Z) != nvar)
      {
        messerr(
          "This function requires %d variables (locator 'Z'). The 'Db' "
          "contains %d variables",
          nvar, getNLoc(ELoc::Z));
        return false;
      }
    }
    else if (compare < 0)
    {
      if (!(getNLoc(ELoc::Z) <= nvar))
      {
        messerr(
          "This function requires nvar <= %d variables (locator 'Z'). The "
          "'Db' "
          "contains %d variables",
          nvar, getNLoc(ELoc::Z));
        return false;
      }
    }
    else
    {
      if (!(getNLoc(ELoc::Z) > nvar))
      {
        messerr(
          "This function requires nvar >= %d variables (locator 'Z'). The "
          "'Db' "
          "contains %d variables",
          nvar, getNLoc(ELoc::Z));
        return false;
      }
    }
    return true;
  }

  /**
   * Check if the information (ELOC.Z) for a sample is isotopic or not
   * Isotopic says that all variables (for this sample) are defined
   * @param iech Index of the sample
   * @param nvar_max Maximum number of variables to be checked (or -1)
   *
   * @remark
   * The returned answer is false is there is no variable defined
   * or if the sample index is not valid.
   * If 'nvar_max' is defined, the test is performed on the 'nvar_max'
   * first variables. Otherwise, it is performed on all ELOC.Z variables
   */
  bool Db::isIsotopic(Id iech, Id nvar_max) const
  {
    auto nvar = getNLoc(ELoc::Z);
    if (nvar_max > 0) nvar = MIN(nvar, nvar_max);
    if (nvar <= 0) return false;
    if (!isSampleIndexValid(iech)) return false;

    for (Id ivar = 0; ivar < nvar; ivar++)
      if (FFFF(getValue(RoleID(ERole::Z, ivar), iech))) return false;
    return true;
  }

  /**
   * Check that all the active samples are isotopic
   */
  bool Db::isAllIsotopic() const
  {
    for (Id iech = 0, nech = getNSample(); iech < nech; iech++)
    {
      if (!isIsotopic(iech)) return false;
    }
    return true;
  }

  /**
   * @brief Check if all the variables (ELOC.Z) for the sample 'iech' are undefined
   *
   * @param iech Target sample index
   * @return true
   * @return false
   */
  bool Db::isAllUndefined(Id iech) const
  {
    if (!isSampleIndexValid(iech)) return false;
    auto nvar = getNLoc(ELoc::Z);
    if (nvar <= 0) return false;

    for (Id ivar = 0; ivar < nvar; ivar++)
      if (!FFFF(getValue(RoleID(ERole::Z, ivar), iech))) return false;
    return true;
  }

  /**
   * @brief Check if all the variables for the sample 'iech' are undefined for a given locator type
   *
   * @param locatorType Target locator type
   * @param iech Target sample index
   * @return true
   * @return false
   */
  bool Db::isAllUndefinedByType(const ELoc& locatorType, Id iech) const
  {
    if (!isSampleIndexValid(iech)) return false;
    auto natt = getNLoc(locatorType);
    if (natt <= 0) return false;

    for (Id iatt = 0; iatt < natt; iatt++)
      if (!FFFF(getValue(RoleID(toERole(locatorType), iatt), iech)))
        return false;
    return true;
  }

  Id Db::getNInterval() const
  {
    return MAX(getNLoc(ELoc::RKLOW), getNLoc(ELoc::RKUP));
  }

  Id Db::getNBounds() const
  {
    return MAX(getNLoc(ELoc::L), getNLoc(ELoc::U));
  }

  void Db::setInterval(Id iech, Id item, double rklow, double rkup)
  {
    if (rklow > rkup)
    {
      messerr(
        "Setting Intervals: Lower (%lf) cannot be larger than upper (%lf)",
        rklow, rkup);
      return;
    }
    setValue(RoleID(ERole::RKLOW, item), iech, rklow);
    setValue(RoleID(ERole::RKUP, item), iech, rkup);
  }

  void Db::setBound(Id iech, Id item, double lower, double upper)
  {
    if (lower > upper)
    {
      messerr(
        "Setting bounds: Lower (%lf) cannot be larger than upper (%lf)", lower,
        upper);
      return;
    }
    setValue(RoleID(ERole::L, item), iech, lower);
    setValue(RoleID(ERole::U, item), iech, upper);
  }

  VectorDouble Db::getWithinBounds(Id item, bool useSel) const
  {
    auto nech = getNSample(useSel);
    VectorDouble vec(nech);
    VectorDouble vecl = getColumn(RoleID(ERole::L, item), useSel);
    VectorDouble vecu = getColumn(RoleID(ERole::U, item), useSel);

    for (Id iech = 0; iech < nech; iech++)
    {
      double vall = (vecl.empty()) ? TEST : vecl[iech];
      double valu = (vecu.empty()) ? TEST : vecu[iech];
      if (FFFF(vall))
      {
        if (FFFF(valu))
          vec[iech] = TEST;
        else
          vec[iech] = valu;
      }
      else
      {
        if (FFFF(valu))
          vec[iech] = vall;
        else
          vec[iech] = (vall + valu) / 2.;
      }
    }
    return vec;
  }

  VectorDouble Db::getGradient(Id item, bool useSel) const
  {
    if (!hasLocator(ELoc::G)) return VectorDouble();
    VectorDouble tab;

    for (Id iech = 0; iech < getNSample(); iech++)
    {
      if (useSel && !isActive(iech)) continue;
      tab.push_back(getValue(RoleID(ERole::G, item), iech));
    }
    return tab;
  }

  VectorDouble Db::getTangent(Id item, bool useSel) const
  {
    if (!hasLocator(ELoc::TGT)) return VectorDouble();
    VectorDouble tab;

    for (Id iech = 0; iech < getNSample(); iech++)
    {
      if (useSel && !isActive(iech)) continue;
      tab.push_back(getValue(RoleID(ERole::TGT, item), iech));
    }
    return tab;
  }

  /**
   * Return the Selection value at Sample 'iech'
   * @param iech Sample number
   * @return
   * @remark If the selection value if TEST, the sample is considered as masked off.
   */
  Id Db::getSelection(Id iech) const
  {
    if (!hasLocator(ELoc::SEL)) return 1;
    double value = getValue(ERole::SEL, iech);
    if (FFFF(value)) return 0;
    Id sel = (!isZero(value)) ? 1 : 0;
    return (sel);
  }

  /**
   * Returns the number of active samples if a Selection is already defined.
   *
   * If no Selection is currently defined, it returns the total number of samples (see getNSample())
   * @return Number of active samples
   *
   * @remark This method is deprecated and should be replaced by a call to
   * getNSample()
   */
  GSTLEARN_DEPRECATED Id Db::getNSampleActive() const
  {
    if (!hasLocator(ELoc::SEL)) return (getNSample());

    /* Case when a selection is present */

    Id count = 0;
    for (Id iech = 0; iech < getNSample(); iech++)
    {
      if (!isZero(getValue(ERole::SEL, iech))) count++;
    }
    return count;
  }

  /**
   * Return the absolute Index of a sample from its relative Index
   * @param irel Relative Index of the sample (among the active samples)
   * @return
   */
  Id Db::getRankRelativeToAbsolute(Id irel) const
  {
    if (!hasLocator(ELoc::SEL)) return irel;
    auto nech = getNSample(false);
    Id jech = 0;
    for (Id iabs = 0; iabs < nech; iabs++)
    {
      if (!isActive(iabs)) continue;
      if (irel == jech) return iabs;
      jech++;
    }
    return -1;
  }

  Id Db::getRankAbsoluteToRelative(Id iabs) const
  {
    if (!hasLocator(ELoc::SEL)) return iabs;
    auto nech = getNSample(false);
    Id irel = 0;
    for (Id jabs = 0; jabs < nech; jabs++)
    {
      if (!isActive(jabs)) continue;
      if (jabs == iabs) return irel;
      irel++;
    }
    return -1;
  }

  /**
   * @brief Returns the vector of Relative ranks attached to each sample using its absolute address
   *
   * @return A vector of (integer) addresses (dimension = total number of samples)
   *
   * @remarks If a sample is masked, the corresponding returned relative Index value is set to TEST
   */
  VectorInt Db::getRankRelativeToAbsoluteVec() const
  {
    Id nechtot = getNSample(false);
    if (getNLoc(ELoc::SEL) <= 0)
    {
      // No selection is defined
      return VH::sequence(nechtot);
    }

    // When a selection is defined
    Id nech = getNSample(true);
    VectorInt vec(nech);
    Id count = 0;
    for (Id iech = 0; iech < nechtot; iech++)
    {
      if (isZero(getValue(ERole::SEL, iech))) continue;
      vec[count++] = iech;
    }
    return vec;
  }

  VectorInt Db::getRankAbsoluteToRelativeVec() const
  {
    Id nechtot = getNSample(false);
    if (getNLoc(ELoc::SEL) <= 0)
    {
      // No selection is defined
      return VH::sequence(nechtot);
    }

    // When a selection is defined
    VectorInt vec(nechtot);
    Id count = 0;
    for (Id iech = 0; iech < nechtot; iech++)
    {
      if (isZero(getValue(ERole::SEL, iech)))
        vec[iech] = ITEST;
      else
        vec[iech] = count++;
    }
    return vec;
  }

  /**
   * Returns the Number of samples
   * @param useSel When FALSE returns the total sample number.
   * When TRUE returns the number of active samples
   * @return
   */
  Id Db::getNSample(bool useSel) const
  {
    if (!hasLocator(ELoc::SEL)) return getNSamples();
    if (!useSel) return getNSamples();

    Id count = 0;
    Id nech = getNSamples();
    for (Id iech = 0; iech < nech; iech++)
    {
      if (!isZero(getValue(ERole::SEL, iech))) count++;
    }
    return count;
  }

  double Db::getWeight(Id iech) const
  {
    if (!hasLocator(ELoc::W)) return 1.;
    double w = getValue(ERole::W, iech);
    if (FFFF(w)) w = 1.;
    if (w < 0) w = 0.;
    return (w);
  }

  VectorDouble Db::getWeights(bool useSel) const
  {
    Id icol = -1;
    auto nech = getNSample();
    VectorDouble sel;
    VectorDouble tab(nech);

    if (useSel) sel = getSelections();
    if (hasLocator(ELoc::W)) icol = getColumnIndex(ERole::W);

    Id ecr = 0;
    for (Id iech = 0; iech < nech; iech++)
    {
      if (useSel && !sel.empty() && isZero(sel[iech])) continue;
      if (icol >= 0)
        tab[ecr] = getValue(icol, iech);
      else
        tab[ecr] = 1.;
      ecr++;
    }
    tab.resize(ecr);
    return tab;
  }

  /****************************************************************************/
  /*!
   **  Returns the list of Unique codes
   **
   ** \return  Pointer to the array containing a single occurence of each code
   **
   *****************************************************************************/
  VectorDouble Db::getCodeList(void) const
  {
    auto nech = getNSamples();
    VectorDouble work(nech);

    /* Load all the codes */

    Id number = 0;
    for (Id iech = 0; iech < nech; iech++)
    {
      if (isActive(iech)) work[number++] = getValue(ERole::C, iech);
    }

    /* Get the Unique occurrence */

    work.resize(number);
    VectorDouble tab = VH::unique(work);
    return (tab);
  }

  bool Db::isActiveDomain(Id iech) const
  {
    if (!hasLocator(ELoc::DOM)) return true;
    if (!GlobalEnvironment::getEnv()->isDomainReference()) return true;
    double value = getValue(ERole::DOM, iech);
    if (FFFF(value)) return false;
    if (!GlobalEnvironment::getEnv()->matchDomainReference(value)) return true;
    return false;
  }

  /**
   * @brief Create the Column descriptor dedicated to one simulation in a multivariate context
   *
   * @param locatorType
   * @param isimu
   * @param ivar
   * @param icase
   * @param nvar
   * @return ColID
   */
  ColID Db::buildColIDForSim(
    const ELoc& locatorType,
    Id isimu,
    Id ivar,
    Id icase,
    Id nvar)
  {
    auto locatorIndex = ivar + nvar * icase;
    auto roleid = RoleID(toERole(locatorType), locatorIndex);
    return ColID(roleid, isimu);
  }

  ColID Db::getColID(const ColID& colid) const
  {
    return _data.getColID(colid);
  }

  bool Db::isActive(Id iech) const
  {
    return (getSelection(iech) != 0 && isActiveDomain(iech));
  }

  bool Db::isActiveAndDefined(Id iech, Id item) const
  {
    if (!isActive(iech)) return false;
    return (!FFFF(getValue(RoleID(ERole::Z, item), iech)));
  }

  /**
   * Returns the number of active samples for which the target variable (ELoc::Z)
   * is defined
   * @param colid Column Descriptor
   * @return Number of samples
   */

  Id Db::getNSampleActiveAndDefined(const ColID& colid) const
  {
    Id number = 0;
    Id nech = getNSamples();
    for (Id iech = 0; iech < nech; iech++)
    {
      if (!isActive(iech)) continue;
      if (FFFF(getValue(colid, iech))) continue;
      number++;
    }
    return (number);
  }

  /**
   * Returns the Index of the lastly added UID in the Db
   * @return
   */
  Id Db::getLastUID() const
  {
    return getColumnIndex(fromUID(_getNUIDMax() - 1));
  }

  String Db::getLastName(Id number) const
  {
    return _data.getName(getNColumn() - number - 1);
  }

  Id Db::getLastColumn(Id number) const
  {
    if (number > getNColumn()) return -1;
    return (getNColumn() - number - 1);
  }

  bool Db::hasColumn(const ColID& colid) const
  {
    ColID colid_copy = colid;
    return _data.hasColumn(std::move(colid_copy));
  }

  bool Db::hasValidVersion(const ColID& colid) const
  {
    ColID colid_copy = colid;
    return _data.hasValidVersion(std::move(colid_copy));
  }

  String Db::getName(const ColID& colid, bool withVersion) const
  {
    ColID colid_copy = colid;
    return _data.getName(std::move(colid_copy), withVersion);
  }

  ColIDs Db::getColIDs(const MultID& multid) const
  {
    return _data.getColumnIndices(multid);
  }

  /**
   * @brief Returns the list of names matching the input argument
   * This function has been inserted here simply to test the interface
   * using the new class ColID.
   *
   * @param multid
   * @return VectorString
   */
  VectorString Db::getNames(const MultID& multid) const
  {
    auto colids = _data.getColumnIndices(multid);
    VectorString names;
    for (Id i = 0; i < static_cast<Id>(colids.size()); i++)
    {
      names.push_back(colids[i].getName());
    }
    return names;
  }

  VectorString
    Db::getAllNames(bool excludeRankAndCoordinates, bool verbose) const
  {
    if (!excludeRankAndCoordinates) return _data.getNames();

    // From the list of all variables, exclude the following variables:
    // - the one named 'rank' (if any)
    // - the coordinates (if any)
    VectorString allnames = _data.getNames();
    VectorString names;
    for (Id icol = 0; icol < getNColumn(); icol++)
    {
      auto name = _data.getName(icol);

      // Exclude variable named 'rank'
      if (matchRegexp(name, "rank", false))
      {
        if (verbose) message("Excluding variable %s\n", name.c_str());
        continue;
      }

      // Exclude coordinates
      if (_data.getRole(icol).isEqual(ERole::X))
      {
        if (verbose) message("Excluding variable %s\n", name.c_str());
        continue;
      }

      // Add the names to the output list
      names.push_back(name);
    }
    return names;
  }

  void Db::setName(const ColID& colid, const String& name)
  {
    ColID colid_copy = colid;
    _data.setName(std::move(colid_copy), name);
  }

  /**
   * @brief Redefine the name of a list of input variables.
   * Each one will receive the new 'name' with an additional suffix number
   * generated automatically
   *
   * @param multid Multi-columns descriptior
   * @param name New name (which serves as a radix)
   */
  void Db::setNames(const MultID& multid, const String& name)
  {
    auto colids = _data.getColumnIndices(multid);
    auto ncol = static_cast<Id>(colids.size());
    if (ncol <= 0) return;

    auto newName = name;
    for (Id i = 0; i < ncol; i++)
    {
      auto icol = colids[i].getICol();
      if (icol < 0) continue;
      if (ncol > 1) newName = generateOneName(name, i + 1);
      _data.setName(icol, newName);
    }
  }

  String Db::_summaryString(void) const
  {
    std::stringstream sstr;

    sstr << toStrTitle(1, "Data Base Summary");

    if (isGrid())
      sstr << "File is organized as a regular grid" << std::endl;
    else
      sstr << "File is organized as a set of isolated points" << std::endl;

    sstr << "Space dimension              = " << getNDim() << std::endl;
    sstr << "Number of Columns            = " << getNColumn() << std::endl;
    sstr << "Total number of samples      = " << getNSample() << std::endl;
    if (hasLocator(ELoc::SEL))
      sstr << "Number of active samples     = " << getNSample(true)
           << std::endl;
    return sstr.str();
  }

  String Db::_summaryExtensions(void) const
  {
    std::stringstream sstr;
    auto ndim = getNDim();
    if (ndim <= 0) return sstr.str();

    /* Printout */

    sstr << toStrTitle(1, "Data Base Extension");
    for (Id idim = 0; idim < ndim; idim++)
    {
      VectorDouble coor = getVecCoordinate(idim, true);
      double vmin = coor.minimum();
      double vmax = coor.maximum();

      sstr << "Coor #" << idim + 1;
      sstr << " - Min = " << toStr(vmin);
      sstr << " - Max = " << toStr(vmax);
      sstr << " - Ext = " << vmax - vmin;
      sstr << std::endl;
    }

    return sstr.str();
  }

  String Db::_summaryVariables(void) const
  {
    std::stringstream sstr;

    if (getNColumn() <= 0) return sstr.str();
    sstr << toStrTitle(1, "Variables");

    for (Id icol = 0; icol < getNColumn(); icol++)
    {
      auto nversion = getNVersions(icol);
      sstr << "Column = " << icol;
      sstr << " - Name = " << getName(icol);
      sstr << " - Locator = " << _getLocatorNameByColIdx(icol);
      if (nversion > 1) sstr << " - Versions = " << nversion;
      sstr << std::endl;
    }
    return sstr.str();
  }

  /**
   * Print statistics on the variable
   * @param cols List of Columns of target variable (all if empty)
   * @param mode 1 for basic statistics; 2 for class statistics
   * @param maxNClass Maximum number of printed classes
   * @return
   */
  String Db::_summaryStats(VectorInt cols, Id mode, Id maxNClass) const
  {
    std::stringstream sstr;

    Id ncol = (cols.empty()) ? getNColumn() : static_cast<Id>(cols.size());
    if (ncol <= 0) return sstr.str();

    sstr << toStrTitle(1, "Data Base Statistics");

    Id nmask, ntest, nout;
    auto nech = getNSample(false);
    VectorDouble tab, wgt;

    // Loop on the columns

    auto ecr = 0;
    for (Id jcol = 0; jcol < ncol; jcol++)
    {
      Id icol = (cols.empty()) ? jcol : cols[jcol];
      if (!isColIdxValid(icol)) continue;

      auto nversion = getNVersions(icol);
      for (Id version = 0; version < nversion; version++, ecr++)
      {
        tab = getColumn({icol, version}, true, true);
        wgt = getWeights(true);
        StatResults stats = ut_statistics(
          static_cast<Id>(tab.size()), tab.data(), NULL, wgt.data());

        // Note: the Locator is no longer printed here
        // as it does not make sense for multi-version variables
        // where the locator is repeated for each version.
        sstr << ecr + 1 << " - Name " << getName({icol, version}, true)
             << std::endl;
        sstr << " Nb of data          = " << toStr(nech) << std::endl;
        sstr << " Nb of active values = " << toStr(stats.nvalid) << std::endl;
        if (stats.nvalid <= 0) continue;

        /* Dispatch */

        if (mode == 1)
        {
          sstr << " Minimum value       = " << toStr(stats.mini) << std::endl;
          sstr << " Maximum value       = " << toStr(stats.maxi) << std::endl;
          sstr << " Mean value          = " << toStr(stats.mean) << std::endl;
          sstr << " Standard Deviation  = " << toStr(stats.stdv) << std::endl;
          sstr << " Variance            = " << toStr(stats.stdv * stats.stdv)
               << std::endl;
        }
        else
        {
          double vmin = floor(stats.mini - 0.5);
          double vmax = ceil(stats.maxi + 0.5);
          Id nclass = static_cast<Id>(vmax - vmin) + 1;
          if (nclass > maxNClass)
            sstr << " Number of classes is truncated to " << maxNClass
                 << std::endl;
          nclass = MIN(maxNClass, nclass);
          VectorInt classe(nclass);
          ut_classify(
            static_cast<Id>(tab.size()), tab.data(), NULL, nclass, vmin, 1.,
            &nmask, &ntest, &nout, classe.data());
          if (ntest > 0)
            sstr << " Unknown values      = " << toStr(ntest) << std::endl;
          if (nout > 0)
            sstr << " Outside classes     = " << toStr(nout) << std::endl;

          for (Id iclass = 0; iclass < nclass; iclass++)
          {
            if (classe[iclass] <= 0) continue;
            sstr << " Class" << toStr(static_cast<Id>(vmin) + iclass);
            sstr << " = " << toStr(classe[iclass]);
            sstr << " (" << toStr(100. * classe[iclass] / stats.nvalid) << "%)";
            sstr << std::endl;
          }
        }
      }
    }
    return sstr.str();
  }

  String Db::_summaryArrays(VectorInt cols, bool useSel) const
  {
    std::stringstream sstr;

    Id ncol = (cols.empty()) ? getNColumn() : static_cast<Id>(cols.size());
    if (ncol <= 0) return sstr.str();

    sstr << toStrTitle(1, "Data Base Contents");

    auto number = getNSample(useSel);

    VectorDouble tab;
    VectorString colnames;
    auto necr = 0;
    for (Id jcol = 0; jcol < ncol; jcol++)
    {
      Id icol = (cols.empty()) ? jcol : cols[jcol];
      if (!isColIdxValid(icol)) continue;

      auto nversion = getNVersions(icol);
      for (Id version = 0; version < nversion; version++, necr++)
      {
        VectorDouble local = getColumn({icol, version}, useSel, true);
        tab.insert(tab.end(), local.begin(), local.end());
        colnames.push_back(getName({icol, version}, true));
      }
    }

    sstr << toStrMatrix(
      String(), colnames, VectorString(), true, number, necr, tab);

    return sstr.str();
  }

  String Db::_toStringCommon(const AStringFormat* strfmt) const
  {
    std::stringstream sstr;
    static Id MAX_NCLASS = 50;

    const auto* dbfmt = dynamic_cast<const DbStringFormat*>(strfmt);
    DbStringFormat dsf;
    if (dbfmt != nullptr) dsf = *dbfmt;

    // Possibly convert 'names' into 'cols'

    VectorInt cols = dsf.getCols();
    if (cols.empty())
    {
      VectorInt iuids = _ids(dsf.getNames(), false);
      if (!iuids.empty()) cols = getColumnIndices(fromUIDs(iuids));
    }

    /* Print the Extension */

    if (dsf.matchExtend()) sstr << _summaryExtensions();

    /* Print the statistics */

    if (dsf.matchStats())
      sstr << _summaryStats(cols, dsf.getMode(), MAX_NCLASS);

    /* Print the contents of the Data Base */

    if (dsf.matchArray()) sstr << _summaryArrays(cols, dsf.getUseSel());

    /* Print the list of variables */

    if (dsf.matchVars()) sstr << _summaryVariables();

    /* Print the locators */

    if (dsf.matchLocator())
    {
      sstr << _summaryLocators() << std::endl;
    }
    return sstr.str();
  }

  String Db::toString(const AStringFormat* strfmt) const
  {
    std::stringstream sstr;

    const auto* dbfmt = dynamic_cast<const DbStringFormat*>(strfmt);
    DbStringFormat dsf;
    if (dbfmt != nullptr) dsf = *dbfmt;

    sstr << toStrTitle(0, "Data Base Characteristics");

    if (dsf.matchResume()) sstr << _summaryString();

    sstr << _toStringCommon(&dsf);

    return sstr.str();
  }

  VectorDouble Db::getSelections(void) const
  {
    auto nech = getNSample();
    VectorDouble tab;

    if (!hasLocator(ELoc::SEL)) return tab;
    auto icol = getColumnIndex(ERole::SEL);
    if (!isColIdxValid(icol)) return tab;

    tab.resize(nech);
    for (Id iech = 0; iech < nech; iech++) tab[iech] = getValue(icol, iech);
    return tab;
  }

  /**
   * Returns the values of the Z variables for the samples
   * @param sampleRanks Vector of ranks of the samples
   * @param means       Vector of means (optional)
   * @param subtractMean Subtract the mean from the values
   * @return VectorDouble
   */
  VectorDouble Db::getValuesByRanks(
    const VectorVectorInt& sampleRanks,
    const VectorDouble& means,
    bool subtractMean) const
  {
    VectorDouble vec;
    getValuesByRanksInPlace(&vec, sampleRanks, means, subtractMean);
    return vec;
  }

  void Db::getValuesByRanksInPlace(
    VectorDouble* values,
    const VectorVectorInt& sampleRanks,
    const VectorDouble& means,
    bool subtractMean) const
  {
    auto nvar = static_cast<Id>(sampleRanks.size());
    VectorInt jvars = VH::sequence(nvar);
    values->clear();
    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      Id jvar = jvars[ivar];
      double meanlocal = (!means.empty() && subtractMean) ? means[jvar] : 0.;
      const VectorInt& local = sampleRanks[ivar];
      for (Id iech = 0, nech = static_cast<Id>(local.size()); iech < nech;
           iech++)
        values->push_back(
          getValue(RoleID(ERole::Z, jvar), local[iech]) - meanlocal);
    }
  }

  /**
   * @brief Return the vector of the ranks within 'index' of data beloging:
   * - to the variable indices 'ivars' (default: all samples)
   * - to the sample indices 'nbgh' (default: all samples)
   *
   * @param index Input data information ranks
   * @param ivars Vector of selection variables
   * @param nbgh  Vector of selection samples
   * @return VectorInt
   */
  VectorInt Db::getMultipleSelectedRanks(
    const VectorVectorInt& index,
    const VectorInt& ivars,
    const VectorInt& nbgh)
  {
    VectorInt vec;

    Id nvar = static_cast<Id>(index.size());
    VectorInt jvars = ivars;
    if (jvars.empty()) jvars = VH::sequence(nvar);

    Id lec = 0;
    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      const VectorInt& local = index[ivar];
      for (Id iech = 0, nech = static_cast<Id>(local.size()); iech < nech;
           iech++)
      {
        if (VH::isInList(jvars, ivar) && VH::isInList(nbgh, iech))
          vec.push_back(lec);
        lec++;
      }
    }
    return vec;
  }

  VectorInt Db::getMultipleSelectedVariables(
    const VectorVectorInt& index,
    const VectorInt& ivars,
    const VectorInt& nbgh)
  {
    VectorInt vec;

    Id nvar = static_cast<Id>(index.size());
    VectorInt jvars = ivars;
    if (jvars.empty()) jvars = VH::sequence(nvar);

    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      const VectorInt& local = index[ivar];
      for (Id iech = 0, nech = static_cast<Id>(local.size()); iech < nech;
           iech++)
      {
        if (VH::isInList(jvars, ivar) && VH::isInList(nbgh, iech))
          vec.push_back(ivar);
      }
    }
    return vec;
  }

  /**
   * @brief Returns the vector of indices for active samples.
   * @brief A sample is discarded if:
   * @brief - it is masked off (if 'useSel' is True)
   * @brief - the variable 'ivar' exists but sample is not defined
   *
   * @param ranks Vector of the (defined) sample indices
   * @param ivar Index of the variable of interest (see remarks)
   * @param useSel  Discard the masked samples (if True)
   * @param checkVariableContents Check if the variable is defined for each sample
   * @return Count of samples defined
   *
   * @remark If 'ivar' is not consistent with the actual number of Z variables in the file,
   * @remark the function does not check that the sample value is defined.
   */
  Id Db::_getListOfSampleIndicesPerVariableInPlace(
    VectorInt& ranks,
    Id ivar,
    bool useSel,
    bool checkVariableContents) const
  {
    auto nech = getNSample();
    auto nvar = getNLoc(ELoc::Z);
    ranks.resize(nech);

    Id count = 0;
    for (Id iech = 0; iech < nech; iech++)
    {
      if (useSel && !isActive(iech)) continue;
      if (checkVariableContents && ivar >= 0 && ivar < nvar)
      {
        double value = getValue(RoleID(ERole::Z, ivar), iech);
        if (FFFF(value) && nvar > 0) continue;
      }

      ranks[count++] = iech;
    }
    ranks.resize(count);
    return count;
  }

  /**
   * @brief Updates (and resizes) the two arguments:
   * - cumul Cumulated number of samples per variable
   * - ranks Ranks of defined samples (or ITEST) if not defined
   * These two arguments have 'nvar' as first dimension
   *
   * @param nvar Number of variables
   * @param cumul Vector of cumulated number of defined samples per variable
   * @param ranks Vector of vectors of ranks of defined samples
   * @param useSel Discard the masked samples (if True)
   * @param checkVariableContents Check if the variable is defined for each sample
   *
   * @return The total number of samples where ALL variables are defined
   *
   * @remark Argument 'nvar' is provided as it may serve for a file which does not
   * contain any variable (Loc::Z) defined.
   */
  Id Db::getListOfSampleIndicesInPlace(
    Id nvar,
    VectorInt& cumul,
    VectorVectorInt& ranks,
    bool useSel,
    bool checkVariableContents) const
  {
    cumul.resize(nvar);
    ranks.resize(nvar);

    // Loop on the variables
    Id total = 0;
    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      auto number = _getListOfSampleIndicesPerVariableInPlace(
        ranks[ivar], ivar, useSel, checkVariableContents);
      cumul[ivar] = total;
      total += number;
    }
    return total;
  }

  /**
   * Returns the list of indices 'index' for valid samples for the set of
   * variables 'ivars'.
   * Note: each address is ABSOLUTE to the target set of available samples.
   *
   * @param ivars   Vector giving the indices of the variables of interest
   * @param nbgh    Vector giving the ranks of the elligible samples (optional)
   * @param useSel  Discard the masked samples (if True)
   * @param useZ    Discard samples when Z is not defined
   * @param useVerr Discard the samples where Verr (optional) is not defined
   * @param useExtD True if the definition of the External Drift must be checked
   *
   * @note: if the current 'db' has some Z-variable defined, only samples
   * @note: where a variable is defined is considered (search for heterotopy).
   *
   * @note: if 'nbgh' is not provided, the absolute and relative indices
   * @note: returned by this function are similar.
   *
   * @note: if 'useExtD' is ON, each sample for each variable is tested against
   * @note: all the values of External Drift functions.
   */
  VectorVectorInt Db::getSampleRanks(
    const VectorInt& ivars,
    const VectorInt& nbgh,
    bool useSel,
    bool useZ,
    bool useVerr,
    bool useExtD) const
  {

    VectorVectorInt index;
    getSampleRanksInPlace(index, ivars, nbgh, useSel, useZ, useVerr, useExtD);
    return index;
  }

  thread_local VectorInt nbgh_init;
  thread_local VectorInt jvars;

  /**
   * Compute the list of indices 'index' for valid samples for the set of
   * variables 'ivars'.
   * Note: each address is ABSOLUTE to the target set of available samples.
   *
   * @param sampleRanks Return the list of indices 'index' for valid samples
   * @param ivars       Vector giving the indices of the variables of interest
   * @param nbgh        Vector giving the ranks of the elligible samples (optional)
   * @param useSel      Discard the masked samples (if True)
   * @param useZ        Discard samples when Z is not defined
   * @param useVerr     Discard the samples where Verr (optional) is not defined
   * @param useExtD     True if the definition of the External Drift must be checked
   *
   * @note: if the current 'db' has some Z-variable defined, only samples
   * @note: where a variable is defined is considered (search for heterotopy).
   *
   * @note: if 'nbgh' is not provided, the absolute and relative indices
   * @note: returned by this function are similar.
   *
   * @note: if 'useExtD' is ON, each sample for each variable is tested against
   * @note: all the values of External Drift functions.
   */
  void Db::getSampleRanksInPlace(
    VectorVectorInt& sampleRanks,
    const VectorInt& ivars,
    const VectorInt& nbgh,
    bool useSel,
    bool useZ,
    bool useVerr,
    bool useExtD) const
  {
    jvars.resize(ivars.size());
    std::copy(ivars.begin(), ivars.end(), jvars.begin());
    if (jvars.empty()) jvars = VH::sequence(getNLoc(ELoc::Z));
    Id nvar = static_cast<Id>(jvars.size());

    sampleRanks.resize(nvar);
    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      Id jvar = jvars[ivar];
      getSampleRanksPerVariable(
        sampleRanks[ivar], nbgh, jvar, useSel, useZ, useVerr, useExtD);
    }
  }

  /**
   * @brief Create the vector of elligible sample ranks for the variable 'ivar'
   *
   * @param ranks Vector of elligible sample ranks (Input/Output)
   * @param nbgh Set of potentiel sample ranks
   * @param ivar Target variable Index
   * @param useSel True if the selection must be taken into account
   * @param useZ   True if the definition of the target variable must be checked
   * @param useVerr True if the definition of the Variance of Measurement Error must be checked
   * @param useExtD True if the definition of the External Drift must be checked
   */
  void Db::getSampleRanksPerVariable(
    VectorInt& ranks,
    const VectorInt& nbgh,
    Id ivar,
    bool useSel,
    bool useZ,
    bool useVerr,
    bool useExtD) const
  {
    double value;
    Id nech_tot = getNSample();

    // Create vector of sample ranks to be searched (using input 'nbgh' or not)
    nbgh_init.resize(nbgh.size());
    std::copy(nbgh.begin(), nbgh.end(), nbgh_init.begin());
    if (nbgh_init.empty()) nbgh_init = VH::sequence(nech_tot);
    Id nech_init = static_cast<Id>(nbgh_init.size());

    // Create the column index for the selection (only if 'useSel')
    Id icol = -1;
    if (useSel) icol = getColumnIndex(ERole::SEL);

    // Update the search for variable, if no variable is defined
    if (getNLoc(ELoc::Z) <= 0) ivar = -1;

    // Count the number of external drifts
    Id nExtD = (useExtD) ? getNLoc(ELoc::F) : 0;

    // Check the presence of variance of measurement error (when 'useVerr')
    bool useV = false;
    if (useVerr && ivar >= 0)
    {
      if (getColumnIndex(RoleID(ERole::V, ivar)) >= 0) useV = true;
    }

    // Constitute the resulting vector of selected sample ranks
    ranks.clear();
    ranks.reserve(nech_init);
    for (Id irel = 0; irel < nech_init; irel++)
    {
      Id iabs = nbgh_init[irel];

      // Check against a possible selection
      if (icol >= 0)
      {
        value = getValue(icol, iabs);
        if (value <= 0) continue;
      }

      // Check against the existence of a target variable
      if (useZ && ivar >= 0)
      {
        value = getValue(RoleID(ERole::Z, ivar), iabs);
        if (FFFF(value)) continue;
      }

      // Check against validity of the Variance of Measurement Error variable
      if (useV)
      {
        value = getValue(RoleID(ERole::V, ivar), iabs);
        if (FFFF(value) || value < 0) continue;
      }

      // Check against the validity of ALL external drifts
      if (useExtD && nExtD > 0)
      {
        bool valid = true;
        for (Id iext = 0; iext < nExtD; iext++)
        {
          value = getValue(RoleID(ERole::F, iext), iabs);
          if (FFFF(value))
          {
            valid = false;
            break;
          }
        }
        if (!valid) continue;
      }

      // The sample is finally accepted: its ABSOLUTE index is stored
      ranks.push_back(iabs);
    }
  }

  VectorDouble Db::getColumnsActiveAndDefined(
    const ELoc& locatorType,
    const VectorDouble& origins) const
  {
    double value;
    VectorString names = getNames(toERole(locatorType));
    Id nvar = static_cast<Id>(names.size());

    // Calculate the dimension of the output vector
    Id size = 0;
    for (Id ivar = 0; ivar < nvar; ivar++)
      size += getNSampleActiveAndDefined(names[ivar]);

    VectorDouble retval(size);

    /* Loop on the variables to be retrieved */

    Id ecr = 0;
    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      VectorDouble local = getColumn(names[ivar], true, true);
      if (local.empty()) continue;
      double origin =
        (ivar < static_cast<Id>(origins.size())) ? origins[ivar] : 0.;
      for (Id iech = 0, nech = static_cast<Id>(local.size()); iech < nech;
           iech++)
      {
        value = local[iech];
        if (!FFFF(value)) retval[ecr++] = local[iech] - origin;
      }
    }
    return retval;
  }

  /**
   * @brief Return a Vector containing the contents of the Column identified by 'colid'.
   *
   * @param colid Column identificator
   * @param useSel When TRUE, the value for the masked off samples will be ignored
   * @param flagCompress When TRUE, the masked samples are skipped. Then the size of the returned vector is smaller than the total number of samples
   * @return VectorDouble
   */
  VectorDouble
    Db::getColumn(const ColID& colid, bool useSel, bool flagCompress) const
  {
    if (!hasColumn(colid)) return VectorDouble();
    if (!hasValidVersion(colid)) return VectorDouble();
    auto nech = getNSample(false);

    VectorDouble tab(nech, TEST);
    VectorDouble sel;
    if (useSel) sel = getSelections();

    Id ecr = 0;
    double value = TEST;
    for (Id iech = 0; iech < nech; iech++)
    {
      bool defined = true;
      if (useSel && !sel.empty()) defined = (isOne(sel[iech]));
      if (!defined)
      {
        // The sample is masked off.
        // If 'flagCompress' is ON, the sample is skipped
        if (flagCompress) continue;
        value = TEST;
      }
      else
      {
        value = getValue(colid, iech);
      }
      tab[ecr] = value;
      ecr++;
    }
    tab.resize(ecr);
    return tab;
  }

  /**
   * @brief Reads the contents of a Multi-Column descriptor and
   * returns the values of the corresponding columns in a single vector.
   *
   * @param multid Multi-column descriptor
   * @param useSel True if the selection must be taken into account
   * @param flagCompress True if masked samples must be skipped
   * @param origins Origins of the columns
   * @return VectorDouble
   *
   * @note For multiversion variables, all versions are concerned
   */
  VectorDouble Db::getColumns(
    const MultID& multid,
    bool useSel,
    bool flagCompress,
    const VectorDouble& origins) const
  {
    VectorDouble retval;

    auto colids = _data.getColumnIndices(multid);
    Id ncol = static_cast<Id>(colids.size());
    if (ncol <= 0) return retval;

    /* Loop on the variables to be retrieved */
    for (Id i = 0; i < ncol; i++)
    {
      VectorDouble local = getColumn(colids[i], useSel, flagCompress);
      if (local.empty()) continue;
      double origin = (i < static_cast<Id>(origins.size())) ? origins[i] : 0.;
      for (Id iech = 0, nech = static_cast<Id>(local.size()); iech < nech;
           iech++)
        retval.push_back(local[iech] - origin);
    }
    return retval;
  }

  /**
   * Returns the contents of a set of columns referred to by their index interval
   */
  VectorDouble Db::getColumnsByColIdxInterval(
    Id icol_beg,
    Id icol_end,
    bool useSel,
    bool flagCompress) const
  {
    VectorInt icols;
    for (Id icol = icol_beg; icol < icol_end; icol++) icols.push_back(icol);
    return getColumns(icols, useSel, flagCompress);
  }

  /**
   * Returns the contents of a set of columns specified by the interval of
   * their user-identification ranks
   *
   */
  VectorDouble Db::getColumnsByUIDInterval(
    Id iuid_beg,
    Id iuid_end,
    bool useSel,
    bool flagCompress) const
  {
    VectorInt iuids;
    for (Id iuid = iuid_beg; iuid < iuid_end; iuid++) iuids.push_back(iuid);
    return getColumns(fromUIDs(iuids), useSel, flagCompress);
  }

  VectorDouble
    Db::_getItem(const String& exp_name, bool useSel, const VectorInt& rows)
      const
  {
    Id nrows = static_cast<Id>(rows.size());
    VectorDouble local(nrows);

    // Read the whole column of values through possible selection
    VectorDouble allvec = getColumn(exp_name, useSel);

    // Shrink the values for the retained rows only
    for (Id irow = 0; irow < nrows; irow++) local[irow] = allvec[rows[irow]];

    return local;
  }

  void Db::_setItem(
    const String& name,
    const VectorInt& rows,
    const VectorDouble& values)
  {
    auto icol = getUID(name);
    auto colid = ColID(fromUID(icol));
    for (Id jjrow = 0; jjrow < static_cast<Id>(rows.size()); jjrow++)
    {
      setValue(colid, rows[jjrow], values[jjrow]);
    }
  }

  void Db::_setItem(const String& name, bool useSel, const VectorDouble& values)
  {
    auto icol = getUID(name);
    auto nrows = getNSample();
    Id jjrow = 0;
    auto colid = ColID(fromUID(icol));
    for (Id jrow = 0; jrow < nrows; jrow++)
    {
      if (useSel && !isActive(jrow)) continue;
      setValue(colid, jjrow, values[jrow]);
      jjrow++;
    }
  }

  bool Db::_isValidCountRows(
    const VectorInt& rows,
    bool useSel,
    const VectorDouble& values) const
  {
    if (rows.empty()) return false;
    if (!isSampleIndicesValid(rows, useSel)) return false;
    if (rows.size() != values.size())
    {
      messerr("Mismatch in dimensions:");
      messerr("- From 'values' = %d", static_cast<Id>(values.size()));
      messerr("- From 'rows' = %d", static_cast<Id>(rows.size()));
      return false;
    }
    return true;
  }

  bool Db::_isValidCountRows(bool useSel, const VectorDouble& values) const
  {
    auto nrows = getNSample(useSel);
    if (nrows != static_cast<Id>(values.size()))
    {
      messerr("Mismatch in dimensions:");
      messerr("- From 'values' = %d", static_cast<Id>(values.size()));
      messerr("- From 'rows' = %d", nrows);
      return false;
    }
    return true;
  }

  VectorString
    Db::_getVarNames(const VectorString& colnames, Id expectedVarCount)
  {
    VectorString exp_names;

    if (colnames.empty()) return exp_names;
    Id number = static_cast<Id>(colnames.size());

    // Constitute the output list by gluing expanded parts

    for (Id i = 0; i < number; i++)
    {
      VectorString sublist = expandNameList(colnames[i]);

      if (sublist.empty())
      {
        // sublist is empty: the variable must be created

        (void)addOneColumn(colnames[i], TEST);
        exp_names.push_back(colnames[i]);
      }
      else
      {

        // Glue the expanded variable names to the output list

        exp_names.insert(exp_names.end(), sublist.begin(), sublist.end());
      }
    }

    Id current = static_cast<Id>(exp_names.size());
    if (current > expectedVarCount)
    {
      messerr("Mismatch between dimension of 'values'(%d) and variable list");
      for (Id i = 0; i < current; i++) messerr("- %s", exp_names[i].c_str());
      return VectorString();
    }
    if (current < expectedVarCount)
    {
      // Complete the variable list by duplicating the last variable

      Id missing = expectedVarCount - current;
      VectorString sublist =
        generateMultipleNames(colnames[number - 1], missing);
      exp_names.insert(exp_names.end(), sublist.begin(), sublist.end());
    }

    return exp_names;
  }

  /**
   * Returns all the Columns contained in a Db
   *
   */
  VectorDouble Db::getAllColumns(bool useSel, bool flagCompress) const
  {
    VectorInt iuids = getUIDsDefined();
    return getColumns(fromUIDs(iuids), useSel, flagCompress);
  }

  /**
   * Setting the contents of all the Columns of a Db
   *
   * @param tabs Vector of vectors containing the values to be assigned
   */
  void Db::setAllColumns(const VectorVectorDouble& tabs)
  {
    VectorInt uids = getUIDsDefined();
    for (Id i = 0; i < static_cast<Id>(uids.size()); i++)
      setColumn(fromUID(uids[i]), tabs[i], false);
  }

  /**
   * Returns the contents of the Columns specified by their names (one
   * variable per column)
   *
   */
  VectorVectorDouble Db::getColumnsAsVVD(
    const VectorString& names,
    bool useSel,
    bool flagCompress) const
  {
    VectorVectorDouble vec;
    if (names.empty()) return vec;
    VectorInt iuids = _ids(names, false);

    for (Id i = 0; i < static_cast<Id>(iuids.size()); i++)
      vec.push_back(getColumn(fromUID(iuids[i]), useSel, flagCompress));
    return vec;
  }

  /**
   * Returns the contents of the columns specified by their names
   */
  MatrixDense Db::getColumnsAsMatrix(
    const VectorString& names,
    bool useSel,
    bool flagCompress) const
  {
    if (names.empty()) return MatrixDense();
    VectorInt iuids = _ids(names, false);
    Id nvar = static_cast<Id>(iuids.size());
    auto nech = getNSample(useSel && flagCompress);

    MatrixDense mat(nech, nvar);
    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      VectorDouble X = getColumn(fromUID(iuids[ivar]), useSel, flagCompress);
      mat.setColumn(ivar, X);
    }
    return mat;
  }

  /**
   * Returns the vector of coordinates along a given Space Dimension
   * @param idim    Index of the Space dimension
   * @param useSel  Use the Data Selection
   * @param flag_rotate Flag for rotation (only for Grid)
   * @return
   */
  VectorDouble
    Db::getVecCoordinate(Id idim, bool useSel, bool flag_rotate) const
  {
    auto nech = getNSample();
    VectorDouble tab, sel;

    tab.resize(nech, TEST);
    if (useSel) sel = getSelections();

    Id ecr = 0;
    for (Id iech = 0; iech < getNSample(); iech++)
    {
      bool defined = true;
      if (useSel && !sel.empty()) defined = (isOne(sel[iech]));
      if (!defined) continue;
      tab[ecr] = getCoordinate(iech, idim, flag_rotate);
      ecr++;
    }

    tab.resize(ecr);
    return tab;
  }

  /**
   * @brief Returns the index (0-based) of the Column identified by 'colid' in the Data Base.
   *
   * @param colid Column identifier
   * @return Id Returned Column index
   */
  Id Db::getColumnIndex(const ColID& colid) const
  {
    ColID colid_copy = colid;
    return _data.getColumnIndex(std::move(colid_copy));
  }

  VectorInt Db::getColumnIndices(const MultID& multid) const
  {
    auto colids = _data.getColumnIndices(multid);
    VectorInt icols;
    for (Id i = 0; i < static_cast<Id>(colids.size()); i++)
    {
      icols.push_back(colids[i].getICol());
    }
    return icols;
  }

  Id Db::getUID(const ColID& colid) const
  {
    ColID colid_copy = colid;
    return _data.getUniqueIndex(std::move(colid_copy));
  }

  /**
   * This is a BASIC function returning the vector of ranks of the UID
   * which corresponds to a set of existing names
   */
  VectorInt Db::_getUIDsBasic(const VectorString& names) const
  {
    if (names.empty()) return VectorInt();

    VectorInt iuids;
    auto colids = _data.getColIDs(names);
    for (size_t i = 0; i < colids.size(); i++)
    {
      auto icol = colids[i].getICol();
      if (icol < 0) continue;
      auto iuid = getUID(icol);
      if (iuid < 0) continue;
      iuids.push_back(iuid);
    }
    return iuids;
  }

  VectorInt Db::getUIDs(const MultID& multid) const
  {
    auto colids = _data.getColumnIndices(multid);
    VectorInt iuids;
    for (Id i = 0; i < static_cast<Id>(colids.size()); i++)
    {
      iuids.push_back(_data.getUniqueIndex(colids[i].getICol()));
    }
    return iuids;
  }

  VectorInt Db::getUIDsDefined() const
  {
    VectorInt iuids;
    for (Id icol = 0; icol < getNColumn(); icol++)
    {
      iuids.push_back(_data.getUniqueIndex(icol));
    }
    return iuids;
  }

  void Db::_loadData(
    const VectorDouble& tab,
    const VectorString& names,
    const VectorString& locatorNames,
    const ELoadBy& order,
    Id shift)
  {
    // Preliminary check

    if (getNColumn() <= 0) return;
    if (tab.empty()) return;
    if (!isMultiple(static_cast<Id>(tab.size()), getNSample()))
    {
      messerr("The Dimension of the array (%d) is inconsistent", tab.size());
      messerr(
        "It should be a multiple of the number of samples (%d)", getNSample());
      return;
    }
    auto nech = getNSamples();
    Id ntab = static_cast<Id>(tab.size()) / nech;
    Id ecr = 0;
    for (Id icol = 0; icol < ntab; icol++)
    {
      auto colid = ColID(icol + shift);
      for (Id iech = 0; iech < nech; iech++, ecr++)
      {
        if (order == ELoadBy::SAMPLE)
          setValue(colid, iech, tab[icol + ntab * iech]);
        else
          setValue(colid, iech, tab[ecr]);
      }
    }

    // Set the names
    _defineDefaultNames(shift, names);

    // Set the locators
    _defineDefaultLocators(shift, locatorNames);
  }

  void Db::generateRank(const String& radix)
  {
    auto nech = getNSample();
    VectorDouble vec(nech);
    for (Id iech = 0; iech < nech; iech++) vec[iech] = iech + 1;

    (void)addOneColumn(radix, 0., vec);
  }

  /**
   * Paint the column 'icol' with sample rank (1-based)
   * @param icol Index of the column to be painted
   */
  void Db::_createRank(Id icol)
  {
    auto nech = getNSample();
    auto colid = ColID(fromUID(icol));
    for (Id iech = 0; iech < nech; iech++) setValue(colid, iech, iech + 1);

    _data.setName(icol, "rank");
  }

  /**
   * Create the sample "rank" variable (1-based) assuming that the Db is empty
   * @param nech Number of samples requested
   */
  void Db::_addRank(Id nech)
  {
    if (getNColumn() > 0 || getNSample() > 0)
    {
      messerr(
        "Error: the Db should be empty in order to call _addRank. "
        "Nothing is done");
      return;
    }
    VectorDouble ranks = VH::sequenceVD(1., static_cast<double>(nech));
    (void)addOneColumn("rank", 0., ranks);
  }

  void Db::_defineDefaultNames(Id shift, const VectorString& names)
  {
    auto ncol = getNColumn() - shift;
    if (!names.empty())
    {
      if (static_cast<Id>(names.size()) != ncol)
      {
        messerr(
          "Argument 'names'(%d) must match the variables in 'tab'(%d)",
          static_cast<Id>(names.size()), ncol);
        messerr("Variables are not renamed");
      }
    }

    for (Id icol = 0; icol < ncol; icol++)
    {
      if (!names.empty())
        _data.setName(icol + shift, names[icol]);
      else
        _data.setName(icol + shift, generateOneName("New", icol + 1));
    }
  }

  void Db::_defineDefaultLocators(Id shift, const VectorString& locatorNames)
  {
    if (locatorNames.empty()) return;

    auto ncol = getNColumn() - shift;
    if (static_cast<Id>(locatorNames.size()) != ncol)
      my_throw("Error in the dimension of 'locatorNames'");

    ELoc locatorType;
    Id locatorIndex, mult;
    for (Id icol = 0; icol < ncol; icol++)
    {
      if (locatorIdentify(
            locatorNames[icol], &locatorType, &locatorIndex, &mult)
          == 0)
        setLocator(fromUID(icol + shift), locatorType, locatorIndex);
    }
  }

  void Db::_defineDefaultLocatorsByNames(Id shift, const VectorString& names)
  {
    if (names.empty()) return;

    auto ncol = getNColumn() - shift;
    if (static_cast<Id>(names.size()) != ncol)
      my_throw("Error in the dimension of 'names'");

    ELoc locatorType;
    Id locatorIndex, mult;
    for (Id icol = 0; icol < ncol; icol++)
    {
      if (locatorIdentify(names[icol], &locatorType, &locatorIndex, &mult) == 0)
        setLocator(fromUID(icol + shift), locatorType, locatorIndex);
    }
  }

  void Db::statisticsBySample(
    const VectorString& names,
    const std::vector<EStatOption>& opers,
    bool flagIso,
    double proba,
    double vmin,
    double vmax,
    const NamingConvention& namconv)
  {
    DECLARE_UNUSED(flagIso);
    if (names.empty()) return;
    if (opers.empty()) return;

    VectorInt iuids = getUIDs(names);
    Id noper = static_cast<Id>(opers.size());

    // Add the variables for PointWise statistics
    auto colids = addEmptyColumns(VectorString(), 0., 0, noper);
    if (colids.empty()) return;

    VectorString nameloc = getNames(fromUIDs(iuids));
    dbStatisticsVariables(
      this, nameloc, opers, getUIDFromColIDs(colids), proba, vmin, vmax);

    namconv.setMultiColumns(this, colids);
    for (Id i = 0; i < noper; i++)
    {
      const EStatOption& oper = opers[i];
      namconv.setMultiColumns(this, {colids[i]}, String{oper.getKey()});
    }
  }

  /**
   * The target variables are referred to by their user-designation ranks
   */
  VectorDouble Db::statisticsMulti(
    const VectorString& names,
    bool flagIso,
    bool verbose,
    const String& title) const
  {
    if (names.empty()) return VectorDouble();
    Table table = dbStatisticsCorrel(this, names, flagIso);
    if (verbose)
    {
      table.setTitle(title);
      table.display();
    }
    return table.getValues();
  }

  Db* Db::createFromNF(const String& NFFilename, bool verbose)
  {
    auto* db = new Db;
    if (db->_fileOpenAndDeserialize(NFFilename, verbose)) return db;
    delete db;
    return nullptr;
  }

  bool Db::_serializeAscii(std::ostream& os) const
  {
    auto ncol = getNColumn();
    VectorString locators = getLocators(true);
    VectorString names = getNames("*");
    VectorDouble vals;

    bool ret = true;
    ret = ret && _recordWrite<Id>(os, "Number of variables", ncol);
    ret = ret && _recordWrite<Id>(os, "Number of samples", getNSample());
    ret = ret && _recordWriteVec<String>(os, "Locators", locators);
    ret = ret && _recordWriteVec<String>(os, "Names", names);
    ret = ret && _commentWrite(os, "Array of values");
    for (Id iech = 0, nech = getNSample(); ret && iech < nech; iech++)
    {
      getArrayBySampleInPlace(vals, iech);
      ret = ret && _recordWriteVec<double>(os, "", vals);
    }
    return ret;
  }

  bool Db::_deserializeAscii(std::istream& is)
  {
    Id ncol = 0;
    Id nech = 0;
    VectorString locators;
    VectorString names;

    // Read the file
    bool ret = true;
    ret = ret && _recordRead<Id>(is, "Number of variables", ncol);
    ret = ret && _recordRead<Id>(is, "Number of samples", nech);
    if (!ret) return ret;
    if (ncol > 0)
    {
      ret = ret && _recordReadVec<String>(is, "Locators", locators, ncol);
      ret = ret && _recordReadVec<String>(is, "Names", names, ncol);
    }

    VectorDouble allvalues(nech * ncol);
    auto it(allvalues.begin());
    for (Id iech = 0; iech < nech && ret; iech++)
    {
      ret =
        ret && _recordReadVecInPlace<double>(is, "Array of values", it, ncol);
    }

    if (ret)
    {
      // Decode the locators
      std::vector<ELoc> tabloc;
      VectorInt tabnum;
      Id inum = 0, mult = 0;
      ELoc iloc;
      for (const auto& loc: locators)
      {
        if (locatorIdentify(loc, &iloc, &inum, &mult) != 0) return true;
        tabloc.push_back(iloc);
        tabnum.push_back(inum);
      }

      // Initialize the Db
      resetDims(ncol, nech);

      // Load the values
      _loadData(ELoadBy::SAMPLE, false, allvalues);

      // Update the column names and locators
      for (Id icol = 0; icol < ncol; icol++)
      {
        setName(icol, names[icol]);
        setLocator(icol, tabloc[icol], tabnum[icol]);
      }
    }
    return ret;
  }

#ifdef HDF5

  bool Db::serializeH5(H5::Group& grp) const
  {
    auto dbG = grp.createGroup("Db");

    auto colsG = dbG.createGroup("Columns");

    const auto dim = static_cast<hsize_t>(getNSample());
    const H5::DataSpace ds{1, &dim};

    const Id ncol = getNColumn();
    const VectorString locators = getLocators(true);
    const VectorString names = getNames("*");
    SerializeHDF5::writeValue(dbG, "NColumn", ncol);

    for (Id icol = 0; icol < ncol; ++icol)
    {
      // Keep the original column name for deserialization and attributes
      const String& origName = names[icol];
      const String grpName =
        origName.empty() ? ("Col_" + std::to_string(icol)) : origName;

      // Each column is a group holding its metadata attributes and version datasets
      auto colG = colsG.createGroup(grpName);
      SerializeHDF5::writeValue(colG, "Name", origName);
      SerializeHDF5::writeValue(colG, "Locator", locators[icol]);
      SerializeHDF5::writeValue(colG, "ColIndex", icol);

      ColID colid(origName);
      const auto nversions = getNVersions(colid);
      SerializeHDF5::writeValue(colG, "NVersions", static_cast<Id>(nversions));

      for (Id version = 0; version < static_cast<Id>(nversions); ++version)
      {
        // Use a clean version key inside the column group so original names stay intact
        const auto vStr = std::to_string(version);
        const auto vName = String{"v"} + vStr;
        auto dataV = colG.createDataSet(vName, H5::PredType::NATIVE_DOUBLE, ds);

        const VectorDouble values =
          getColumn(colid.setVersion(version), false, false);
        dataV.write(values.data(), H5::PredType::NATIVE_DOUBLE);
      }
    }
    return true;
  }

  bool Db::deserializeH5(H5::Group& grp)
  {
    auto dbG = SerializeHDF5::getGroup(grp, "Db");
    if (!dbG) return false;

    auto colsG = SerializeHDF5::getGroup(*dbG, "Columns");
    if (!colsG) return false;

    Id ncol = static_cast<Id>(colsG->getNumObjs());
    if (dbG->attrExists("NColumn"))
    {
      SerializeHDF5::readValue<Id>(*dbG, "NColumn", ncol);
    }
    if (ncol <= 0) return true;

    VectorString locators(static_cast<size_t>(ncol));
    VectorString names(static_cast<size_t>(ncol));
    VectorInt colIndices(static_cast<size_t>(ncol), 0);
    VectorInt nversionsPerCol(static_cast<size_t>(ncol), 1);

    hsize_t nech{};
    bool hasNech = false;

    const hsize_t nObjs = colsG->getNumObjs();
    for (hsize_t i = 0; i < nObjs; ++i)
    {
      if (colsG->getObjTypeByIdx(i) != H5G_GROUP) continue;

      const String grpName = colsG->getObjnameByIdx(i);
      auto colG = colsG->openGroup(grpName);

      Id colIndex = static_cast<Id>(i);
      if (colG.attrExists("ColIndex"))
      {
        SerializeHDF5::readValue<Id>(colG, "ColIndex", colIndex);
      }
      if (colIndex < 0 || colIndex >= ncol) continue;

      const auto idx = static_cast<size_t>(colIndex);

      // Store the index of the Column in _data for each group read from File
      colIndices[i] = colIndex;

      // Restore original column name; fall back to group name only if attribute is absent
      String origName = grpName;
      if (colG.attrExists("Name"))
      {
        SerializeHDF5::readValue(colG, "Name", origName);
      }
      names[idx] = origName;

      if (colG.attrExists("Locator"))
      {
        SerializeHDF5::readValue(colG, "Locator", locators[idx]);
      }

      Id nversions = 1;
      if (colG.attrExists("NVersions"))
      {
        SerializeHDF5::readValue<Id>(colG, "NVersions", nversions);
      }
      nversionsPerCol[idx] = nversions;

      if (!hasNech && nversions > 0)
      {
        const String firstV = "v0";
        if (colG.nameExists(firstV)
            && colG.childObjType(firstV) == H5O_TYPE_DATASET)
        {
          const auto dataV = colG.openDataSet(firstV);
          const auto ds = dataV.getSpace();
          ds.getSimpleExtentDims(&nech);
          hasNech = true;
        }
      }
    }

    // Initialize Db dimensions before loading version datasets
    resetDims(ncol, nech, nversionsPerCol);

    for (Id icol = 0; icol < ncol; ++icol)
    {
      const auto idx = static_cast<size_t>(colIndices[icol]);
      const String grpName =
        names[idx].empty() ? ("Col_" + std::to_string(icol)) : names[idx];
      if (!colsG->nameExists(grpName)
          || colsG->childObjType(grpName) != H5O_TYPE_GROUP)
        continue;

      auto colG = colsG->openGroup(grpName);
      const Id nversions = nversionsPerCol[idx];
      auto colid = ColID(idx);

      for (Id version = 0; version < nversions; ++version)
      {
        const String vName = "v" + std::to_string(version);
        if (!colG.nameExists(vName)
            || colG.childObjType(vName) != H5O_TYPE_DATASET)
          continue;

        const auto dataV = colG.openDataSet(vName);
        auto vecSpan =
          _data.getColumnByVersion<VectorDouble>(std::move(colid), version);
        if (nech > 0 && !vecSpan.empty())
        {
          dataV.read(vecSpan.data(), H5::PredType::NATIVE_DOUBLE);
        }
      }
    }

    // Decode locators and restore original names and locators
    std::vector<ELoc> tabloc;
    VectorInt tabnum;
    tabloc.reserve(static_cast<size_t>(ncol));
    tabnum.reserve(static_cast<size_t>(ncol));

    Id inum = 0, mult = 0;
    ELoc iloc;
    for (const auto& loc: locators)
    {
      if (locatorIdentify(loc, &iloc, &inum, &mult) != 0) return false;
      tabloc.push_back(iloc);
      tabnum.push_back(inum);
    }

    for (Id icol = 0; icol < ncol; ++icol)
    {
      const auto idx = static_cast<size_t>(icol);
      setName(fromUID(icol), names[idx]);
      setLocator(fromUID(icol), tabloc[idx], tabnum[idx]);
    }

    return true;
  }
#endif

  void Db::_loadData(
    const ELoadBy& order,
    bool flagAddSampleRank,
    const VectorDouble& tab)
  {
    // Preliminary check

    if (getNColumn() <= 0) return;
    Id jcol = 0;

    // Add the Sample "rank" variable (optional)
    if (flagAddSampleRank)
    {
      for (Id iech = 0; iech < getNSample(); iech++)
        setValue(jcol, iech, iech + 1);
      setName(fromUID(jcol), "rank");
      jcol++;
    }

    // Add the input array 'tab' (if provided)

    if (tab.empty()) return;
    Id ntab = (flagAddSampleRank) ? getNColumn() - 1 : getNColumn();
    Id nsample = getNSample();
    Id ecr = 0;
    for (Id icol = 0; icol < ntab; icol++)
    {
      auto colid = ColID(jcol);
      for (Id iech = 0; iech < nsample; iech++, ecr++)
      {
        if (order == ELoadBy::SAMPLE)
          setValue(colid, iech, tab[icol + ntab * iech]);
        else
          setValue(colid, iech, tab[icol * nsample + iech]);
      }
      jcol++;
    }
  }

  bool
    Db::_isCountValid(const VectorInt& iuids, bool flagOne, bool verbose) const
  {
    if (iuids.empty() && flagOne)
    {
      if (verbose) messerr("No variable name corresponding to your criterion");
      return false;
    }
    if (iuids.size() > 1 && flagOne)
    {
      if (verbose)
      {
        messerr("You wanted to designate a SINGLE variable.");
        messerr("There are several variables matching your criterion:");
        for (size_t i = 0; i < iuids.size(); i++)
          messerr("- %s", getName(fromUID(iuids[i])).c_str());
      }
      return false;
    }
    return true;
  }

  /**
   * Returns the Number of different facies (labelling starts at 1)
   * The facies variable must be locatorized as ELoc::Z and be unique
   */
  Id Db::getNFacies(void) const
  {
    if (getNLoc(ELoc::Z) != 1)
    {
      messerr(
        "This function requires the number of variables (%d) to be "
        "equal to 1",
        getNLoc(ELoc::Z));
      return ITEST;
    }
    auto nech = getNSample();

    // Find the number of Facies (labelled starting from 1)

    Id nfac = 0;
    for (Id iech = 0; iech < nech; iech++)
    {
      if (!isActiveAndDefined(iech, 0)) continue;
      Id ifac = static_cast<Id>(getValue(RoleID(ERole::Z, 0), iech));
      if (ifac <= 0) continue;
      if (ifac > nfac) nfac = ifac;
    }
    return nfac;
  }

  /**
   * Returns the Number of different elements for a given Locator
   */
  Id Db::getNOccurence(const ELoc& locatorType) const
  {
    if (getNLoc(locatorType) != 1)
    {
      messerr(
        "This function requires the number of locators (%d) to be "
        "equal to 1",
        getNLoc(locatorType));
      return 0;
    }
    auto nech = getNSample();

    // Find the number of Occurrences

    Id noccurence = 0;
    for (Id iech = 0; iech < nech; iech++)
    {
      if (!isActive(iech)) continue;
      Id ioccurence =
        static_cast<Id>(getValue(RoleID(toERole(locatorType), 0), iech));
      if (ioccurence > noccurence) noccurence = ioccurence;
    }
    return noccurence;
  }

  VectorBool Db::getActiveArray() const
  {
    auto nech = getNSample();
    VectorBool status(nech);
    for (Id iech = 0; iech < nech; iech++) status[iech] = isActive(iech);
    return status;
  }

  VectorBool Db::getActiveAndDefinedArray(Id item) const
  {
    auto nech = getNSample();
    VectorBool status(nech);
    for (Id iech = 0; iech < nech; iech++)
    {
      status[iech] =
        isActive(iech) && !FFFF(getValue(RoleID(ERole::Z, item), iech));
    }
    return status;
  }

  /****************************************************************************/
  /*!
  **  Return the vector of ordered samples by increasing coordinate along X
  **
  ** \return    Array containing the increasing order
  **
  ** \remarks  The returned array must be desallocated
  **
  *****************************************************************************/
  VectorInt Db::getSortArray() const
  {
    VectorInt rindex;
    VectorDouble xval;

    /* Initializations */

    auto nech = getNSample();

    /* Core allocation */

    xval.resize(nech);
    rindex.resize(nech);

    /* Load the arrays */

    for (Id iech = 0; iech < nech; iech++)
    {
      rindex[iech] = iech;
      xval[iech] = getCoordinate(iech, 0);
    }

    /* Sorting */

    VH::arrangeInPlace(0, rindex, xval, true, nech);

    return (rindex);
  }

  /****************************************************************************/
  /*!
   **  Calculates the cosine of the angle between a reference direction
   **  and the increment between two points in the same Db
   **
   ** \return  Cosine of the angle
   **
   ** \param[in]  iech1  Index of the first sample
   ** \param[in]  iech2  Index of the second sample
   ** \param[in]  codir  Direction coefficient
   **
   *****************************************************************************/
  double Db::getCosineToDirection(Id iech1, Id iech2, const VectorDouble& codir)
    const
  {
    double cosdir = 0.;
    double dn1 = 0.;
    double dn2 = 0.;
    for (Id idim = 0; idim < getNDim(); idim++)
    {
      double delta = getIncrement1D(iech1, iech2, idim);
      if (FFFF(delta)) return TEST;
      cosdir += delta * codir[idim];
      dn1 += delta * delta;
      dn2 += codir[idim] * codir[idim];
    }
    double prod = dn1 * dn2;
    if (prod <= 0.) return (1.);
    return (cosdir / sqrt(prod));
  }

  /**
   * Sampling an input Db to create the output Db by selecting a subset of
   * samples
   *
   * @param dbin       Pointer to the input Db
   * @param proportion Proportion of samples to be retained
   * @param number     Number of samples to be retained
   * @param names      Vector of Names to be copied (empty: all names)
   * @param seed       Seed used for the random number generator
   * @param verbose    Verbose flag
   * @param flagAddSampleRank true if the sample "rank" variable must be generated
   *
   * @remark A possible selection in 'dbin' will not be taken into account
   * @remark You can use either 'proportion' or 'number'
   */
  Id Db::resetSamplingDb(
    const Db* dbin,
    double proportion,
    Id number,
    const VectorString& names,
    Id seed,
    bool verbose,
    bool flagAddSampleRank)
  {
    if (proportion <= 0. && number <= 0)
    {
      messerr("You must specify either 'proportion' or 'number'");
      return 1;
    }
    _clear();

    // Creating the vector of selected samples

    Id nfrom = dbin->getNSample();
    VectorInt ranks = VH::sampleRanks(nfrom, proportion, number, seed);
    auto nech = static_cast<Id>(ranks.size());
    if (verbose)
      message(
        "From %d samples, the extraction concerns %d samples\n", nfrom, nech);

    // Creating the vector of variables

    VectorString namloc = names;
    if (namloc.empty()) namloc = dbin->getAllNames();
    auto ncol = static_cast<Id>(namloc.size());
    if (flagAddSampleRank) ncol++;

    // Create the (empty) architecture

    resetDims(ncol, nech);

    if (flagAddSampleRank) _createRank(0);

    // Define the variables and the Locators

    _defineVariableAndLocators(
      dbin, namloc, static_cast<Id>(flagAddSampleRank));

    // Load samples

    _loadValues(dbin, namloc, ranks, static_cast<Id>(flagAddSampleRank));

    return 0;
  }

  /**
   * Define the Name and Locator of the variables, coming from the list of
   * variables contained in 'dbin' whose names are contained in 'names'.
   * @param dbin Input Db
   * @param names List of variables to be copied
   * @param shift Shift when storing the first attribute
   */
  void Db::_defineVariableAndLocators(
    const Db* dbin,
    const VectorString& names,
    Id shift)
  {
    ELoc locatorType;
    Id locatorIndex;
    Id mult;
    for (Id icol = 0, ncol = static_cast<Id>(names.size()); icol < ncol; icol++)
    {
      setName(fromUID(icol + shift), names[icol]);
      if (dbin->getLocator(names[icol], &locatorType, &locatorIndex, &mult))
        setLocator(names[icol], locatorType, locatorIndex);
    }
  }

  /**
   * Load values of the variables 'names' of 'dbin' into the current Db
   * This copy is restricted to only active samples of 'dbin' (given by
   * 'ranks')
   * @param db    Input Db
   * @param names List of variables to be copied
   * @param ranks Vector of ranks of the samples to be copied
   * @param shift Shift when storing the first vector of attributes
   */
  void Db::_loadValues(
    const Db* db,
    const VectorString& names,
    const VectorInt& ranks,
    Id shift)
  {
    auto nech = getNSamples();
    VectorDouble values(nech);
    for (Id icol = 0, ncol = static_cast<Id>(names.size()); icol < ncol; icol++)
    {
      Id jcol = db->getColumnIndex(names[icol]);
      for (Id iech = 0; iech < nech; iech++)
        values[iech] = db->getValue(jcol, ranks[iech]);
      setColumn(icol + shift, values);
    }
  }

  /**
   * @brief Copy in 'this' the contents of 'dbin' while:
   * - reducing the list of variables
   * - reducing the count of samples
   * - restricting to the isotopic sub dataset
   *
   * @param dbin Input Db
   * @param names List of saved variable names
   * @param ranks List of saved samples
   * @param flagIsotopic When True, restrict copy to isotropic samples
   * @param verbose Verbose flag
   * @return Id
   */
  Id Db::resetReduce(
    const Db* dbin,
    const VectorString& names,
    const VectorInt& ranks,
    bool flagIsotopic,
    bool verbose)
  {
    // Creating the vector of variables
    VectorString namloc = names;
    if (namloc.empty()) namloc = dbin->getAllNames();

    // Creating the vector of selected samples
    VectorInt ranksel = ranks;
    if (ranksel.empty())
    {
      if (dbin->hasLocator(ELoc::SEL))
        dbin->getSampleRanksPerVariable(ranksel);
      else
        ranksel = VH::sequence(dbin->getNSample());
    }

    // Restrict to the isotopic sub dataset (optional)

    if (flagIsotopic)
    {
      VectorInt rankInit = ranksel;
      ranksel.clear();
      for (Id jech = 0, ninter = static_cast<Id>(rankInit.size());
           jech < ninter; jech++)
      {
        Id iech = rankInit[jech];
        bool keep = true;
        for (Id ivar = 0, nvar = static_cast<Id>(namloc.size());
             ivar < nvar && keep; ivar++)
        {
          if (FFFF(dbin->getValue(namloc[ivar], iech))) keep = false;
        }
        if (keep) ranksel.push_back(iech);
      }
    }
    auto nech = static_cast<Id>(ranksel.size());
    bool flagMask = (nech != dbin->getNSample());
    if (verbose)
      message(
        "From %d samples, the extraction concerns %d samples\n",
        dbin->getNSample(), nech);

    // Create the (empty) architecture
    auto ncol = static_cast<Id>(namloc.size());
    resetDims(ncol, nech);

    // Define the variables and the Locators

    _defineVariableAndLocators(dbin, namloc);

    // Load samples

    _loadValues(dbin, namloc, ranksel);

    // When the number of coordinates is 0 and if the input Db is a grid,
    // Create the coordinates before running the reduction.
    // Otherwise, the resulting Db (which is a 'point' Db) will have no
    // coordinate the coordinates are added before reduction

    if (getNLoc(ELoc::X) <= 0)
    {
      // Extract vector of coordinates from input 'Db' (converted into 'DbGrid')
      const auto* dbgrid = dynamic_cast<const DbGrid*>(dbin);
      if (dbgrid != nullptr)
      {
        Id ndim = dbin->getNDim();
        VectorVectorDouble coors = dbgrid->getAllCoordinates();
        namloc = generateMultipleNames("Coor", ndim);

        // Save the coordinates in the output file (after possible sample
        // selection)
        for (Id idim = 0; idim < ndim; idim++)
        {
          if (flagMask)
          {
            VectorDouble coor = VH::compress(coors[idim], ranksel);
            (void)addOneColumn(namloc[idim], 0., coor, ERole::X, idim);
          }
          else
          {
            (void)addOneColumn(namloc[idim], 0., coors[idim], ERole::X, idim);
          }
        }
      }
    }
    return 0;
  }

  Id Db::resetFromGridRandomized(
    const DbGrid* dbin,
    double randperc,
    bool flagAddSampleRank)
  {
    // Creating the vector of selected samples

    auto nech = dbin->getNSample();
    VectorInt ranks = VH::sequence(nech);

    // Creating the vector of variables

    VectorString namloc = dbin->getAllNames();
    auto ncol = static_cast<Id>(namloc.size());
    if (flagAddSampleRank) ncol++;

    resetDims(ncol, nech);

    if (flagAddSampleRank) _createRank(0);

    // Define the variables and the Locators

    _defineVariableAndLocators(
      dbin, namloc, static_cast<Id>(flagAddSampleRank));

    // Load samples

    _loadValues(dbin, namloc, ranks, static_cast<Id>(flagAddSampleRank));

    // Perturbate the coordinates

    double perc = 0.5 * randperc / 100;
    for (Id idim = 0; idim < getNDim(); idim++)
    {
      double dx = dbin->getDX(idim);
      for (Id iech = 0; iech < dbin->getNSample(); iech++)
      {
        double coor = getCoordinate(iech, idim);
        coor += dx * law_uniform(-perc, perc);
        setCoordinate(iech, idim, coor);
      }
    }

    return 0;
  }

  /*****************************************************************************/
  /*!
   **  Create a new Data Base with points generated at random
   **
   ** \return  Pointer for the new Db structure
   **
   ** \param[in]  nech        Expected number of samples
   ** \param[in]  dbgrid      Descriptor of the Db grid parameters
   ** \param[in]  seed        Seed for the random number generator
   ** \param[in]  flag_exact  True if the number of samples must not be drawn
   ** \param[in]  flag_repulsion True if repulsion is processed
   ** \param[in]  range       Repulsion range
   ** \param[in]  beta        Bending coefficient
   ** \param[in]  flagAddSampleRank true if the Sample "rank" variable must be generated
   **
   *****************************************************************************/
  Db* Db::createFromDbGrid(
    Id nech,
    DbGrid* dbgrid,
    Id seed,
    bool flag_exact,
    bool flag_repulsion,
    double range,
    double beta,
    bool flagAddSampleRank)
  {
    Db* db = db_point_init(
      nech, VectorDouble(), VectorDouble(), dbgrid, flag_exact, flag_repulsion,
      range, beta, 0., seed, flagAddSampleRank);
    return db;
  }

  Db* Db::createFromGridRandomized(
    DbGrid* dbgrid,
    double randperc,
    bool flagAddSampleRank)
  {
    Db* db = new Db;
    if (db->resetFromGridRandomized(dbgrid, randperc, flagAddSampleRank) != 0)
    {
      messerr("Error when creating Db from Randomized Grid");
      delete db;
      return nullptr;
    }
    return db;
  }

  const Db* Db::coverSeveralDbs(const Db* db1, const Db* db2, bool* isBuilt)
  {
    *isBuilt = false;
    Id ndef = 0;
    if (db1 != nullptr) ndef++;
    if (db2 != nullptr) ndef++;
    if (ndef == 0)
    {
      messerr("One of the Dbs must be defined at least");
      return nullptr;
    }

    if (ndef == 1)
    {
      // One of the two files is defined only
      if (db1 == nullptr) return db2;
      if (db2 == nullptr) return db1;
    }

    // Check that the two Dbs share the same space dimensions
    if (db1->getNDim() != db2->getNDim())
    {
      messerr("Both Dbs should share the same space dimension");
      return nullptr;
    }
    Id ndim = db1->getNDim();

    // If the two Dbs are provided and create a new Db (with no rotation)
    // covering both Dbs
    VectorVectorDouble ext1 = db1->getExtremas();
    VectorVectorDouble ext2 = db2->getExtremas();
    VectorDouble ext(ndim);
    VectorDouble dx(ndim);
    VectorDouble x0(ndim);
    VectorInt nx(ndim, 2);
    for (Id idim = 0; idim < ndim; idim++)
    {
      ext[0] = MIN(ext1[idim][0], ext2[idim][0]);
      ext[1] = MAX(ext1[idim][1], ext2[idim][1]);
      dx[idim] = ext[1] - ext[0];
      x0[idim] = ext[0];
    }

    // Create the new Db
    DbGrid* db = DbGrid::create(nx, dx, x0);
    *isBuilt = true;
    return db;
  }

  /**
   * Combine 'sel' input argument with an already existing selection (if any)
   * @param sel Input selection (only 0 and 1)
   * @param combine Type of combination: "set", "not", "or", "and", "xor", "notand", "notor"
   * @remark Argument 'sel' may be modified by this procedure
   */
  void Db::_combineSelection(VectorDouble& sel, const String& combine) const
  {
    Id nech = static_cast<Id>(sel.size());
    if (nech <= 0) return;

    if (combine == "set")
    {
      return;
    }

    if (combine == "not")
    {
      for (Id iech = 0; iech < nech; iech++) sel[iech] = 1. - sel[iech];
      return;
    }

    // Read an already existing selection
    VectorDouble oldsel = getColumn(ERole::SEL);
    if (oldsel.empty()) return;

    if (combine == "or")
    {
      for (Id iech = 0; iech < nech; iech++)
        sel[iech] = sel[iech] || oldsel[iech];
      return;
    }
    if (combine == "and")
    {
      for (Id iech = 0; iech < nech; iech++)
        sel[iech] = sel[iech] && oldsel[iech];
      return;
    }
    if (combine == "xor")
    {
      for (Id iech = 0; iech < nech; iech++)
        sel[iech] = !isEqual(sel[iech], oldsel[iech]);
      return;
    }
    if (combine == "notor")
    {
      for (Id iech = 0; iech < nech; iech++)
        sel[iech] = (1. - sel[iech]) || oldsel[iech];
      return;
    }
    if (combine == "notand")
    {
      for (Id iech = 0; iech < nech; iech++)
        sel[iech] = (1. - sel[iech]) && oldsel[iech];
      return;
    }

    // The 'combine' argument is not valid

    messerr(
      "Error in 'combine' argument. It should be one of the following ones:");
    messerr(
      "('sel' is the current selection and 'oldsel' the already "
      "existing one)");
    messerr("'set': Do not combine with previous selection");
    messerr("'not': sel = 1 - sel");
    messerr("'or' : sel = sel || oldsel");
    messerr("'and': sel = sel && oldsel");
    messerr("'xor': sel = sel != oldsel");
    messerr("'notor': sel = (1 - sel) || oldsel");
    messerr("'notand': sel = (1 - sel) && oldsel");
  }

  Db* Db::create()
  {
    return new Db();
  }

  Db* Db::createFromSamples(
    Id nech,
    const ELoadBy& order,
    const VectorDouble& tab,
    const VectorString& names,
    const VectorString& locatorNames,
    bool flagAddSampleRank)
  {
    Db* db = new Db;
    if (db->resetFromSamples(
          nech, order, tab, names, locatorNames, flagAddSampleRank)
        != 0)
    {
      messerr("Error when creating Db from Samples");
      delete db;
      return nullptr;
    }
    return db;
  }

  Db* Db::createFromCSV(
    const String& filename,
    const CSVformat& csv,
    bool verbose,
    Id ncol_max,
    Id nrow_max,
    bool flagAddSampleRank)
  {
    Db* db = new Db;
    if (db->resetFromCSV(
          filename, verbose, csv, ncol_max, nrow_max, flagAddSampleRank)
        != 0)
    {
      messerr("Error when creating Db from Grid");
      delete db;
      return nullptr;
    }
    return db;
  }

  Db* Db::createFromBox(
    Id nech,
    const VectorDouble& coormin,
    const VectorDouble& coormax,
    Id seed,
    bool flag_exact,
    bool flag_repulsion,
    double range,
    double beta,
    double extend,
    bool flagAddSampleRank)
  {
    Db* db = db_point_init(
      nech, coormin, coormax, nullptr, flag_exact, flag_repulsion, range, beta,
      extend, seed, flagAddSampleRank);
    return db;
  }

  Db* Db::createFromOnePoint(const VectorDouble& tab, bool flagAddSampleRank)
  {
    Db* db = new Db;
    if (db->resetFromOnePoint(tab, flagAddSampleRank) != 0)
    {
      messerr("Error when creating Db from One Point");
      delete db;
      return nullptr;
    }
    return db;
  }

  Db* Db::createSamplingDb(
    const Db* dbin,
    double proportion,
    Id number,
    const VectorString& names,
    Id seed,
    bool verbose,
    bool flagAddSampleRank)
  {
    Db* db = new Db;
    if (db->resetSamplingDb(
          dbin, proportion, number, names, seed, verbose, flagAddSampleRank)
        != 0)
    {
      messerr("Error when clearing Db by Sampling another Db");
      delete db;
      return nullptr;
    }
    return db;
  }

  Db* Db::createReduce(
    const Db* dbin,
    const VectorString& names,
    const VectorInt& ranks,
    bool flagIsotopic,
    bool verbose)
  {
    Db* db = new Db;
    if (db->resetReduce(dbin, names, ranks, flagIsotopic, verbose) != 0)
    {
      db = dbin->clone();
    }
    return db;
  }

  bool Db::areSame(
    const String& name1,
    const String& name2,
    double eps,
    bool useSel,
    bool verbose,
    Id version1,
    Id version2) const
  {
    // Initialization
    Id ndiff = 0;
    VectorDouble tab1 = getColumn({name1, version1}, useSel, true);
    VectorDouble tab2 = getColumn({name2, version2}, useSel, true);
    if (tab1.empty() || tab2.empty()) return true;

    // Checking if the two coluns are equal (up to the tolerance 'eps')
    Id nech = static_cast<Id>(tab1.size());
    for (Id iech = 0; iech < nech; iech++)
    {
      Id ntest = 0;
      if (FFFF(tab1[iech])) ntest++;
      if (FFFF(tab2[iech])) ntest++;
      if (ntest == 1) return false;
      if (ntest == 2) continue;
      double dist = tab1[iech] - tab2[iech];
      if (ABS(dist) > eps)
      {
        ndiff++;
        if (verbose)
          message(
            "Sample #%d: V1=%lf V2=%lf\n", iech + 1, tab1[iech], tab2[iech]);
      }
    }

    // Summary of the results
    String name1loc = getName({name1, version1}, true);
    String name2loc = getName({name2, version2}, true);
    if (ndiff > 0)
      message(
        "Differences between %s and %s (eps = %lf) = %d / %d\n",
        name1loc.c_str(), name2loc.c_str(), eps, ndiff, nech);
    else
      message(
        "Variables %s and %s are similar (eps=%lf)\n", name1loc.c_str(),
        name2loc.c_str(), eps);
    return (ndiff > 0);
  }

  /**
   * Find the occurrence of a given range of values for a given variable
   *
   * @param name     Name of the Target variable
   * @param interval Interval definition
   * @param belowRow If specified, search must be performed below this row
   * @param aboveRow If specified, search must be performed above this row
   * @return
   */
  VectorInt Db::filter(
    const String& name,
    const Interval& interval,
    Id belowRow,
    Id aboveRow) const
  {
    VectorInt rows;

    VectorDouble tab = getColumn(name, false);
    if (tab.empty()) return rows;

    Id rankFrom = 0;
    if (!isNA(belowRow)) rankFrom = belowRow;
    auto rankTo = getNSample() - 1;
    if (!isNA(aboveRow)) rankTo = aboveRow;

    for (Id irow = rankFrom; irow <= rankTo; irow++)
    {
      if (interval.isInside(tab[irow])) rows.push_back(irow);
    }
    return rows;
  }

  VectorInt Db::shrinkToValidRows(const VectorInt& rows) const
  {
    if (rows.empty()) return rows;

    auto nech = getNSamples();
    VectorInt new_rows;
    for (Id i = 0; i < static_cast<Id>(rows.size()); i++)
    {
      if (rows[i] >= 0 && rows[i] < nech) new_rows.push_back(rows[i]);
    }
    return new_rows;
  }

  VectorInt Db::shrinkToValidCols(const VectorInt& cols) const
  {
    if (cols.empty()) return cols;

    VectorInt new_cols;
    for (Id i = 0; i < static_cast<Id>(cols.size()); i++)
    {
      if (cols[i] >= 0 && cols[i] < getNColumn()) new_cols.push_back(cols[i]);
    }
    return new_cols;
  }

  /**
   * Creating a new Db loaded with random values
   * @param ndat Number of samples
   * @param ndim Dimension of the space
   * @param nvar Number of variables
   * @param nfex Number of external drift functions
   * @param ncode Number of codes (no code when 0)
   * @param varmax Maximum value for the measurement error
   * @param selRatio Percentage of samples that must be masked off (between 0 and 1)
   * @param heteroRatio Vector of proportions of NA to be generated per
   * variable (is not taken into account if not dimensionned to 'nvar')
   * @param coormin Vector of minima of the rectangle containing data (0s if
   * not defined)
   * @param coormax Vector of maxima of the rectangle containing data (1s if
   * not defined)
   * @param seed Value for the Random Generator seed
   * @param flagAddSampleRank True if the sample "rank" variable must be generated
   * @return A pointer to the newly created Db
   *
   * @remarks
   * The coordinates are generated uniformly within [0,1]
   * The variance of measurement error is created only if 'varmax' is
   * positive. Then a field is created for each variable. this field is filled
   * with random values uniformly generated in [0, varmax] The external drift
   * values are generated according to Normal distribution.
   */
  Db* Db::createFillRandom(
    Id ndat,
    Id ndim,
    Id nvar,
    Id nfex,
    Id ncode,
    double varmax,
    double selRatio,
    const VectorDouble& heteroRatio,
    const VectorDouble& coormin,
    const VectorDouble& coormax,
    Id seed,
    bool flagAddSampleRank)
  {
    // Set the seed
    law_set_random_seed(seed);

    // Create the Db
    Db* db = Db::create();
    VectorDouble buffer;

    // Add the sample "rank" variable (optional)
    if (flagAddSampleRank) db->_addRank(ndat);

    // Generate the vector of coordinates
    VectorDouble coors;
    coors.reserve(ndim * ndat);
    for (Id idim = 0; idim < ndim; idim++)
    {
      double mini =
        (static_cast<Id>(coormin.size()) == ndim) ? coormin[idim] : 0.;
      double maxi =
        (static_cast<Id>(coormax.size()) == ndim) ? coormax[idim] : 1.;
      buffer = VH::simulateUniform(ndat, mini, maxi);
      coors.insert(coors.end(), buffer.begin(), buffer.end());
    }
    // In next statement, 'nechInit' must be provided as there is no possibility
    // to know the number of samples from the size of 'coors'
    db->addMultiColumns(
      {"x"}, 0., coors, ERole::X, 1, false, false, 1352, ndat);

    // Generate the Vectors of Variance of measurement error (optional)
    if (varmax > 0.)
    {
      VectorDouble varms;
      varms.reserve(nvar * ndat);
      for (Id ivar = 0; ivar < nvar; ivar++)
      {
        buffer = VH::simulateUniform(ndat, 0., varmax);
        varms.insert(varms.end(), buffer.begin(), buffer.end());
      }
      db->addMultiColumns({"v"}, 0., varms, ERole::V);
    }

    // Generate the External Drift functions (optional)
    if (nfex > 0)
    {
      VectorDouble fexs;
      fexs.reserve(nfex * ndat);
      for (Id ifex = 0; ifex < nfex; ifex++)
      {
        buffer = VH::simulateGaussian(ndat);
        fexs.insert(fexs.end(), buffer.begin(), buffer.end());
      }
      db->addMultiColumns({"f"}, 0., fexs, ERole::F);
    }

    // Generate the selection (optional)
    if (selRatio > 0)
    {
      VectorDouble sel(ndat);
      VectorDouble rnd = VH::simulateUniform(ndat);
      for (Id idat = 0; idat < ndat; idat++)
        sel[idat] = (rnd[idat] > selRatio) ? 1. : 0.;
      (void)db->addSelection("sel", sel);
    }

    // Generate the variables
    bool flag_hetero = (static_cast<Id>(heteroRatio.size()) == nvar);
    VectorDouble vars;
    vars.reserve(nvar * ndat);
    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      buffer = VH::simulateGaussian(ndat);
      if (flag_hetero)
      {
        VectorDouble rnd = VH::simulateUniform(ndat);
        for (Id idat = 0; idat < ndat; idat++)
          if (rnd[idat] <= heteroRatio[ivar]) buffer[idat] = TEST;
      }
      vars.insert(vars.end(), buffer.begin(), buffer.end());
    }
    db->addMultiColumns({"z"}, 0., vars, ERole::Z);

    // Generate the code (optional)
    if (ncode > 0)
    {
      VectorDouble codes = VH::simulateUniform(ndat);
      for (Id idat = 0; idat < ndat; idat++)
        codes[idat] = floor(ncode * codes[idat]);
      (void)db->addOneColumn("code", 0., codes, ERole::C);
    }

    return db;
  }

  Db* Db::createEmpty(
    Id ndat,
    Id ndim,
    Id nvar,
    Id nfex,
    Id ncode,
    bool flagVerr,
    bool flagSel,
    bool flagAddSampleRank)
  {
    // Create the Db
    Db* db = Db::create();

    // Add the sample "rank" variable (optional)
    if (flagAddSampleRank) db->_addRank(ndat);

    // Generate the vector of coordinates
    VectorDouble coors(ndat * ndim, 0.);
    // In next statement, 'nechInit' must be provided as there is no possibility
    // to know the number of samples from the size of 'coors'
    db->addMultiColumns(
      {"x"}, 0., coors, ERole::X, 1, false, false, 1352, ndat);

    // Generate the Vectors of Variance of measurement error (optional)
    if (flagVerr)
    {
      VectorDouble varms(nvar * ndat, 0.);
      db->addMultiColumns({"v"}, 0., varms, ERole::V);
    }

    // Generate the External Drift functions (optional)
    if (nfex > 0)
    {
      VectorDouble fexs(nfex * ndat, 0.);
      db->addMultiColumns({"f"}, 0., fexs, ERole::F);
    }

    // Generate the selection (optional)
    if (flagSel) db->addOneColumn("sel", 1.0, VectorDouble(), ERole::SEL);

    // Generate the variables
    VectorDouble vars(nvar * ndat, 0.);
    db->addMultiColumns({"z"}, 0., vars, ERole::Z);

    // Generate the code (optional)
    if (ncode > 0)
    {
      (void)db->addOneColumn("code", 0., VectorDouble(), ERole::C);
    }

    return db;
  }

  Table Db::printOneSample(
    Id iech,
    const VectorString& names,
    bool excludeCoordinates,
    bool skipTitle) const
  {
    Table table;
    VectorString allNames = names;
    if (allNames.empty()) allNames = getAllNames(excludeCoordinates);
    VectorString localNames = expandNameList(allNames);

    const Id nvar = static_cast<Id>(localNames.size());
    if (nvar <= 0) return table;
    if (!isSampleIndexValid(iech)) return table;

    table.reset(nvar, 1);
    table.setSkipDescription(true);
    if (!skipTitle)
      table.setTitle(
        "Sample " + std::to_string(iech + 1) + " / "
        + std::to_string(getNSample()));

    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      table.setRowName(ivar, localNames[ivar]);
      table.setValue(ivar, 0, getValue(localNames[ivar], iech));
    }
    return table;
  }

  void Db::copyByUID(Id iuidIn, Id iuidOut, Id versionIn, Id versionOut)
  {
    auto icolIn = getColumnIndex(fromUID(iuidIn));
    auto icolOut = getColumnIndex(fromUID(iuidOut));
    copyByCol(icolIn, icolOut, versionIn, versionOut);
  }

  void Db::copyByCol(Id icolIn, Id icolOut, Id versionIn, Id versionOut)
  {
    if (!isColIdxValid(icolIn)) return;
    if (!isColIdxValid(icolOut)) return;

    auto colIDOut = ColID(icolOut, versionOut);
    for (Id iech = 0, nech = getNSample(); iech < nech; iech++)
      _data.setValue(
        std::move(colIDOut), iech,
        *_data.getValue<double>({icolIn, versionIn}, iech));
  }

  void Db::copyByName(
    const String& nameIn,
    const String& nameOut,
    Id versionIn,
    Id versionOut)
  {
    auto icolIn = getColumnIndex(nameIn);
    auto icolOut = getColumnIndex(nameOut);
    copyByCol(icolIn, icolOut, versionIn, versionOut);
  }

  void Db::dumpGeometry(Id iech, Id jech) const
  {
    auto ndim = getNDim();
    // TODO[space]: Use default space
    SpacePoint P1(ndim);
    SpacePoint P2(ndim);
    getSampleAsSPInPlace(P1, iech);
    getSampleAsSPInPlace(P2, jech);

    message("Comparing samples #%d and #%d\n", iech, jech);

    double dist = P1.getDistance(P2);
    message("- Distance = %lf\n", dist);

    VectorDouble incr = P1.getIncrement(P2);
    printVector(incr, "- Increments = ", true, false);

    VectorDouble angles = GH::rotationFromIncrements(incr, true);
    printVector(angles, "- Angles (deg) = ", true, false);
  }

  /**
   * @brief Provide a table containing some statistics on some variables within the Db
   *
   * @param names Vector of variable names (empty: all variables)
   * @param opers Vector of statistical operations to perform
   * @return Table Output table
   *
   * @remarks This table can easily be printed using the display() facility
   */
  Table Db::getStatsAsTable(
    const VectorString& names,
    const std::vector<EStatOption>& opers) const
  {
    auto namesArg = names;
    if (namesArg.empty()) namesArg = getAllNames(false);
    VectorString namesLoc = expandNameList(namesArg);

    Table table = dbStatisticsMono(this, namesLoc, opers, false);
    return table;
  }

  Table Db::getCorrelationAsTable(const VectorString& names) const
  {
    auto namesArg = names;
    if (namesArg.empty()) namesArg = getAllNames(false);
    VectorString namesLoc = expandNameList(namesArg);

    Table table = dbStatisticsCorrel(this, namesLoc);
    return table;
  }

  Table Db::getStatsByCategoryAsTable(
    const String& name,
    const String& category,
    const std::vector<EStatOption>& opers,
    double eps)
  {
    // Read the contents of the variable 'category'
    VectorDouble tabCat = getColumn(category, true, true);

    // Find the list of unique categories
    VectorDouble uniqueCats = VH::unique(tabCat);

    // Define the table
    Id nrows = uniqueCats.count(1);
    Id ncols = opers.size();
    Table table(nrows, ncols);
    table.setSkipTitle(true);
    table.setSkipDescription(true);

    // Loop on the categories
    for (Id irow = 0; irow < nrows; irow++)
    {
      double catValue = uniqueCats[irow];
      if (isNA(catValue)) continue;

      // Create a selection based on the current category
      auto colid_sel = addSelectionByVariable(
        "catSel", category, catValue - eps, catValue + eps);

      // Get the statisics for the current category
      Table tabloc = getStatsAsTable({name}, opers);

      // Delete the selection
      deleteColumn(colid_sel);

      // Copy the Column Names
      if (irow == 0)
      {
        for (Id icol = 0; icol < ncols; icol++)
          table.setColumnName(icol, tabloc.getColumnName(icol));
      }

      // Copy the statistics
      table.setRow(irow, tabloc.getRow(0));

      // Change the Name of the row
      if (isNA(catValue))
        table.setRowName(irow, "Category: N/A");
      else
        table.setRowName(irow, "Category: " + std::to_string(catValue));
    }
    return table;
  }

  Table Db::getContentsAsTable(const VectorString& names, bool useSel) const
  {
    auto namesArg = names;
    if (namesArg.empty()) namesArg = getAllNames(false);
    VectorString namesLoc = expandNameList(namesArg);

    // Define the table
    Id nrows = getNSample(useSel);
    Id ncols = namesLoc.size();
    Id ncoltot = 0;
    for (Id icol = 0; icol < ncols; icol++)
      ncoltot += getNVersions(namesLoc[icol]);
    Table table(nrows, ncoltot);
    table.setSkipTitle(true);
    table.setSkipDescription(true);

    // Loop on the variables
    for (Id icol = 0, ecr = 0; icol < ncols; icol++)
    {
      auto nversion = getNVersions(icol);
      for (Id version = 0; version < nversion; version++, ecr++)
      {
        auto colid = ColID(namesLoc[icol], version);
        table.setColumnName(ecr, getName(colid, true));
        VectorDouble tabloc = getColumn(colid, true, useSel);
        table.setColumn(ecr, tabloc);
      }
    }
    return table;
  }

  /**
   * Return the name of Locator
   * @param locatorType    Type of the Locator
   * @param locatorIndex   Index of the locator (<0 for the keyword only)
   * @return
   */
  String getLocatorName(const ELoc& locatorType, Id locatorIndex)
  {
    const RoleID roleID = RoleID(toERole(locatorType), locatorIndex);
    return roleID.getName();
  }

  /**
   * Given a locator string, extract its characteristics
   * @param string     Locator string
   * @param ret_locatorType  Resulting Locator type
   * @param ret_locatorIndex Resulting Locator Index
   * @param ret_mult   Resulting Locator multiplicity (1: unique; 0: multiple)
   * @return Error code
   */
  Id locatorIdentify(
    const String& string,
    ELoc* ret_locatorType,
    Id* ret_locatorIndex,
    Id* ret_mult)
  {
    auto roleID = RoleID::createFromName(string);
    if (!roleID) return 1;

    *ret_locatorType = toELoc(roleID->getRole());
    *ret_locatorIndex = roleID->getIndex();
    *ret_mult = roleID->isUnique() ? 1 : 0;

    return 0;
  }

} // namespace gstlrn
