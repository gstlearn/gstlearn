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

#include "Basic/ASerializable.hpp"
#include "Basic/AStringable.hpp"
#include "Basic/CSVformat.hpp"
#include "Basic/ICloneable.hpp"
#include "Basic/Limits.hpp"
#include "Basic/NamingConvention.hpp"
#include "DataBase/ColID.hpp"
#include "DataBase/DbData.hpp"
#include "Enum/ELoadBy.hpp"
#include "Enum/EStatOption.hpp"
#include "Matrix/MatrixDense.hpp"
#include "Matrix/Table.hpp"
#include "Space/ASpace.hpp"
#include "gstlearn_export.hpp"

namespace gstlrn
{
  class ASpace;
  class DbGrid;
  class Interval;
  class SpacePoint;
  class SpaceTarget;
  class ModelGeneric;

  /**
   * \brief
   * Class containing the Data Information.
   *
   * This Data Set benefits from the comparison to an Excel spread sheet:
   * it can be considered as a Data Frame with a number of rows and a number of columns.
   * The columns will correspond to **variables** and the rows to **samples**.
   *
   * Notes:
   * - For short, this Data Base organization is referred to as **Db**,
   * - At any time, variables can be added, renamed or deleted,
   * The data frame is necessarily completely filled with values: therefore, a specific value
   * stands for a missing value (printed as **NA**);
   *
   * Moreover each variable may be assigned a *role* (or functionality) in the rest of a script:
   * for example, a variable can serve as a coordinate (ERole::X) or a target variable (ERole::Z).
   * The roles can be viewed in the following list (see ERole.hpp).
   * Note that a variable which does not play any role in particular may be assigned to an idle
   * role (ERole::NA);
   * This Role may be modified or cancelled (by the user) at any time.
   *
   * There are two status for these Roles: **unique** or **multiple**.
   *
   * *Unique*. Only one variable can be assigned this unique Role: this is the
   * case for the selection (*SEL*) as there may be only one current selection activated at a time.
   *
   * *Multiple*. Several variable may be assigned the same Role: this is the case for the
   * coordinates (*X*). In that case, the Role name is followed by its rank (1-based).
   * Then the first coordinate will correspond to the Role *X1*, the second coordinate to *X2*, ...
   * Note that:
   * - for a given Role name, the ranks are always consecutive between 1 and N (if it
   * happens that you delete X3, the Role X4 is automatically modified into X3, X5 into X4, and
   * so on up to X{N} into X{N-1}.
   * - there is no limitation in the number of ranks for a given Role name
   * - Roles are defined using a 0-based convention in the code, but they are **printed**
   *   using a 1-based convention (for example, the first coordinate is printed x1, but its index is 0 in the code.).
   * The regroupment of the Role name and the Role rank is called a *RoleID* (see RoleID.hpp).
   *
   * Each variable (or column) can be designated:
   * - by its name (unique in the Data Base) or
   * - by its Role (name and rank) or
   * - by its column index (0-based): this designation mode is dangerous (and not recommended) as the index may change over time.
   *
   * All methods used for Column Management always start with a systematic first argument:
   * - a ColID structure (see ColID.hpp) when the method addresses a single column, or
   * - a multID structure (see MultID.hpp) when the method addresses several columns.
   * Both structures are very versatile as they can be specified using:
   * - by Column name
   * - by RoleID
   * - by Column index
   */
  class GSTLEARN_EXPORT Db: public AStringable,
                            public ASerializable,
                            public ICloneable
  {
  public:
    Db();
    Db(const Db& r) = default;
    Db& operator=(const Db& r) = default;
    Db(Db&& r) = default;
    Db& operator=(Db&& r) = default;
    ~Db() override = default;

  public:
    /// Has a specific implementation in the Target language
    DECLARE_TOTL;

    /// ICloneable interface
    IMPLEMENT_CLONING(Db)

    /// AStringable Interface
    String toString(const AStringFormat* strfmt = nullptr) const override;

    /// ASerializable interface
    String getNFName() const override { return "Db"; }
#ifdef HDF5
    bool deserializeH5(H5::Group& grp) override;
    bool serializeH5(H5::Group& grp) const override;
#endif

    /// Interface for Db
    virtual bool isGrid() const { return false; }

    virtual bool isLine() const { return false; }

    virtual bool isMesh() const { return false; }

    virtual double
      getCoordinate(Id iech, Id idim, bool flag_rotate = true) const;

    virtual void getCoordinatesInPlace(
      VectorDouble& coor,
      Id iech,
      bool flag_rotate = true) const;

    virtual double getUnit(Id idim = 0) const;

    virtual Id getNDim() const;

    virtual Id getNSamples() const { return _nsamples; };

    virtual bool mayChangeSampleNumber() const { return true; }

    virtual void
      resetDims(Id ncol, Id nech, const VectorInt& nversions = VectorInt());

    virtual bool isConsistent() const { return true; };

    /**
     * \defgroup DB Data Base
     *
     **/

    /** @addtogroup DB_Reset Reset the contents of an already existing Db
     * \ingroup DB
     *
     * All methods enabling to Reset the contents of an already existing Db.
     *
     * They clean the initial contents and replace it by the new one.
     *  @{
     */
    Id resetFromSamples(
      Id nech,
      const ELoadBy& order = ELoadBy::fromKey("SAMPLE"),
      const VectorDouble& tab = VectorDouble(),
      const VectorString& names = VectorString(),
      const VectorString& locatorNames = VectorString(),
      bool flagAddSampleRank = true);
    Id resetFromCSV(
      const String& filename,
      bool verbose,
      const CSVformat& csvfmt,
      Id ncol_max = -1,
      Id nrow_max = -1,
      bool flagAddSampleRank = true);
    Id resetFromBox(
      Id nech,
      const VectorDouble& coormin,
      const VectorDouble& coormax,
      Id ndim = 2,
      double extend = 0.,
      Id seed = 321415,
      bool flagAddSampleRank = true);
    Id resetFromOnePoint(
      const VectorDouble& tab = VectorDouble(),
      bool flagAddSampleRank = true);
    Id resetSamplingDb(
      const Db* dbin,
      double proportion = 0,
      Id number = 0,
      const VectorString& names = VectorString(),
      Id seed = 23241,
      bool verbose = false,
      bool flagAddSampleRank = true);
    Id resetReduce(
      const Db* dbin,
      const VectorString& names = VectorString(),
      const VectorInt& ranks = VectorInt(),
      bool flagIsotopic = false,
      bool verbose = false);
    Id resetFromGridRandomized(
      const DbGrid* dbin,
      double randperc = 0.,
      bool flagAddSampleRank = true);
    /**@}*/

    /** @addtogroup DB_Creators Creating a Db structure
     * \ingroup DB
     *
     * All methods enabling to Create a new Db in various conditions.
     *
     * They all return a pointer to the newly created Db structure.
     *  @{
     */
    static Db* create();
    static Db* createFromNF(const String& NFFilename, bool verbose = true);
    static Db* createFromSamples(
      Id nech,
      const ELoadBy& order = ELoadBy::fromKey("SAMPLE"),
      const VectorDouble& tab = VectorDouble(),
      const VectorString& names = VectorString(),
      const VectorString& locatorNames = VectorString(),
      bool flagAddSampleRank = true);
    static Db* createFromCSV(
      const String& filename,
      const CSVformat& csv = CSVformat(),
      bool verbose = false,
      Id ncol_max = -1,
      Id nrow_max = -1,
      bool flagAddSampleRank = true);
    static Db* createFromBox(
      Id nech,
      const VectorDouble& coormin,
      const VectorDouble& coormax,
      Id seed = 43241,
      bool flag_exact = true,
      bool flag_repulsion = false,
      double range = 0.,
      double beta = 0.,
      double extend = 0.,
      bool flagAddSampleRank = true);
    static Db* createFromOnePoint(
      const VectorDouble& tab = VectorDouble(),
      bool flagAddSampleRank = true);
    static Db* createSamplingDb(
      const Db* dbin,
      double proportion = 0.,
      Id number = 0,
      const VectorString& names = VectorString(),
      Id seed = 23241,
      bool verbose = false,
      bool flagAddSampleRank = true);
    static Db* createFromDbGrid(
      Id nech,
      DbGrid* dbgrid,
      Id seed = 432423,
      bool flag_exact = true,
      bool flag_repulsion = false,
      double range = 0.,
      double beta = 0.,
      bool flagAddSampleRank = true);
    static Db* createReduce(
      const Db* dbin,
      const VectorString& names = VectorString(),
      const VectorInt& ranks = VectorInt(),
      bool flagIsotopic = false,
      bool verbose = false);
    static Db* createFillRandom(
      Id ndat = 10,
      Id ndim = 2,
      Id nvar = 1,
      Id nfex = 0,
      Id ncode = 0,
      double varmax = 0.,
      double selRatio = 0.,
      const VectorDouble& heteroRatio = VectorDouble(),
      const VectorDouble& coormin = VectorDouble(),
      const VectorDouble& coormax = VectorDouble(),
      Id seed = 124234,
      bool flagAddSampleRank = true);
    static Db* createEmpty(
      Id ndat,
      Id ndim = 2,
      Id nvar = 1,
      Id nfex = 0,
      Id ncode = 0,
      bool flagVerr = false,
      bool flagSel = false,
      bool flagAddSampleRank = true);
    static Db* createFromGridRandomized(
      DbGrid* dbgrid,
      double randperc = 0.,
      bool flagAddSampleRank = true);

    virtual void initThread() const {}

    /**@}*/

    /**
     * @brief Convert a unique identifier to a ColID.
     *
     * @param iuid Target UID number
     * @param version Target version number (default is 0)
     * @return ColID Returned ColID structure
     *
     * @remark This function is a temporary version to allow the soft transition for
     * all methods of Db such as getXXXByUID() ou setXXXByUID().
     */
    ColID fromUID(Id iuid, Id version = 0) const
    {
      return _data.fromUID(iuid, version);
    }

    MultID fromUIDs(const VectorInt& iuids) const
    {
      return _data.fromUIDs(iuids);
    }

    static ColID buildColIDForSim(
      const ELoc& locatorType,
      Id isimu,
      Id ivar,
      Id icase,
      Id nvar);

    /** @addtogroup DB_Add_Column Methods for adding one or several Columns to a Db
     * \ingroup DB
     *
     * @param name Name assigned to new column (see remarks)
     * @param names Names assigned to new columns (see remarks)
     * @param valinit Initial value for the new column
     * @param tab Tab of values for the new column
     * @param roleType Role type for the new column
     * @param roleIndex Role index for the new column
     * @param nversion Version number for the new column
     * @param useSel When TRUE, the contents of 'tab' only concerns the active samples
     * @param flagRandom When TRUE, the contents of 'tab' is simulated using a Uniform [0,1] distribution
     * @param seed Seed used for the random number generator (if 'flagRandom' is True)
     * @param nechInit Number of samples for the new column(s) (see remarks)
     * @param nvarInit Number of variables for the new column(s)
     *
     *  @remarks
     *  - Concerning 'name' or 'names':
     *    If 'name' or 'names' is empty, a default name is automatically assigned to the new column(s).
     *    If the dimension of 'names' does not match the number of variables, 'name' is considered as a radix from which the actual names are elaborated.
     *  - Concerning 'tab':
     *    'tab' is an optional argument.
     *    If 'tab' is not present, all samples of the newly created columns are set to 'valinit'.
     *    If 'tab' is provided, it contains the information of the new column(s): the sample index varies first, then the version number (if relevant), then the variable index.
     *  - Concerning 'nechInit' and 'nvarInit':
     *    When the Data Base already contains some information, the number of samples is known and 'nechInit' is not used.
     *    When the Data Base is empty, 'nechInit' is used to set the number of samples for the new column(s).
     *  @{
     */
    ColID addOneColumn(
      const String& name = String(),
      double valinit = 0.,
      const VectorDouble& tab = VectorDouble(),
      const ERole& roleType = ERole::fromKey("UNDEFINED"),
      Id roleIndex = 0,
      Id nversion = 1,
      bool useSel = false,
      bool flagRandom = false,
      Id seed = 1352,
      Id nechInit = 0);
    ColIDs addMultiColumns(
      const VectorString& names = VectorString(),
      double valinit = 0.,
      const VectorDouble& tab = VectorDouble(),
      const ERole& roleType = ERole::fromKey("UNDEFINED"),
      Id nversion = 1,
      bool useSel = false,
      bool flagRandom = false,
      Id seed = 1352,
      Id nechInit = 0,
      Id nvarInit = 0);
    ColIDs addEmptyColumns(
      const VectorString& names = VectorString(),
      double valinit = 0.,
      Id nechInit = 0,
      Id nvarInit = 0,
      Id nversion = 1);

    ColID addSelection(
      const String& name = "NewSel",
      const VectorDouble& tab = VectorDouble(),
      const String& combine = "set");
    ColID addSelectionByVariable(
      const String& name,
      const String& varname,
      double lower = TEST,
      double upper = TEST,
      const String& combine = "set");
    ColID addSelectionByLimit(
      const String& name,
      const String& testvar,
      const Limits& limits = Limits(),
      const String& combine = "set");
    ColID addSelectionByRanks(
      const String& name,
      const VectorInt& ranks,
      const String& combine = "set");
    ColID addSelectionRandom(
      const String& name,
      double prop,
      Id seed = 138213,
      const String& combine = "set");

    Id buildSelectionFromConvexHull(
      Db* db,
      double dilate = 0.,
      bool verbose = false,
      const NamingConvention& namconv =
        NamingConvention("Hull", true, true, true, ELoc::fromKey("SEL")));

    /**@}*/

    /** @addtogroup DB_Mono_Column Methods for a Managing Single Column.
     * \ingroup DB
     *
     * All methods systematically use the ColID standardized first argument.
     *  @{
     */
    bool hasColumn(const ColID& colid) const;
    bool hasLocator(const ELoc& locatorType) const;
    bool hasValidVersion(const ColID& colid) const;

    String getName(const ColID& colid, bool withVersion = false) const;
    Id getColumnIndex(const ColID& colid) const;
    Id getUID(const ColID& colid) const;
    Id getNVersions(const ColID& colid) const;

    void setName(const ColID& colid, const String& name);

    Id getSelection(Id iech) const;
    double getValue(const ColID& colid, Id iech, bool verbose = true) const;
    void setValue(const ColID& colid, Id iech, double value);
    void updValue(
      const ColID& colid,
      Id iech,
      const EOperator& oper,
      double value);

    bool getLocator(
      const ColID& colid,
      ELoc* ret_locatorType,
      Id* ret_locatorIndex,
      Id* ret_mult) const;

    void setLocator(
      const ColID& colid,
      const ELoc& locatorType = ELoc::fromKey("UNDEFINED"),
      Id locatorIndex = 0,
      bool cleanSameLocator = false);

    void setColumn(
      const ColID& colid,
      const VectorDouble& tab,
      bool useSel = false);

    VectorDouble getColumn(
      const ColID& colid,
      bool useSel = false,
      bool flagCompress = true) const;

    void deleteColumn(const ColID& colid);

    Id getNSampleActiveAndDefined(const ColID& colid) const;

    const double* getColumnPtrUnprotected(const ColID& colid) const;

    ColID getColID(const ColID& colid) const;

    /**@}*/

    /** @addtogroup DB_Multi_Column Methods for a Managing Several Column.
     * \ingroup DB
     *
     * All methods systematically use the MultID standardized first argument.
     *  @{
     */

    VectorString getNames(const MultID& multid) const;
    VectorInt getColumnIndices(const MultID& multid) const;
    VectorInt getUIDs(const MultID& multid) const;
    Id getNLoc(const ELoc& locatorType) const;

    void deleteColumns(const MultID& multid);

    void setNames(const MultID& multid, const String& name);

    VectorDouble getValues(
      const MultID& multid,
      const VectorInt& iechs,
      bool bySample = false,
      Id nitemmax = 0) const;
    void setValues(
      const MultID& multid,
      const VectorInt& iechs,
      const VectorDouble& values,
      bool bySample = false);

    VectorDouble getColumns(
      const MultID& multid,
      bool useSel = false,
      bool flagCompress = true,
      const VectorDouble& origins = VectorDouble()) const;
    void setColumns(
      const MultID& multid,
      const VectorDouble& tabs,
      bool useSel = false);

    void setLocators(
      const MultID& multid,
      const ELoc& locatorType = ELoc::fromKey("UNDEFINED"),
      Id locatorIndex = 0,
      bool cleanSameLocator = false);

    ColIDs getColIDs(const MultID& multid) const;

    // TODO: still to be upgraded
    void deleteColumnsByUIDRange(Id i_del, Id n_del);
    void setLocatorsByUIDRange(
      Id number,
      Id iuid,
      const ELoc& locatorType = ELoc::fromKey("UNDEFINED"),
      Id locatorIndex = 0,
      bool cleanSameLocator = false);
    /**@}*/

    VectorString getAllNames(
      bool excludeRankAndCoordinates = false,
      bool verbose = false) const;

    VectorString expandNameList(const VectorString& names) const;
    VectorString expandNameList(const String& names) const;
    VectorString identifyNames(const VectorString& names) const;

    // Unprotected access (used temporarily while DbData is part of Db)
    DbData& getData() { return _data; }

    inline Id getNColumn() const { return _data.getNColumns(); }

    Id getNSample(bool useSel = false) const;

    Id getNSampleActive() const;
    Id getRankRelativeToAbsolute(Id irel) const;
    Id getRankAbsoluteToRelative(Id iabs) const;
    VectorInt getRankRelativeToAbsoluteVec() const;
    VectorInt getRankAbsoluteToRelativeVec() const;

    void clearLocator(const String& name);
    void clearLocators(const ELoc& locatorType);

    void clearSelection() { clearLocators(ELoc::SEL); }

    void switchLocator(const ELoc& locatorType_in, const ELoc& locatorType_out);

    Id addSamples(Id nadd, double valinit = TEST);
    Id deleteSample(Id e_del);
    Id deleteSamples(const VectorInt& e_dels);
    void resizeSamples(Id nnew);
    Id deleteVersion(const String& name, Id version = 0);

    Id getLastColumn(Id number = 0) const;
    Id getLastUID() const;
    String getLastName(Id number = 0) const;

    void extractVersion(
      const String& nameIn,
      const String& nameOut,
      Id versionIn = 0,
      const ELoc& locatorType = ELoc::fromKey("UNDEFINED"),
      Id locatorIndex = 0,
      bool cleanSameLocator = false);

    void duplicateColumnByUID(
      Id iuid_in,
      Id iuid_out,
      Id versionIn = 0,
      Id versionOut = 0);
    void extractAllVersions(
      const String& name,
      const ELoc& locatorType = ELoc::fromKey("UNDEFINED"),
      bool cleanSameLocator = false,
      bool deleteInitialColumn = false);

    VectorString getLocators(
      bool anyLocator = true,
      const ELoc& locatorType = ELoc::fromKey("UNDEFINED")) const;

    VectorInt getUIDsDefined() const;

    void copyByUID(Id iuidIn, Id iuidOut, Id versionIn = 0, Id versionOut = 0);
    void copyByCol(Id icolIn, Id icolOut, Id versionIn = 0, Id versionOut = 0);
    void copyByName(
      const String& nameIn,
      const String& nameOut,
      Id versionIn = 0,
      Id versionOut = 0);

    Id getNFacies(void) const;
    Id getNOccurence(const ELoc& locatorType) const;
    bool hasLocatorDefined(
      const String& name,
      const ELoc& locatorType,
      Id locatorIndex = 0) const;

    // Accessing elements of the contents

    VectorDouble getSampleCoordinates(Id iech) const;
    void getSampleAsSPInPlace(SpacePoint& P, Id iabs) const;
    virtual void getSampleAsSTInPlace(Id iech, SpaceTarget& P) const;
    VectorDouble getSampleLocators(const ELoc& locatorType, Id iech) const;
    VectorVectorDouble
      getIncrements(const VectorInt& iechs, const VectorInt& jechs) const;
    VectorDouble
      getSamplesOneCoordinate(const VectorInt& iechs, Id idim = 0) const;
    Id getSampleClosestTo(const VectorDouble& coor, bool useSel = false) const;

    VectorDouble
      getVecCoordinate(Id idim, bool useSel = false, bool flag_rotate = true)
        const;
    VectorVectorDouble getAllCoordinates(bool useSel = false) const;
    MatrixDense
      getAllCoordinatesMat(const MatrixDense& box = MatrixDense()) const;
    void setCoordinate(Id iech, Id idim, double value);
    void setCoordinates(Id idim, const VectorDouble& coor, bool useSel = false);
    void setSampleCoordinates(Id iech, const VectorDouble& coor);

    Id getSumNVersions(const VectorInt& iuids) const;

    double getIncrement1D(Id iech, Id jech, Id idim = 0) const;
    double getDistance1D(Id iech, Id jech, Id idim = 0) const;
    double getDistance(Id iech, Id jech) const;
    Id getDistanceVecInPlace(
      Id iech,
      Id jech,
      VectorDouble& dd,
      const Db* db2 = nullptr) const;

    void getArrayBySampleInPlace(VectorDouble& vals, Id iech) const;
    void
      getArrayVec(const VectorInt& iechs, Id iuid, VectorDouble& values) const;
    VectorDouble getArrayVecByUID(Id iuid, bool useSel = false) const;

    void setArrayBySample(Id iech, const VectorDouble& vec);
    void
      setArrayVec(const VectorInt& iechs, Id iuid, const VectorDouble& values);

    void getSamplesAsSP(
      std::vector<SpacePoint>& pvec,
      const ASpaceSharedPtr& space,
      bool useSel = false) const;
    void getSamplesFromNbghAsSP(
      std::vector<SpacePoint>& pvec,
      const ASpaceSharedPtr& space,
      const VectorInt& nbgh) const;

    Table getStatsAsTable(
      const VectorString& names = VectorString(),
      const std::vector<EStatOption>& opers = EStatOption::fromKeys(
        {"NUM", "MINI", "MAXI", "MEAN", "STDV", "VAR"})) const;
    Table getCorrelationAsTable(const VectorString& names) const;
    Table getStatsByCategoryAsTable(
      const String& name,
      const String& category,
      const std::vector<EStatOption>& opers =
        EStatOption::fromKeys({"NUM", "MINI", "MAXI", "MEAN", "STDV", "VAR"}),
      double eps = EPSILON6);
    Table getContentsAsTable(
      const VectorString& names = VectorString(),
      bool useSel = false) const;

    bool isNVarComparedTo(Id nvar, Id compare = 0) const;
    bool isIsotopic(Id iech, Id nvar_max = -1) const;
    bool isAllUndefined(Id iech) const;
    bool isAllUndefinedByType(const ELoc& locatorType, Id iech) const;
    bool isAllIsotopic() const;

    void setInterval(Id iech, Id item, double rklow = TEST, double rkup = TEST);
    Id getNInterval() const;
    Id getNBounds() const;
    void setBound(Id iech, Id item, double lower = TEST, double upper = TEST);
    VectorDouble getWithinBounds(Id item, bool useSel = false) const;
    VectorDouble getGradient(Id item, bool useSel = false) const;
    VectorDouble getTangent(Id item, bool useSel = false) const;
    VectorDouble getCodeList(void) const;

    VectorDouble getSelections(void) const;
    void getSampleRanksPerVariable(
      VectorInt& ranks,
      const VectorInt& nbgh = VectorInt(),
      Id ivar = -1,
      bool useSel = true,
      bool useZ = true,
      bool useVerr = false,
      bool useExtD = true) const;
    VectorVectorInt getSampleRanks(
      const VectorInt& ivars = VectorInt(),
      const VectorInt& nbgh = VectorInt(),
      bool useSel = true,
      bool useZ = true,
      bool useVerr = false,
      bool useExtD = true) const;
    void getSampleRanksInPlace(
      VectorVectorInt& sampleRanks,
      const VectorInt& ivars = VectorInt(),
      const VectorInt& nbgh = VectorInt(),
      bool useSel = true,
      bool useZ = true,
      bool useVerr = false,
      bool useExtD = true) const;
    VectorDouble getValuesByRanks(
      const VectorVectorInt& sampleRanks,
      const VectorDouble& means = VectorDouble(),
      bool subtractMean = true) const;
    void getValuesByRanksInPlace(
      VectorDouble* values,
      const VectorVectorInt& sampleRanks,
      const VectorDouble& means = VectorDouble(),
      bool subtractMean = true) const;
    static VectorInt getMultipleSelectedRanks(
      const VectorVectorInt& index,
      const VectorInt& ivars = VectorInt(),
      const VectorInt& nbgh = VectorInt());
    static VectorInt getMultipleSelectedVariables(
      const VectorVectorInt& index,
      const VectorInt& ivars = VectorInt(),
      const VectorInt& nbgh = VectorInt());

    Id getListOfSampleIndicesInPlace(
      Id nvar,
      VectorInt& cumul,
      VectorVectorInt& ranks,
      bool useSel = true,
      bool checkVariableContents = true) const;
    double getWeight(Id iech) const;
    VectorDouble getWeights(bool useSel = false) const;

    bool isActive(Id iech) const;
    bool isActiveDomain(Id iech) const;
    bool isActiveAndDefined(Id iech, Id item) const;
    VectorBool getActiveArray() const;
    VectorBool getActiveAndDefinedArray(Id item) const;
    VectorInt getSortArray() const;
    double
      getCosineToDirection(Id iech1, Id iech2, const VectorDouble& codir) const;

    VectorDouble
      getAllColumns(bool useSel = false, bool flagCompress = true) const;

    VectorVectorDouble getColumnsAsVVD(
      const VectorString& names = VectorString(),
      bool useSel = false,
      bool flagCompress = true) const;
    MatrixDense getColumnsAsMatrix(
      const VectorString& names,
      bool useSel = false,
      bool flagCompress = true) const;

    VectorDouble getColumnsByColIdxInterval(
      Id icol_beg,
      Id icol_end,
      bool useSel = false,
      bool flagCompress = true) const;
    VectorDouble getColumnsActiveAndDefined(
      const ELoc& locatorType,
      const VectorDouble& origins = VectorDouble()) const;

    VectorDouble getColumnsByUIDInterval(
      Id iuid_beg,
      Id iuid_end,
      bool useSel = false,
      bool flagCompress = true) const;

    void setAllColumns(const VectorVectorDouble& tabs);

    /** @addtogroup DB_4 Calculating Spatial characteristics on the Db
     * \ingroup DB
     *
     * @param idim Rank of the target space dimension (0 based)
     * @param useSel When TRUE, the characteristics are derived from the only
     * active samples
     * @param mini Vector of minimum values (modified by this function)
     * @param maxi Vector of maximum values (modified by this function)
     *
     *  @{
     */
    VectorDouble getExtrema(Id idim, bool useSel = false) const;
    VectorVectorDouble getExtremas(bool useSel = false) const;
    VectorDouble getExtends(bool useSel = false) const;
    VectorDouble getCoorMinimum(bool useSel = false) const;
    VectorDouble getCoorMaximum(bool useSel = false) const;
    double getExtension(Id idim, bool useSel = false) const;
    double getExtensionDiagonal(bool useSel = false) const;
    double getCenter(Id idim, bool useSel = false) const;
    VectorDouble getCenters(bool useSel = false) const;
    void getExtensionInPlace(
      VectorDouble& mini,
      VectorDouble& maxi,
      bool flagPreserve = false,
      bool useSel = false) const;
    /**@}*/

    /** @addtogroup DB_5 Calculating basic Statistics
     * \ingroup DB
     *
     * Calculate some basic statistics on the active samples of variables stored in a Db.
     *
     * @param name Target variable name
     * @param name1 First  target variable name
     * @param name2 Second  target variable name
     *
     * @param useSel When TRUE, the statistics are derived from the only active samples
     *
     *  @{
     */
    double getMinimum(const String& name, bool useSel = false) const;
    double getMaximum(const String& name, bool useSel = false) const;
    VectorDouble getRange(const String& name, bool useSel = false) const;
    double getMean(const String& name, bool useSel = false) const;
    double getVariance(const String& name, bool useSel = false) const;
    double getStdv(const String& name, bool useSel = false) const;
    double getCorrelation(
      const String& name1,
      const String& name2,
      bool useSel = false) const;
    /**@}*/

    bool hasSameDimension(const Db* dbaux) const;
    bool hasLargerDimension(const Db* dbaux) const;

    /** @addtogroup DB_6 Checking validity for various parameters
     * \ingroup DB
     *
     * These functions are used in order to check that the arguments are valid
     * (such as the sample rank, the locator type, the user-designation rank)
     *
     * @param icol Column rank to be checked
     * @param iuid User-designated rank
     * @param iech Sample rank to be checked
     * @param idim Space rank to be checked
     * @param iechs Vector of sample ranks to be checked
     * @param useSel When TRUE, the rank corresponds to the *active* sample
     * @param locatorType Type of the Locator
     * @param locatorIndex Rank of the locator (0-based)
     *
     *  @{
     */
    bool isUIDValid(Id iuid) const;
    bool isColIdxValid(Id icol) const;
    bool isSampleIndexValid(Id iech) const;
    bool
      isSampleIndicesValid(const VectorInt& iechs, bool useSel = false) const;
    bool isLocatorIndexValid(const ELoc& locatorType, Id locatorIndex) const;
    bool isDimensionIndexValid(Id idim) const;
    /**@}*/

    void
      _combineSelection(VectorDouble& sel, const String& combine = "set") const;

    void generateRank(const String& radix = "rank");

    VectorInt shrinkToValidRows(const VectorInt& rows) const;
    VectorInt shrinkToValidCols(const VectorInt& cols) const;

    static const Db*
      coverSeveralDbs(const Db* db1, const Db* db2, bool* isBuilt);

    /** @addtogroup DB_7 Calculating several statistics in Db
     * \ingroup DB
     *
     * These functions are meant to calculate several statistics on a set of target variables per sample.
     * The resulting values are stored in variables newly created in the same Db.
     *
     * @param names Vector of target variable names
     * @param opers Vector of operations to be performed
     * @param flagIso The statistics are calculated only for samples where all target variables have defined values
     * @param proba              For 'quant': the quantile for this probability is calculated
     * @param vmin               For 'prop', 'T', 'Q', 'M', 'B': defines the lower bound of the interval to work in
     * @param vmax               For 'prop', 'T', 'Q', 'M', 'B': defines the upper bound of the interval to work in
     * @param namconv            Naming Convention used as a radix for the variables newly created in the Db
     * (only used when 'flagStoreInDb' is TRUE)
     *
     * @return If there is more than one operator and more than one variable, the statistics are ordered first by variables
     * (all the statistics of the first variable, then all the statistics of the second variable...).
     *
     *  @{
     */
    void statisticsBySample(
      const VectorString& names,
      const std::vector<EStatOption>& opers = EStatOption::fromKeys({"MEAN"}),
      bool flagIso = true,
      double proba = TEST,
      double vmin = TEST,
      double vmax = TEST,
      const NamingConvention& namconv = NamingConvention("Stats"));
    /**@}*/

    /** @addtogroup DB_8 Calculating correlations on variables of a Db
     * \ingroup DB
     *
     * These functions calculate the correlation matrix based on a set of variables contained in a Db.
     * Although the result stands as a matrix, they are returned as a Vector.
     *
     * @param names Vector of target variable names
     * @param flagIso The statistics are calculated only for samples where all target variables have defined values
     * @param verbose Verbose flag
     * @param title If verbose, the title of the printed statistics.
     *
     * @return These functions return a vector containing the correlation matrix.
     *  @{
     */
    VectorDouble statisticsMulti(
      const VectorString& names,
      bool flagIso = true,
      bool verbose = false,
      const String& title = "") const;
    /**@}*/

    bool areSame(
      const String& name1,
      const String& name2,
      double eps = EPSILON3,
      bool useSel = true,
      bool verbose = false,
      Id version1 = 0,
      Id version2 = 0) const;

    VectorInt filter(
      const String& name,
      const Interval& interval,
      Id belowRow = ITEST,
      Id aboveRow = ITEST) const;

    Table printOneSample(
      Id iech,
      const VectorString& names = VectorString(),
      bool excludeCoordinates = true,
      bool skipTitle = false) const;

    void dumpGeometry(Id iech, Id jech) const;

    // Operator overload
    double& operator()(Id iech, const String& name)
    {
      static double dummy = std::numeric_limits<double>::quiet_NaN();
      auto iuid = getUID(name);
      if (iuid < 0) return dummy;
      auto icol = getColumnIndex(fromUID(iuid));
      if (icol < 0) return dummy;
      if (!isColIdxValid(icol)) return dummy;
      if (!isSampleIndexValid(iech)) return dummy;
      auto& vec = _data.getColumn<VectorDouble>(icol);
      return vec[iech];
    }

    double operator()(Id iech, const String& name) const
    {
      static const double dummy = std::numeric_limits<double>::quiet_NaN();
      auto iuid = getUID(name);
      auto icol = getColumnIndex(fromUID(iuid));
      if (icol < 0) return dummy;
      if (!isColIdxValid(icol)) return dummy;
      if (!isSampleIndexValid(iech)) return dummy;
      return *_data.getValue<double>(icol, iech);
    }

    static void setOldStyle(bool status, bool verbose = true);
    static bool isOldStyle();

  protected:
    bool _deserializeAscii(std::istream& is) override;
    bool _serializeAscii(std::ostream& os) const override;

    void _clear();
    void _createRank(Id icol = 0);
    void _addRank(Id nech);
    void _loadData(
      const VectorDouble& tab,
      const VectorString& names,
      const VectorString& locatorNames,
      const ELoadBy& order,
      Id shift);
    void _loadData(
      const ELoadBy& order,
      bool flagAddSampleRank,
      const VectorDouble& tab);
    void _defineDefaultNames(Id shift, const VectorString& names);
    void _defineDefaultLocators(Id shift, const VectorString& locatorNames);
    String _toStringCommon(const AStringFormat* strfmt) const;
    String _summaryString(void) const;

  private:
    void _setNSamples(Id nsamples) { _nsamples = nsamples; }

    Id _getNUIDMax() const { return _data.getUniqueIndexCounter(); }

    VectorDouble _expandUseSel(
      const VectorDouble& tabin,
      Id ivar,
      Id nversion,
      bool useSel) const;
    Id _getNextLocator(const ELoc& locatorType) const;
    Id _getAddress(Id iech, Id icol) const;
    void _columnInit(
      Id ncol,
      Id nversion,
      Id icol0,
      bool flagCst = true,
      double valinit = TEST);
    void _setColumnOldStyle(
      const ColID& colid,
      const double* tab,
      bool useSel = false);

    String _summaryVariables(void) const;
    String _summaryExtensions(void) const;
    String _summaryStats(VectorInt cols, Id mode = 1, Id maxNClass = 50) const;
    String _summaryLocators(void) const;
    String _summaryArrays(VectorInt cols, bool useSel = true) const;

    void _defineDefaultLocatorsByNames(Id shift, const VectorString& names);
    VectorInt _getUIDsBasic(const VectorString& names) const;

    Id _findColumnInLocator(const ELoc& locatorType, Id icol) const;
    Id _findUIDInLocator(const ELoc& locatorType, Id iuid) const;
    String _getLocatorNameByColIdx(Id icol) const;
    VectorInt _ids(const String& name, bool flagOne, bool verbose = true) const;
    VectorInt
      _ids(const VectorString& names, bool flagOne, bool verbose = true) const;
    VectorInt
      _ids(const ELoc& locatorType, bool flagOne, bool verbose = true) const;
    VectorInt
      _ids(const VectorInt& iuids, bool flagOne, bool verbose = true) const;

    VectorDouble
      _getItem(const String& exp_name, bool useSel, const VectorInt& rows)
        const;
    void _setItem(
      const String& name,
      const VectorInt& rows,
      const VectorDouble& values);
    void _setItem(const String& name, bool useSel, const VectorDouble& values);
    bool _isValidCountRows(
      const VectorInt& rows,
      bool useSel,
      const VectorDouble& values) const;
    bool _isValidCountRows(bool useSel, const VectorDouble& values) const;
    VectorString
      _getVarNames(const VectorString& colnames, Id expectedVarCount);
    Id _getListOfSampleIndicesPerVariableInPlace(
      VectorInt& ranks,
      Id ivar = 0,
      bool useSel = true,
      bool checkVariableContents = true) const;

    // Higher level methods
    bool
      _isCountValid(const VectorInt& iuids, bool flagOne, bool verbose = true)
        const;

  protected:
    void _defineVariableAndLocators(
      const Db* dbin,
      const VectorString& names,
      Id shift = 0);
    void _loadValues(
      const Db* db,
      const VectorString& names,
      const VectorInt& ranks,
      Id shift = 0);

  private:
    Id _nsamples; //!< Number of samples (needed when creating an empty Db)
    DbData _data;

    // Internal variable used to store the status of the Old Style naming convention
    static bool Old_Style_status;
  };

  GSTLEARN_EXPORT bool haveSameNDim(
    const Db* db1,
    const Db* db2,
    const ModelGeneric* model,
    Id* ndim);
  GSTLEARN_EXPORT bool haveCompatibleNVar(
    const Db* db1,
    const Db* db2,
    const ModelGeneric* model,
    Id* nvar);
  GSTLEARN_EXPORT String
    getLocatorName(const ELoc& locatorType, Id locatorIndex = 1);
  GSTLEARN_EXPORT Id locatorIdentify(
    const String& string,
    ELoc* ret_locatorType,
    Id* ret_locatorIndex,
    Id* ret_mult);

  inline ERole toERole(const ELoc& locatorType)
  {
    return ERole::fromKey(locatorType.getKey());
  }

  inline ELoc toELoc(const ERole& role)
  {
    return ELoc::fromKey(role.getKey());
  }

} // namespace gstlrn
