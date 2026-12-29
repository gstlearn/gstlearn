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
#include "DataBase/DbData.hpp"
#include "Basic/SerializeHDF5.hpp"
#include "DataBase/DbOptim.hpp"
#include "DataBase/MultID.hpp"
#include <boost/math/special_functions/detail/fp_traits.hpp>

#include <unordered_set>

namespace gstlrn
{
  DbData* DbData::createFromNF(const String& NFFilename, bool verbose)
  {
    auto* dbdata = new DbData;
    if (dbdata->_fileOpenAndDeserialize(NFFilename, verbose)) return dbdata;
    delete dbdata;
    return nullptr;
  }

#ifdef HDF5
  bool DbData::serializeH5(H5::Group& grp) const
  {
    auto dbG = grp.createGroup("DbData");
    SerializeHDF5::writeValue(dbG, "NColumn", getNColumns());

    for (Id i = 0; i < getNColumns(); i++)
    {
      auto colG = dbG.createGroup("Column_" + std::to_string(i));

      // Information contained in DbData
      SerializeHDF5::writeValue(colG, "Role", _roleIDs[i].getRole().getValue());
      SerializeHDF5::writeValue(colG, "Index", _roleIDs[i].getIndex());

      // Information contained in DbCol
      if (!_cols[i].serializeH5(colG)) return false;
    }

    return true;
  }

  bool DbData::deserializeH5(H5::Group& grp)
  {
    auto dbG = grp.openGroup("DbData");

    Id ncols;
    Id roleValue;
    Id index;

    // Read number of columns
    SerializeHDF5::readValue(dbG, "NColumn", ncols);

    // Clear previous contents of the Data Base
    deleteAllColumns();

    for (Id i = 0; i < ncols; i++)
    {
      auto colG = dbG.openGroup("Column_" + std::to_string(i));

      // Read DbData information
      SerializeHDF5::readValue(colG, "Role", roleValue);
      SerializeHDF5::readValue(colG, "Index", index);

      // Read DbCol information
      _cols.push_back(DbCol::createEmpty());

      if (!_cols.back().deserializeH5(colG)) return false;

      _roleIDs.emplace_back(ERole::fromValue(roleValue), index);
    }

    _rebuildRoleMap();
    _rebuildUIDMap();
    _rebuildNameMap();

    return true;
  }
#endif

  bool DbData::renameColumn(const ColID& colid, const String& newName)
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return false;
    this->_cols[*icol].setName(newName);
    _rebuildNameMap();
    return true;
  }

  void DbData::deleteColumn(const ColID& colid)
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return;

    auto roleID = _roleIDs[*icol];
    if (static_cast<Id>(this->_cols.size()) > (*icol))
    {
      this->_cols.erase(this->_cols.begin() + (*icol));
      this->_roleIDs.erase(this->_roleIDs.begin() + (*icol));
    }

    // Update the RoleID list after deletion
    _updateRoleIDDeletion(roleID);

    _rebuildRoleMap();
    _rebuildUIDMap();
    _rebuildNameMap();
  }

  void DbData::deleteAllColumns()
  {
    this->_cols.clear();
    this->_roleIDs.clear();
    _rebuildRoleMap();
    _rebuildUIDMap();
    _rebuildNameMap();
  }

  /**
   * @brief Identify and returns a reference on the Column of interest
   *
   * @param colid Column Identifier
   * @return std::optional<std::reference_wrapper<DbCol>>
   */
  std::optional<std::reference_wrapper<DbCol>>
    DbData::_identifyColumn(const ColID& colid)
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return std::nullopt;
    return {this->_cols[*icol]};
  }

  std::optional<std::reference_wrapper<const DbCol>>
    DbData::_identifyColumn(const ColID& colid, bool verbose) const
  {
    const auto icol = _getColumnIndex(colid, verbose);
    if (!icol) return std::nullopt;
    return {this->_cols[*icol]};
  }

  bool DbData::hasColumn(const ColID& colid) const

  {
    const auto icol = _getColumnIndex(colid, false);
    return static_cast<bool>(icol >= 0);
  }

  bool DbData::hasValidVersion(const ColID& colid) const

  {
    const auto icol = _getColumnIndex(colid, false);
    if (!icol) return false;

    // The end of this code should not be called anymore as it is already incorporated in _getColumnIndex().
    auto version = colid._getVersion();
    if (version < 0) return true;

    auto a = _cols[*icol];
    auto nversion = a.getNVersions();
    return a.checkVersion(version, nversion);
  }

  /**
   * @brief Get the Name object
   *
   * @param colid Column Identifier
   * @param withVersion Whether to include the version in the name
   * @return String
   */
  String DbData::getName(const ColID& colid, bool withVersion) const
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return String();

    if (!hasValidVersion(colid)) return String();

    auto name = _cols[*icol].getName();

    if (withVersion && _cols[*icol].getNVersions() > 1)
    {
      auto version = colid._getVersion();
      auto loc_number = concatenateString("S", version + 1, "");
      name = concatenateStrings(".", name, loc_number);
    }
    return name;
  }

  Id DbData::getUniqueIndex(const ColID& colid) const
  {
    const auto icol = _getColumnIndex(colid, true);
    return icol ? _cols[*icol].getUniqueIndex() : -1;
  }

  /**
   * @brief Get the Index of the Column
   *
   * @param colid Column Identifier
   * @return Id
   */
  Id DbData::getColumnIndex(const ColID& colid) const
  {
    const auto icol = _getColumnIndex(colid, false);
    return icol ? *icol : -1;
  }

  /**
   * @brief Get the RoleID of the Column
   *
   * @param colid Column Identifier
   * @return RoleID
   */
  RoleID DbData::getRoleID(const ColID& colid) const
  {
    const auto icol = _getColumnIndex(colid);
    return icol ? _roleIDs[*icol] : RoleID();
  }

  const ERole& DbData::getRole(const ColID& colid) const
  {
    const auto icol = _getColumnIndex(colid);
    return icol ? _roleIDs[*icol].getRole() : ERole::UNDEFINED;
  }

  String DbData::getTypeName(const ColID& colid) const
  {
    const auto icol = _getColumnIndex(colid);
    return icol ? _cols[*icol].getTypeName() : String();
  }

  ColID DbData::resolveColID(const ColID& colid) const
  {
    const auto icol = _getColumnIndex(colid, false);
    if (!icol || !isValidColumn(*icol)) return ColID();

    ColID colIDout(*icol);
    colIDout._setName(_cols[*icol].getName());
    colIDout._setRoleID(_roleIDs[*icol]);
    colIDout.setVersion(colid._getVersion());
    colIDout._setUID(_cols[*icol].getUniqueIndex());
    return colIDout;
  }

  Id DbData::_searchColumnByUID(Id iuid) const
  {
    auto it = _uidToColMap.find(iuid);
    if (it != _uidToColMap.end()) return it->second;
    return -1;
  }

  /**
   * @brief Retrieve a populated ColID for the last existing column in _uidToColMap,
   *        stepping backward by a given number of existing columns, with version set to 0.
   *
   * @param number Number of existing columns to step back from the last one
   *               (0 returns the last existing column itself).
   * @return Populated ColID with version 0 if found, or an empty/invalid ColID otherwise.
   */
  ColID DbData::findLastColumn(Id number) const
  {
    if (number < 0 || _uidToColMap.empty()) return ColID();

    Id skipped = 0;
    for (auto it = _uidToColMap.rbegin(); it != _uidToColMap.rend(); ++it)
      if (number < 0 || _uidToColMap.empty()) return ColID();

    for (auto it = _uidToColMap.rbegin(); it != _uidToColMap.rend(); ++it)
    {
      if (isValidColumn(it->second))
      {
        if (skipped == number)
        {
          ColID colid = _makeColIDFromIndex(it->second);
          colid.setVersion(0);
          return colid;
        }
        ++skipped;
      }
    }
    return ColID();
  }

  void DbData::setRoleID(const ColID& colid, const RoleID& roleID)
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return;
    if (roleID.isEqual(_roleIDs[*icol], true)) return;

    auto roleIDLocal = roleID;
    _updateRoleIDAddition(*icol, roleIDLocal);
    _roleIDs[*icol] = roleIDLocal;

    _rebuildRoleMap();
  }

  void DbData::deleteVersion(const ColID& colid, Id version)
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return;

    _cols[*icol].deleteVersion(version);
  }

  void DbData::setName(const ColID& colid, const String& newName)
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return;
    if (newName == _cols[*icol].getName()) return;

    auto proposedName = newName;
    _updateName(proposedName);
    _cols[*icol].setName(proposedName);

    _rebuildNameMap();
  }

  /**
   * @brief Return a set of Column Identifiers starting from a Column Name
   *
   * @param name Column Name (with regexp facility)
   * @return ColIDs
   */
  ColIDs DbData::getColIDs(const String& name) const
  {
    // Looking for matching names
    VectorString matchNames = expandList(getNames(), name);

    // Loop to create the list of Column Identifiers
    ColIDs colids;
    for (const auto& matchName: matchNames)
    {
      const auto colID = resolveColID(matchName);
      if (colID._getICol() >= 0) colids.push_back(colID);
    }
    return colids;
  }

  /**
   * @brief Return a set of Column Identifiers starting from a set of Column Names
   *
   * @param names Column Names (with regexp facility)
   * @return ColIDs
   */
  ColIDs DbData::getColIDs(const VectorString& names) const
  {
    VectorString matchNames = expandList(getNames(), names);
    ColIDs colids;
    for (const auto& matchName: matchNames)
    {
      const auto colID = resolveColID(matchName);
      if (colID._getICol() >= 0) colids.push_back(colID);
    }
    return colids;
  }

  /**
   * @brief Returns a set of Column Identifiers matching a given Role
   *
   * @param role Target Role to be searched
   * @return ColIDs
   */
  ColIDs DbData::getColIDs(const ERole& role) const
  {
    ColIDs colids;
    for (const auto& id: this->_roleIDs)
    {
      if (id.getRole().isEqual(role))
      {
        const auto colID = resolveColID(id);
        if (colID._getICol() >= 0) colids.push_back(colID);
      }
    }
    return colids;
  }

  Id DbData::getNSamples() const
  {
    if (getNColumns() <= 0) return 0;
    return _cols[0].getNSamples();
  }

  void DbData::removeRole(const ColID& colid)
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return;
    _roleIDs[*icol].removeRole();

    _rebuildRoleMap();
  }

  void DbData::removeAllRoles()
  {
    for (auto& roleID: _roleIDs)
    {
      roleID.removeRole();
    }
    _rebuildRoleMap();
  }

  Id DbData::getNVersions(const ColID& colid) const
  {
    const auto icol = _getColumnIndex(colid);
    if (!icol) return 0;
    return _cols[*icol].getNVersions();
  }

  Id DbData::getNRoles(const ERole& role) const
  {
    Id count = 0;

    if (role.isEqual(ERole::UNDEFINED)) return 0;

    for (const auto& roleID: _roleIDs)
      if (roleID.getRole().isEqual(role)) ++count;
    return count;
  }

  Id DbData::getNRoles(const ColID& colid) const
  {
    const auto icol = _getColumnIndex(colid, false);
    if (!icol) return 0;

    const auto& role = _roleIDs[*icol].getRole();
    return getNRoles(role);
  }

  /**
   * @brief Erase the Role of all Columns with the given Role
   *
   * @param role Target Role to be erased
   */
  void DbData::clearRole(const ERole& role)
  {
    ColIDs colids = getColIDs(role);
    for (const auto& colID: colids) _roleIDs[colID._getICol()].removeRole();
    _rebuildRoleMap();
  }

  void DbData::clearAllRoles()
  {
    for (auto& roleID: _roleIDs) roleID.removeRole();
    _rebuildRoleMap();
  }

  /**
   * @brief Produces the contents of the DbData content
   */
  void DbData::printContents(const String& title) const
  {
    Id ncols = getNColumns();

    if (!title.empty()) std::cout << title << '\n';
    std::cout << "The Data Base contains " << ncols << " column(s) of "
              << getNSamples() << " samples\n";
    for (Id icol = 0; icol < ncols; ++icol)
    {
      const auto& c = _cols[icol];
      const auto& id = _roleIDs[icol];

      std::cout << "Column " << icol << "/" << ncols;
      std::cout << " : " << c.getDescr();
      std::cout << " {Role: " << id.getName() << "}";
      if (c.forbidNA()) std::cout << " [NA forbidden]";
      std::cout << std::endl;
    }
  }

  /**
   * @brief Check if the new name is compatible with existing ones
   *
   * @param name Name of the new column to be added (possibly modified)
   *
   * @remark If the new name matches an already existing one, it is modified to be unique
   */
  void DbData::_updateName(String& name) const
  {
    // Establish the list of already existing names
    VectorString existingNames = getNames();

    // Prepare a list with the name to be checked for duplicates
    VectorString newNames = {name};

    // Check for duplicates
    correctNamesForDuplicates(newNames, existingNames);

    name = newNames[0];
  }

  /**
   * @brief Check the addition of a new column with the roleID provided as argument
   *
   * @param columnIndex0 Index of the column to be added (<0 for a non existing column)
   * @param roleID RoleID of the new column to be added (possibly modified)
   *
   * @remark
   * If the Role of the new Column is already present in the already defined ones:
   * - if the Index of the new Column matches the one of the old matching Column:
   *   the Old matching Column is moved to an UNDEFINED Role (and a Index set to 0).
   *   the New Column keeps its Role and Index unchanged
   * - if the Index of the new Column does not match the one of the old matching Column,
   *   this index is calculated as the largest Index found in matching Columns incremented by 1.
   * A safety patch:
   * - If a Column has several versions, the Role cannot be accepted (except for SIMU)
   */
  void DbData::_updateRoleIDAddition(Id columnIndex0, RoleID& roleID)
  {
    auto ncol = getNColumns();
    auto wasDefined = columnIndex0 >= 0 && _roleIDs[columnIndex0].isDefined();
    const auto newRole = roleID.getRole();
    const auto newIndex = roleID.getIndex();

    // Check that the new Role can be accepted
    if (columnIndex0 >= 0
        && !roleID.checkRoleVsMultipleVersions(
          getNVersions(columnIndex0), false))
      return;

    // Check if the target Column does not already have the same roleID (ERole and Index)
    if (columnIndex0 >= 0 && roleID.isEqual(_roleIDs[columnIndex0], true))
      return;

    // The ERole of the new Column is defined.
    if (roleID.isDefined())
    {
      Id rankMin = -1;

      // Look for a Column with the same roleID (same ERole and same Index)
      for (Id icol = 0; icol < ncol; icol++)
      {
        if (icol == columnIndex0) continue;

        // Look for a column (different from the new one) with the same RoleID
        if (roleID.isEqual(_roleIDs[icol], true))
        {
          // Set it to UNDEFINED
          _roleIDs[icol] = RoleID(ERole::UNDEFINED, 0);
        }

        // Calculate the highest index of the same RoleID already present in the DataBase
        if (roleID.isEqual(_roleIDs[icol], false))
        {
          auto curIndex = _roleIDs[icol].getIndex();
          if (curIndex > rankMin) rankMin = curIndex;
        }
      }

      // Modify the Index of the new Column (if necessary)
      if (rankMin >= 0 && newIndex > rankMin) roleID._setIndex(rankMin + 1);
    }
    else
    {
      // The new Column exists: it is undefined, but was defined previously
      if (wasDefined)
      {
        // Look for all Columns with same ERole (but possibly different Index)
        for (Id icol = 0; icol < ncol; icol++)
        {
          if (icol == columnIndex0) continue;
          if (!_roleIDs[columnIndex0].isEqual(_roleIDs[icol], false)) continue;

          auto oldIndex = _roleIDs[columnIndex0].getIndex();
          auto curIndex = _roleIDs[icol].getIndex();
          if (curIndex > oldIndex)
          {
            // Same role and a larger Index already exists: decrease the index of the old Column by one
            _roleIDs[icol]._setIndex(curIndex - 1);
          }
        }
      }
    }

    _rebuildRoleMap();
  }

  void DbData::_updateRoleIDDeletion(RoleID& roleID)
  {
    const auto& newRole = roleID.getRole();
    const auto newIndex = roleID.getIndex();

    // Look for already existing Columns with the same RoleID
    for (auto& id: this->_roleIDs)
    {
      if (id.getRole().isEqual(newRole) && id.getIndex() > newIndex)
      {
        // Same role and a larger Index already exists:
        // Decrease the Index of the old one by 1
        id._setIndex(id.getIndex() - 1);
      }
    }

    _rebuildRoleMap();
  }

  /**
   * @brief Rebuild the _roleToColMap by scanning all columns and keeping the first match per RoleID
   */
  void DbData::_rebuildRoleMap()
  {
    DbOptim::incrementCounter("DbData::rebuildRoleMap");

    _roleToColMap.clear();
    const auto ncol = getNColumns();
    for (Id jcol = 0; jcol < ncol; ++jcol)
    {
      // Keep the first column index jcol found for each RoleID
      _roleToColMap.emplace(_roleIDs[jcol], jcol);
    }
  }

  /**
   * @brief Rebuild the _uidToColMap by mapping each column's unique index (UID) to its column index
   */
  void DbData::_rebuildUIDMap()
  {
    DbOptim::incrementCounter("DbData::rebuildUIDMap");

    _uidToColMap.clear();
    const Id ncol = getNColumns();
    for (Id icol = 0; icol < ncol; ++icol)
    {
      _uidToColMap.emplace(_cols[icol].getUniqueIndex(), icol);
    }
  }

  void DbData::_rebuildNameMap()
  {
    DbOptim::incrementCounter("DbData::rebuildNameMap");

    _nameToColMap.clear();
    const Id ncol = getNColumns();
    for (Id icol = 0; icol < ncol; ++icol)
    {
      _nameToColMap.emplace(_cols[icol].getName(), icol);
    }
  }

  /**
   * @brief Check if the new Category Column is Valid when forbidNA is true
   *
   * @param tab VectorCategory of the new column to be added
   */
  bool DbData::_checkForbidNA(const VectorCategory& tab)
  {
    for (size_t i = 0; i < tab.size(); i++)
    {
      if (!tab[i].has_value())
      {
        messerr("Column forbids NA values, but the input tab contains some.");
        return false;
      }
    }
    return true;
  }

  /**
   * @brief Get the Names of all the Columns
   *
   * @return VectorString
   */
  VectorString DbData::getNames() const
  {
    VectorString names;
    for (const auto& col: _cols)
    {
      names.push_back(col.getName());
    }
    return names;
  }

  void DbData::addSamples(Id nadd, const double valinit)
  {
    if (nadd <= 0) return;
    for (Id icol = 0, ncol = getNColumns(); icol < ncol; icol++)
    {
      _cols[icol].addSamples(nadd, valinit);
    }
  }

  void DbData::deleteSample(Id idel)
  {
    for (Id icol = 0, ncol = getNColumns(); icol < ncol; icol++)
    {
      _cols[icol].deleteSample(idel);
    }
  }

  void DbData::_checkNVersion(Id& nversion)
  {
    if (nversion <= 0)
    {
      messerr(
        "The number of versions (%d) must be strictly positive. It has "
        "been set to 1.",
        nversion);
      nversion = 1;
    }
  }

  bool DbData::isValidColumn(Id columnIndex) const
  {
    return (columnIndex >= 0 && columnIndex < getNColumns());
  }

  String DbData::summaryRoles(void) const
  {
    std::stringstream sstr;

    auto it = ERole::getIterator();
    while (it.hasNext())
    {
      const auto& role = *it;

      auto colids = getColIDs(role);
      if (!colids.empty())
      {
        sstr << "Role: " << role.getKey() << " (" << getNRoles(role) << ")";
        sstr << " - Columns = ";
        for (const auto& colID: colids) sstr << colID._getICol() << " ";
        sstr << std::endl;
      }
      it.toNext();
    }
    return sstr.str();
  }

  void DbData::_unknownName(const String& name)
  {
    messerr("Column Name '%s' does not exist.", name.c_str());
  }

  void DbData::_unknownRoleID(const ColID& colID)
  {
    messerr(
      "Column Role '%s' does not exist.", colID._getRoleID().getName().c_str());
  }

  void DbData::_unknownColumnIndex(Id columnIndex, Id ncol)
  {
    (void)checkArg("Column Index", columnIndex, ncol - 1);
  }

  /************************************************************************/
  /* Internal helper classes for column access syntax                     */
  /* Only used for aliasing and slicing operations, not for data storage. */
  /************************************************************************/
  DbData::ColProxy DbData::X(Id index)
  {
    return ColProxy(*this, ColID(RoleID(ERole::X, index)));
  }

  DbData::ColProxy DbData::Z(Id index)
  {
    return ColProxy(*this, ColID(RoleID(ERole::Z, index)));
  }

  DbData::ColProxy DbData::W(Id index)
  {
    DECLARE_UNUSED(index);
    return ColProxy(*this, ColID(ERole::W));
  }

  DbData::ColProxy DbData::F(Id index)
  {
    return ColProxy(*this, ColID(RoleID(ERole::F, index)));
  }

  DbData::ColProxy DbData::SEL(Id index)
  {
    DECLARE_UNUSED(index);
    return ColProxy(*this, ColID(ERole::SEL));
  }

  DbData::ColProxy DbData::role(const ERole& role, Id index)
  {
    return ColProxy(*this, ColID(role, index));
  }

  /**
   * @brief The Column 'columnIndex0' has been identified.
   * Check if its UID contents is valid and consistent with the one provided in 'colid' (if any).
   * If the match is not correct, launch a search by UID to find the correct Column.
   *
   * @param colid Column Identifier
   * @param columnIndex0 Index of the Column initially identified
   * @return Resulting Index of the column identified
   */
  Id DbData::_checkUID(const ColID& colid, Id columnIndex0) const
  {
    auto uidCol = colid._getUID();
    auto ncol = getNColumns();
    bool validColIndex = (columnIndex0 >= 0 && columnIndex0 < ncol);

    // No UID information provided in ColID. Simply check against the number of columns in the DataBase.
    if (uidCol < 0)
    {
      if (validColIndex) return columnIndex0;
      _unknownColumnIndex(columnIndex0, ncol);
      return -1;
    }

    if (validColIndex)
    {
      // Read the UID information from ColID
      auto uidRef = _cols[columnIndex0].getUniqueIndex();
      if (uidRef == uidCol) return columnIndex0;

      DbOptim::incrementCounter("DbData::_checkByUID");
    }

    columnIndex0 = _searchByUID(uidCol);
    return columnIndex0;
  }

  bool DbData::_checkVersion(const ColID& colid, Id columnIndex0) const
  {
    auto version = colid._getVersion();
    if (version > 0)
    {
      auto nversion = _cols[columnIndex0].getNVersions();
      if (!_cols[columnIndex0].checkVersion(version, nversion))
      {
        return false;
      }
    }
    return true;
  }

  Id DbData::_searchByRole(const RoleID& roleid, bool verbose) const
  {
    DbOptim::incrementCounter("DbData::searchByRole");

    auto it = _roleToColMap.find(roleid);
    if (it != _roleToColMap.end()) return it->second;

    if (verbose) _unknownRoleID(roleid);

    return -1;
  }

  Id DbData::_searchByName(const String& name, bool verbose) const
  {
    DbOptim::incrementCounter("DbData::searchByName");

    auto it = _nameToColMap.find(name);
    if (it != _nameToColMap.end()) return it->second;

    const auto ncol = getNColumns();
    for (Id jcol = 0; jcol < ncol; ++jcol)
    {
      if (matchRegexp(_cols[jcol].getName(), name)) return jcol;
    }
    if (verbose) _unknownName(name);

    return -1;
  }

  Id DbData::_searchByUID(Id uniqueIndex) const
  {
    DbOptim::incrementCounter("DbData::_searchByUID");

    auto it = _uidToColMap.find(uniqueIndex);
    if (it != _uidToColMap.end()) return it->second;

    return -1;
  }

  // Build a ColID from a valid column index using existing DbData members
  ColID DbData::_makeColIDFromIndex(Id icol) const
  {
    ColID colid(icol);
    colid._setName(_cols[icol].getName());
    colid._setRoleID(_roleIDs[icol]);
    colid._setUID(_cols[icol].getUniqueIndex());
    return colid;
  }

  /**
   * @brief Returns the Column index corresponding to the given Column Identifier (ColID)
   *
   * @param colid Column Identifier
   * @param verbose Whether to print error messages if the Column is not found (default = true)
   * @return std::optional<Id>
   *
   * @remark: The Column Identifier (ColID) is searched in the following order:
   * - by Column index
   * - by Column Name
   * - by Column Role (and Index)
   */
  std::optional<Id>
    DbData::_getColumnIndex(const ColID& colid, bool verbose) const
  {
    Id icol0 = -1;

    // 1. Identification by Index
    auto icol = colid._getICol();
    if (icol >= 0)
    {
      icol0 = icol;
    }

    // 2. Identification By Name (with regexp matching)
    else if (!colid._getName().empty())
    {
      icol0 = _searchByName(colid._getName(), verbose);
      if (icol0 < 0) return std::nullopt;
    }

    // 3. Identification by Role
    else if (colid._getRole().isDifferent(ERole::UNDEFINED))
    {
      icol0 = _searchByRole(colid._getRoleID(), verbose);
      if (icol0 < 0) return std::nullopt;
    }

    // 4. No valid identifier provided
    else
    {
      if (verbose)
      {
        messerr(
          "Column Identifier is invalid: it must contain either a valid "
          "index, a name, or a role.");
      }
      return std::nullopt;
    }

    // Check if the UID information (if any) is consistent with the found Column
    icol0 = _checkUID(colid, icol0);
    if (icol0 < 0) return std::nullopt;

    // Check the version number
    if (!_checkVersion(colid, icol0)) return std::nullopt;

    return icol0;
  }

  /**
   * @brief Returns a list of ColIDs corresponding to the given Column Identifier (ColID)
   *
   * @param multid Multi-Column Identifier
   *
   * @remark: The Column Identifier (ColID) is searched in the following order:
   * - by Column indices
   * - by Column Names
   * - by Column Roles (and Ranks)
   *
   * @note:
   * - the order of the input columns in 'multid' is maintained
   * (as long as duplicate column references are suppressed).
   * - the invalid column references are ignored
   */
  ColIDs DbData::resolveMultID(const MultID& multid) const
  {
    // 1. Direct ColIDs provided
    const ColIDs& directColIDs = multid._getColIDs();
    if (!directColIDs.empty())
    {
      return directColIDs;
    }

    auto ncols = getNColumns();
    ColIDs colids;
    if (ncols <= 0) return colids;

    // Local utility to add an index if it is valid and not already present (preserves order)
    std::unordered_set<Id> seen;
    auto add_unique = [&](Id icol)
    {
      if (icol >= 0 && icol < ncols && seen.insert(icol).second)
      {
        colids.push_back(_makeColIDFromIndex(icol));
      }
    };

    // 2. Selection by column index list (icols)
    const VectorInt& icols = multid._getICols();
    if (!icols.empty())
    {
      colids.reserve(icols.size());
      seen.reserve(icols.size());
      for (Id icol: icols)
      {
        add_unique(icol);
      }
      return colids;
    }

    // 3. Selection by names (with expansion)
    const VectorString& names = multid._getNames();
    if (!names.empty())
    {
      DbOptim::incrementCounter("DbData::resolveMultID::byName");

      const VectorString matchNames = expandList(getNames(), names);
      colids.reserve(matchNames.size());
      seen.reserve(matchNames.size());
      for (const auto& matchName: matchNames)
      {
        const Id icol = _searchByName(matchName, false);
        if (isValidColumn(icol))
        {
          add_unique(icol);
        }
      }
      return colids;
    }

    // 4. Selection by role (all indices for this role, sorted by ascending index via _roleToColMap)
    const ERole& role = multid._getRole();
    if (role.isDifferent(ERole::UNDEFINED))
    {
      DbOptim::incrementCounter("DbData::resolveMultID::byRole");

      // _roleToColMap is ordered by RoleID (so by ascending index for a given ERole)
      auto it = _roleToColMap.lower_bound(RoleID(role, 0));
      while (it != _roleToColMap.end() && it->first.getRole().isEqual(role))
      {
        add_unique(it->second);
        ++it;
      }
      return colids;
    }

    return colids;
  }

} // namespace gstlrn
