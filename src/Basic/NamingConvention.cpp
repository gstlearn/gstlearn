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
#include "Basic/NamingConvention.hpp"
#include "Basic/String.hpp"
#include "Db/Db.hpp"

#include <string>

namespace gstlrn
{
  // Default value for the Style used for Variable encoding
  bool NamingConvention::Old_Style_status = false;

  /**
   * @brief Activate or deactivate the old naming convention.
   *
   * This method is provided for compatibility with the historical naming
   * convention.
   *
   * @param status If true, activate the old naming convention.
   * @param verbose If true, display a message indicating the change in naming convention.
   */
  void NamingConvention::setOldStyle(bool status, bool verbose)
  {
    if (verbose && status && !Old_Style_status)
    {
      message(
        "NamingConvention::setOldStyle: Activating the Old Style for naming "
        "variables in Db\n");
      message("This feature is deprecated and will be abandoned soon\n");
    }
    Old_Style_status = status;
  }

  bool NamingConvention::isOldStyle()
  {
    return Old_Style_status;
  }

  NamingConvention::NamingConvention(
    const String& prefix,
    bool flag_varname,
    bool flag_qualifier,
    bool flag_locator,
    const ELoc& locatorOutType,
    const String& delim,
    bool cleanSameLocator)
    : AStringable()
    , _prefix(prefix)
    , _delim(delim)
    , _flagVarname(flag_varname)
    , _flagQualifier(flag_qualifier)
    , _flagLocator(flag_locator)
    , _locatorOutType(locatorOutType)
    , _cleanSameLocator(cleanSameLocator)
  {
  }

  NamingConvention::NamingConvention(const NamingConvention& m)
    : AStringable(m)
    , _prefix(m._prefix)
    , _delim(m._delim)
    , _flagVarname(m._flagVarname)
    , _flagQualifier(m._flagQualifier)
    , _flagLocator(m._flagLocator)
    , _locatorOutType(m._locatorOutType)
    , _cleanSameLocator(m._cleanSameLocator)
  {
  }

  NamingConvention& NamingConvention::operator=(const NamingConvention& m)
  {
    if (this != &m)
    {
      AStringable::operator=(m);
      _prefix = m._prefix;
      _locatorOutType = m._locatorOutType;
      _flagVarname = m._flagVarname;
      _flagQualifier = m._flagQualifier;
      _flagLocator = m._flagLocator;
      _delim = m._delim;
      _cleanSameLocator = m._cleanSameLocator;
    }
    return *this;
  }

  NamingConvention::~NamingConvention() {}

  /**
   * @brief Create a NamingConvention object.
   *
   * This static method is a convenience function for creating a
   * NamingConvention object with the specified naming options.
   *
   * @param prefix Prefix used for naming the output variables.
   * @param flag_varname If true, the variable name is included in the
   * generated name.
   * @param flag_qualifier If true, the qualifier is included in the
   * generated name.
   * @param flag_locator If true, a locator is assigned to the output
   * variables.
   * @param locatorOutType Type of locator assigned to the output variables.
   * @param delim Delimiter used to separate the components of the generated
   * name.
   * @param cleanSameLocator If true, variables with the same locator are
   * cleaned beforehand.
   * @return Pointer to the newly created NamingConvention object.
   */
  NamingConvention* NamingConvention::create(
    const String& prefix,
    bool flag_varname,
    bool flag_qualifier,
    bool flag_locator,
    const ELoc& locatorOutType,
    const String& delim,
    bool cleanSameLocator)
  {
    return new NamingConvention(
      prefix, flag_varname, flag_qualifier, flag_locator, locatorOutType, delim,
      cleanSameLocator);
  }

  /**
   * @brief Generate names for output variables.
   *
   * The generated names are assigned to the output variables starting at
   * the specified attribute index. Depending on the options of the
   * NamingConvention object, the input variable name and qualifier can be
   * included in the generated names.
   *
   * The output variables can also be assigned the configured locator.
   *
   * @param names Names of the input variables.
   * @param nvar Number of variables.
   * @param dbout Output Db containing the variables to be named.
   * @param iattout_start Index of the first output variable.
   * @param qualifier Qualifier describing the output variables.
   * @param nitems Number of items generated for each variable.
   * @param flagSetLocator If true, assign the configured locator to the
   * output variables.
   * @param locatorShift Shift applied when assigning the locator.
   */
  void NamingConvention::_setOutput(
    const VectorString& names,
    Id nvar,
    Db* dbout,
    Id iattout_start,
    const String& qualifier,
    Id nitems,
    bool flagSetLocator,
    Id locatorShift) const
  {
    // If (starting) UID is negative, simply skip the naming process
    // (this is a common case when no output variable is created)
    if (iattout_start < 0) return;

    // The corresponding column may have been deleted in the meantime,
    // so we check that the UID is still valid
    if (!dbout->isUIDValid(iattout_start)) return;

    VectorString nameloc;
    nvar = _getNames(names, nvar, nameloc);

    VectorString outnames;
    _setNames(dbout, iattout_start, nameloc, nvar, qualifier, nitems, outnames);

    if (flagSetLocator)
      setLocators(dbout, iattout_start, nvar, nitems, locatorShift);

    if (Db::isOldStyle())
    {
      // In the case of Old_Style storage, the output variable in the multiversion case,
      // must be replaced by a set of monoversion columns.
      _setMultipleVariables(dbout, outnames);
    }
  }

  Id NamingConvention::_getNames(
    const VectorString& names,
    Id nvar,
    VectorString& nameloc)
  {
    nameloc = names;
    if (nameloc.empty())
    {
      // 'names' is not provided, 'nvar' prevails (if not defined, it is set to 1)
      if (nvar <= 0) nvar = 1;
    }
    else
    {
      // 'names' is provided
      auto namesize = static_cast<Id>(nameloc.size());
      if (nvar <= 0)
      {
        // If 'nvar' is not defined, argument 'names' prevails
        nvar = namesize;
      }
      else
      {
        // 'names' and 'nvar' are both defined: 'nvar' prevails
        if (namesize == 1 && nvar > 1)
        {
          // Particular case where 'nvar' > 1 but 'names' contains a single name: the name is expanded
          nameloc = generateMultipleNames(names[0], nvar);
        }
        else
        {
          // 'names' and 'nvar' are both defined: 'names' is reset to 'nvar' if needed
          nameloc.resize(nvar);
        }
      }
    }
    return nvar;
  }

  void NamingConvention::_setMultipleVariables(
    Db* dbout,
    const VectorString& names) const
  {
    if (dbout == nullptr) return;
    if (names.empty()) return;
    Id number = static_cast<Id>(names.size());
    for (Id i = 0; i < number; i++)
    {
      const auto& name = names[i];

      // Check if the variable is multiversion
      auto nversions = dbout->getNVersions(name);
      if (nversions <= 1) continue;

      // The variable is multiversion: replace it by a set of monoversion columns
      dbout->extractAllVersions(name, _locatorOutType, true, true);
    }
  }

  /**
   * @brief Assign the configured locator to output variables.
   *
   * The locator is assigned to a set of output variables starting at
   * `iattout_start`.
   *
   * @param dbout Output Db containing the variables.
   * @param iattout_start Index of the first variable receiving the locator.
   * @param nvar Number of variables.
   * @param nitems Number of items associated with each variable.
   * @param locatorShift Shift applied when assigning the locator.
   */
  void NamingConvention::setLocators(
    Db* dbout,
    Id iattout_start,
    Id nvar,
    Id nitems,
    Id locatorShift) const
  {
    if (!_flagLocator || _locatorOutType == ELoc::UNDEFINED) return;

    // Erase already existing locators of the same Type
    // (this is only done if you are not precisely adding higher order version for given locator)
    if (_cleanSameLocator && locatorShift == 0)
      dbout->clearLocators(_locatorOutType);

    // Set the locator for all variables
    for (Id ecr = 0; ecr < nvar * nitems; ecr++)
      dbout->setLocator(
        dbout->fromUID(iattout_start + ecr), _locatorOutType,
        ecr + locatorShift);
  }

  Id NamingConvention::_getNameCount(const VectorString& names, Id nvar)
  {
    if (nvar <= 0)
    {
      // Argument 'nvar' is not defined yet
      if (names.empty()) return 1;
      return static_cast<Id>(names.size());
    }

    // Argument 'nvar' is provided: is it consistent with 'names'
    if (names.empty()) return nvar;

    // Both 'nvar' and 'names' are provided. For safety reasons,
    // the number of variables is the minimum between the two
    return MIN(nvar, static_cast<Id>(names.size()));
  }

  void NamingConvention::_setNames(
    Db* dbout,
    Id iattout_start,
    const VectorString& names,
    Id nvar,
    const String& qualifier,
    Id nitems,
    VectorString& outnames) const
  {
    auto nloc = _getNameCount(names, nvar);
    outnames = _createNames(names, nloc, qualifier, nitems);

    VectorInt iuids;
    VectorString reservedList;
    for (Id ivar = 0, ecr = 0; ivar < nloc; ivar++)
    {
      for (Id item = 0; item < nitems; item++, ecr++)
      {
        auto iuid = iattout_start + ecr;
        iuids.push_back(iuid);
        reservedList.push_back(dbout->getName(dbout->fromUID(iuid)));
      }
    }
    auto navoid = static_cast<Id>(reservedList.size());

    correctNamesForDuplicates(outnames, dbout->getAllNames(), reservedList);

    for (Id i = 0; i < navoid; i++)
    {
      dbout->setName(dbout->fromUID(iuids[i]), outnames[i]);
    }
  }

  VectorString NamingConvention::_createNames(
    const VectorString& names,
    Id nvar,
    const String& qualifier,
    Id nitems) const
  {
    VectorString outnames;

    for (Id ivar = 0; ivar < nvar; ivar++)
    {
      // Variable 'local' defined for each variable, is:
      // - extracted from the array 'names' (if defined)
      // - generated as the rank of the variable (if several)
      String loc_varname;
      String loc_number;
      if (_flagVarname)
      {
        if (static_cast<Id>(names.size()) == nvar) loc_varname = names[ivar];
        if (loc_varname.empty() && nvar > 1)
        {
          if (isOldStyle())
            loc_varname = std::to_string(ivar + 1);
          else
            loc_varname = concatenateString("V", ivar + 1, "");
        }
      }
      else
      {
        // Build the rank from the variable number (possibly overwritten by item number)
        if (nvar > 1)
        {
          if (isOldStyle())
            loc_number = std::to_string(ivar + 1);
          else
            loc_number = concatenateString("V", ivar + 1, "");
        }
      }

      for (Id item = 0; item < nitems; item++)
      {
        String loc_qualifier;

        if (_flagQualifier)
        {
          loc_qualifier = qualifier;
          if (nitems > 1)
          {
            if (isOldStyle())
              loc_number = std::to_string(item + 1);
            else
              loc_number = concatenateString("S", item + 1, "");
          }
        }

        // Compose the variable name
        String name = concatenateStrings(
          _delim, _prefix, loc_varname, loc_qualifier, loc_number);

        if (name.empty()) name = "Dummy";
        outnames.push_back(name);
      }
    }
    return outnames;
  }

  String NamingConvention::toString(const AStringFormat* /*strfmt*/) const
  {
    std::stringstream sstr;

    sstr << toStrTitle(0, "Naming Convention");
    sstr << "- Prefix  = " << _prefix << std::endl;
    sstr << "- Delimitor = '" << _delim << "'" << std::endl;
    sstr << "- Add the Variable Name = " << _flagVarname << std::endl;
    sstr << "- Add the Qualifier     = " << _flagQualifier << std::endl;
    sstr << "- Assign a Locator to output variables = " << _flagLocator
         << std::endl;
    sstr << "- Type of assigned locator = " << _locatorOutType.getDescr()
         << std::endl;
    sstr << "- Clean any other similar locator = " << _cleanSameLocator
         << std::endl;

    return sstr.str();
  }

  /**
   * @brief Generate a variable name according to the naming convention.
   *
   * This static method provides a way to generate a variable name without
   * creating a NamingConvention object.
   *
   * Depending on the arguments, the generated name can include the input
   * variable name, variable rank, simulation rank and an extension.
   *
   * @param prefix Prefix used in the generated name.
   * @param db Db containing the input variable names. May be nullptr when
   * the variable name is not required.
   * @param ivar Index of the input variable.
   * @param nvar Number of variables.
   * @param isimu Index of the simulation.
   * @param nbsimu Number of simulations.
   * @param extension Additional extension appended to the generated name.
   * @param delim Delimiter used to separate the different components.
   * @return Generated variable name.
   */
  String NamingConvention::getNameEncoded(
    const String& prefix,
    const Db* db,
    Id ivar,
    Id nvar,
    Id isimu,
    Id nbsimu,
    const String& extension,
    const String& delim)
  {
    String loc_varname;
    if (db != nullptr)
    {
      if (db->getNLoc(ELoc::Z) > 0)
        loc_varname = db->getName(RoleID(ERole::Z, ivar));
    }
    else
    {
      if (ivar < 0)
      {
        loc_varname = "*";
      }
      else
      {
        if (nvar > 1 && ivar > 0)
          loc_varname = concatenateString("V", ivar, "");
      }
    }

    String loc_qualifier;
    if (!extension.empty())
    {
      loc_qualifier = extension;
    }
    else
    {
      if (isimu < 0)
      {
        loc_qualifier = "*";
      }
      else
      {
        if (nbsimu > 1 && isimu > 0)
          loc_qualifier = concatenateString("S", isimu, "");
      }
    }

    String name = concatenateStrings(delim, prefix, loc_varname, loc_qualifier);
    if (name.empty()) name = "Dummy";

    return name;
  }

  /**
   * @brief Operate the renaming of a single variable in a Db according to the naming convention.
   *
   * @param dbout Db file containing the variable to be renamed.
   * @param colid Column descriptor of the variable to be renamed.
   * @param radix Radix of the new Name
   * @param name Suffix of the new Name (if not defined, the name is set to 'qualifier')
   * @param flagSetRole When TRUE, set the locator (as defined in NamingConvetion class)
   * @param roleIndex Index of the Role
   */
  void NamingConvention::setOneColumn(
    Db* dbout,
    const ColID& colid,
    const String& radix,
    const String& name,
    bool flagSetRole,
    Id roleIndex) const
  {
    auto iuid = dbout->getUID(colid);
    _setOutput({name}, 1, dbout, iuid, radix, 1, flagSetRole, roleIndex);
  }

  /**
   * @brief Generate names for output variables.
   *
   * The generated names are assigned to the output variables starting at
   * the specified attribute index. Depending on the options of the
   * NamingConvention object, the input variable name and qualifier can be
   * included in the generated names.
   *
   * The output variables can also be assigned the configured locator.
   *
   * @param dbout Output Db containing the variables to be named.
   * @param colids Set of Column Identifiers of the output variable.
   * @param radix Radix describing the output variables.
   * @param names Names of the input variables.
   * @param nitems Number of items generated for each variable.
   * @param flagSetRole If true, assign the configured role to the output variables.
   * @param roleIndex Index of the role to be assigned.
   */
  void NamingConvention::setMultiColumns(
    Db* dbout,
    const ColIDs& colids,
    const String& radix,
    const VectorString& names,
    Id nitems,
    bool flagSetRole,
    Id roleIndex) const
  {
    auto number = static_cast<Id>(colids.size());
    if (number <= 0) return;

    if (nitems <= 0) nitems = 1;
    auto nvar = number / nitems;

    // For the time being, the variables are assumed to be allocated continuously.
    // Then it suffices to consider the UID of the first variable to derive the whole set
    // TODO: this should be improved to allow for non-continuous allocation of the variable
    auto iuid0 = getUIDFromColIDs(colids);
    _setOutput(
      names, nvar, dbout, iuid0, radix, nitems, flagSetRole, roleIndex);
  }
} // namespace gstlrn
