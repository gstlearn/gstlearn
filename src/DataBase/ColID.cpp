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
#include "DataBase/ColID.hpp"

namespace gstlrn
{
  // Kept for SWIG, which currently resolves this overload more reliably than
  // the std::string_view constructor.
  ColID::ColID(const std::string& name, Id version)
    : ColID(std::string_view(name), version)
  {
  }

  ColID::ColID()
    : _icol(-1)
    , _name()
    , _roleID()
    , _version(0)
  {
  }

  ColID::ColID(const std::string_view name, Id version)
    : _icol(-1)
    , _name(name)
    , _roleID()
    , _version(version)
  {
  }

  ColID::ColID(Id icol, Id version)
    : _icol(icol)
    , _name()
    , _roleID()
    , _version(version)
  {
  }

  ColID::ColID(const RoleID& roleID, Id version)
    : _icol(-1)
    , _name()
    , _roleID(roleID)
    , _version(version)
  {
  }

  ColID::ColID(const ERole& role, Id version)
    : _icol(-1)
    , _name()
    , _roleID(role, 0)
    , _version(version)
  {
  }

  bool ColID::hasRoleDefined() const
  {
    return _roleID.getRole().isDifferent(ERole::UNDEFINED);
  }

#ifndef SWIG
  ColID ColID::create(std::string_view name, Id version)
  {
    return ColID(name, version);
  }

  ColID ColID::create(Id icol, Id version)
  {
    return ColID(icol, version);
  }

  ColID ColID::create(const RoleID& roleID, Id version)
  {
    return ColID(roleID, version);
  }

  ColID ColID::create(const ColID& colid, Id version)
  {
    ColID res(colid);
    if (version != 0) res.setVersion(version);
    return res;
  }
#endif

  void ColID::clear()
  {
    _icol = -1;
    _name.clear();
    _roleID = RoleID(ERole::UNDEFINED, 0);
    _version = 0;
    _uid = -1;
  }

  String ColID::toString(const AStringFormat* strfmt) const
  {
    DECLARE_UNUSED(strfmt);
    std::stringstream sstr;

    sstr << "Name: " << _name << "\n";
    sstr << "Column Index: " << _icol << "\n";
    sstr << "Role: " << _roleID.getName() << "\n";
    sstr << "Version: " << _version << "\n";

    return sstr.str();
  }

  bool ColID::empty() const
  {
    return (
      _icol < 0 && _name.empty() && _roleID.getRole().isEqual(ERole::UNDEFINED)
      && _uid < 0);
  }

  // This temporary method has been designed to get the UID of the first item of a ColIDs object.
  // It is used when the function called needs an UID rather than the ColIDs directly.
  Id getUIDFromColIDs(const ColIDs& colids, Id shift)
  {
    if (colids.empty()) return -1;
    if (static_cast<Id>(colids.size()) <= shift) return -1;
    return colids[shift].getUID();
  }

} // namespace gstlrn
