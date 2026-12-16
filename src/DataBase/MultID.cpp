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
#include "DataBase/MultID.hpp"

namespace gstlrn
{
  MultID::MultID(const String& name)
    : _icols()
    , _names()
    , _role(ERole::UNDEFINED)
    , _colids()
  {
    _names.push_back(name);
  }

  MultID::MultID(const VectorInt& icols)
    : _icols(icols)
    , _names()
    , _role(ERole::UNDEFINED)
    , _colids()
  {
  }

  MultID::MultID(const VectorString& names)
    : _icols()
    , _names(names)
    , _role(ERole::UNDEFINED)
    , _colids()
  {
  }

  MultID::MultID(const ERole& role)
    : _icols()
    , _names()
    , _role(role)
    , _colids()
  {
  }

  MultID::MultID(Id icol)
    : _icols()
    , _names()
    , _role(ERole::UNDEFINED)
    , _colids()
  {
    _icols.push_back(icol);
  }

  MultID::MultID(const ColIDs& colids)
    : _icols()
    , _names()
    , _role(ERole::UNDEFINED)
    , _colids(colids)
  {
  }

  MultID MultID::create(const ColIDs& colids)
  {
    return MultID(colids);
  }

  MultID::MultID(std::initializer_list<const char*> names)
    : _icols()
    , _names()
    , _role(ERole::UNDEFINED)
  {
    for (const auto& name: names)
    {
      _names.push_back(String(name));
    }
  }

  MultID::MultID(std::initializer_list<String> names)
    : _icols()
    , _names(names)
    , _role(ERole::UNDEFINED)
  {
  }

  MultID::MultID(std::initializer_list<Id> icols)
    : _icols(icols)
    , _names()
    , _role(ERole::UNDEFINED)
  {
  }

  String MultID::toString(const AStringFormat* strfmt) const
  {
    DECLARE_UNUSED(strfmt);
    std::stringstream sstr;

    if (!_names.empty())
    {
      sstr << "Names: ";
      for (const auto& name: _names)
      {
        sstr << name << " ";
      }
      return sstr.str();
    }

    if (!_icols.empty())
    {
      sstr << "Column Indices: ";
      for (const auto& icol: _icols)
      {
        sstr << icol << " ";
      }
      return sstr.str();
    }

    if (_hasRoleDefined())
    {
      sstr << "Role: " << _role.getKey() << ", ";
    }
    return sstr.str();
  }

  bool MultID::_hasRoleDefined() const
  {
    return _role.isDifferent(ERole::UNDEFINED);
  }

  MultID MultID::create(const String& name)
  {
    return MultID(name);
  }

  MultID MultID::create(const VectorInt& icols)
  {
    return MultID(icols);
  }

  MultID MultID::create(const ERole& role)
  {
    return MultID(role);
  }

  MultID MultID::create(const MultID& multid)
  {
    return MultID(multid);
  }

} // namespace gstlrn
