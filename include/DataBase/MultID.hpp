/******************************************************************************/
/*                                                                            */
/*                            gstlearn C++ Library                            */
/*                                                                            */
/* Copyright (c) (2025) MINES Paris / ARMINES                                 */
/* Authors: gstlearn Team                                                     */
/* Website: https://gstlearn.org                                              */
/* License: BSD 3-clause                                                      */
/*                                                                            */
/******************************************************************************/
#pragma once

#include "Basic/AStringable.hpp"
#include "Basic/VectorNumT.hpp"
#include "DataBase/ColID.hpp"
#include "Enum/ERole.hpp"
#include "geoslib_define.h"
#include "gstlearn_export.hpp"

#include <initializer_list>

namespace gstlrn
{
  /**
   * @brief This class describes a set of Columns in a DbData. They can be described by:
   * - their column index
   * - their name (unique in the Data Base)
   * - their Role (name and index)
   * Note that the Column Name(s) can take the regexp syntax into account,
   * allowing to select a set of Columns by their name(s) adding the '*' special symbol.
   *
   * Two special entries have been provided:
   * - using a single Name, as this name can be inflated to many names using the '*' special symbol
   * - using a single Column Index: this entry is weird as it only corresponds to a single column.
   * Nevertheless, it is provided for consistency with the other entries, and to allow a single column selection.
   *
   * The aim of this class is to return internally a list of ColID(s), where one Colid is assigned
   * to each one of the targeted Columns.
   */
  class GSTLEARN_EXPORT MultID: public AStringable
  {
  public:
    MultID(const String& name);
    MultID(const VectorString& names);
    MultID(const VectorInt& icols);
    MultID(const ERole& role);
    MultID(Id icol);
    MultID(const ColIDs& colids);

#ifndef SWIG
    template<int N>
    MultID(const char (&name)[N])
      : MultID(String(name))
    {
    }

    MultID(std::initializer_list<const char*> names);
    MultID(std::initializer_list<String> names);
    MultID(std::initializer_list<Id> icols);
#endif

    /// AStringable Interface
    String
      toString(const AStringFormat& strfmt = AStringFormat()) const override;

    /**
     * Factory helpers mainly intended for language bindings (SWIG).
     */
#ifndef SWIG
    static MultID create(const String& name);
    static MultID create(const VectorString& names);
    static MultID create(const VectorInt& icols);
    static MultID create(const ERole& role);
    static MultID create(const ColIDs& colids);
    static MultID create(const MultID& MultID);
#endif

  protected:
    void _setNames(const VectorString& names) { _names = names; }

    void _setICols(const VectorInt& icols) { _icols = icols; }

    void _setERole(const ERole& role) { _role = role; }

    void _setColIDs(const ColIDs& colids) { _colids = colids; }

    const VectorString& _getNames() const { return _names; }

    const VectorInt& _getICols() const { return _icols; }

    const ERole& _getRole() const { return _role; }

    const ColIDs& _getColIDs() const { return _colids; }

    bool _hasRoleDefined() const;

  private:
    VectorInt _icols{};
    VectorString _names{};
    ERole _role{ERole::UNDEFINED};
    ColIDs _colids{};

    friend class DbData;
  };

} // namespace gstlrn
