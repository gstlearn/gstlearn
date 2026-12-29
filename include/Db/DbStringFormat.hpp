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

#include "Basic/AStringFormat.hpp"
#include "Basic/AStringable.hpp"
#include "Basic/VectorNumT.hpp"
#include "Basic/VectorT.hpp"
#include "gstlearn_export.hpp"

#include "geoslib_define.h"

namespace gstlrn
{
  static constexpr unsigned char FLAG_SUMMARY = 1; //!< Summary
  static constexpr unsigned char FLAG_VARS = 2; //!< Field names
  static constexpr unsigned char FLAG_EXTEND = 4; //!< Db extension
  static constexpr unsigned char FLAG_STATS = 8; //!< Variable statistics
  static constexpr unsigned char FLAG_ARRAY = 16; //!< Variable contents
  static constexpr unsigned char FLAG_LOCATOR = 32; //!< Variable Locators

  /**
   * @brief Class to define the options used to print the contents of a Db object
   *
   * The constructor if the class allows to define the options used to print the contents of a Db object.
   * The options are defined by a set of flags, which can be combined using the bitwise OR operator.
   * The flags are:
   * - FLAG_SUMMARY: Print a summary of the Db
   * - FLAG_VARS: Print the field names
   * - FLAG_EXTEND: Print the Db extension
   * - FLAG_STATS: Print the variable statistics
   * - FLAG_ARRAY: Print the variable contents
   * - FLAG_LOCATOR: Print the variable locators
   *
   * The set of flags has been designed to allow transcription in different languages.
   * The following line give examples of how to instantiate the class:
   * auto dbfmt = DbStringFormat(FLAG_SUMMARY | FLAG_STATS, {"var1", "var2"}); (in C++)
   * dbfmt = gl.DbStringFormat(gl.FLAG_SUMMARY | gl.FLAG_STATS, ["var1", "var2"]) (in Python)
   * dbfmt = DbStringFormat(FLAG_SUMMARY() + FLAG_STATS(), c("var1", "var2")) (in R)
   */
  class GSTLEARN_EXPORT DbStringFormat: public AStringable, public AStringFormat
  {
  public:
    DbStringFormat(
      unsigned char params = FLAG_SUMMARY | FLAG_VARS,
      const VectorString& names = VectorString(),
      const VectorInt& cols = VectorInt(),
      bool useSel = true,
      bool useCategory = false);
    DbStringFormat(const DbStringFormat& r);
    DbStringFormat& operator=(const DbStringFormat& r);
    virtual ~DbStringFormat();

    /// Interface to AStringable
    String
      toString(const AStringFormat& strfmt = AStringFormat()) const override;

    static DbStringFormat* create(
      unsigned char params = FLAG_SUMMARY | FLAG_VARS,
      const VectorString& names = VectorString(),
      const VectorInt& cols = VectorInt(),
      bool useSel = true,
      bool useCategory = false);

    const VectorInt& getCols() const { return _cols; }

    bool getUseSel() const { return _useSel; }

    bool getUseCategory() const { return _useCategory; }

    bool getShowUID() const { return _showUID; }

    const VectorString& getNames() const { return _names; }

    bool matchSummary() const { return _matchFlag(FLAG_SUMMARY); }

    bool matchVars() const { return _matchFlag(FLAG_VARS); }

    bool matchExtend() const { return _matchFlag(FLAG_EXTEND); }

    bool matchStats() const { return _matchFlag(FLAG_STATS); }

    bool matchArray() const { return _matchFlag(FLAG_ARRAY); }

    bool matchLocator() const { return _matchFlag(FLAG_LOCATOR); }

  private:
    bool _matchFlag(unsigned char flag) const;

  private:
    unsigned char _params;
    VectorInt _cols;
    VectorString _names;
    bool _useSel;
    bool _useCategory;
    Id _mode;
    bool _showUID;
  };
} // namespace gstlrn
