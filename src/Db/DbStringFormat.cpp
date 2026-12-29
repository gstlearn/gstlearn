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
#include "Db/DbStringFormat.hpp"
#include "Basic/String.hpp"

namespace gstlrn
{
  DbStringFormat::DbStringFormat(
    unsigned char params,
    const VectorString& names,
    const VectorInt& cols,
    bool useSel,
    bool useCategory)
    : AStringable()
    , AStringFormat(1)
    , _params(params)
    , _cols(cols)
    , _names(names)
    , _useSel(useSel)
    , _useCategory(useCategory)
    , _mode(1)
    , _showUID(false)
  {
  }

  DbStringFormat::DbStringFormat(const DbStringFormat& r)
    : AStringable(r)
    , AStringFormat(r)
    , _params(r._params)
    , _cols(r._cols)
    , _names(r._names)
    , _useSel(r._useSel)
    , _useCategory(r._useCategory)
    , _mode(r._mode)
    , _showUID(r._showUID)
  {
  }

  DbStringFormat& DbStringFormat::operator=(const DbStringFormat& r)
  {
    if (this != &r)
    {
      AStringable::operator=(r);
      AStringFormat::operator=(r);
      _params = r._params;
      _cols = r._cols;
      _names = r._names;
      _useSel = r._useSel;
      _useCategory = r._useCategory;
      _mode = r._mode;
      _showUID = r._showUID;
    }
    return *this;
  }

  DbStringFormat::~DbStringFormat() {}

  String DbStringFormat::toString(const AStringFormat* strfmt) const
  {
    DECLARE_UNUSED(strfmt);

    std::stringstream sstr;

    sstr << toStrTitle(1, "Db Format Specification");

    if (_matchFlag(FLAG_SUMMARY)) sstr << "- Summary" << std::endl;
    if (_matchFlag(FLAG_VARS))
      sstr << "- Variable characteristics" << std::endl;
    if (_matchFlag(FLAG_EXTEND)) sstr << "- Data Base Extension" << std::endl;
    if (_matchFlag(FLAG_STATS))
      sstr << "- Statistics on Variables" << std::endl;
    if (_matchFlag(FLAG_ARRAY)) sstr << "- Printout of Variables" << std::endl;
    if (_matchFlag(FLAG_LOCATOR)) sstr << "- Locator Assignments" << std::endl;

    if (!_cols.empty())
      sstr << "- Statistics on following columns: " << _cols.toString()
           << std::endl;

    if (!_names.empty())
      sstr << "- Statistics on following variables: " << _names.toString()
           << std::endl;

    if (_useSel)
      sstr << "- Takes the Selection into account (if available)" << std::endl;

    if (_useCategory)
      sstr << "- Statistics are performed on Categorical values" << std::endl;
    else
      sstr << "- Statistics are performed on Real values" << std::endl;

    return sstr.str();
  }

  bool DbStringFormat::_matchFlag(unsigned char flag) const
  {
    unsigned char reste = _params & flag;
    return (reste > 0);
  }

  DbStringFormat* DbStringFormat::create(
    unsigned char params,
    const VectorString& names,
    const VectorInt& cols,
    bool useSel,
    bool useCategory)
  {
    return new DbStringFormat(params, names, cols, useSel, useCategory);
  }

} // namespace gstlrn
