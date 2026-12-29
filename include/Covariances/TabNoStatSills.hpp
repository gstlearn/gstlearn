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

#include "Basic/ICloneable.hpp"
#include "Covariances/TabNoStat.hpp"
#include "Enum/EConsElem.hpp"

namespace gstlrn
{
  class GSTLEARN_EXPORT TabNoStatSills: public TabNoStat
  {
  public:
    TabNoStatSills();
    TabNoStatSills(const TabNoStatSills& m);
    TabNoStatSills& operator=(const TabNoStatSills& m);
    virtual ~TabNoStatSills();

    IMPLEMENT_CLONING(TabNoStatSills)

    bool isDefinedForVariance() const;
    Id getNSills() const;

    String
      toString(const AStringFormat& strfmt = AStringFormat()) const override;

  private:
    bool _isValid(const EConsElem& econs) const override;
  };
} // namespace gstlrn
