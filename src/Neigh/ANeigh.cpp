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
#include "geoslib_old_f.h"

#include "Basic/OptDbg.hpp"
#include "Basic/SerializeHDF5.hpp"
#include "Db/Db.hpp"
#include "Db/DbGrid.hpp"
#include "Neigh/ANeigh.hpp"
#include "Neigh/NeighBench.hpp"
#include "Neigh/NeighMoving.hpp"
#include "Neigh/NeighUnique.hpp"

#include <algorithm>
#include <cmath>

namespace gstlrn
{
  // Value for the Maximum Number of Samples for returning a Unique Neighborhood
  // (when the Neighborhood is constructed by default)
  Id _maxSampleNumberForUnique = 500;

  void ANeigh::setMaximumSampleNumberForUnique(Id number)
  {
    _maxSampleNumberForUnique = number;
  }

  Id ANeigh::getMaxSampleNumberForUnique()
  {
    return _maxSampleNumberForUnique;
  }

  ANeigh::ANeigh(const ASpaceSharedPtr& space)
    : ASpaceObject(space)
    , ASerializable()
    , _dbin(nullptr)
    , _dbout(nullptr)
    , _dbgrid(nullptr)
    , _iechMemo(-1)
    , _flagSimu(false)
    , _flagXvalid(false)
    , _flagKFold(false)
    , _useBallSearch(false)
    , _ballLeafSize(10)
    , _flagIsUnchanged(false)
    , _nbghMemo()
    , _ball()
  {
  }

  ANeigh::ANeigh(const ANeigh& r)
    : ASpaceObject(r)
    , ASerializable(r)
    , _dbin(r._dbin)
    , _dbout(r._dbout)
    , _dbgrid(r._dbgrid)
    , _iechMemo(r._iechMemo)
    , _flagSimu(r._flagSimu)
    , _flagXvalid(r._flagXvalid)
    , _flagKFold(r._flagKFold)
    , _useBallSearch(r._useBallSearch)
    , _ballLeafSize(r._ballLeafSize)
    , _flagIsUnchanged(r._flagIsUnchanged)
    , _nbghMemo(r._nbghMemo)
    , _ball(r._ball)
  {
  }

  ANeigh& ANeigh::operator=(const ANeigh& r)
  {
    if (this != &r)
    {
      ASpaceObject::operator=(r);
      ASerializable::operator=(r);
      _dbin = r._dbin;
      _dbout = r._dbout;
      _dbgrid = r._dbgrid;
      _iechMemo = r._iechMemo;
      _flagSimu = r._flagSimu;
      _flagXvalid = r._flagXvalid;
      _flagKFold = r._flagKFold;
      _useBallSearch = r._useBallSearch;
      _ballLeafSize = r._ballLeafSize;
      _flagIsUnchanged = r._flagIsUnchanged;
      _nbghMemo = r._nbghMemo;
      _ball = r._ball;
    }
    return *this;
  }

  ANeigh::~ANeigh() {}

  Id ANeigh::attach(const Db* dbin, const Db* dbout)
  {
    if (dbin == nullptr || dbout == nullptr) return 1;
    _dbin = dbin;
    _dbout = dbout;

    // Check if the output Db is defined and is a grid
    if (_dbout != nullptr) _dbgrid = dynamic_cast<const DbGrid*>(_dbout);

    // Attach the Ball Tree search (if relevant)

    attachBall();

    setIsChanged();
    return 0;
  }

  Id ANeigh::attachByCoords(const std::vector<SpacePoint>& points)
  {
    _points = points;
    if (!_useBallSearch) return 0;

    _ball.initByCoords(_points, _ballLeafSize, 1);
    return 0;
  }

  void ANeigh::attachBall()
  {
    // Attach the Ball only if the option is switched ON
    if (!_useBallSearch) return;

    // Nothing can be done unless the Input Db is specifiied
    if (_dbin == nullptr) return;

    _ball.init(_dbin, _ballLeafSize, false, 1, false);
  }

  void ANeigh::setIsChanged(bool status)
  {
    _flagIsUnchanged = status;
    _nbghMemo.clear();
  };

  void ANeigh::reset()
  {
    _flagIsUnchanged = false;
    _nbghMemo.clear();
    _iechMemo = -1;
    _flagSimu = false;
    _flagXvalid = false;
    _flagKFold = false;
  }

  /**
   * Generic function for performing neighborhood selection.
   * This function ALWAYS modifies (and resizes) the returned array 'ranks'
   * @param iech_out Rank of the target point (in 'dbout')
   * @param ranks Input / Output vector of neighboring sample ranks
   */
  void ANeigh::select(Id iech_out, VectorInt& ranks)
  {
    // Validating the call with respect to the input and output Dbs
    if ((_dbin == nullptr && _points.empty()) || _dbout == nullptr)
    {
      messageAbort("'dbin' and 'dbout' must have been attached beforehand");
      return;
    }
    if (!_dbout->isSampleIndexValid(iech_out))
    {
      ranks.clear();
      return;
    }

    // Check if the current target coincides with the previous one
    // Then do not do anything (even in presence of collocation)
    if (_isSameTarget(iech_out))
    {
      ranks = _nbghMemo;
      _flagIsUnchanged = true;
      return;
    }

    // Performing the selection of the neighboring samples

    if (hasChanged(iech_out))
    {
      getNeigh(iech_out, ranks);

      // Set the flag telling if neighborhood has changed or not
      // and memorize the new set of ranks
      _checkUnchanged(iech_out, ranks);
    }
    else
    {
      ranks = _nbghMemo;
      _flagIsUnchanged = true;
    }

    // Stop the neighborhood search if not enough point is available
    if (static_cast<Id>(ranks.size()) <= 0) return;
  }

  void ANeigh::selectByCoords(const VectorDouble& coords, VectorInt& ranks)
  {
    getNeighByCoords(coords, ranks);
  }

  void ANeigh::getNeighByCoords(const VectorDouble& coords, VectorInt& ranks)
  {
    DECLARE_UNUSED(coords);
    DECLARE_UNUSED(ranks);
    messerr(
      "Method getNeighByCoords(VectorDouble&, VectorInt&) is not implemented "
      "for "
      "this neighborhood type");
  }

  /**
   * Checks if the current target matches the target previously treated
   * in the same procedure. If match is reached, then there is no need
   * to compute a new neighborhood: use the previous Vector of sample ranks.
   * Store the references of the new 'dbout' and 'iech_out' for next optimizations
   * @param iech_out Rank of the current target sample
   * @return
   */
  bool ANeigh::_isSameTarget(Id iech_out)
  {
    // Check if the target remained unchanged
    bool flagSame = true;
    if (_iechMemo < 0 || iech_out != _iechMemo) flagSame = false;
    if (_nbghMemo.empty()) flagSame = false;

    _flagIsUnchanged = flagSame;
    return flagSame;
  }

  void ANeigh::_checkUnchanged(Id iech_out, const VectorInt& ranks)
  {
    VectorInt rsorted = ranks;
    std::sort(rsorted.begin(), rsorted.end());

    // Check if Neighborhood has changed

    if (_nbghMemo.size() != ranks.size())
      // Two series do not share the same dimension

      _flagIsUnchanged = false;
    else
    {
      // Two (sorted) series have the same size: check if they are equal

      _flagIsUnchanged = (rsorted == _nbghMemo);
    }

    // Store the vector of sample ranks for the current neighborhood search

    _iechMemo = iech_out;
    _nbghMemo = rsorted;
  }

  /** Display the neighborhood characteristics when the debug option is set
   * @param ranks Compressed Vector of sample ranks in neighborhood
   */
  void ANeigh::displayDebug(VectorInt& ranks) const
  {
    if (OptDbg::query(EDbg::NBGH)) _display(ranks, true);
  }

  /****************************************************************************/
  /*!
   **  Print the information selected in the neighborhood
   **
   ** \param[in]  ranks     Array of the data ranks
   ** \li                   -1 if not selected
   ** \li                   >=0 gives the angular sector in ENeigh::MOVING
   ** \param[in]  flagCompress True or False (see remarks)
   **
   ** \remarks - When flagCompress=TRUE, the array ranks[] is dimensioned to the
   ** \remarks number of active samples and ranks[i] gives the absolute rank of
   ** \remarks each active sample,
   ** \remarks - when flagCompress=FALSE, the array ranks[] is dimensioned to the
   ** \remarks total number of samples and ranks[i] gives either -1 (not selected)
   ** \remarks or 0 (if selected). It can even give the angular sector
   ** \remarks if defined in a Moving Neighborhood
   *****************************************************************************/
  void ANeigh::_display(const VectorInt& ranks, bool flagCompress) const
  {
    String string;
    Id ndim = _dbin->getNDim();
    Id nerr = _dbin->getNLoc(ELoc::V);
    Id ncode = _dbin->getNLoc(ELoc::C);
    Id nblex = _dbin->getNLoc(ELoc::BLEX);
    Id nvar = _dbin->getNLoc(ELoc::Z);
    nvar = 0;

    /* Title */

    mestitle(1, "Data selected in neighborhood");

    // Rank
    printElement("Rank");

    // Sample number
    printElement("Sample");

    // Code
    if (ncode > 0) printElement("Code");
    // Coordinates
    for (Id idim = 0; idim < ndim; idim++)
    {
      string = getLocatorName(ELoc::X, idim);
      printElement(string);
    }

    // Variables
    if (nvar > 0)
    {
      for (Id ivar = 0; ivar < nvar; ivar++)
      {
        string = getLocatorName(ELoc::Z, ivar);
        printElement(string);
      }
    }

    // Variance of measurement errors
    if (nerr > 0)
    {
      for (Id ierr = 0; ierr < nerr; ierr++)
      {
        string = getLocatorName(ELoc::V, ierr);
        printElement(string);
      }
    }

    // Variable Block extensions
    if (nblex > 0)
    {
      for (Id idim = 0; idim < ndim; idim++)
      {
        string = getLocatorName(ELoc::BLEX, idim);
        printElement(string);
      }
    }

    // Sector
    if (getType() == ENeigh::MOVING) printElement("Sector");
    message("\n");

    /* Loop on the sample points */

    Id nsel = 0;
    Id number = static_cast<Id>(ranks.size());
    for (Id jech = 0; jech < number; jech++)
    {
      Id iech;
      if (flagCompress)
        iech = ranks[jech];
      else
        iech = jech;
      if (ranks[jech] < 0) continue;

      // Rank
      printElement(nsel + 1);

      // Sample number
      printElement(iech + 1);

      // Code
      if (ncode > 0)
        printElement(static_cast<Id>(_dbin->getValue(ERole::C, iech)));
      // Coordinates
      for (Id idim = 0; idim < ndim; idim++)
        printElement(_dbin->getCoordinate(iech, idim));

      // Variables
      for (Id ivar = 0; ivar < nvar; ivar++)
        printElement(_dbin->getValue(RoleID(ERole::Z, ivar), iech));
      // Variance of measurement errors
      for (Id ierr = 0; ierr < nerr; ierr++)
        printElement(_dbin->getValue(RoleID(ERole::V, ierr), iech));

      // Variable block extension
      if (nblex > 0)
      {
        for (Id idim = 0; idim < ndim; idim++)
          printElement(_dbin->getValue(RoleID(ERole::BLEX, idim), iech));
      }

      // Sector
      if (getType() == ENeigh::MOVING) printElement(ranks[jech] + 1);

      message("\n");
      nsel++;
    }
  }

  /****************************************************************************/
  /*!
   **  Discard a sample for which all variables are undefined
   **
   **  Returns 1 if all variables are undefined; 0 otherwise
   **
   ** \param[in]  iech      Rank of the sample
   **
   ** \remarks When the Neighborhood is performed in the case of Simulations
   ** \remarks checking for all variables being undefined is performed
   ** \remarks on ELoc::SIMU rather than on ELoc::Z
   **
   *****************************************************************************/
  bool ANeigh::_discardUndefined(Id iech)
  {
    if (_dbin->getNLoc(ELoc::Z) <= 0) return 0;

    if (!_flagSimu)
    {
      if (_dbin->isAllUndefined(iech)) return 1;
    }
    else
    {
      // Here the check is performed on all variables belonging to ELoc::SIMU
      // The number of variables is equal to 'nbsimu' * 'nvar'
      if (_dbin->isAllUndefinedByType(ELoc::SIMU, iech)) return 1;
    }
    return 0;
  }

  /****************************************************************************/
  /*!
   **  Mask the data sample in the case of cross-validation
   **
   ** \return  1 if the sample is masked; 0 otherwise
   **
   ** \param[in]  iech_in  Rank in the input Db structure
   ** \param[in]  iech_out Rank in the output Db structure
   ** \param[in]  eps      Tolerance
   **
   *****************************************************************************/
  Id ANeigh::_xvalid(Id iech_in, Id iech_out, double eps)
  {
    if (!getFlagXvalid()) return 0;
    if (!getFlagKFold())
    {
      VectorDouble dvect(getNDim());
      if (distance_inter(_dbin, _dbout, iech_in, iech_out, dvect) < eps)
        return 1;
    }
    else
    {
      if (!_dbin->hasLocator(ELoc::C)) return 0;
      if (_dbin->getValue(ERole::C, iech_in)
          == _dbout->getValue(ERole::C, iech_out))
        return 1;
    }
    return 0;
  }

  bool ANeigh::_isDimensionValid(Id idim) const
  {
    if (idim < 0 || idim >= static_cast<Id>(getNDim()))
    {
      messerr(
        "Error in 'idim'(%d). It should lie within [0,%d[", idim, getNDim());
      return false;
    }
    return true;
  }

  bool ANeigh::_deserializeAscii(std::istream& is)
  {
    Id ndim = 0;

    bool ret = true;
    ret = ret && _recordRead<Id>(is, "Space Dimension", ndim);
    if (ret) setNDim(ndim);
    return ret;
  }

  bool ANeigh::_serializeAscii(std::ostream& os) const
  {
    bool ret = true;
    ret = ret
       && _recordWrite<Id>(os, "Space Dimension", static_cast<Id>(getNDim()));

    return ret;
  }

  void ANeigh::setBallSearch(bool status, Id leaf_size)
  {
    if (leaf_size <= 0) status = false;
    _useBallSearch = status;
    _ballLeafSize = leaf_size;
  }

  void ANeigh::_neighCompress(VectorInt& ranks)
  {
    Id necr = 0;
    Id number = static_cast<Id>(ranks.size());
    for (Id i = 0; i < number; i++)
      if (ranks[i] >= 0) ranks[necr++] = i;
    ranks.resize(necr);
  }

  ANeigh* ANeigh::createDefaultNeighborhood(
    ANeigh* neigh,
    const Db* dbin,
    const Db* dbout)
  {
    // If a neighborhood is already defined, this is the correct solution
    if (neigh != nullptr) return neigh;

    // We are about to define a Unique Neighborhood by default
    // Let us first check that the number of active samples is not too large
    Id ndim = -1;
    if (dbin != nullptr)
    {
      Id nech = dbin->getNSample(true);
      if (nech > getMaxSampleNumberForUnique())
      {
        messerr("No neighborhood has been defined");
        messerr(
          "The number of active samples (%d) is too large (>%d)", nech,
          getMaxSampleNumberForUnique());
        messerr("to allow the definition of a Unique Neighborhood by default");
        return nullptr;
      }
      ndim = dbin->getNDim();
    }

    if (dbout != nullptr) ndim = MAX(ndim, dbout->getNDim());

    // Create a default unique neighborhood
    auto* neighUnique = new NeighUnique();
    // Changing the space dimension is only possible in RN
    if (neighUnique->getSpace()->getType() == ESpaceType::RN)
      neighUnique->setNDim(ndim);
    return neighUnique;
  }

#ifdef HDF5
  bool ANeigh::deserializeH5(H5::Group& grp)
  {
    auto aneighG = SerializeHDF5::getGroup(grp, "ANeigh");
    if (!aneighG)
    {
      return false;
    }

    /* Read the grid characteristics */
    bool ret = true;
    Id ndim = 0;

    ret = ret && SerializeHDF5::readValue(*aneighG, "NDim", ndim);

    if (ret) setNDim(ndim);

    return ret;
  }

  bool ANeigh::serializeH5(H5::Group& grp) const
  {
    auto aneighG = grp.createGroup("ANeigh");

    bool ret = true;

    ret =
      ret
      && SerializeHDF5::writeValue(aneighG, "NDim", static_cast<Id>(getNDim()));

    return ret;
  }
#endif

} // namespace gstlrn
