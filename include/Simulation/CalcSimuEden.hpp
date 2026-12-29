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

#include "gstlearn_export.hpp"

#include "geoslib_define.h"

#include "Basic/AStringable.hpp"
#include "Simulation/ACalcSimulation.hpp"
#include "Skin/ISkinFunctions.hpp"

namespace gstlrn
{
  class Skin;
  class MatrixDense;

  /**
   * Multivariate multiphase propagation into a set of components
   * constrained by initial conditions and fluid densities
   *
   * \remark  Directions are ordered as follows :
   * \remark  0: +X; 1: -X; 2: +Y; 3: -Y; 4: +Z(up); 5: -Z(down)
   * \remark  The coding of the matrix is:
   * \remark              facies + nfacies * fluid
   * \remark  Facies: 0 (Shale), 1 to nfacies, -1 (Cork)
   * \remark  Fluids: 0 (undefined), 1 to nfluids, -1 (No Fluid)
   * \remark  Fluids should be ordered by increasing weight
   * \remark  A Permeability variable is a value (>=1) which divides
   * \remark  the velocities. This variable is optional.
   * \remark  A Porosity variable is a value (in [0,1]) which multiplies
   * \remark  the volumes. This variable is optional.
   * \remark  Volume_max represents the volumic part of the invaded area:
   * \remark  it is always <= number of cells invaded.
   */

  class GSTLEARN_EXPORT CalcSimuEden: public ACalcSimulation,
                                      public AStringable,
                                      public ISkinFunctions
  {
  public:
    CalcSimuEden(
      Id nfacies = 0,
      Id nfluids = 0,
      Id niter = 1,
      Id nbsimu = 0,
      Id seed = 4324324,
      bool verbose = false);
    CalcSimuEden(const CalcSimuEden& r) = delete;
    CalcSimuEden& operator=(const CalcSimuEden& r) = delete;
    virtual ~CalcSimuEden();

    /// Interface to AStringable
    String
      toString(const AStringFormat& strfmt = AStringFormat()) const override;

    /// Interface to ISkinFunctions
    Id isAlreadyFilled(Id ipos) const override;
    Id isToBeFilled(Id ipos) const override;
    double getWeight(Id ipos, Id idir) const override;

    void setColIDFacies(const ColID& colidFacies)
    {
      _colidFacies = colidFacies;
    }

    void setColIDFluid(const ColID& colidFluid) { _colidFluid = colidFluid; }

    void setColIDPerm(const ColID& colidPerm) { _colidPerm = colidPerm; }

    void setColIDPoro(const ColID& colidPoro) { _colidPoro = colidPoro; }

    void setColIDDate(const ColID& colidDate) { _colidDate = colidDate; }

    void setSpeeds(const VectorInt& speeds) { _speeds = speeds; }

    void setNMax(double numberMax) { _numberMax = numberMax; }

    void setShowFluid(bool showFluid) { _showFluid = showFluid; }

    void setVolumeMax(double volumeMax) { _volumeMax = volumeMax; }

  private:
    bool _check() override;
    bool _preprocess() override;
    bool _run() override;
    bool _postprocess() override;
    void _rollback() override;

    bool _simulateCalculate();
    bool _fluid_check(void);
    Id _getWT(Id ifacies, Id ifluid, Id perm, Id idir);
    Id _getFACIES(Id iech) const;
    Id _getFLUID(Id iech) const;
    Id _getFLUID_OLD(Id iech) const;
    Id _getPERM(Id iech) const;
    double _getDATE(Id iech);
    double _getPORO(Id iech) const;
    void _setFLUID(Id iech, Id ifluid);
    void _setFACIES(Id iech, Id ifacies);
    void _setFACIES_CORK(Id iech);
    void _setDATE(Id iech, Id idate);
    void _printParams(bool verbose);
    void _statsDefine(void);
    void _statsReset();
    void _statsInit();
    void _setStatCount(Id ifacies, Id ifluid, Id value);
    void _setStatVolume(Id ifacies, Id ifluid, double value);
    void _addStatCount(Id ifacies, Id ifluid, Id value);
    void _addStatVolume(Id ifacies, Id ifluid, double value);
    void _checkInconsistency(bool verbose);
    Id _getStatCount(Id ifacies, Id ifluid) const;
    double _getStatVolume(Id ifacies, Id ifluid) const;
    Id _checkMax(double number_max, double volume_max);
    Id _fluidModify(Skin* skin, Id ipos, Id& ref_fluid_loc);
    void _statsPrint(const char* title);
    void _statsEmpty(const char* title);
    void _calculateCumul(void);
    void _updateResults(Id reset_facies, Id show_fluid);
    void _normalizeCumul(Id niter);
    Id _countAlreadyFilled() const;
    Id _countIsToBeFilled() const;

  private:
    bool _verbose;
    /// 1 for modifying the value of the cells to show
    ///\li                       the initial valid fluid information
    ///\li                       the cork (different from shale)
    bool _showFluid;
    ColIDs _colidsStatFluid;
    ColIDs _colidsStatCork;
    ColIDs _colidsFluid;
    ColIDs _colidsDate;
    Id _niter; /// Number of iterations
    Id _nfacies; /// number of facies (facies 0 excluded)
    Id _nfluids; /// number of fluids
    VectorInt _speeds; /// array containing the travel speeds
    double _numberMax; /// Maximum count of cells invaded (or TEST)
    double _volumeMax; /// Maximum volume invaded (or TEST)

    ColID _colidFacies; /// Rank of the variable containing the Facies
    ColID _colidFluid; /// Rank of the variable containing the Fluid
    ColID _colidPerm; /// Rank of the variable containing the Permeability
    ColID _colidPoro; /// Rank of the variable containing the Porosity
    ColID _colidDate; /// Rank of the variable containing the Date

    Id _nxyz;
    Id _ncork;
    VectorInt _numbers;
    VectorDouble _volumes;
  };

} // namespace gstlrn
