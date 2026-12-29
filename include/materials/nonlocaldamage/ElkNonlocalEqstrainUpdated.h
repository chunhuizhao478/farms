//* This file is part of the MOOSE framework
//* https://www.mooseframework.org
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "MooseTypes.h"
#include "Material.h"
#include "ElkRadialAverageUpdated.h"

// Forward declarations

/*
Declare a nonlocal eqstrain material property ""
update it using "ElkRadialAverageUpdated"
Then the nonlocal eqstrain material property will be in the initial values of "eqstrain_nonlocal"
in the "ElkComputeSmearedCrackingStressModifiedMazars"

Created By Chunhui Zhao, Oct 19th, 2024
*/

class ElkNonlocalEqstrainUpdated : public Material
{
public:
  static InputParameters validParams();

  ElkNonlocalEqstrainUpdated(const InputParameters & parameters);

  virtual void initQpStatefulProperties() override;

  virtual void computeQpProperties() override;
  virtual void timestepSetup() override;

protected:

  /// @brief define nonlocal eqstrain
  MaterialProperty<Real> & _eqstrain_nonlocal;
  const MaterialProperty<Real> & _eqstrain_nonlocal_old;

  // Averaged Material
  // std::string _avg_material_name;
  const ElkRadialAverageUpdated::Result & _average;
  ElkRadialAverageUpdated::Result::const_iterator _average_eqstrain_nonlocal;

  // Pointer to last element for comparison for speed
  const Elem * _prev_elem;

  const MaterialProperty<Real> & _eqstrain_nonlocal_initial;

  int & _step;

  /// true from the first time step of this run on
  bool _stepping;

};
