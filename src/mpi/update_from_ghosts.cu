/*
Licensed to the Apache Software Foundation (ASF) under one
or more contributor license agreements. See the NOTICE file
distributed with this work for additional information
regarding copyright ownership. The ASF licenses this file
to you under the Apache License, Version 2.0 (the
"License"); you may not use this file except in compliance
with the License. You may obtain a copy of the License at
  http://www.apache.org/licenses/LICENSE-2.0
Unless required by applicable law or agreed to in writing,
software distributed under the License is distributed on an
"AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
KIND, either express or implied. See the License for the
specific language governing permissions and limitations
under the License.
*/

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/grid.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/mpi/update_from_ghosts.h>

namespace exaStamp
{
  using namespace exanb;
    
  // === register factory ===
  template<typename GridT> using UpdateForceEnergyFromGhosts = UpdateFromGhosts< GridT , FieldSet<field::_fx,field::_fy,field::_fz, field::_ep>, UpdateValueAdd , true >;
  template<typename GridT> using UpdateFlatForceEnergyFromGhosts = UpdateFromGhosts< GridT , FieldSet<field::_flat_fx,field::_flat_fy,field::_flat_fz, field::_flat_ep>, UpdateValueAdd , true >;
  template<typename GridT> using UpdateVirialForceEnergyFromGhosts = UpdateFromGhosts< GridT , FieldSet<field::_fx,field::_fy,field::_fz, field::_ep, field::_virial>, UpdateValueAdd , true >;
  template<typename GridT> using UpdateFromGhostsTestId = UpdateFromGhosts< GridT , FieldSet<field::_id>, UpdateValueAssertEqual , true >;

  // forces only, for force operators that leave ghost energies untouched (25% fewer bytes per ghost particle)
  template<typename GridT>
  struct UpdateForceFromGhosts : public UpdateFromGhosts< GridT , FieldSet<field::_fx,field::_fy,field::_fz>, UpdateValueAdd , true >
  {
    inline std::string documentation() const override final
    {
      return R"EOF(
Adds the forces (fx,fy,fz) accumulated on ghost particles back to the particles that own them.
The per particle energy ep of ghost particles is NOT summed back (update_force_energy_from_ghost does both).

Valid only if no operator of the compute_force chain adds energy to ghost particles, that is if every
force operator writes ep for the central (owned) particle only and uses ghosts for the reaction force only.
This holds for snap_force_optim, with or without its zbl overlay. It does not hold for symmetric pair
operators that split the pair energy between both particles and visit each pair once (e.g. zbl_multi_force
and the other *_force pair potentials when run with ghost: true / symmetric forces).

The operator cannot detect a violation. To check an input, run it once with update_force_energy_from_ghost
and once with update_force_from_ghost: the potential energy printed at step 0 must be identical; any
difference means a force operator writes ghost energies and this operator must not be used.
)EOF";
    }
  };

  template<typename GridT> using UpdateForceEnergyFromGhostsNoGCV = UpdateFromGhosts< GridT , FieldSet<field::_fx,field::_fy,field::_fz, field::_ep>, UpdateValueAdd , false >;  
  template<typename GridT> using UpdateFlatForceEnergyFromGhostsNoGCV = UpdateFromGhosts< GridT , FieldSet<field::_flat_fx,field::_flat_fy,field::_flat_fz, field::_flat_ep>, UpdateValueAdd , false >;
  template<typename GridT> using UpdateVirialForceEnergyFromGhostsNoGCV = UpdateFromGhosts< GridT , FieldSet<field::_fx,field::_fy,field::_fz, field::_ep, field::_virial>, UpdateValueAdd , false >;
  template<typename GridT> using UpdateFromGhostsTestIdNoGCV = UpdateFromGhosts< GridT , FieldSet<field::_id>, UpdateValueAssertEqual , false >;
  
  ONIKA_AUTORUN_INIT(update_from_ghosts)
  {
    OperatorNodeFactory::instance()->register_factory( "update_force_energy_from_ghost", make_grid_variant_operator<UpdateForceEnergyFromGhosts> );
    OperatorNodeFactory::instance()->register_factory( "flat_force_energy_from_ghost", make_grid_variant_operator<UpdateFlatForceEnergyFromGhosts> );
    OperatorNodeFactory::instance()->register_factory( "update_virial_force_energy_from_ghost", make_grid_variant_operator<UpdateVirialForceEnergyFromGhosts> );
    OperatorNodeFactory::instance()->register_factory( "update_force_from_ghost", make_grid_variant_operator<UpdateForceFromGhosts> );
    OperatorNodeFactory::instance()->register_factory( "update_from_ghost_check_id", make_grid_variant_operator<UpdateFromGhostsTestId> );
    OperatorNodeFactory::instance()->register_factory( "update_force_energy_from_ghost_no_gcv", make_grid_variant_operator<UpdateForceEnergyFromGhostsNoGCV> );    
    OperatorNodeFactory::instance()->register_factory( "flat_force_energy_from_ghost_no_gcv", make_grid_variant_operator<UpdateFlatForceEnergyFromGhostsNoGCV> );
    OperatorNodeFactory::instance()->register_factory( "update_virial_force_energy_from_ghost_no_gcv", make_grid_variant_operator<UpdateVirialForceEnergyFromGhostsNoGCV> );
    OperatorNodeFactory::instance()->register_factory( "update_from_ghost_check_id_no_gcv", make_grid_variant_operator<UpdateFromGhostsTestIdNoGCV> );    
  }

}

