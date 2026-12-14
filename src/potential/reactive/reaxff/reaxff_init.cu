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

// reaxff_init: reads a ReaxFF ffield file, maps the species onto its elements (FFname if set, else name) and raises
// rcut_max to max(nonbonded, hbond, bond) cutoffs.
//
//   init_parameters: [ species, reaxff_init: { file: ffield.reax.cho } ]
//
// tapered: true (Furman & Wales, J. Phys. Chem. Lett. 10, 7215 (2019)): 7th-order switches S replace the hard cutoffs
// of the bonded terms. BO' = S(BO'_s)(BO'_s - bo_cut) + S(BO'_pi) BO'_pi + S(BO'_pipi) BO'_pipi (S over
// [bo_cut, (1 + taper_bo) bo_cut]); angle terms x S(BO_ij) S(BO_ik), torsion terms x S(BO_ij) S(BO_ik) S(BO_jl) (S over
// [thb_cut, (1 + taper_bo) thb_cut]), the bond order product cutoffs removed (or switched, taper_products: true);
// hydrogen bonds x S(BO_ij) S(r_ik), S(r) from 1 at (1 - taper_hb) hbond_cut to 0 at hbond_cut.

#include <onika/scg/operator.h>
#include <onika/scg/operator_factory.h>
#include <onika/scg/operator_slot.h>
#include <onika/log.h>
#include <onika/file_utils.h>
#include <onika/physics/units.h>
#include <exaStamp/particle_species/particle_specie.h>

#include <exaStamp/reactive/reaxff_params.h>

#include <sstream>

namespace exaStamp
{
  using namespace exanb;
  using onika::scg::OperatorNode;
  using onika::scg::OperatorNodeFactory;

  class ReaxFFInit : public OperatorNode
  {
    ADD_SLOT( std::string             , file        , INPUT , REQUIRED , DocString{"ReaxFF ffield file"} );
    ADD_SLOT( double                  , hbond_cut   , INPUT , 7.5 , DocString{"hydrogen bond cutoff (ang)"} );
    ADD_SLOT( double                  , bond_cut    , INPUT , 5.0 , DocString{"bond list cutoff (ang)"} );
    ADD_SLOT( double                  , thb_cut     , INPUT , 0.001 , DocString{"bond order threshold of the valence angles"} );
    ADD_SLOT( double                  , thb_cutsq   , INPUT , 0.00001 , DocString{"product of bond orders threshold of the valence angles"} );
    ADD_SLOT( bool                    , enobonds    , INPUT , true , DocString{"energy of atoms without bonds (lone pair, under-coordination)"} );
    ADD_SLOT( bool                    , tapered     , INPUT , false , DocString{"tapered ReaxFF (Furman & Wales 2019): smooth switches instead of the bond order cutoffs"} );
    ADD_SLOT( double                  , taper_bo    , INPUT , 3.0 , DocString{"tapered: bond order switch width, in units of the bond order cutoff"} );
    ADD_SLOT( double                  , taper_hb    , INPUT , 0.9 , DocString{"tapered: hydrogen bond distance switch width, in units of hbond_cut"} );
    ADD_SLOT( bool                    , taper_products , INPUT , false , DocString{"tapered: switches at the bond order product cutoffs of angles and torsions instead of removing them"} );
    ADD_SLOT( ParticleSpecies         , species     , INPUT , REQUIRED );
    ADD_SLOT( double                  , rcut_max    , INPUT_OUTPUT , 0.0 );
    ADD_SLOT( reaxff::ReaxFFContext   , reaxff      , INPUT_OUTPUT , DocString{"ReaxFF parameters, for the reaxff_* operators"} );

  public:
    inline void execute() override final
    {
      reaxff::ReaxFFContext& ctx = *reaxff;
      if( ! ctx.initialized )
      {
        const std::string fname = onika::data_file_path( *file );
        try { ctx.params = reaxff::read_ffield( fname ); }
        catch( const std::exception& e ) { fatal_error() << "reaxff_init: " << e.what() << std::endl; }
        for(const auto& w : ctx.params.warnings) lout << "ReaxFF warning: " << w << std::endl;

        ctx.control.hbond_cut = *hbond_cut;
        ctx.control.bond_cut = *bond_cut;
        ctx.control.thb_cut = *thb_cut;
        ctx.control.thb_cutsq = *thb_cutsq;
        ctx.control.enobonds = *enobonds;
        ctx.control.tapered = *tapered;
        ctx.control.taper_bo = *taper_bo;
        ctx.control.taper_hb = *taper_hb;
        ctx.control.taper_products = *taper_products;
        if( *tapered && ( *taper_bo <= 0.0 || *taper_hb <= 0.0 || *taper_hb > 1.0 ) ) fatal_error() << "reaxff_init: taper_bo > 0 and 0 < taper_hb <= 1" << std::endl;

        // species -> potential type: one potential type per species present in the ffield
        const size_t ns = species->size();
        ctx.species_type.assign( ns , -1 );
        ctx.ptype_to_ffield.clear();
        std::ostringstream map_str;
        for(size_t s=0;s<ns;s++)
        {
          const std::string ff = species->at(s).FFname();
          const std::string el = ff.empty() ? species->at(s).name() : ff;
          const int ft = ctx.params.type_of( el );
          if( ft < 0 ) { lout << "ReaxFF: species " << species->at(s).name() << " (" << el << ") not in " << fname << ", ignored by ReaxFF" << std::endl; continue; }
          ctx.species_type[s] = int( ctx.ptype_to_ffield.size() );
          ctx.ptype_to_ffield.push_back( ft );
          map_str << " " << species->at(s).name() << "->" << ctx.params.atom_prm[ft].name;
        }
        if( ctx.ptype_to_ffield.empty() ) fatal_error() << "reaxff_init: no species of the simulation is in " << fname << std::endl;
        ctx.initialized = true;
        ctx.invalidate_ro();

        lout << "ReaxFF ffield       = " << fname << " (" << ctx.params.nt << " elements, vdW type " << ctx.params.vdw_type << ")" << std::endl
             << "ReaxFF species      =" << map_str.str() << std::endl
             << "ReaxFF cutoffs      : nonbonded " << ctx.params.nonb_cut() << " (taper from " << ctx.params.nonb_low() << "), hbond " << ctx.control.hbond_cut
             << ", bond " << ctx.control.bond_cut << ", bo_cut " << ctx.params.bo_cut() << " ang" << std::endl;
        if( ctx.control.tapered )
          lout << "ReaxFF tapered      : bond orders switched over [" << ctx.params.bo_cut() << "," << ctx.params.bo_cut() * ( 1.0 + ctx.control.taper_bo )
               << "], angles/torsions over [" << ctx.control.thb_cut << "," << ctx.control.thb_cut * ( 1.0 + ctx.control.taper_bo )
               << "], hbond BO over [" << reaxff::HBOND_BO_MIN << "," << reaxff::HBOND_BO_MIN * ( 1.0 + ctx.control.taper_bo )
               << "], hbond distance over [" << ctx.control.hbond_cut * ( 1.0 - ctx.control.taper_hb ) << "," << ctx.control.hbond_cut << "] ang"
               << ( ctx.control.taper_products ? ", product cutoffs switched" : ", no product cutoffs" ) << std::endl;
        if( std::abs( ctx.params.nonb_low() ) > 0.01 ) lout << "ReaxFF warning: non-zero lower taper-radius cutoff" << std::endl;
        if( ctx.params.nonb_cut() < 5.0 ) lout << "ReaxFF warning: very low taper-radius cutoff " << ctx.params.nonb_cut() << std::endl;
        if( ctx.cutmax() < 2.0 * ctx.control.bond_cut ) lout << "ReaxFF warning: total cutoff < 2*bond cutoff, may need a larger ghost layer" << std::endl;
      }
      *rcut_max = std::max( *rcut_max , ctx.cutmax() );
    }
  };

  ONIKA_AUTORUN_INIT(reaxff_init)
  {
    OperatorNodeFactory::instance()->register_factory( "reaxff_init", make_simple_operator<ReaxFFInit> );
  }
}
