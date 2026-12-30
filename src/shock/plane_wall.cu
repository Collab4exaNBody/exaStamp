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
#include <onika/scg/operator_slot.h>
#include <onika/scg/operator_factory.h>
#include <exanb/core/make_grid_variant_operator.h>
#include <exanb/core/parallel_grid_algorithm.h>
#include <exanb/core/grid.h>
#include <onika/math/basic_types.h>
#include <onika/math/basic_types_operators.h>
#include <exanb/core/domain.h>

#include <onika/cuda/cuda.h>

#include <exanb/compute/compute_cell_particles.h>
#include <exanb/compute/compute_pair_optional_args.h>

#include <exaStamp/unit_system.h>

#include <cmath>

namespace exaStamp
{
  using namespace exanb;
  using namespace onika;

  template <class XFormT>
  struct PlaneWallComputeFunc
  {
    const Vec3d N;
    const double D;
    const double R;
    const long exposant = 12;
    const double epsilon = onika::physics::make_quantity(1.0e-19, "J").convert();
    XFormT xform;

    ONIKA_HOST_DEVICE_FUNC inline void operator()(double rx, double ry, double rz, double &fx, double &fy, double &fz, double &ep) const
    {
      Vec3d r{rx, ry, rz};
      r = xform.transformCoord(r);

      double d_sign = dot(r, N) + D;
      double d = std::abs(d_sign);

      if (d <= R)
      {
        const double ratio = 1.0 - R / d;
        const double ratio_puis_exposant = pow(ratio, exposant);

        double f_contrib = -epsilon * exposant * (R / (d * d)) * ratio_puis_exposant / ratio;
        Vec3d F = N * f_contrib;
        if (d_sign < 0.)
          F = -F;

        // Energy
        ep += epsilon * ratio_puis_exposant;

        // Forces
        fx += F.x;
        fy += F.y;
        fz += F.z;
      }
    }
  };

}

namespace exanb
{
  template <class XFormT>
  struct ComputeCellParticlesTraits<exaStamp::PlaneWallComputeFunc<XFormT>>
  {
    static inline constexpr bool RequiresBlockSynchronousCall = false;
    static inline constexpr bool CudaCompatible = true;
  };
}

namespace exaStamp
{
  using namespace exanb;

  template <typename GridT, class = AssertGridHasFields<GridT, field::_fx, field::_fy, field::_fz, field::_ep>>
  class PlaneWall : public OperatorNode
  {
    static inline constexpr double default_epsilon = ONIKA_CONST_QUANTITY(1.0e-19 * J).convert(exaStamp::UNIT_SYSTEM);

    ADD_SLOT(GridT, grid, INPUT_OUTPUT);
    ADD_SLOT(Vec3d, normal, INPUT, Vec3d{1.0, 0.0, 0.0});
    ADD_SLOT(double, offset, INPUT, 0.0);
    ADD_SLOT(double, cutoff, INPUT, REQUIRED);
    ADD_SLOT(Domain, domain, INPUT, REQUIRED);
    ADD_SLOT(long, exponent, INPUT, 12);
    ADD_SLOT(double, epsilon, INPUT, default_epsilon);

    static constexpr FieldSet<field::_rx, field::_ry, field::_rz, field::_fx, field::_fy, field::_fz, field::_ep> compute_field_set{};

  public:
    inline std::string documentation() const override final
    {
      return R"EOF(
Applies a repulsive potential wall to every particle: a planar barrier defined by
`normal` (unit vector) and `offset` (signed distance from the origin along normal),
repelling particles within `cutoff` of the plane along a power-law of exponent
`exponent`, scaled by `epsilon`.

For a particle at signed distance d = dot(r, normal) + offset (|d| <= cutoff):
ep += epsilon * (1 - cutoff/d)^exponent
f  = -epsilon * exponent * (cutoff/d^2) * (1 - cutoff/d)^(exponent - 1) * normal

Typically fed by `move_wall`, which computes normal/offset/cutoff/epsilon/exponent
for the current instant so the wall can move over time.

YAML example, moving wall (via move_wall):

myoperator:
  - move_wall:
      init_cutoff: 5.0 ang
      init_epsilon: 1.0e-19 J
      init_time: 10.0 ps
      final_time: 50.0 ps
      init_velocity: 0.01 ang/ps
  - wall

YAML example, fixed wall (normal/offset/cutoff/epsilon/exponent set directly, no move_wall):

myoperator:
  - wall:
      normal: [1.0, 0.0, 0.0]
      offset: 0.0
      cutoff: 5.0 ang
      epsilon: 1.0e-19 J
      exponent: 12
)EOF";
    }

    inline void execute() override final
    {
      if (!domain->xform_is_identity())
      {
        PlaneWallComputeFunc<LinearXForm> func{*normal, -(*offset), *cutoff, *exponent, *epsilon, LinearXForm{domain->xform()}};
        compute_cell_particles(*grid, false, func, compute_field_set, parallel_execution_context());
      }
      else
      {
        PlaneWallComputeFunc<NullXForm> func{*normal, -(*offset), *cutoff, *exponent, *epsilon, NullXForm{}};
        compute_cell_particles(*grid, false, func, compute_field_set, parallel_execution_context());
      }
    }
  };

  template <class GridT>
  using PlaneWallTmpl = PlaneWall<GridT>;

  // === register factories ===
  ONIKA_AUTORUN_INIT(plane_wall)
  {
    OperatorNodeFactory::instance()->register_factory("plane_wall", make_grid_variant_operator<PlaneWallTmpl>);
  }

}
