// *****************************************************************************
/*!
  \file      src/Transfer/CollisionGrid.hpp
  \copyright 2026 Triad National Security, LLC.
  \brief     Mesh-to-mesh collision voxel-grid sizing
*/
// *****************************************************************************
#ifndef CollisionGrid_h
#define CollisionGrid_h

#include <array>
#include <cmath>
#include <cstddef>

#include "Exception.hpp"
#include "Types.hpp"

namespace exam2m {

//! Coordinate bounds ordered as xmin, xmax, ymin, ymax, zmin, zmax
using MeshBounds = std::array< tk::real, 6 >;

//! Target number of background-mesh elements per collision voxel
//! \details The voxel count scales with mesh size. The search inside a voxel
//!   costs about n log n, so voxels only need to be small enough to spread
//!   the work across PEs, and large enough that per-voxel messaging overhead
//!   and boxes duplicated across voxel boundaries stay small. 2000 is an
//!   initial estimate, not a tuned value.
inline constexpr std::size_t elemPerVoxel = 2000;

//! Compute a cubic collision-voxel size from background-mesh bounds
//! \param[in] bounds Coordinate bounds of the background mesh
//! \param[in] target Target number of voxels within the bounding box
//! \return Voxel width in the x, y, and z directions
//! \details The returned cube has volume equal to the background bounding-box
//!   volume divided by target. The number of sparse grid voxels actually used
//!   can differ because grid dimensions are integral and geometry can cross
//!   cell boundaries.
inline std::array< tk::real, 3 >
voxelSize( const MeshBounds& bounds, std::size_t target )
{

  tk::real volume = 1.0;
  for (std::size_t d=0; d<3; ++d) {
    const auto extent = bounds[d*2+1] - bounds[d*2];
    volume *= extent;
  }

  const auto width =
    std::cbrt( volume / static_cast< tk::real >( target ) );
  return {{ width, width, width }};
}

} // exam2m::

#endif // CollisionGrid_h
