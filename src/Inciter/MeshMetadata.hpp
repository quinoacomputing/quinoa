// *****************************************************************************
/*!
  \file      src/Inciter/MeshMetadata.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Mesh metadata collected while reading a distributed mesh
  \details   Mesh metadata collected while reading a distributed mesh.
*/
// *****************************************************************************
#ifndef MeshMetadata_h
#define MeshMetadata_h

#include <array>
#include <cstddef>
#include <type_traits>

#include "Types.hpp"

namespace inciter {

//! Mesh metadata collected across all compute nodes during mesh read
struct MeshMetadata {
  std::size_t meshid;
  std::size_t nelem;
  std::array< tk::real, 3 > lower;
  std::array< tk::real, 3 > upper;
};

static_assert( std::is_trivially_copyable< MeshMetadata >::value,
               "Mesh metadata must be safe to copy as raw bytes" );

} // inciter::

#endif // MeshMetadata_h
