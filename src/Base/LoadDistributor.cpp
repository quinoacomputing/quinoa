// *****************************************************************************
/*!
  \file      src/Base/LoadDistributor.cpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Load distributors
  \details   Load distributors compute chunksize based on the degree of
     virtualization.
*/
// *****************************************************************************

#include <limits>

#include "Types.hpp"
#include "LoadDistributor.hpp"
#include "Exception.hpp"

namespace tk {

uint64_t
linearLoadDistributor( real virtualization,
                       uint64_t load,
                       int npe,
                       uint64_t& chunksize,
                       uint64_t& remainder )
// *****************************************************************************
//  Compute linear load distribution for given total work and virtualization
//! \param[in] virtualization Degree of virtualization [0.0...1.0]
//! \param[in] load Total load, e.g., number of particles, number of mesh cells
//! \param[in] npe Number of processing elements to distribute the load to
//! \param[inout] chunksize Chunk size, see detailed description
//! \param[inout] remainder Remainder, see detailed description
//! \return Number of work units
//! \details Compute load distibution (number of chares and chunksize) based on
//!   total work (e.g., total number of particles) and virtualization
//!
//!   The virtualization parameter, specified by the user, is a real number
//!   between 0.0 and 1.0, inclusive, which controls the degree of
//!   virtualization or over-decomposition. Independent of the value of
//!   virtualization the work is approximately evenly distributed among the
//!   available processing elements, given by npe. For zero virtualization (no
//!   over-decomposition), the work is simply decomposed into total_work/numPEs,
//!   which yields the smallest number of Charm++ chares and the largest chunks
//!   of work units. The other extreme is unity virtualization, which decomposes
//!   the total work into the smallest size work units possible, yielding the
//!   largest number of Charm++ chares. Obviously, the optimum will be between
//!   0.0 and 1.0, depending on the problem.
//!
//!   The formula implemented uses a linear relationship between the
//!   virtualization parameter and the number of work units with the extremes
//!   described above. The formula is given by
//!
//!   chunksize = (1 - n) * v + n;
//!
//!   where
//!    - v = degree of virtualization
//!    - n = load/npes
//!    - load = total work, e.g., number of particles, number of mesh cells
//!    - npes = number of hardware processing elements
// *****************************************************************************
{
  Assert( virtualization > -std::numeric_limits< real >::epsilon() &&
          virtualization < 1.0+std::numeric_limits< real >::epsilon(),
          "Virtualization parameter must be between [0.0...1.0]" );
  Assert( npe > 0, "Number of processing elements must be larger than zero" );

  // Compute minimum number of work units
  const auto n = static_cast< real >( load ) / npe;

  // Compute work unit size based on the linear formula above
  chunksize = static_cast< uint64_t >( (1.0 - n) * virtualization + n );

  Assert( load >= chunksize, "Load must be larger than chunksize" );

  // Compute number of work units with size computed ignoring remainder
  uint64_t nchare = load / chunksize;

  // Compute remainder of work if the above number of units were to be created
  remainder = load - nchare * chunksize;

  // Redistribute remainder among the work units for a more equal distribution
  chunksize += remainder / nchare;

  // Compute new remainder (after redistribution of the previous remainder)
  remainder = load - nchare * chunksize;

  // Return number of work units (number of Charm++ chares)
  return nchare;
}

std::vector< uint64_t >
linearLoadDistributor( real virtualization,
                       const std::vector< uint64_t >& loads,
                       int npe,
                       uint64_t& chunksize )
// *****************************************************************************
//  Overload of the above function to handle multiple independent loads and
//  calculate nchare for each, based on a chunksize derived from total, summed
//  load
//! \param[in] virtualization Degree of virtualization [0.0...1.0]
//! \param[in] loads Separately partitioned loads
//! \param[in] npe Number of processing elements to distribute the load to
//! \param[in,out] chunksize Common target work-unit size
//! \return Number of work units for each input load
//! \details Computes a common work-unit size from the total load. Each input
//!   load is then assigned the positive integer number of work units whose
//!   average size is closest to that common target.
// *****************************************************************************
{
  // calculate total summed load
  uint64_t total{0};
  for (auto load : loads) {
    total += load;
  }

  // Get chunksize/remainder from total
  uint64_t remainder;
  linearLoadDistributor( virtualization, total, npe, chunksize, remainder );

  // Return vector of number of chares corresponding to number of loads
  std::vector< uint64_t > nchare;
  nchare.reserve( loads.size() );
  for (auto load : loads) {
    auto count = load / chunksize;
    const auto rem = load % chunksize;
    if (rem >= chunksize - rem) ++count;
    if (count == 0) count = 1;
    nchare.push_back( count );
  }

  return nchare;
}

} // tk::
