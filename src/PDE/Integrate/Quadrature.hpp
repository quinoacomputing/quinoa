// *****************************************************************************
/*!
  \file      src/PDE/Integrate/Quadrature.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Quadrature coordinates and weights for numerical integration
  \details   This file contains functions that provide Gauss quadrature
    coordinates and weights for numerical integration.
*/
// *****************************************************************************
#ifndef Quadrature_h
#define Quadrature_h

#include <array>
#include <vector>
#include <stdexcept>

#include "Types.hpp"
#include "Exception.hpp"

namespace tk {
//! Initialization of number of Gauss points for volume integration
//! \param[in] ndof Number of degrees of freedom
constexpr std::size_t NGvol( const std::size_t ndof ) {
  return ndof == 1 ? 1 :
         ndof == 4 ? 5 :
         ndof == 10 ? 11 :
         ndof == 20 ? 24 :
         throw std::logic_error("ndof must be one of 1,4,10,20");
}


//! Initialization of number of Gauss points for face integration
//! \param[in] ndof Number of degrees of freedom
constexpr std::size_t NGfa( const std::size_t ndof ) {
  return ndof == 1 ? 1 :
         ndof == 4 ? 3 :
         ndof == 10 ? 6 :
         ndof == 20 ? 12 :
         throw std::logic_error("ndof must be one of 1,4,10,20");
}

//! \brief Initialization of number of Gauss points for volume integration
//!   in error estimation
//! \param[in] ndof Number of degrees of freedom
constexpr std::size_t NGdiag( const std::size_t ndof ) {
  return ndof == 1 ? 1 :
         ndof == 4 ? 4 :
         ndof == 10 ? 14 :
         ndof == 20 ? 24 :
         throw std::logic_error("ndof must be one of 1,4,10,20");
}

//! \brief Initialization of number of Gauss points for volume integration
//!   in DG initialization
//! \param[in] ndof Number of degrees of freedom
constexpr std::size_t NGinit( const std::size_t ndof ) {
  return ndof == 1 ? 1 :
         ndof == 4 ? 14 :
         ndof == 10 ? 14 :
         ndof == 20 ? 24 :
         throw std::logic_error("ndof must be one of 1,4,10,20");
}

//! Diagonal mass matrix for Dubiner basis functions on a reference tetrahedron
//! \return Diagonal mass matrix
constexpr std::array< real, 20 > massMatrixDubiner() {
  return {{
    1.0,
    1.0/10.0,
    3.0/10.0,
    3.0/5.0,
    1.0/35.0,
    1.0/21.0,
    1.0/14.0,
    1.0/7.0,
    3.0/14.0,
    3.0/7.0,
    1.0/84.0,
    1.0/60.0,
    1.0/45.0,
    1.0/36.0,
    1.0/27.0,
    1.0/18.0,
    1.0/12.0,
    1.0/9.0,
    1.0/6.0,
    1.0/3.0 }};
}

//! Face centroid coords in standard-tet-reference frame
const std::array< std::array< tk::real, 3 > , 4 > fc_coord {{
    { 1.0/3.0, 1.0/3.0, 1.0/3.0 },
    { 0.0, 1.0/3.0, 1.0/3.0 },
    { 1.0/3.0, 0.0, 1.0/3.0 },
    { 1.0/3.0, 1.0/3.0, 0.0 } }};

//! Initialize Gaussian quadrature points locations and weights for a tetrahedron
void
GaussQuadratureTet( std::size_t NG,
                    std::array< std::vector< real >, 3 >& coordgp,
                    std::vector< real >& wgp );

//! Initialize Gaussian quadrature points locations and weights for a triangle
void
GaussQuadratureTri( std::size_t NG,
                    std::array< std::vector< real >, 2 >& coordgp,
                    std::vector< real >& wgp );
} // tk::

#endif // Quadrature_h
