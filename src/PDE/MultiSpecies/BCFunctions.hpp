// *****************************************************************************
/*!
  \file      src/PDE/MultiSpecies/BCFunctions.hpp
  \copyright 2012-2015 J. Bakosi,
             2016-2018 Los Alamos National Security, LLC.,
             2019-2021 Triad National Security, LLC.
             All rights reserved. See the LICENSE file for details.
  \brief     Functions specifying boundary conditions.
  \details   Functions that return boundary state when the interior state at
             at the boundary location is provided.
*/
// *****************************************************************************
#ifndef BCFunctions_h
#define BCFunctions_h

#include "FunctionPrototypes.hpp"
#include "MiscMultiSpeciesFns.hpp"

namespace inciter {

  //! \brief Boundary state function providing the left and right state of a
  //!   face at symmetry boundaries
  //! \param[in] ncomp Number of scalar components in this PDE system
  //! \param[in] ul Left (domain-internal) state
  //! \param[in] fn Unit face normal
  //! \return Left and right states for all scalar components in this PDE
  //!   system
  //! \note The function signature must follow tk::StateFn.
  static tk::StateFn::result_type
  symmetry( [[maybe_unused]] ncomp_t ncomp,
            const std::vector< EOS >&,
            const std::vector< tk::real >& ul,
            tk::real, tk::real, tk::real, tk::real,
            const std::array< tk::real, 3 >& fn )
  {
    auto nspec = g_inputdeck.get< tag::multispecies, tag::nspec >();

    Assert( ul.size() == ncomp+1, "Incorrect size for appended "
            "internal state vector" );

    tk::real rho(0.0);
    for (std::size_t k=0; k<nspec; ++k)
      rho += ul[multispecies::densityIdx(nspec, k)];

    auto ur = ul;

    // Internal cell velocity components
    auto v1l = ul[multispecies::momentumIdx(nspec, 0)]/rho;
    auto v2l = ul[multispecies::momentumIdx(nspec, 1)]/rho;
    auto v3l = ul[multispecies::momentumIdx(nspec, 2)]/rho;
    // Normal component of velocity
    auto vnl = v1l*fn[0] + v2l*fn[1] + v3l*fn[2];
    // Ghost state velocity components
    auto v1r = v1l - 2.0*vnl*fn[0];
    auto v2r = v2l - 2.0*vnl*fn[1];
    auto v3r = v3l - 2.0*vnl*fn[2];
    // Boundary condition
    ur[multispecies::momentumIdx(nspec, 0)] = rho * v1r;
    ur[multispecies::momentumIdx(nspec, 1)] = rho * v2r;
    ur[multispecies::momentumIdx(nspec, 2)] = rho * v3r;

    Assert( ur.size() == ncomp+1, "Incorrect size for appended "
            "boundary state vector" );

    return {{ std::move(ul), std::move(ur) }};
  }

  //! \brief Boundary state function providing the left and right state of a
  //!   face at farfield boundaries
  //! \param[in] ncomp Number of scalar components in this PDE system
  //! \param[in] ul Left (domain-internal) state
  //! \param[in] fn Unit face normal
  //! \return Left and right states for all scalar components in this PDE
  //!   system
  //! \details The farfield boudary calculation, implemented here, is
  //!   based on the characteristic theory of hyperbolic systems.
  //! \note The function signature must follow tk::StateFn
  static tk::StateFn::result_type
  farfield( [[maybe_unused]] ncomp_t ncomp,
            const std::vector< EOS >& mat_blk,
            const std::vector< tk::real >& ul,
            tk::real, tk::real, tk::real, tk::real,
            const std::array< tk::real, 3 >& fn )
  {
    auto nspec = g_inputdeck.get< tag::multispecies, tag::nspec >();

    // Farfield primitive quantities
    auto fp =
      g_inputdeck.get< tag::bc >()[0].get< tag::pressure >();
    auto ft =
      g_inputdeck.get< tag::bc >()[0].get< tag::temperature >();
    auto fu =
      g_inputdeck.get< tag::bc >()[0].get< tag::velocity >();
    auto fspec =
      g_inputdeck.get< tag::bc >()[0].get< tag::mass_fractions >();

    Assert( ul.size() == ncomp+1, "Incorrect size for appended "
            "internal state vector" );

    auto ur = ul;

    Mixture mixl(nspec, ul, mat_blk); // Initialize mixture class
    tk::real rhol = mixl.get_mix_density();

    // Internal cell velocity components
    auto v1l = ul[multispecies::momentumIdx(nspec, 0)]/rhol;
    auto v2l = ul[multispecies::momentumIdx(nspec, 1)]/rhol;
    auto v3l = ul[multispecies::momentumIdx(nspec, 2)]/rhol;

    // Normal velocity
    auto vn = v1l*fn[0] + v2l*fn[1] + v3l*fn[2];

    // Acoustic speed
    auto Tl = ul[ncomp+multispecies::temperatureIdx(nspec,0)];
    auto pl = mixl.pressure(rhol, Tl);
    auto a = mixl.frozen_soundspeed(rhol, Tl, mat_blk);

    // Mach number
    auto Ma = vn / a;

    if (Ma <= -1) {  // Supersonic inflow
      // For supersonic inflow, all the characteristics are from outside.
      // Therefore, we calculate the ghost cell state using the primitive
      // variables from outside.
      Mixture mixr(nspec, fspec, fp, ft, mat_blk);

      tk::real rhor = mixr.get_mix_density();
      for (std::size_t k=0; k<nspec; ++k) {
        ur[multispecies::densityIdx(nspec,k)] = fspec[k] * rhor;
      }
      ur[multispecies::energyIdx(nspec,0)] = mixr.totalenergy(rhor, fu[0],
        fu[1], fu[2], ft, mat_blk);
      for (std::size_t i=0; i<3; ++i) {
        ur[multispecies::momentumIdx(nspec,i)] = rhor * fu[i];
      }
      ur[ncomp+multispecies::temperatureIdx(nspec,0)] = ft;

    } else if (Ma > -1 && Ma < 0) {  // Subsonic inflow
      // For subsonic inflow, there is 1 outgoing characteristic and 4
      // incoming characteristics. Therefore, we calculate the ghost cell state
      // by taking pressure from the internal cell and other quantities from
      // the outside.
      Mixture mixr(nspec, fspec, pl, ft, mat_blk);

      tk::real rhor = mixr.get_mix_density();
      for (std::size_t k=0; k<nspec; ++k) {
        ur[multispecies::densityIdx(nspec,k)] = fspec[k] * rhor;
      }
      ur[multispecies::energyIdx(nspec,0)] = mixr.totalenergy(rhor, fu[0],
        fu[1], fu[2], Tl, mat_blk);
      for (std::size_t i=0; i<3; ++i) {
        ur[multispecies::momentumIdx(nspec,i)] = rhor * fu[i];
      }

    } else if (Ma >= 0 && Ma < 1) {  // Subsonic outflow
      // For subsonic outflow, there is 1 incoming characteristic and 4
      // outgoing characteristics. Therefore, we calculate the ghost cell state
      // by taking temperature from the outside and other quantities from the
      // internal cell.
      std::vector< tk::real > massfrac_l(nspec,
        1.0/static_cast< tk::real >(nspec));
      for (std::size_t k = 0; k < nspec; k++)
        massfrac_l[k] = ul[multispecies::densityIdx(nspec, k)] / rhol;
      Mixture mixr(nspec, massfrac_l, fp, Tl, mat_blk);

      ur[multispecies::energyIdx(nspec,0)] = mixr.totalenergy(rhol, v1l,
        v2l, v3l, Tl, mat_blk);
    }
    // Otherwise, for supersonic outflow, all the characteristics are from
    // internal cell. Therefore, we calculate the ghost cell state using the
    // conservative variables from internal cell (which is what ur is
    // initialized to).

    Assert( ur.size() == ncomp+1, "Incorrect size for appended "
            "boundary state vector" );

    return {{ std::move(ul), std::move(ur) }};
  }

  //! \brief Boundary state function providing the left and right state of a
  //!   face at extrapolation boundaries
  //! \param[in] ul Left (domain-internal) state
  //! \return Left and right states for all scalar components in this PDE
  //!   system
  //! \note The function signature must follow tk::StateFn.
  static tk::StateFn::result_type
  extrapolate( ncomp_t,
               const std::vector< EOS >&,
               const std::vector< tk::real >& ul,
               tk::real, tk::real, tk::real, tk::real,
               const std::array< tk::real, 3 >& )
  {
    return {{ ul, ul }};
  }

  //! \brief Boundary state function providing the left and right state of a
  //!   face at no-slip wall boundaries
  //! \param[in] ncomp Number of scalar components in this PDE system
  //! \param[in] ul Left (domain-internal) state
//  //! \param[in] fn Unit face normal
  //! \return Left and right states for all scalar components in this PDE
  //!   system
  //! \note The function signature must follow tk::StateFn.
  static tk::StateFn::result_type
  noslipwall( [[maybe_unused]] ncomp_t ncomp,
              const std::vector< EOS >&,
              const std::vector< tk::real >& ul,
              tk::real, tk::real, tk::real, tk::real,
              const std::array< tk::real, 3 >& /*fn*/ )
  {
    auto nspec = g_inputdeck.get< tag::multispecies, tag::nspec >();

    Assert( ul.size() == ncomp+1, "Incorrect size for appended "
            "internal state vector" );

    tk::real rho(0.0);
    for (std::size_t k=0; k<nspec; ++k)
      rho += ul[multispecies::densityIdx(nspec, k)];

    auto ur = ul;

    // Internal cell velocity components
    auto v1l = ul[multispecies::momentumIdx(nspec, 0)]/rho;
    auto v2l = ul[multispecies::momentumIdx(nspec, 1)]/rho;
    auto v3l = ul[multispecies::momentumIdx(nspec, 2)]/rho;
    // Ghost state velocity components
    auto v1r = -v1l;
    auto v2r = -v2l;
    auto v3r = -v3l;
    // Boundary condition
    ur[multispecies::momentumIdx(nspec, 0)] = rho * v1r;
    ur[multispecies::momentumIdx(nspec, 1)] = rho * v2r;
    ur[multispecies::momentumIdx(nspec, 2)] = rho * v3r;

    Assert( ur.size() == ncomp+1, "Incorrect size for appended "
            "boundary state vector" );

    return {{ std::move(ul), std::move(ur) }};
  }

  //! \brief Boundary state function providing the left and right state of a
  //!   face at isothermal boundaries, with remaining variables treated as
  //!   no slip wall boundaries. 
  //! \param[in] ncomp Number of scalar components in this PDE system
  //! \param[in] ul Left (domain-internal) state
  //! \return Left and right states for all scalar components in this PDE
  //!   system
  //! \note The function signature must follow tk::StateFn.
  static tk::StateFn::result_type
  isothermal_wall( [[maybe_unused]] ncomp_t ncomp,
                   const std::vector< EOS >& mat_blk,
                   const std::vector< tk::real >& ul,
                   tk::real, tk::real, tk::real, tk::real,
                   const std::array< tk::real, 3 >& )
  {
    auto nspec = g_inputdeck.get< tag::multispecies, tag::nspec >();

    auto tw =
      g_inputdeck.get< tag::bc >()[0].get< tag::wall_temperature >();

    Assert( ul.size() == ncomp+1, "Incorrect size for appended "
            "internal state vector" );

    tk::real rho(0.0);
    for (std::size_t k=0; k<nspec; ++k)
      rho += ul[multispecies::densityIdx(nspec, k)];

    auto ur = ul;

    // Internal cell velocity components
    auto v1l = ul[multispecies::momentumIdx(nspec, 0)]/rho;
    auto v2l = ul[multispecies::momentumIdx(nspec, 1)]/rho;
    auto v3l = ul[multispecies::momentumIdx(nspec, 2)]/rho;
    // Ghost state velocity components
    auto v1r = -v1l;
    auto v2r = -v2l;
    auto v3r = -v3l;
    // Boundary condition
    ur[multispecies::momentumIdx(nspec, 0)] = rho * v1r;
    ur[multispecies::momentumIdx(nspec, 1)] = rho * v2r;
    ur[multispecies::momentumIdx(nspec, 2)] = rho * v3r;

    // Define right side temperature.
    // We want Tw = (Tl+Tr)/2 => Tr = 2Tw-Tl
    Mixture mixl(nspec, ul, mat_blk);
    int iconv(0);
    tk::real tl = mixl.temperature(rho, v1l, v2l, v3l,
      ul[multispecies::energyIdx(nspec, 0)], mat_blk, iconv, tw);
    tk::real tr = 2*tw-tl;
    // Find energy associated with that temperature
    Mixture mixr(nspec, ur, mat_blk);
    ur[multispecies::energyIdx(nspec, 0)] =
      mixr.totalenergy(rho, v1r, v2r, v3r, tr, mat_blk);
    ur[ncomp+multispecies::temperatureIdx(nspec, 0)] = tr;

    Assert( ur.size() == ncomp+1, "Incorrect size for appended "
            "boundary state vector" );

    return {{ std::move(ul), std::move(ur) }};
  }

  //----------------------------------------------------------------------------
  // Boundary Gradient functions
  //----------------------------------------------------------------------------

  //! \brief Boundary gradient function copying the left gradient to the right
  //!   gradient at a face
  //! \param[in] dul Left (domain-internal) state
  //! \return Left and right states for all scalar components in this PDE
  //!   system
  //! \note The function signature must follow tk::StateFn.
  static tk::StateFn::result_type
  noOpGrad( ncomp_t,
            const std::vector< EOS >&,
            const std::vector< tk::real >& dul,
            tk::real, tk::real, tk::real, tk::real,
            const std::array< tk::real, 3 >& )
  {
    return {{ dul, dul }};
  }

  //! \brief Boundary gradient function for the symmetry boundary condition
  //! \param[in] ncomp Number of variables whos gradients are needed
  //! \param[in] dul Left (domain-internal) gradients
  //! \return Left and right states for all scalar components in this PDE
  //!   system
  //! \note The function signature must follow tk::StateFn.
  static tk::StateFn::result_type
  symmetryGrad( ncomp_t ncomp,
                const std::vector< EOS >&,
                const std::vector< tk::real >& dul,
                tk::real, tk::real, tk::real, tk::real,
                const std::array< tk::real, 3 >& )
  {
    Assert(dul.size() == 3*ncomp, "Incorrect size of boundary gradient vector");

    auto dur = dul;

    for (std::size_t i=0; i<3*ncomp; ++i)
      dur[i] = -dul[i];

    return {{ std::move(dul), std::move(dur) }};
  }

  //! \brief Compute Jacobian of ghost state wrt internal state for symmetry BC
  //! \param[in] ncomp Number of scalar components in this PDE system
  //! \param[in] fn Unit face normal
  //! \return Jacobian matrix dU_ghost/dU_internal (ncomp x ncomp)
  //! \details For symmetry BC, the ghost velocity is:
  //!   v_ghost = v_int - 2*(v_int·n)*n,
  //!   which reflects the normal component while preserving tangential.
  //!   The Jacobian captures how momentum components in the ghost state depend
  //!   on the internal state momentum components. Since momentum is rho*v, and
  //!   rho is the same for both states, we have:
  //!   (rho*v_ghost)_i = (rho*v_int)_i - 2*n_i * sum_j( n_j * (rho*v_int)_j )
  //!   Therefore: d(rho*v_ghost)_i / d(rho*v_int)_k = delta_ik - 2*n_i*n_k
  //!   Other derivatives are just equal to the identity matrix.
  //! \note This function is used in the point-implicit Jacobian calculation to
  //!   apply the chain rule when computing dF/dU for boundary faces.
  static std::vector< std::vector< tk::real > >
  symmetryJacobian( ncomp_t ncomp,
                    const std::array< tk::real, 3 >& fn )
  {
    auto nspec = g_inputdeck.get< tag::multispecies, tag::nspec >();

    // Initialize as identity matrix
    std::vector< std::vector< tk::real > >
      dUgdUi( ncomp, std::vector< tk::real >( ncomp, 0.0 ) );

    // Species densities: ghost = internal (identity mapping)
    for (std::size_t k=0; k<nspec; ++k) {
      const auto didx = multispecies::densityIdx( nspec, k );
      dUgdUi[didx][didx] = 1.0;
    }

    // Energy: ghost = internal (identity mapping)
    const auto eidx = multispecies::energyIdx( nspec, 0 );
    dUgdUi[eidx][eidx] = 1.0;

    // Momentum transformation: Apply reflection formula derivatives
    const auto uid = multispecies::momentumIdx(nspec, 0);
    const auto vid = multispecies::momentumIdx(nspec, 1);
    const auto wid = multispecies::momentumIdx(nspec, 2);

    dUgdUi[uid][uid] = 1.0 - 2.0*fn[0]*fn[0];
    dUgdUi[uid][vid] =     - 2.0*fn[0]*fn[1];
    dUgdUi[uid][wid] =     - 2.0*fn[0]*fn[2];

    dUgdUi[vid][uid] =     - 2.0*fn[1]*fn[0];
    dUgdUi[vid][vid] = 1.0 - 2.0*fn[1]*fn[1];
    dUgdUi[vid][wid] =     - 2.0*fn[1]*fn[2];

    dUgdUi[wid][uid] =     - 2.0*fn[2]*fn[0];
    dUgdUi[wid][vid] =     - 2.0*fn[2]*fn[1];
    dUgdUi[wid][wid] = 1.0 - 2.0*fn[2]*fn[2];

    return dUgdUi;
  }

  //! \brief Copy the interior conserved-variable gradients to the ghost side
  //! \note The function signature must follow tk::BoundaryGradientFn.
  static tk::BoundaryGradientFn::result_type
  noOpConservedGrad(
    ncomp_t ncomp,
    const std::vector< EOS >&,
    const std::array< std::vector< tk::real >, 2 >& state,
    const tk::BoundaryGradient& gradMinus,
    tk::real, tk::real, tk::real, tk::real,
    const std::array< tk::real, 3 >& )
  {
    Assert( state[0].size() >= ncomp && state[1].size() >= ncomp,
            "Incorrect boundary state size" );
    Assert( gradMinus.size() == ncomp,
            "Incorrect boundary gradient size" );

    return gradMinus;
  }

  //! \brief Reflect conserved-variable gradients at a symmetry boundary
  //! \note The function signature must follow tk::BoundaryGradientFn.
  static tk::BoundaryGradientFn::result_type
  symmetryConservedGrad(
    ncomp_t ncomp,
    const std::vector< EOS >&,
    const std::array< std::vector< tk::real >, 2 >& state,
    const tk::BoundaryGradient& gradMinus,
    tk::real, tk::real, tk::real, tk::real,
    const std::array< tk::real, 3 >& fn )
  {
    Assert( state[0].size() >= ncomp && state[1].size() >= ncomp,
            "Incorrect boundary state size" );
    Assert( gradMinus.size() == ncomp,
            "Incorrect boundary gradient size" );

    auto gradPlus = gradMinus;
    for (std::size_t c=0; c<ncomp; ++c) {
      const auto normalGradient =
        gradMinus[c][0]*fn[0] + gradMinus[c][1]*fn[1] +
        gradMinus[c][2]*fn[2];
      for (std::size_t d=0; d<3; ++d)
        gradPlus[c][d] -= 2.0*normalGradient*fn[d];
    }

    return gradPlus;
  }

  //! \brief Construct ghost conserved gradients at an adiabatic no-slip wall
  //! \details Density and momentum gradients are copied to the ghost side.
  //!   The normal component of the specific-internal-energy gradient is
  //!   reflected, then the ghost total-energy gradient is reconstructed from
  //!   the ghost state and primitive gradients.
  //! \note This DDG boundary treatment currently supports the five-equation,
  //!   single-species system only. The function signature must follow
  //!   tk::BoundaryGradientFn.
  static tk::BoundaryGradientFn::result_type
  adiabaticWallGrad(
    ncomp_t ncomp,
    const std::vector< EOS >&,
    const std::array< std::vector< tk::real >, 2 >& state,
    const tk::BoundaryGradient& gradMinus,
    tk::real, tk::real, tk::real, tk::real,
    const std::array< tk::real, 3 >& fn )
  {
    const auto nspec =
      g_inputdeck.get< tag::multispecies, tag::nspec >();

    Assert( nspec == 1,
            "DDG adiabatic-wall gradients require one species" );
    Assert( ncomp == 5,
            "DDG adiabatic-wall gradients require five equations" );
    Assert( state[0].size() >= ncomp && state[1].size() >= ncomp,
            "Incorrect boundary state size" );
    Assert( gradMinus.size() == ncomp,
            "Incorrect boundary gradient size" );

    const auto& qMinus = state[0];
    const auto& qPlus = state[1];
    const auto density = multispecies::densityIdx(nspec, 0);
    const auto energy = multispecies::energyIdx(nspec, 0);

    const auto rhoMinus = qMinus[density];
    const auto rhoPlus = qPlus[density];
    Assert( rhoMinus > 0.0 && rhoPlus > 0.0,
            "Non-positive density at adiabatic wall" );

    std::array< tk::real, 3 > velocityMinus{{ 0.0, 0.0, 0.0 }};
    std::array< tk::real, 3 > velocityPlus{{ 0.0, 0.0, 0.0 }};
    std::array< std::array< tk::real, 3 >, 3 > gradVelocityMinus{};
    std::array< std::array< tk::real, 3 >, 3 > gradVelocityPlus{};

    for (std::size_t i=0; i<3; ++i) {
      const auto momentum = multispecies::momentumIdx(nspec, i);
      velocityMinus[i] = qMinus[momentum] / rhoMinus;
      velocityPlus[i] = qPlus[momentum] / rhoPlus;
      for (std::size_t d=0; d<3; ++d) {
        gradVelocityMinus[i][d] =
          (gradMinus[momentum][d] -
           velocityMinus[i]*gradMinus[density][d]) / rhoMinus;
      }
    }

    std::array< tk::real, 3 > gradInternalEnergy{{ 0.0, 0.0, 0.0 }};
    for (std::size_t d=0; d<3; ++d) {
      gradInternalEnergy[d] =
        (gradMinus[energy][d] -
         qMinus[energy]/rhoMinus*gradMinus[density][d]) / rhoMinus;
      for (std::size_t i=0; i<3; ++i)
        gradInternalEnergy[d] -=
          velocityMinus[i]*gradVelocityMinus[i][d];
    }

    const auto normalInternalEnergyGradient =
      gradInternalEnergy[0]*fn[0] + gradInternalEnergy[1]*fn[1] +
      gradInternalEnergy[2]*fn[2];
    for (std::size_t d=0; d<3; ++d)
      gradInternalEnergy[d] -= 2*normalInternalEnergyGradient*fn[d];

    auto gradPlus = gradMinus;
    for (std::size_t i=0; i<3; ++i) {
      const auto momentum = multispecies::momentumIdx(nspec, i);
      for (std::size_t d=0; d<3; ++d) {
        gradVelocityPlus[i][d] =
          (gradPlus[momentum][d] -
           velocityPlus[i]*gradPlus[density][d]) / rhoPlus;
      }
    }

    for (std::size_t d=0; d<3; ++d) {
      gradPlus[energy][d] =
        qPlus[energy]/rhoPlus*gradPlus[density][d] +
        rhoPlus*gradInternalEnergy[d];
      for (std::size_t i=0; i<3; ++i)
        gradPlus[energy][d] +=
          rhoPlus*velocityPlus[i]*gradVelocityPlus[i][d];
    }

    return gradPlus;
  }
} // inciter::

#endif // BCFunctions_h
