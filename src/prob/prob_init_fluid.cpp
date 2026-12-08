#include <incflo.H>
#include <AMReX_Random.H>
#include <AMReX_Reduce.H>

using namespace amrex;

void incflo::prob_init_fluid (int lev)
{
    auto& ld = *m_leveldata[lev];
    Box const& domain = geom[lev].Domain();
    auto const& dx = geom[lev].CellSizeArray();
    auto const& problo = geom[lev].ProbLoArray();
    auto const& probhi = geom[lev].ProbHiArray();

    if (m_use_cc_proj) {
        ld.p_cc.setVal(0.0);
    } else {
        ld.p_nd.setVal(0.0);
    }

    ld.gp.setVal(0.0);

    ld.density.setVal(m_ro_0);
    ld.density_o.setVal(m_ro_0);

    AMREX_D_TERM(ld.velocity.setVal(m_ic_u, 0, 1);,
                 ld.velocity.setVal(m_ic_v, 1, 1);,
                 ld.velocity.setVal(m_ic_w, 2, 1););

    for (int comp = 0; comp < m_ntrac; comp++) {
        ld.tracer.setVal(m_ic_t[comp], comp, 1);
    }

    if (m_use_temperature) {
        ld.temperature.setVal(m_ic_tem);
    }

    Real kh_sigma = Real(0);
    Real kh_eps = Real(0);
    Real kh_U_initial = Real(0);
    Gpu::DeviceVector<Real> eta1;
    Gpu::DeviceVector<Real> eta2;

    Real F_0 = Real(0);
    Real n_WN = Real(0);

    Real thermal_velocity_stddev = Real(0);

    // probtype 5020 only: thermal noise sampled exactly like probtype 5000,
    // then added on top of the KH shear by init_KH_2d_smoothed_thermal.
    MultiFab thermal_noise;

    if (3001 == m_probtype || 3002 == m_probtype) {
        ParmParse pp("kh");
        pp.get("eps", kh_eps);
        pp.get("sigma", kh_sigma);
    }

    if (3001 == m_probtype) {
        ParmParse pp("kh");
        pp.get("U_initial", kh_U_initial);
    }

    if (3020 == m_probtype || 5020 == m_probtype) {
        ParmParse pp("kh");
        pp.get("sigma", kh_sigma);
        pp.get("U_initial", kh_U_initial);
    }

    if (3001 == m_probtype) {
        // ParmParse pp("kh");
        // pp.get("sigma", kh_sigma);
        // pp.get("eps", kh_eps);

        // const int nx = domain.length(0);
        // eta.resize(nx);
        // Real* eta_ptr = eta.dataPtr();

        // ParallelForRNG(nx, [=] AMREX_GPU_DEVICE (int i, RandomEngine const& engine) noexcept
        // {
        //     eta_ptr[i] = RandomNormal(Real(0), Real(1), engine);
        // });

        const int nx = domain.length(0);
        eta1.resize(nx);
        eta2.resize(nx);
        
        amrex::Gpu::HostVector<Real> host_eta1(nx);
        amrex::Gpu::HostVector<Real> host_eta2(nx);
        
        if (ParallelDescriptor::IOProcessor()) {
            Real sum1 = 0.0;
            Real sum2 = 0.0;
            for (int i = 0; i < nx; ++i) {
                host_eta1[i] = amrex::RandomNormal(0.0, 1.0);
                sum1 += host_eta1[i];

                host_eta2[i] = amrex::RandomNormal(0.0, 1.0);
                sum2 += host_eta2[i];
            }
            
            Real mean1 = sum1 / Real(nx);
            Real mean2 = sum2 / Real(nx);
            for (int i = 0; i < nx; ++i) {
                host_eta1[i] -= mean1;
                host_eta2[i] -= mean2;
            }
        }
        
        // const Real eta_mean = Reduce::Sum(nx, eta_ptr, Real(0)) / Real(nx);
        // ParallelFor(nx, [=] AMREX_GPU_DEVICE (int i) noexcept
        // {
        //     eta_ptr[i] -= eta_mean;
        // });


        ParallelDescriptor::Bcast(host_eta1.dataPtr(), nx, ParallelDescriptor::IOProcessorNumber());
        ParallelDescriptor::Bcast(host_eta2.dataPtr(), nx, ParallelDescriptor::IOProcessorNumber());

        amrex::Gpu::copy(amrex::Gpu::hostToDevice, host_eta1.begin(), host_eta1.end(), eta1.begin());
        amrex::Gpu::copy(amrex::Gpu::hostToDevice, host_eta2.begin(), host_eta2.end(), eta2.begin());
        
        Real* eta_ptr1 = eta1.dataPtr();
        Real* eta_ptr2 = eta2.dataPtr();

        // int my_rank = amrex::ParallelDescriptor::MyProc();
        // std::stringstream ss;
        // ss << "Rank " << my_rank << " | nx = " << nx << " | First 5 etas: ";
        
        // // Print the first 5 elements of the array
        // for (int i = 0; i < std::min(nx, 5); ++i) {
        //     ss << eta[i] << " ";
        // }
        // ss << "\n";

        // // 3. Print it out across all MPI processors!
        // amrex::AllPrint() << ss.str();

    } else if (4000 == m_probtype) {
        ParmParse pp("kolm");
        pp.query("F_0", F_0);
        pp.query("n_WN", n_WN);
    } else if (5000 == m_probtype) {
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_ro_0 > Real(0),
            "probtype 5000 requires incflo.ro_0 > 0");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_stochastic_k_B > Real(0),
            "probtype 5000 requires incflo.stochastic_k_B > 0");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_stochastic_temperature > Real(0),
            "probtype 5000 requires incflo.stochastic_temperature > 0");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_stochastic_cell_depth > Real(0),
            "probtype 5000 requires incflo.stochastic_cell_depth > 0");

        Real cell_volume = Real(1);
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            cell_volume *= dx[dir];
        }
#if (AMREX_SPACEDIM == 2)
        cell_volume *= m_stochastic_cell_depth;
#endif
        thermal_velocity_stddev = std::sqrt(
            m_stochastic_k_B * m_stochastic_temperature /
            (m_ro_0 * cell_volume));
    } else if (5020 == m_probtype) {
        // Same requirements and stddev as probtype 5000. The noise is sampled
        // into a temporary buffer in the dispatch below so the KH shear can be
        // added on top without consuming RNG.
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_ro_0 > Real(0),
            "probtype 5020 requires incflo.ro_0 > 0");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_stochastic_k_B > Real(0),
            "probtype 5020 requires incflo.stochastic_k_B > 0");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_stochastic_temperature > Real(0),
            "probtype 5020 requires incflo.stochastic_temperature > 0");
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(
            m_stochastic_cell_depth > Real(0),
            "probtype 5020 requires incflo.stochastic_cell_depth > 0");

        Real cell_volume = Real(1);
        for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            cell_volume *= dx[dir];
        }
#if (AMREX_SPACEDIM == 2)
        cell_volume *= m_stochastic_cell_depth;
#endif
        thermal_velocity_stddev = std::sqrt(
            m_stochastic_k_B * m_stochastic_temperature /
            (m_ro_0 * cell_volume));

        thermal_noise.define(ld.velocity.boxArray(), ld.velocity.DistributionMap(),
                             AMREX_SPACEDIM, 0);
    }

    for (MFIter mfi(ld.density); mfi.isValid(); ++mfi)
    {
        const Box& vbx = mfi.validbox();
        const Box& gbx = mfi.fabbox();
        if (0 == m_probtype || 114 == m_probtype )
        { }
        else if (1 == m_probtype)
        {
            init_taylor_green(vbx, gbx,
                              ld.velocity.array(mfi),
                              ld.density.array(mfi),
                              ld.tracer.array(mfi),
                              domain, dx, problo, probhi);
        }
        else if (2 == m_probtype)
        {
            init_taylor_vortex(vbx, gbx,
                               ld.velocity.array(mfi),
                               ld.density.array(mfi),
                               ld.tracer.array(mfi),
                               domain, dx, problo, probhi);
        }
        else if (3 == m_probtype)
        {
            init_taylor_green3d(vbx, gbx,
                                ld.velocity.array(mfi),
                                ld.density.array(mfi),
                                ld.tracer.array(mfi),
                                domain, dx, problo, probhi);
        }
        else if (4 == m_probtype)
        {
            init_couette(vbx, gbx,
                         ld.velocity.array(mfi),
                         ld.density.array(mfi),
                         ld.tracer.array(mfi),
                         domain, dx, problo, probhi);
        }
        else if (5 == m_probtype)
        {
            init_rayleigh_taylor(vbx, gbx,
                                 ld.velocity.array(mfi),
                                 ld.density.array(mfi),
                                 ld.tracer.array(mfi),
                                 domain, dx, problo, probhi);
        }
        else if (6 == m_probtype)
        {
            init_channel_slant(vbx, gbx,
                               ld.velocity.array(mfi),
                               ld.density.array(mfi),
                               ld.tracer.array(mfi),
                               domain, dx, problo, probhi);
        }
        else if (11 == m_probtype)
        {
            init_tuscan(vbx, gbx,
                        ld.velocity.array(mfi),
                        ld.density.array(mfi),
                        ld.tracer.array(mfi),
                        domain, dx, problo, probhi);
        }
        else if (1100 == m_probtype || 1101 == m_probtype || 1102 == m_probtype)
        {
#if (AMREX_SPACEDIM == 2)
            if (1100 == m_probtype || 1102 == m_probtype) {
                amrex::Abort("prob_init_fluid: probtypes 1100 and 1102 involve the z direction "
                             "and need a 3D build");
            }
#endif
            init_jump(vbx, gbx,
                      ld.velocity.array(mfi),
                      ld.density.array(mfi),
                      ld.tracer.array(mfi),
                      domain, dx, problo, probhi);
        }
        else if (111 == m_probtype || 112 == m_probtype || 113 == m_probtype)
        {
            init_boussinesq_bubble(vbx, gbx,
                                   ld.velocity.array(mfi),
                                   ld.density.array(mfi),
                                   ld.tracer.array(mfi),
                                   domain, dx, problo, probhi);
        }
        else if (12 == m_probtype || 122 == m_probtype)
        {
            init_periodic_tracer(vbx, gbx,
                                 ld.velocity.array(mfi),
                                 ld.density.array(mfi),
                                 ld.tracer.array(mfi),
                                 domain, dx, problo, probhi);
        }
        else if (13 == m_probtype)
        {
            init_flow_in_box(vbx, gbx,
                             ld.velocity.array(mfi),
                             ld.density.array(mfi),
                             ld.tracer.array(mfi),
                             domain, dx, problo, probhi);
        }
        else if (14 == m_probtype)
        {
            init_circ_traceradvect(vbx, gbx,
                                   ld.velocity.array(mfi),
                                   ld.density.array(mfi),
                                   ld.tracer.array(mfi),
                                   domain, dx, problo, probhi);
        }
        else if (15 == m_probtype)
        {
            init_gaussian_traceradvect(vbx, gbx,
                                       ld.velocity.array(mfi),
                                       ld.density.array(mfi),
                                       ld.tracer.array(mfi),
                                       domain, dx, problo, probhi);
        }
        else if (16 == m_probtype)
        {
            init_burggraf(vbx, gbx,
                          ld.velocity.array(mfi),
                          ld.density.array(mfi),
                          ld.tracer.array(mfi),
                          domain, dx, problo, probhi);
        }
        else if (66 == m_probtype)
        {
            init_vortex_in_sphere(vbx, gbx,
                                  ld.velocity.array(mfi),
                                  ld.density.array(mfi),
                                  ld.tracer.array(mfi),
                                  domain, dx, problo, probhi);
        }
        else if (21 == m_probtype || 22 == m_probtype || 23 == m_probtype)
        {
            init_double_shear_layer(vbx, gbx,
                                    ld.velocity.array(mfi),
                                    ld.density.array(mfi),
                                    ld.tracer.array(mfi),
                                    domain, dx, problo, probhi);
        }
        else if (31  == m_probtype || 32  == m_probtype || 33  == m_probtype ||
                 311 == m_probtype || 322 == m_probtype || 333 == m_probtype ||
                 41  == m_probtype || 42 == m_probtype  || 43 == m_probtype)
        {
            init_plane_poiseuille(vbx, gbx,
                                  ld.velocity.array(mfi),
                                  ld.density.array(mfi),
                                  ld.tracer.array(mfi),
                                  domain, dx, problo, probhi);
        }
#if 0
        else if (500 == m_probtype)
        {
            init_heated_ground(vbx, gbx,
                               ld.velocity.array(mfi),
                               ld.density.array(mfi),
                               ld.tracer.array(mfi),
                               domain, dx, problo, probhi);
        }
#endif
        else if (2000 == m_probtype)
        {
            init_rotating_flow(vbx, gbx,
                               ld.velocity.array(mfi),
                               ld.density.array(mfi),
                               ld.tracer.array(mfi),
                               domain, dx, problo, probhi);

        }
        else if (3000 == m_probtype)
        {
            init_KH_2d(vbx, gbx,
                       ld.velocity.array(mfi),
                       ld.density.array(mfi),
                       ld.tracer.array(mfi),
                       domain, dx, problo, probhi);
        }
        else if (3001 == m_probtype)
        {
            init_KH_2d_pertubed(vbx, gbx,
                                ld.velocity.array(mfi),
                                ld.density.array(mfi),
                                ld.tracer.array(mfi),
                                domain, dx, problo, probhi,
                                eta1.dataPtr(), eta2.dataPtr(), kh_sigma, kh_eps,
                                kh_U_initial);
        } 
        else if (3002 == m_probtype)
        {
            init_KH_2d_sine_perturbed(
                vbx, gbx,
                ld.velocity.array(mfi),
                ld.density.array(mfi),
                ld.tracer.array(mfi),
                domain, dx, problo, probhi, kh_eps, kh_sigma);
        } 
        else if (3020 == m_probtype)
        {
            init_KH_2d_smoothed(
                vbx, gbx,
                ld.velocity.array(mfi),
                ld.density.array(mfi),
                ld.tracer.array(mfi),
                domain, dx, problo, probhi, kh_sigma, kh_U_initial);
        }
        else if (4000 == m_probtype)
        {
            init_KOLMOGOROV_2d(vbx, gbx,
                               ld.velocity.array(mfi),
                               ld.density.array(mfi),
                               ld.tracer.array(mfi),
                               domain, dx, problo, probhi, F_0, n_WN);
        }
        else if (5000 == m_probtype)
        {
            Array4<Real> const& vel = ld.velocity.array(mfi);
            ParallelForRNG(vbx, AMREX_SPACEDIM,
            [=] AMREX_GPU_DEVICE (int i, int j, int k, int n,
                                  RandomEngine const& engine) noexcept
            {
                vel(i,j,k,n) = thermal_velocity_stddev *
                    RandomNormal(Real(0), Real(1), engine);
            });
        }
        else if (5020 == m_probtype)
        {
            // Sample the thermal noise exactly as probtype 5000 does -- same
            // kernel, same loop order and draws -- so with the same incflo.seed
            // the noise field equals a probtype-5000 run's initial velocity. It
            // goes into a temporary buffer instead of ld.velocity so the KH
            // shear setup below can add it without consuming RNG.
            Array4<Real> const& noise = thermal_noise.array(mfi);
            ParallelForRNG(vbx, AMREX_SPACEDIM,
            [=] AMREX_GPU_DEVICE (int i, int j, int k, int n,
                                  RandomEngine const& engine) noexcept
            {
                noise(i,j,k,n) = thermal_velocity_stddev *
                    RandomNormal(Real(0), Real(1), engine);
            });

            init_KH_2d_smoothed_thermal(
                vbx, gbx,
                ld.velocity.array(mfi),
                ld.density.array(mfi),
                ld.tracer.array(mfi),
                domain, dx, problo, probhi,
                noise, kh_sigma, kh_U_initial);
        }
        else
        {
            amrex::Abort("prob_init_fluid: unknown m_probtype");
        };
    }
}

void incflo::init_rotating_flow (Box const& vbx, Box const& /*gbx*/,
                                 Array4<Real> const& vel,
                                 Array4<Real> const& /*density*/,
                                 Array4<Real> const& tracer,
                                 Box const& /*domain*/,
                                 GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                 GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                                 GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real x = (Real(i)+Real(0.5))*dx[0] - Real(0.5);
        Real y = (Real(j)+Real(0.5))*dx[1] - Real(0.5);
        Real r = std::sqrt(x*x + y*y);

        Real r0 = Real(0.45);
        Real const_val = Real(0.1);

        // We want flow to be 0 at origin and at cylinder boundary
        //    This will peak at half the radius
        Real magvel = const_val * (r) * (r0-r);

        // clockwise rotation with flow decreasing to 0 at cylinder boundary
        vel(i,j,k,0) = -(y/r) * magvel;
        vel(i,j,k,1) =  (x/r) * magvel;
#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = Real(0);
#endif
        Real x_t = Real(i+Real(0.5))*dx[0] - Real(0.5);
        Real y_t = Real(j+Real(0.5))*dx[1] - Real(0.3);
#if (AMREX_SPACEDIM == 3)
        Real z_t = Real(k+Real(0.5))*dx[2] - Real(0.5);
        Real r_t = std::sqrt(x_t*x_t + y_t*y_t + z_t*z_t);
#else
        // The velocity field is a purely planar rotation, so in 2D the blob is
        // the mid-plane slice of the 3D one (z_t = 0).
        Real r_t = std::sqrt(x_t*x_t + y_t*y_t);
#endif
        Real width = Real(0.25);

        tracer(i,j,k) = Real(0.5)*(Real(1)-std::tanh((r_t)/width));

        //if (r_t < Real(0.2)) {
        //    tracer(i,j,k) = Real(1);
        //} else {
        //    tracer(i,j,k) = Real(0);
       // }
    });
}

void incflo::init_taylor_green (Box const& vbx, Box const& /*gbx*/,
                                Array4<Real> const& vel,
                                Array4<Real> const& /*density*/,
                                Array4<Real> const& /*tracer*/,
                                Box const& /*domain*/,
                                GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                                GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real x = (Real(i)+Real(0.5))*dx[0];
        Real y = (Real(j)+Real(0.5))*dx[1];
        constexpr Real twopi = Real(2.0)*Real(3.1415926535897932);
        vel(i,j,k,0) =  std::sin(twopi*x) * std::cos(twopi*y);
        vel(i,j,k,1) = -std::cos(twopi*x) * std::sin(twopi*y);
#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = Real(0.0);
#endif
    });
}

void incflo::init_taylor_green3d (Box const& vbx, Box const& /*gbx*/,
                                  Array4<Real> const& vel,
                                  Array4<Real> const& /*density*/,
                                  Array4<Real> const& /*tracer*/,
                                  Box const& /*domain*/,
                                  GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                  GpuArray<Real, AMREX_SPACEDIM> const& problo,
                                  GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real x = problo[0] + (Real(i)+Real(0.5))*dx[0];
        Real y = problo[1] + (Real(j)+Real(0.5))*dx[1];
#if (AMREX_SPACEDIM == 3)
        Real z = problo[2] + (Real(k)+Real(0.5))*dx[2];
#else
        Real z = 0.0_rt;
#endif
        constexpr Real twopi = Real(2.0)*Real(3.1415926535897932);
        AMREX_D_TERM(vel(i,j,k,0) =  std::sin(twopi*x) * std::cos(twopi*y) * std::cos(twopi*z);,
                     vel(i,j,k,1) = -std::cos(twopi*x) * std::sin(twopi*y) * std::cos(twopi*z);,
                     vel(i,j,k,2) = 0.0;);
    });
}

void incflo::init_taylor_vortex (Box const& vbx, Box const& /*gbx*/,
                                 Array4<Real> const& vel,
                                 Array4<Real> const& /*density*/,
                                 Array4<Real> const& /*tracer*/,
                                 Box const& /*domain*/,
                                 GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                 GpuArray<Real, AMREX_SPACEDIM> const& problo,
                                 GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real x = problo[0] + (Real(i)+Real(0.5))*dx[0];
        Real y = problo[1] + (Real(j)+Real(0.5))*dx[1];
        constexpr Real pi = Real(3.1415926535897932);
        constexpr Real u0 = Real(1.0);
        constexpr Real v0 = Real(1.0);
        vel(i,j,k,0) =  u0 - std::cos(pi*x) * std::sin(pi*y);
        vel(i,j,k,1) =  v0 + std::sin(pi*x) * std::cos(pi*y);
#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = Real(0.0);
#endif
    });
}


void incflo::init_vortex_in_sphere (Box const& vbx, Box const& /*gbx*/,
                               Array4<Real> const& vel,
                               Array4<Real> const& /*density*/,
                               Array4<Real> const& /*tracer*/,
                               Box const& /*domain*/,
                               GpuArray<Real, AMREX_SPACEDIM> const& dx,
                               GpuArray<Real, AMREX_SPACEDIM> const& problo,
                               GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real x = problo[0] + (Real(i)+Real(0.5))*dx[0];
        Real y = problo[1] + (Real(j)+Real(0.5))*dx[1];
        Real deltax = x;
        Real deltay = y;
        Real d_sq = deltax*deltax + deltay*deltay;
        Real r_sq = Real(0.003)*Real(0.003);
        Real u_vort = -Real(0.2)*deltay/r_sq * std::exp(-d_sq/r_sq/Real(2.0));
        Real v_vort =  Real(0.2)*deltax/r_sq * std::exp(-d_sq/r_sq/Real(2.0));
        vel(i,j,k,0) =  u_vort;
        vel(i,j,k,1) =  v_vort;
#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = Real(0.0);
#endif
    });
}

void incflo::init_flow_in_box (Box const& vbx, Box const& /*gbx*/,
                               Array4<Real> const& vel,
                               Array4<Real> const& /*density*/,
                               Array4<Real> const& tracer,
                               Box const& /*domain*/,
                               GpuArray<Real, AMREX_SPACEDIM> const& dx,
                               GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                               GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    ParmParse pp("box");

    Vector<Real> boxLo(AMREX_SPACEDIM), boxHi(AMREX_SPACEDIM);
    Real offset = Real(1.0e-15);

    for(int i = 0; i < AMREX_SPACEDIM; i++)
    {
        boxLo[i] = geom[0].ProbLo(i);
        boxHi[i] = geom[0].ProbHi(i);
    }

    pp.queryarr("Lo", boxLo, 0, AMREX_SPACEDIM);
    pp.queryarr("Hi", boxHi, 0, AMREX_SPACEDIM);

#if (AMREX_SPACEDIM == 3)
    int periodic_dir;
    pp.get("periodic_dir", periodic_dir);
#endif

    pp.query("offset", offset);

    Real xlo = boxLo[0] + offset;
    Real xhi = boxHi[0] - offset;

    Real ylo = boxLo[1] + offset;
    Real yhi = boxHi[1] - offset;

#if (AMREX_SPACEDIM == 3)
    Real zlo = boxLo[2] + offset;
    Real zhi = boxHi[2] - offset;
#endif

#if (AMREX_SPACEDIM == 3)
    if (periodic_dir == 0)
    {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real y = Real(j+0.5)*dx[1]*(yhi-ylo) + ylo;
            Real z = Real(k+0.5)*dx[2]*(zhi-zlo) + zlo;
            constexpr Real pi = Real(3.1415926535897932);
            vel(i,j,k,1) =  std::sin(pi*y) * std::cos(pi*z);
            vel(i,j,k,2) = -std::cos(pi*y) * std::sin(pi*z);
            vel(i,j,k,0) = Real(1.0);
            if (y < 0.5)
                tracer(i,j,k) = Real(0.0);
            else
                tracer(i,j,k) = Real(1.0);
        });
    } else if (periodic_dir == 1)
    {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real x = Real(i+0.5)*dx[0]*(xhi-xlo) + xlo;
            Real z = Real(k+0.5)*dx[2]*(zhi-zlo) + zlo;
            constexpr Real pi = Real(3.1415926535897932);
            vel(i,j,k,2) =  std::sin(pi*z) * std::cos(pi*x);
            vel(i,j,k,0) = -std::cos(pi*z) * std::sin(pi*x);
            vel(i,j,k,1) = Real(1.0);
            if (z < Real(0.5))
                tracer(i,j,k) = Real(0.0);
            else
                tracer(i,j,k) = Real(1.0);
        });
    } else if (periodic_dir == 2)
#endif
    {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real x = Real(i+0.5)*dx[0]*(xhi-xlo) + xlo;
            Real y = Real(j+0.5)*dx[1]*(yhi-ylo) + ylo;
            constexpr Real pi = Real(3.1415926535897932);
            vel(i,j,k,0) =  std::sin(pi*x) * std::cos(pi*y);
            vel(i,j,k,1) = -std::cos(pi*x) * std::sin(pi*y);
#if (AMREX_SPACEDIM == 3)
            vel(i,j,k,2) = Real(1.0);
#endif
            if (x < Real(0.5))
                tracer(i,j,k) = Real(0.0);
            else
                tracer(i,j,k) = Real(1.0);
        });
#if (AMREX_SPACEDIM == 3)
    } else {
       amrex::Error("flow_in_box assumes a periodic direction");
#endif
    }
}

void incflo::init_circ_traceradvect (Box const& vbx, Box const& /*gbx*/,
                                     Array4<Real> const& vel,
                                     Array4<Real> const& density,
                                     Array4<Real> const& tracer,
                                     Box const& /*domain*/,
                                     GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                     GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                                     GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{

#if (AMREX_SPACEDIM == 2)
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        vel(i,j,k,0) = Real(1);
        vel(i,j,k,1) = Real(0.5);

        density(i,j,k) = Real(1);

        Real sum = Real(0);
        for (int jj=0; jj<10; ++jj) {
            Real yy = (j + (jj+Real(0.5))/Real(10)) * dx[1];
            for (int ii=0; ii<10; ++ii) {
                Real xx = (i + (ii+Real(0.5))/Real(10)) * dx[0];

                Real r = std::sqrt( (xx-Real(0.5))*(xx-Real(0.5)) + (yy-Real(0.5))*(yy-Real(0.5)) );

                if (r < Real(0.1)) {
                    sum += Real(1);
                } else if (r == Real(0.1)) {
                    sum += Real(0.5);
                }

            }
        }

        tracer(i,j,k) = sum * Real(0.01);

    });

#elif (AMREX_SPACEDIM == 3)
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        vel(i,j,k,0) = Real(1);
        vel(i,j,k,1) = Real(0.5);
        vel(i,j,k,2) = Real(0.25);

        density(i,j,k) = Real(1);

        Real sum = 0.;
        for (int kk=0; kk<10; ++kk) {
            Real zz = (k + (kk+Real(0.5))/Real(10)) * dx[2];
            for (int jj=0; jj<10; ++jj) {
                Real yy = (j + (jj+Real(0.5))/Real(10)) * dx[1];
                for (int ii=0; ii<10; ++ii) {
                    Real xx = (i + (ii+Real(0.5))/Real(10)) * dx[0];

                    Real r = std::sqrt( (xx-Real(0.5))*(xx-Real(0.5)) + (yy-Real(0.5))*(yy-Real(0.5))
                                       +(zz-Real(0.5))*(zz-Real(0.5)) );

                    if (r < Real(0.1)) {
                        sum += Real(1);
                    } else if (r == Real(0.1)) {
                        sum += Real(0.5);
                    }

                }
            }
        }

        tracer(i,j,k) = sum * Real(0.001);

    });
#endif

}void incflo::init_gaussian_traceradvect (Box const& vbx, Box const& /*gbx*/,
                                          Array4<Real> const& vel,
                                          Array4<Real> const& density,
                                          Array4<Real> const& tracer,
                                          Box const& /*domain*/,
                                          GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                          GpuArray<Real, AMREX_SPACEDIM> const& problo,
                                          GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{

    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real x = problo[0] + (Real(i)+Real(0.5))*dx[0];
        Real y = problo[1] + (Real(j)+Real(0.5))*dx[1];

        vel(i,j,k,0) = Real(1);
        vel(i,j,k,1) = Real(1);

        density(i,j,k) = Real(1);

#if (AMREX_SPACEDIM == 2)
        Real r = std::sqrt( (x-Real(0.5))*(x-Real(0.5)) + (y-Real(0.5))*(y-Real(0.5)) );
#elif (AMREX_SPACEDIM == 3)
        Real z = problo[2] + (Real(k)+Real(0.5))*dx[2];
        vel(i,j,k,2) = Real(1);

        Real r = std::sqrt( (x-Real(0.5))*(x-Real(0.5)) + (y-Real(0.5))*(y-Real(0.5)) + (z-Real(0.5))*(z-Real(0.5)) );
#endif

        tracer(i,j,k) = std::exp(-Real(300)*r*r);
    });

}

void incflo::init_couette (Box const& vbx, Box const& /*gbx*/,
                           Array4<Real> const& vel,
                           Array4<Real> const& /*density*/,
                           Array4<Real> const& /*tracer*/,
                           Box const& domain,
                           GpuArray<Real, AMREX_SPACEDIM> const& /*dx*/,
                           GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                           GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    Real num_cells_y = static_cast<Real>(domain.length(1));
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real y = Real(j+0.5) / num_cells_y;
        AMREX_D_TERM(vel(i,j,k,0) *= (y-Real(0.5));,
                     vel(i,j,k,1) = Real(0.0);,
                     vel(i,j,k,2) = Real(0.0););
    });
}

void incflo::init_channel_slant (Box const& vbx, Box const& /*gbx*/,
                                 Array4<Real> const& /*vel*/,
                                 Array4<Real> const& density,
                                 Array4<Real> const& tracer,
                                 Box const& domain,
                                 GpuArray<Real, AMREX_SPACEDIM> const& /*dx*/,
                                 GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                                 GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    const auto dhi = amrex::ubound(domain);
    int direction  = -1;

    // Get cylinder information from inputs file.                               *
    ParmParse pp("cylinder");
    pp.get("direction",  direction);

    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        if (density(i,j,k)>0) {

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n)
                tracer(i,j,k,n) = Real(0.0);

            if (direction == 0) {
                if (nt > 0 && i <= dhi.x/8)   tracer(i,j,k,0) = Real(1.0);
                if (nt > 1 && i <= dhi.x/2)   tracer(i,j,k,1) = Real(2.0);
                if (nt > 2 && i <= dhi.x*3/4) tracer(i,j,k,2) = Real(3.0);
            } else if (direction == 1) {
                if (nt > 0 && j <= dhi.y/8)   tracer(i,j,k,0) = Real(1.0);
                if (nt > 1 && j <= dhi.y/2)   tracer(i,j,k,1) = Real(2.0);
                if (nt > 2 && j <= dhi.y*3/4) tracer(i,j,k,2) = Real(3.0);
#if (AMREX_SPACEDIM == 3)
            } else {
                if (nt > 0 && k <= dhi.z/8)   tracer(i,j,k,0) = Real(1.0);
                if (nt > 1 && k <= dhi.z/2)   tracer(i,j,k,1) = Real(2.0);
                if (nt > 2 && k <= dhi.z*3/4) tracer(i,j,k,2) = Real(3.0);
#endif
            }
        }
    });
}

void incflo::init_rayleigh_taylor (Box const& vbx, Box const& /*gbx*/,
                                   Array4<Real> const& vel,
                                   Array4<Real> const& density,
                                   Array4<Real> const& tracer,
                                   Box const& /*domain*/,
                                   GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                   GpuArray<Real, AMREX_SPACEDIM> const& problo,
                                   GpuArray<Real, AMREX_SPACEDIM> const& probhi)
{
    static constexpr Real pi    = Real(3.1415926535897932);
    static constexpr Real rho_1 = Real(0.5);
    static constexpr Real rho_2 = Real(2.0);
    static constexpr Real tra_1 = Real(0.0);
    static constexpr Real tra_2 = Real(1.0);

    static constexpr Real width = Real(0.005);

    const Real splitx = Real(0.5)*(problo[0] + probhi[0]);
    const Real L_x    = probhi[0] - problo[0];

#if (AMREX_SPACEDIM == 2)
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        vel(i,j,k,0) = Real(0.0);
        vel(i,j,k,1) = Real(0.0);

        Real x = problo[0] + (Real(i)+Real(0.5))*dx[0];
        Real y = problo[1] + (Real(j)+Real(0.5))*dx[1];

        const Real r2d = amrex::min(std::abs(x-splitx), Real(0.5)*L_x);
        const Real pertheight = Real(0.5) - Real(0.01)*std::cos(Real(2.0)*pi*r2d/L_x);

        density(i,j,k) = rho_1 + (Real(0.5)*(rho_2-rho_1))*(Real(1.0)+std::tanh((y-pertheight)/width));
        tracer(i,j,k)  = tra_1 + (Real(0.5)*(tra_2-tra_1))*(Real(1.0)+std::tanh((y-pertheight)/width));
    });

#elif (AMREX_SPACEDIM == 3)

    const Real splity = Real(0.5)*(problo[1] + probhi[1]);
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        vel(i,j,k,0) = Real(0.0);
        vel(i,j,k,1) = Real(0.0);
        vel(i,j,k,2) = Real(0.0);

        Real x = problo[0] + (Real(i)+Real(0.5))*dx[0];
        Real y = problo[1] + (Real(j)+Real(0.5))*dx[1];
        Real z = problo[2] + (Real(k)+Real(0.5))*dx[2];

        const Real r2d = amrex::min(std::hypot((x-splitx),(y-splity)), Real(0.5)*L_x);
        const Real pertheight = Real(0.5) - Real(0.01)*std::cos(Real(2.0)*pi*r2d/L_x);

        density(i,j,k) = rho_1 + (Real(0.5)*(rho_2-rho_1))*(Real(1.0)+std::tanh((z-pertheight)/width));
        tracer(i,j,k)  = tra_1 + (Real(0.5)*(tra_2-tra_1))*(Real(1.0)+std::tanh((z-pertheight)/width));
    });
#endif
}

void incflo::init_tuscan (Box const& vbx, Box const& /*gbx*/,
                          Array4<Real> const& vel,
                          Array4<Real> const& density,
                          Array4<Real> const& tracer,
                          Box const& domain,
                          GpuArray<Real, AMREX_SPACEDIM> const& /*dx*/,
                          GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                          GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)

{
    int half_num_cells = domain.length(AMREX_SPACEDIM-1) / 2;
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        AMREX_D_TERM(vel(i,j,k,0) = Real(0.0);,
                     vel(i,j,k,1) = Real(0.0);,
                     vel(i,j,k,2) = Real(0.0););
        density(i,j,k) = Real(1.0);
        // half_num_cells comes from the vertical dimension, which is y in 2D and z in 3D
#if (AMREX_SPACEDIM == 2)
        const int kvert = j;
#else
        const int kvert = k;
#endif
        if (kvert <= half_num_cells) {
            tracer(i,j,k) = Real(0.0);
        } else {
            tracer(i,j,k) = Real(0.01);
        }
    });
}

void incflo::init_jump (Box const& vbx, Box const& /*gbx*/,
                        Array4<Real> const& vel,
                        Array4<Real> const& /*density*/,
                        Array4<Real> const& /*tracer*/,
                        Box const& domain,
                        GpuArray<Real, AMREX_SPACEDIM> const& /*dx*/,
                        GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                        GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/) const
{
    // Only 1101 (jump along y, flipping u) is meaningful in 2D; 1100 and 1102 flip w
    // / index the z direction and are refused for a 2D build in prob_init_fluid.
    int direction = 0;
    if (1101 == m_probtype) {
        direction = 1;
    }
#if (AMREX_SPACEDIM == 3)
    else if (1102 == m_probtype) {
        direction = 2;
    }
#endif

    int half_num_cells = domain.length(direction) / 2;
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
#if (AMREX_SPACEDIM == 3)
        if (direction == 0) {
            if (i <= half_num_cells) {
                vel(i,j,k,2) = -vel(i,j,k,2);
            }
        }
        else
#endif
        if (direction == 1) {
            if (j <= half_num_cells) {
                vel(i,j,k,0) = -vel(i,j,k,0);
            }
        }
#if (AMREX_SPACEDIM == 3)
        else if (direction == 2) {
            if (k <= half_num_cells) {
                vel(i,j,k,1) = -vel(i,j,k,1);
            }
        }
#endif
    });
}

void incflo::init_boussinesq_bubble (Box const& vbx, Box const& /*gbx*/,
                                     Array4<Real> const& vel,
                                     Array4<Real> const& density,
                                     Array4<Real> const& tracer,
                                     Box const& /*domain*/,
                                     GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                     GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                                     GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/) const

{
#if (AMREX_SPACEDIM == 3)
    constexpr Real   m_half = Real(0.50);
    constexpr Real m_fourth = Real(0.25);
#endif

    if (111 == m_probtype)
    {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            vel(i,j,k,0) = 0.0;
            vel(i,j,k,1) = 0.0;
#if (AMREX_SPACEDIM == 3)
            vel(i,j,k,2) = 0.0;
#endif
            density(i,j,k) = 1.0;

            Real x = Real(i+0.5)*dx[0];
            Real y = Real(j+0.5)*dx[1];
#if (AMREX_SPACEDIM == 2)
            Real r = std::sqrt((x-Real(0.25))*(x-Real(0.25)) + (y-Real(0.5))*(y-Real(0.5)));
#elif  (AMREX_SPACEDIM == 3)
            Real z = Real(k+0.5)*dx[2];
            Real r = std::sqrt((x-m_half)*(x-m_half) + (y-m_fourth)*(y-m_fourth) + (z-m_fourth)*(z-m_fourth));
#endif
            if (r < Real(0.1))
                tracer(i,j,k,0) = Real(0.0);
            else
                tracer(i,j,k,0) = Real(0.01);
        });
    }
#if (AMREX_SPACEDIM == 3)
    else if (112 == m_probtype) {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            vel(i,j,k,0) = Real(0.0);
            vel(i,j,k,1) = Real(0.0);
            vel(i,j,k,2) = Real(0.0);
            density(i,j,k) = Real(1.0);

            Real x = Real(i+0.5)*dx[0];
            Real y = Real(j+0.5)*dx[1];
            Real z = Real(k+0.5)*dx[2];

            Real r = std::sqrt( (x-m_fourth)*(x-m_fourth) + (y-m_half )*(y-m_half)
                               +(z-m_fourth)*(z-m_fourth));

            if(r < Real(0.1))
                tracer(i,j,k,0) = Real(0.0);
            else
                tracer(i,j,k,0) = Real(0.01);
        });
    } else if (113 == m_probtype) {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            vel(i,j,k,0) = 0.0;
            vel(i,j,k,1) = 0.0;
            vel(i,j,k,2) = 0.0;
            density(i,j,k) = 1.0;

            Real x = Real(i+0.5)*dx[0];
            Real y = Real(j+0.5)*dx[1];
            Real z = Real(k+0.5)*dx[2];

            Real r = std::sqrt((x-m_fourth)*(x-m_fourth) + (y-m_fourth)*(y-m_fourth) + (z-m_half)*(z-m_half));

            if(r < Real(0.1))
                tracer(i,j,k,0) = Real(0.0);
            else
                tracer(i,j,k,0) = Real(0.01);
        });
    }
#endif
}

void incflo::init_periodic_tracer (Box const& vbx, Box const& /*gbx*/,
                                   Array4<Real> const& vel,
                                   Array4<Real> const& density,
                                   Array4<Real> const& tracer,
                                   Box const& /*domain*/,
                                   GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                   GpuArray<Real, AMREX_SPACEDIM> const& problo,
                                   GpuArray<Real, AMREX_SPACEDIM> const& probhi) const
{
    Real L = probhi[0]-problo[0];
    Real C = Real(2.0)*Real(3.1415926535897932) / L;

    if (m_probtype == 12)
    {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            constexpr Real A = Real(1.0);
            Real x = Real(i+0.5)*dx[0];
            Real y = Real(j+0.5)*dx[1];
#if (AMREX_SPACEDIM == 3)
            Real z = Real(k+0.5)*dx[2];
#else
            Real z = 0.0_rt;
#endif
            AMREX_D_TERM(vel(i,j,k,0) = Real(1.0);,
                         vel(i,j,k,1) = Real(0.1)*(std::sin(C*(x+z) - Real(0.00042)) + Real(1.0)) * std::exp(y);,
                         vel(i,j,k,2) = Real(0.1)*(std::sin(C*(x+y) - Real(0.00042)) + Real(1.0)) * std::exp(z););
            tracer(i,j,k,0) = A *(std::sin(C*(y+z) - Real(0.00042)) + Real(1.0)) * std::exp(x);
        });
    }
    else if (m_probtype == 122)
    {
        Real B = Real(0.1);
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            constexpr Real A = Real(1.0);
            Real x = Real(i+0.5)*dx[0];
            Real y = Real(j+0.5)*dx[1];
#if (AMREX_SPACEDIM == 3)
            Real z = Real(k+0.5)*dx[2];
#else
            Real z = 0.0_rt;
#endif
            AMREX_D_TERM(vel(i,j,k,0) = Real(1.0);,
                         vel(i,j,k,1) = Real(0.1)*(std::sin(C*(x+z) - Real(0.00042)) + Real(1.0)) * std::exp(y);,
                         vel(i,j,k,2) = Real(0.1)*(std::sin(C*(x+y) - Real(0.00042)) + Real(1.0)) * std::exp(z););
            density(i,j,k)  = A + B*(x + y + z);
            tracer(i,j,k,0) = A *(std::sin(C*(y+z) - Real(0.00042)) + Real(1.0)) * std::exp(x);
            if (tracer.nComp() > 1) {
                tracer(i,j,k,1) = A *(std::sin(C*(y+z) - Real(0.00042)) + Real(1.0)) * std::exp(x);
            }
        });
    } else {
        Abort("Unknown periodic tracer probtype");
    }
}

void incflo::init_double_shear_layer (Box const& vbx, Box const& /*gbx*/,
                                      Array4<Real> const& vel,
                                      Array4<Real> const& /*density*/,
                                      Array4<Real> const& tracer,
                                      Box const& /*domain*/,
                                      GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                      GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                                      GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/) const
{
    static constexpr Real twopi = Real(2.0) * Real(3.1415926535897932);
    if (21 == m_probtype)
    {
        constexpr Real m_fourth = Real(0.25);
        constexpr Real m_half   = Real(0.5);
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real x = Real(i+0.5) * dx[0];
            Real y = Real(j+0.5) * dx[1];
            vel(i,j,k,0) = std::tanh(Real(30.0)*(Real(0.25)-amrex::Math::abs(y-Real(0.5))));
            vel(i,j,k,1) = Real(0.05)*std::sin(twopi*x);
#if (AMREX_SPACEDIM == 3)
            vel(i,j,k,2) = Real(0.0);
#endif
            Real r = std::sqrt((x-m_half)*(x-m_half) + (y-m_fourth)*(y-m_fourth));
            if (r < Real(0.1))
                tracer(i,j,k,0) = Real(0.0);
            else
                tracer(i,j,k,0) = Real(0.01);
        });
    }
#if (AMREX_SPACEDIM == 3)
    else if (22 == m_probtype)
    {
        constexpr Real m_half = Real(0.5);
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real y = Real(j+0.5) * dx[1];
            Real z = Real(k+0.5) * dx[2];
            vel(i,j,k,1) = std::tanh(Real(30.0)*(Real(0.25)-amrex::Math::abs(z-m_half)));
            vel(i,j,k,2) = Real(0.05)*std::sin(twopi*y);
            vel(i,j,k,0) = Real(0.0);

            Real r = std::sqrt((y-m_half)*(y-m_half) + (z-m_half)*(z-m_half));
            if (r < Real(0.1))
                tracer(i,j,k,0) = Real(0.0);
            else
                tracer(i,j,k,0) = Real(0.01);
        });
    }
    else if (23 == m_probtype)
    {
        constexpr Real m_half = Real(0.5);
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real x = Real(i+0.5) * dx[0];
            Real z = Real(k+0.5) * dx[2];
            vel(i,j,k,2) = std::tanh(Real(30.0)*(Real(0.25)-amrex::Math::abs(x-m_half)));
            vel(i,j,k,0) = Real(0.05)*std::sin(twopi*z);
            vel(i,j,k,1) = Real(0.0);

            Real r = std::sqrt((x-m_half)*(x-m_half) + (z-m_half)*(z-m_half));
            if (r < .1)
                tracer(i,j,k,0) = Real(0.0);
            else
                tracer(i,j,k,0) = Real(0.01);
        });
    }
#endif
    else
    {
        amrex::Abort("Unknown double shear layer m_probtype");
    };
}

void incflo::init_plane_poiseuille (Box const& vbx, Box const& /*gbx*/,
                                    Array4<Real> const& vel,
                                    Array4<Real> const& /*density*/,
                                    Array4<Real> const& tracer,
                                    Box const& domain,
                                    GpuArray<Real, AMREX_SPACEDIM> const& /*dx*/,
                                    GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                                    GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/) const
{
    Real dxinv = Real(1.0) / domain.length(0);
    Real dyinv = Real(1.0) / domain.length(1);
#if (AMREX_SPACEDIM == 3)
    Real dzinv = Real(1.0) / domain.length(2);
#else
    Real dzinv = 0.0;
#endif
    const auto dhi = amrex::ubound(domain);

    if (31 == m_probtype)
    {
        Real u = m_ic_u;
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real y = Real(j+0.5)*dyinv;
            AMREX_D_TERM(vel(i,j,k,0) = Real(6.0) * u * y * (Real(1.0)-y);,
                         vel(i,j,k,1) = Real(0.0);,
                         vel(i,j,k,2) = Real(0.0););

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
            if (nt > 0 && i <= dhi.x/8)   tracer(i,j,k,0) = 1.0;
            if (nt > 1 && i <= dhi.x/2)   tracer(i,j,k,1) = 2.0;
            if (nt > 2 && i <= dhi.x*3/4) tracer(i,j,k,2) = 3.0;
        });
    }
    else if (311 == m_probtype)
    {
        Real u = m_ic_u;
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real z = Real(k+0.5)*dzinv;
            AMREX_D_TERM(vel(i,j,k,0) = Real(6.0) * u * z * (Real(1.0)-z);,
                         vel(i,j,k,1) = Real(0.0);,
                         vel(i,j,k,2) = Real(0.0););

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
            if (nt > 0 && i <= dhi.x/8)   tracer(i,j,k,0) = 1.0;
            if (nt > 1 && i <= dhi.x/2)   tracer(i,j,k,1) = 2.0;
            if (nt > 2 && i <= dhi.x*3/4) tracer(i,j,k,2) = 3.0;
        });
    }
    else if (41 == m_probtype)
    {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real z = Real(k+0.5)*dzinv;
            AMREX_D_TERM(vel(i,j,k,0) = Real(0.5)*z;,
                         vel(i,j,k,1) = Real(0.0);,
                         vel(i,j,k,2) = Real(0.0););

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
            if (nt > 0 && i <= dhi.x/8)   tracer(i,j,k,0) = 1.0;
            if (nt > 1 && i <= dhi.x/2)   tracer(i,j,k,1) = 2.0;
            if (nt > 2 && i <= dhi.x*3/4) tracer(i,j,k,2) = 3.0;
        });
    }
    else if (42 == m_probtype)
    {
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            vel(i,j,k,0) = 0.0;
            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
        });
    }
    else if (43 == m_probtype)
    {
        // Start from the zero-net-flux in/out profile that IncfloVelFill imposes on
        // the x faces (prob_bc.H), so that the outflow part of the direction_dependent
        // boundary has a non-zero velocity when the initial projection enforces
        // in/out solvability.
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real y = Real(j+0.5)*dyinv;
            AMREX_D_TERM(vel(i,j,k,0) = Real(6.0) * y * (Real(1.0)-y) - Real(1.0);,
                         vel(i,j,k,1) = Real(0.0);,
                         vel(i,j,k,2) = Real(0.0););

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
        });
    }
    else if (32 == m_probtype)
    {
        Real v = m_ic_v;
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real z = Real(k+0.5)*dzinv;
            AMREX_D_TERM(vel(i,j,k,0) = Real(0.0);,
                         vel(i,j,k,1) = Real(6.0) * v * z * (Real(1.0)-z);,
                         vel(i,j,k,2) = Real(0.0););

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
            if (nt > 0 && j <= dhi.y/8)   tracer(i,j,k,0) = 1.0;
            if (nt > 1 && j <= dhi.y/2)   tracer(i,j,k,1) = 2.0;
            if (nt > 2 && j <= dhi.y*3/4) tracer(i,j,k,2) = 3.0;
        });
    }
    else if (322 == m_probtype)
    {
        Real v = m_ic_v;
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real x = Real(i+0.5)*dxinv;
            AMREX_D_TERM(vel(i,j,k,0) = Real(0.0);,
                         vel(i,j,k,1) = Real(6.0) * v * x * (Real(1.0)-x);,
                         vel(i,j,k,2) = Real(0.0););

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
            if (nt > 0 && j <= dhi.y/8)   tracer(i,j,k,0) = Real(1.0);
            if (nt > 1 && j <= dhi.y/2)   tracer(i,j,k,1) = Real(2.0);
            if (nt > 2 && j <= dhi.y*3/4) tracer(i,j,k,2) = Real(3.0);
        });
    }
    else if (33 == m_probtype)
    {
#if (AMREX_SPACEDIM == 3)
        Real w = m_ic_w;
#endif
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
#if (AMREX_SPACEDIM == 3)
            Real x = Real(i+0.5)*dxinv;
#endif
            AMREX_D_TERM(vel(i,j,k,0) = 0.0;,
                         vel(i,j,k,1) = 0.0;,
                         vel(i,j,k,2) = Real(6.0) * w * x * (Real(1.0)-x););

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
            if (nt > 0 && k <= dhi.z/8)   tracer(i,j,k,0) = Real(1.0);
            if (nt > 1 && k <= dhi.z/2)   tracer(i,j,k,1) = Real(2.0);
            if (nt > 2 && k <= dhi.z*3/4) tracer(i,j,k,2) = Real(3.0);
        });
    }
    else if (333 == m_probtype)
    {
#if (AMREX_SPACEDIM == 3)
        Real w = m_ic_w;
#endif
        ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
#if (AMREX_SPACEDIM == 3)
            Real y = Real(j+0.5)*dyinv;
#endif
            AMREX_D_TERM(vel(i,j,k,0) = 0.0;,
                         vel(i,j,k,1) = 0.0;,
                         vel(i,j,k,2) = Real(6.0) * w * y * (Real(1.0)-y););

            const int nt = tracer.nComp();
            for (int n = 0; n < nt; ++n) {
                tracer(i,j,k,n) = 0.0;
            }
            if (nt > 0 && k <= dhi.z/Real(8))   tracer(i,j,k,0) = Real(1);
            if (nt > 1 && k <= dhi.z/Real(2))   tracer(i,j,k,1) = Real(2);
            if (nt > 2 && k <= dhi.z*3/Real(4)) tracer(i,j,k,2) = Real(3);
        });
    }
    else
    {
        amrex::Abort("Unknown plane poiseuille m_probtype");
    };
}

void incflo::init_burggraf (Box const& vbx, Box const& /*gbx*/,
                            Array4<Real> const& vel,
                            Array4<Real> const& /*density*/,
                            Array4<Real> const& /*tracer*/,
                            Box const& /*domain*/,
                            GpuArray<Real, AMREX_SPACEDIM> const& dx,
                            GpuArray<Real, AMREX_SPACEDIM> const& /*problo*/,
                            GpuArray<Real, AMREX_SPACEDIM> const& /*probhi*/)
{
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        // Same cell coordinates as the probtype-16 forcing (incflo_compute_forces.cpp),
        // the lid profile (prob_bc.H) and DiffFromExact: the cavity is [0,1]^2.
        Real x = (Real(i)+Real(0.5))*dx[0];
        Real y = (Real(j)+Real(0.5))*dx[1];
        vel(i,j,k,0) =  Real(8) * (x*x*x*x - Real(2) * x*x*x + x*x) * (Real(4)*y*y*y - Real(2)*y);
        vel(i,j,k,1) = -Real(8) * (Real(4)*x*x*x - Real(6) * x*x + Real(2)*x) * (y*y*y*y - y*y);
#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = Real(0);
#endif
    });
}

void incflo::init_KOLMOGOROV_2d (Box const& vbx, Box const& /*gbx*/,
                         Array4<Real> const& vel,
                         Array4<Real> const& /*density*/,
                         Array4<Real> const& /*tracer*/,
                         Box const& /*domain*/,
                         GpuArray<Real, AMREX_SPACEDIM> const& dx,
                         GpuArray<Real, AMREX_SPACEDIM> const& problo,
                         GpuArray<Real, AMREX_SPACEDIM> const& probhi,
                         Real F_0,
                         Real n_WN)
{
    const Real Ly = probhi[1] - problo[1];
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        // Real y = problo[1] + (Real(j)+Real(0.5))*dx[1];
        // constexpr Real twopi = Real(2.0)*Real(3.1415926535897932);
        // const Real F_ext = F_0 * std::sin(twopi*n_WN*y/Ly);
        const Real F_ext = 0;
        AMREX_D_TERM(vel(i,j,k,0) = F_ext;,
                     vel(i,j,k,1) = F_ext;,
                     vel(i,j,k,2) = 0.0;);
    });
}

void incflo::init_KH_2d (Box const& vbx, Box const& /*gbx*/,
                         Array4<Real> const& vel,
                         Array4<Real> const& /*density*/,
                         Array4<Real> const& /*tracer*/,
                         Box const& /*domain*/,
                         GpuArray<Real, AMREX_SPACEDIM> const& dx,
                         GpuArray<Real, AMREX_SPACEDIM> const& problo,
                         GpuArray<Real, AMREX_SPACEDIM> const& probhi)
{
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Real quarter = problo[1] + 0.25*(probhi[1]-problo[1]);
        Real threequarter = problo[1] + 0.75*(probhi[1]-problo[1]);
        Real y = problo[1] + (Real(j)+Real(0.5))*dx[1];
        if (y < quarter || y > threequarter) {
            AMREX_D_TERM(vel(i,j,k,0) = -1.0;,
                         vel(i,j,k,1) = 0.0;,
                         vel(i,j,k,2) = 0.0;);
        } else {
            AMREX_D_TERM(vel(i,j,k,0) = 1.0;,
                         vel(i,j,k,1) = 0.0;,
                         vel(i,j,k,2) = 0.0;);
        }
    });
}

void incflo::init_KH_2d_smoothed (Box const& vbx, Box const& /*gbx*/,
                                  Array4<Real> const& vel,
                                  Array4<Real> const& /*density*/,
                                  Array4<Real> const& /*tracer*/,
                                  Box const& /*domain*/,
                                  GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                  GpuArray<Real, AMREX_SPACEDIM> const& problo,
                                  GpuArray<Real, AMREX_SPACEDIM> const& probhi,
                                  Real sigma, Real U_initial)
{
    const Real Ly = probhi[1] - problo[1];
    const Real quarter = problo[1] + Real(0.25) * Ly;
    const Real threequarter = problo[1] + Real(0.75) * Ly;

    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real y = problo[1] + (Real(j) + Real(0.5)) * dx[1];
        vel(i,j,k,0) = Real(0.5) * U_initial *
            (std::tanh((y - quarter) / sigma) -
             std::tanh((y - threequarter) / sigma) - Real(1));
        vel(i,j,k,1) = Real(0);
#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = Real(0);
#endif
    });
}

void incflo::init_KH_2d_smoothed_thermal (Box const& vbx, Box const& /*gbx*/,
                                          Array4<Real> const& vel,
                                          Array4<Real> const& /*density*/,
                                          Array4<Real> const& /*tracer*/,
                                          Box const& /*domain*/,
                                          GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                          GpuArray<Real, AMREX_SPACEDIM> const& problo,
                                          GpuArray<Real, AMREX_SPACEDIM> const& probhi,
                                          Array4<Real> const& thermal_noise,
                                          Real sigma, Real U_initial)
{
    const Real Ly = probhi[1] - problo[1];
    const Real quarter = problo[1] + Real(0.25) * Ly;
    const Real threequarter = problo[1] + Real(0.75) * Ly;

    // Same smooth shear layer as init_KH_2d_smoothed, plus the pre-sampled
    // thermal noise (identical to a probtype-5000 initial field with the same
    // incflo.seed). RNG-free: the noise was drawn in the dispatch.
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real y = problo[1] + (Real(j) + Real(0.5)) * dx[1];
        vel(i,j,k,0) = Real(0.5) * U_initial *
            (std::tanh((y - quarter) / sigma) -
             std::tanh((y - threequarter) / sigma) - Real(1)) +
            thermal_noise(i,j,k,0);
        vel(i,j,k,1) = thermal_noise(i,j,k,1);
#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = thermal_noise(i,j,k,2);
#endif
    });
}

void incflo::init_KH_2d_pertubed (Box const& vbx, Box const& /*gbx*/,
                                  Array4<Real> const& vel,
                                  Array4<Real> const& /*density*/,
                                  Array4<Real> const& /*tracer*/,
                                  Box const& domain,
                                  GpuArray<Real, AMREX_SPACEDIM> const& dx,
                                  GpuArray<Real, AMREX_SPACEDIM> const& problo,
                                  GpuArray<Real, AMREX_SPACEDIM> const& probhi,
                                  Real const* eta1,
                                  Real const* eta2,
                                  Real sigma, Real eps, Real U_initial)
{
    const int domlo_x = domain.smallEnd(0);

    const Real Ly = probhi[1] - problo[1];
    const Real y_low = problo[1] + Real(0.25) * Ly;
    const Real y_high = problo[1] + Real(0.75) * Ly;
    const Real inv_sqrt2_sigma = Real(1) / (std::sqrt(Real(2)) * sigma);

    // int my_rank = amrex::ParallelDescriptor::MyProc();

    // amrex::AllPrint() << "Rank " << my_rank << " | "
    //                   << "Ly: " << Ly << ", "
    //                   << "y_low: " << y_low << ", "
    //                   << "y_high: " << y_high << ", "
    //                   << "dx[1]: " << dx[1] << ", "
    //                   << "inv_sigma: " << inv_sqrt2_sigma << "\n";

    
    // ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real y_rel = problo[1] + (Real(j) + Real(0.5)) * dx[1];

        // const Real h_low =
        //     Real(0.5) * (Real(1) + std::erf((y_rel - y_low) * inv_sqrt2_sigma));
        // const Real h_high =
        //     Real(0.5) * (Real(1) + std::erf((y_rel - y_high) * inv_sqrt2_sigma));
        // const Real s = h_low - h_high;

        // const int ii = i - domlo_x;
        // int nx = domain.length(0);
        // ii = (ii % nx + nx) % nx;

        // const Real a = Real(1) + eps * eta[ii];

        // vel(i,j,k,0) = a * (Real(2) * s - Real(1));
        // vel(i,j,k,1) = Real(0);

        // Smooth interface
        vel(i,j,k,0) = Real(0.5) * U_initial *
            (std::tanh((y_rel - y_low) / sigma) -
             std::tanh((y_rel - y_high) / sigma) - Real(1));
        vel(i,j,k,1) = Real(0);
#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = Real(0);
#endif


        // // Discontinuous setup:
        // if (y_rel < y_low || y_rel > y_high) {
        //     AMREX_D_TERM(vel(i,j,k,0) = -1.0;,
        //                  vel(i,j,k,1) = 0.0;,
        //                  vel(i,j,k,2) = 0.0;);
        // } else {
        //     AMREX_D_TERM(vel(i,j,k,0) = 1.0;,
        //                  vel(i,j,k,1) = 0.0;,
        //                  vel(i,j,k,2) = 0.0;);
        // }

        

        int nx = domain.length(0);
        int iip1 = (i+1) % nx;
        // Add in perturbations at the interface:
        Real term_A = 0.0;
        Real term_B = 0.0;
        if (y_rel > (problo[1] + Ly / 2)){
            term_A = dx[1] * eps * eta1[i];
            term_B = dx[1] * eps * eta1[iip1];
        } else {
            term_A = dx[1] * eps * eta2[i];
            term_B = dx[1] * eps * eta2[iip1];
        }
        

        // if (amrex::Math::abs(y_low - y_rel) < dx[1] || amrex::Math::abs(y_high - y_rel) < dx[1]){
        if ((y_rel < y_low && (y_low - y_rel) < dx[1]) || (y_rel < y_high && (y_high - y_rel) < dx[1])){
            
            AMREX_D_TERM(vel(i,j,k,0) += term_A + term_B;,
                         vel(i,j,k,1) = term_A - term_B;,
                         vel(i,j,k,2) = 0.0;);
        }

        if ((y_rel > y_low && (y_rel - y_low) < dx[1]) || (y_rel > y_high && (y_rel - y_high) < dx[1])){
            
            AMREX_D_TERM(vel(i,j,k,0) += -term_A - term_B;,
                         vel(i,j,k,1) = term_A - term_B;,
                         vel(i,j,k,2) = 0.0;);
        }
    });
}

void incflo::init_KH_2d_sine_perturbed (
      Box const& vbx, Box const& /*gbx*/,
      Array4<Real> const& vel,
      Array4<Real> const& /*density*/,
      Array4<Real> const& /*tracer*/,
      Box const& /*domain*/,
      GpuArray<Real, AMREX_SPACEDIM> const& dx,
      GpuArray<Real, AMREX_SPACEDIM> const& problo,
      GpuArray<Real, AMREX_SPACEDIM> const& probhi,
      Real eps, Real sigma)
{
    constexpr Real pi = Real(3.14159265358979323846);
    const Real Lx = probhi[0] - problo[0];

    ParallelFor(vbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real x = problo[0] + (Real(i) + Real(0.5)) * dx[0];
        const Real y = problo[1] + (Real(j) + Real(0.5)) * dx[1];

        const Real quarter =
            problo[1] + Real(0.25) * (probhi[1] - problo[1]);
        const Real threequarter =
            problo[1] + Real(0.75) * (probhi[1] - problo[1]);

        // Smooth velocity transition using hyperbolic tangent
        vel(i,j,k,0) = std::tanh((y - quarter) / sigma) - 
                       std::tanh((y - threequarter) / sigma) - Real(1.0);

        vel(i,j,k,1) =
            eps * std::sin(Real(2.0) * pi * (x - problo[0]) / Lx);

#if (AMREX_SPACEDIM == 3)
        vel(i,j,k,2) = Real(0.0);
#endif
    });
}
