#ifndef INCFLO_PROB_I_H_
#define INCFLO_PROB_I_H_

// This header is include by incflo.H.  These functions are members of incflo class.

    static void init_rotating_flow  (amrex::Box const& vbx, amrex::Box const& gbx,
                                     amrex::Array4<amrex::Real> const& vel,
                                     amrex::Array4<amrex::Real> const& density,
                                     amrex::Array4<amrex::Real> const& tracer,
                                     amrex::Box const& domain,
                                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_taylor_green (amrex::Box const& vbx, amrex::Box const& gbx,
                            amrex::Array4<amrex::Real> const& vel,
                            amrex::Array4<amrex::Real> const& density,
                            amrex::Array4<amrex::Real> const& tracer,
                            amrex::Box const& domain,
                            amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                            amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                            amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_taylor_green3d (amrex::Box const& vbx, amrex::Box const& gbx,
                              amrex::Array4<amrex::Real> const& vel,
                              amrex::Array4<amrex::Real> const& density,
                              amrex::Array4<amrex::Real> const& tracer,
                              amrex::Box const& domain,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_taylor_vortex (amrex::Box const& vbx, amrex::Box const& gbx,
                             amrex::Array4<amrex::Real> const& vel,
                             amrex::Array4<amrex::Real> const& density,
                             amrex::Array4<amrex::Real> const& tracer,
                             amrex::Box const& domain,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_couette (amrex::Box const& vbx, amrex::Box const& gbx,
                       amrex::Array4<amrex::Real> const& vel,
                       amrex::Array4<amrex::Real> const& density,
                       amrex::Array4<amrex::Real> const& tracer,
                       amrex::Box const& domain,
                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                       amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_channel_slant (amrex::Box const& vbx, amrex::Box const& gbx,
                             amrex::Array4<amrex::Real> const& vel,
                             amrex::Array4<amrex::Real> const& density,
                             amrex::Array4<amrex::Real> const& tracer,
                             amrex::Box const& domain,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_rayleigh_taylor (amrex::Box const& vbx, amrex::Box const& gbx,
                               amrex::Array4<amrex::Real> const& vel,
                               amrex::Array4<amrex::Real> const& density,
                               amrex::Array4<amrex::Real> const& tracer,
                               amrex::Box const& domain,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_tuscan (amrex::Box const& vbx, amrex::Box const& gbx,
                      amrex::Array4<amrex::Real> const& vel,
                      amrex::Array4<amrex::Real> const& density,
                      amrex::Array4<amrex::Real> const& tracer,
                      amrex::Box const& domain,
                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    void init_boussinesq_bubble (amrex::Box const& vbx, amrex::Box const& gbx,
                                 amrex::Array4<amrex::Real> const& vel,
                                 amrex::Array4<amrex::Real> const& density,
                                 amrex::Array4<amrex::Real> const& tracer,
                                 amrex::Box const& domain,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi) const;

    void init_periodic_tracer (amrex::Box const& vbx, amrex::Box const& gbx,
                               amrex::Array4<amrex::Real> const& vel,
                               amrex::Array4<amrex::Real> const& density,
                               amrex::Array4<amrex::Real> const& tracer,
                               amrex::Box const& domain,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi) const;

    void init_double_shear_layer (amrex::Box const& vbx, amrex::Box const& gbx,
                                  amrex::Array4<amrex::Real> const& vel,
                                  amrex::Array4<amrex::Real> const& density,
                                  amrex::Array4<amrex::Real> const& tracer,
                                  amrex::Box const& domain,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                  amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi) const;

    void init_plane_poiseuille (amrex::Box const& vbx, amrex::Box const& gbx,
                                amrex::Array4<amrex::Real> const& vel,
                                amrex::Array4<amrex::Real> const& density,
                                amrex::Array4<amrex::Real> const& tracer,
                                amrex::Box const& domain,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi) const;

    void init_flow_in_box (amrex::Box const& vbx, amrex::Box const& gbx,
                           amrex::Array4<amrex::Real> const& vel,
                           amrex::Array4<amrex::Real> const& density,
                           amrex::Array4<amrex::Real> const& tracer,
                           amrex::Box const& domain,
                           amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                           amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                           amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_circ_traceradvect (amrex::Box const& vbx, amrex::Box const& gbx,
                                 amrex::Array4<amrex::Real> const& vel,
                                 amrex::Array4<amrex::Real> const& density,
                                 amrex::Array4<amrex::Real> const& tracer,
                                 amrex::Box const& domain,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                 amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_gaussian_traceradvect (amrex::Box const& vbx, amrex::Box const& gbx,
                                     amrex::Array4<amrex::Real> const& vel,
                                     amrex::Array4<amrex::Real> const& density,
                                     amrex::Array4<amrex::Real> const& tracer,
                                     amrex::Box const& domain,
                                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_vortex_in_sphere (amrex::Box const& vbx, amrex::Box const& gbx,
                                amrex::Array4<amrex::Real> const& vel,
                                amrex::Array4<amrex::Real> const& density,
                                amrex::Array4<amrex::Real> const& tracer,
                                amrex::Box const& domain,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    static void init_burggraf (amrex::Box const& vbx, amrex::Box const& gbx,
                               amrex::Array4<amrex::Real> const& vel,
                               amrex::Array4<amrex::Real> const& density,
                               amrex::Array4<amrex::Real> const& tracer,
                               amrex::Box const& domain,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                               amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    void init_jump (amrex::Box const& vbx, amrex::Box const& gbx,
                    amrex::Array4<amrex::Real> const& vel,
                    amrex::Array4<amrex::Real> const& density,
                    amrex::Array4<amrex::Real> const& tracer,
                    amrex::Box const& domain,
                    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi) const;
    
    void init_KOLMOGOROV_2d (amrex::Box const& vbx, amrex::Box const& gbx,
                             amrex::Array4<amrex::Real> const& vel,
                             amrex::Array4<amrex::Real> const& density,
                             amrex::Array4<amrex::Real> const& tracer,
                             amrex::Box const& domain,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                             amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                             amrex::Real F_0,
                             amrex::Real n_WN);

    void init_KH_2d (amrex::Box const& vbx, amrex::Box const& gbx,
                     amrex::Array4<amrex::Real> const& vel,
                     amrex::Array4<amrex::Real> const& density,
                     amrex::Array4<amrex::Real> const& tracer,
                     amrex::Box const& domain,
                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                     amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi);

    void init_KH_2d_smoothed (amrex::Box const& vbx, amrex::Box const& gbx,
                              amrex::Array4<amrex::Real> const& vel,
                              amrex::Array4<amrex::Real> const& density,
                              amrex::Array4<amrex::Real> const& tracer,
                              amrex::Box const& domain,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                              amrex::Real sigma, amrex::Real U_initial);

    void init_KH_2d_smoothed_thermal (amrex::Box const& vbx, amrex::Box const& gbx,
                                      amrex::Array4<amrex::Real> const& vel,
                                      amrex::Array4<amrex::Real> const& density,
                                      amrex::Array4<amrex::Real> const& tracer,
                                      amrex::Box const& domain,
                                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                      amrex::Array4<amrex::Real> const& thermal_noise,
                                      amrex::Real sigma, amrex::Real U_initial);

    void init_KH_2d_pertubed (amrex::Box const& vbx, amrex::Box const& gbx,
                              amrex::Array4<amrex::Real> const& vel,
                              amrex::Array4<amrex::Real> const& density,
                              amrex::Array4<amrex::Real> const& tracer,
                              amrex::Box const& domain,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                              amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                              amrex::Real const* eta1,
                              amrex::Real const* eta2,
                              amrex::Real sigma, amrex::Real eps,
                              amrex::Real U_initial);
    
    void init_KH_2d_sine_perturbed (amrex::Box const& vbx, amrex::Box const& gbx,
                                    amrex::Array4<amrex::Real> const& vel,
                                    amrex::Array4<amrex::Real> const& density,
                                    amrex::Array4<amrex::Real> const& tracer,
                                    amrex::Box const& domain,
                                    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dx,
                                    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& problo,
                                    amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& probhi,
                                    amrex::Real eps, amrex::Real sigma);
      
#endif
