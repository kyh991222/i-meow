e_commputator_Hx_psi.o : ../src/e_commputator_Hx_psi.f90 i_gauge_vel.o 
e_compute_ppsi_NL.o : ../src/e_compute_ppsi_NL.f90 e_wvfct.o 
e_compute_ppsi_US.o : ../src/e_compute_ppsi_US.f90 
e_env.o : ../src/e_env.f90 i_utils.o 
e_etot.o : ../src/e_etot.f90 e_scf.o e_wvfct.o i_const.o 
e_force_hub.o : ../src/e_force_hub.f90 e_wvfct.o 
e_forces.o : ../src/e_forces.f90 i_gauge_vel.o 
e_force_us.o : ../src/e_force_us.f90 e_wvfct.o 
e_hs_1psi.o : ../src/e_hs_1psi.f90 
e_io_input.o : ../src/e_io_input.f90 
e_posi.o : ../src/e_posi.f90 
e_punch.o : ../src/e_punch.f90 
e_rho.o : ../src/e_rho.f90 e_scf.o e_wvfct.o 
e_scf.o : ../src/e_scf.f90 e_wvfct.o 
e_v_of_rho.o : ../src/e_v_of_rho.f90 
e_write_collected_wfc.o : ../src/e_write_collected_wfc.f90 e_wvfct.o 
e_wvfct.o : ../src/e_wvfct.f90 
i_const.o : ../src/i_const.f90 
i_g2kin.o : ../src/i_g2kin.f90 i_gauge_vel.o 
i_gauge_vel.o : ../src/i_gauge_vel.f90 e_posi.o i_const.o 
i_io.o : ../src/i_io.f90 
i_obs.o : ../src/i_obs.f90 
i_ppsi.o : ../src/i_ppsi.f90 i_gauge_vel.o i_const.o e_wvfct.o 
i_utils.o : ../src/i_utils.f90 
