e_atomic.o : 
e_commputator_Hx_psi.o : i_gauge_vel.o 
e_compute_ppsi_NL.o : e_wvfct.o 
e_compute_ppsi_US.o : 
e_env.o : i_utils.o 
e_etot.o : e_scf.o e_wvfct.o i_const.o 
e_force_hub.o : e_wvfct.o 
e_force_us.o : e_wvfct.o 
e_forces.o : i_gauge_vel.o 
e_hs_1psi.o : 
e_io_input.o : 
e_mag.o : 
e_motion.o : 
e_posi.o : 
e_punch.o : 
e_rho.o : e_scf.o e_wvfct.o 
e_scf.o : e_motion.o e_wvfct.o 
e_v_of_rho.o : 
e_write_collected_wfc.o : e_wvfct.o 
e_wvfct.o : e_io_input.o 
i_angular.o : i_ppsi.o i_var.o e_wvfct.o i_const.o 
i_atomic_angular.o : i_const.o 
i_atomic_basis_convert.o : i_const.o 
i_atomic_main.o : i_angular.o i_ppsi.o i_var.o i_const.o e_atomic.o 
i_atomic_nlmchi.o : e_atomic.o 
i_const.o : 
i_g2kin.o : i_gauge_vel.o 
i_gauge_vel.o : e_posi.o i_const.o 
i_hist.o : e_wvfct.o i_const.o 
i_io.o : 
i_obs.o : 
i_occ.o : 
i_para.o : 
i_ppsi.o : i_gauge_vel.o i_const.o e_wvfct.o 
i_prjwfc.o : e_wvfct.o 
i_utils.o : 
i_var.o : 
