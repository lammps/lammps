# Install/unInstall package files in LAMMPS
# mode = 0/1/2 for uninstall/install/update

mode=$1

# enforce using portable C locale
LC_ALL=C
export LC_ALL

# arg1 = file, arg2 = file it depends on

action () {
  if (test $mode = 0) then
    rm -f ../$1
  fi
}

# force rebuild of files with LMP_KOKKOS switch

KOKKOS_INSTALLED=0
if (test -e ../Makefile.package) then
  KOKKOS_INSTALLED=`grep DLMP_KOKKOS ../Makefile.package | wc -l`
fi

if (test $mode = 1) then
  if (test $KOKKOS_INSTALLED = 0) then
    touch ../accelerator_kokkos.h
  fi
elif (test $mode = 0) then
  if (test $KOKKOS_INSTALLED = 1) then
    touch ../accelerator_kokkos.h
  fi
fi

# list of files with optional dependencies

action angle_charmm_kokkos.cpp angle_charmm.cpp
action angle_charmm_kokkos.h angle_charmm.h
action angle_class2_kokkos.cpp angle_class2.cpp
action angle_class2_kokkos.h angle_class2.h
action angle_cosine_kokkos.cpp angle_cosine.cpp
action angle_cosine_kokkos.h angle_cosine.h
action angle_table_kokkos.cpp angle_table.cpp
action angle_table_kokkos.h angle_table.h
action angle_harmonic_kokkos.cpp angle_harmonic.cpp
action angle_harmonic_kokkos.h angle_harmonic.h
action angle_hybrid_kokkos.cpp angle_hybrid.cpp
action angle_hybrid_kokkos.h angle_hybrid.h
action angle_spica_kokkos.cpp angle_spica.cpp
action angle_spica_kokkos.h angle_spica.h
action atom_kokkos.cpp
action atom_kokkos.h
action atom_map_kokkos.cpp
action atom_vec_angle_kokkos.cpp atom_vec_angle.cpp
action atom_vec_angle_kokkos.h atom_vec_angle.h
action atom_vec_atomic_kokkos.cpp
action atom_vec_atomic_kokkos.h
action atom_vec_bond_kokkos.cpp atom_vec_bond.cpp
action atom_vec_bond_kokkos.h atom_vec_bond.h
action atom_vec_charge_kokkos.cpp
action atom_vec_charge_kokkos.h
action atom_vec_dipole_kokkos.cpp atom_vec_dipole.cpp
action atom_vec_dipole_kokkos.h atom_vec_dipole.h
action atom_vec_dpd_kokkos.cpp atom_vec_dpd.cpp
action atom_vec_dpd_kokkos.h atom_vec_dpd.h
action atom_vec_ellipsoid_kokkos.cpp atom_vec_ellipsoid.cpp
action atom_vec_ellipsoid_kokkos.h atom_vec_ellipsoid.h
action atom_vec_full_kokkos.cpp atom_vec_full.cpp
action atom_vec_full_kokkos.h atom_vec_full.h
action atom_vec_hybrid_kokkos.cpp
action atom_vec_hybrid_kokkos.h
action atom_vec_kokkos.cpp
action atom_vec_kokkos.h
action atom_vec_molecular_kokkos.cpp atom_vec_molecular.cpp
action atom_vec_molecular_kokkos.h atom_vec_molecular.h
action atom_vec_oxdna_kokkos.cpp atom_vec_oxdna.cpp
action atom_vec_oxdna_kokkos.h atom_vec_oxdna.h
action atom_vec_sphere_kokkos.cpp atom_vec_sphere.cpp
action atom_vec_sphere_kokkos.h atom_vec_sphere.h
action atom_vec_spin_kokkos.cpp atom_vec_spin.cpp
action atom_vec_spin_kokkos.h atom_vec_spin.h
action bond_class2_kokkos.cpp bond_class2.cpp
action bond_class2_kokkos.h bond_class2.h
action bond_fene_kokkos.cpp bond_fene.cpp
action bond_fene_kokkos.h bond_fene.h
action bond_table_kokkos.cpp bond_table.cpp
action bond_table_kokkos.h bond_table.h
action bond_harmonic_kokkos.cpp bond_harmonic.cpp
action bond_harmonic_kokkos.h bond_harmonic.h
action bond_hybrid_kokkos.cpp bond_hybrid.cpp
action bond_hybrid_kokkos.h bond_hybrid.h
action bond_oxdna_fene_kokkos.cpp bond_oxdna_fene.cpp
action bond_oxdna_fene_kokkos.h bond_oxdna_fene.h
action bond_oxdna2_fene_kokkos.h bond_oxdna_fene_kokkos.h
action bond_oxrna2_fene_kokkos.h bond_oxdna_fene_kokkos.h
action bond_oxdna3_fene_kokkos.cpp bond_oxdna3_fene.cpp
action bond_oxdna3_fene_kokkos.h bond_oxdna_fene_kokkos.h
action bond_quartic_exp_kokkos.cpp bond_quartic_exp.cpp
action bond_quartic_exp_kokkos.h bond_quartic_exp.h
action comm_kokkos.cpp
action comm_kokkos.h
action comm_tiled_kokkos.cpp
action comm_tiled_kokkos.h
action compute_ave_sphere_atom_kokkos.cpp compute_ave_sphere_atom.cpp
action compute_ave_sphere_atom_kokkos.h compute_ave_sphere_atom.h
action compute_coord_atom_kokkos.cpp
action compute_coord_atom_kokkos.h
action compute_entropy_atom_kokkos.cpp compute_entropy_atom.cpp
action compute_entropy_atom_kokkos.h compute_entropy_atom.h
action compute_centro_atom_kokkos.cpp
action compute_centro_atom_kokkos.h
action compute_com_kokkos.cpp
action compute_com_kokkos.h
action compute_gyration_kokkos.cpp
action compute_gyration_kokkos.h
action compute_hexorder_atom_kokkos.cpp compute_hexorder_atom.cpp
action compute_hexorder_atom_kokkos.h compute_hexorder_atom.h
action compute_inertia_kokkos.cpp
action compute_inertia_kokkos.h
action compute_ke_kokkos.cpp
action compute_ke_kokkos.h
action compute_ke_atom_kokkos.cpp
action compute_ke_atom_kokkos.h
action compute_erotate_asphere_kokkos.cpp compute_erotate_asphere.cpp
action compute_erotate_asphere_kokkos.h compute_erotate_asphere.h
action compute_erotate_sphere_atom_kokkos.cpp
action compute_erotate_sphere_atom_kokkos.h
action compute_erotate_sphere_kokkos.cpp
action compute_erotate_sphere_kokkos.h
action compute_composition_atom_kokkos.cpp compute_composition_atom.cpp
action compute_composition_atom_kokkos.h compute_composition_atom.h
action compute_orientorder_atom_kokkos.cpp
action compute_orientorder_atom_kokkos.h
action compute_sna_grid_kokkos.cpp compute_sna_grid.cpp
action compute_sna_grid_kokkos.h compute_sna_grid.h
action compute_sna_grid_kokkos_impl.h compute_sna_grid.cpp
action compute_sna_grid_local_kokkos.cpp compute_sna_grid_local.cpp
action compute_sna_grid_local_kokkos.h compute_sna_grid_local.h
action compute_sna_grid_local_kokkos_impl.h compute_sna_grid_local.cpp
action compute_gaussian_grid_local_kokkos.cpp compute_gaussian_grid_local.cpp
action compute_gaussian_grid_local_kokkos.h compute_gaussian_grid_local.h
action compute_temp_com_kokkos.cpp
action compute_temp_com_kokkos.h
action compute_temp_deform_kokkos.cpp
action compute_temp_deform_kokkos.h
action compute_temp_kokkos.cpp
action compute_temp_kokkos.h
action compute_temp_partial_kokkos.cpp
action compute_temp_partial_kokkos.h
action compute_temp_profile_kokkos.cpp
action compute_temp_profile_kokkos.h
action compute_temp_ramp_kokkos.cpp
action compute_temp_ramp_kokkos.h
action compute_temp_region_kokkos.cpp
action compute_temp_region_kokkos.h
action compute_temp_sphere_kokkos.cpp
action compute_temp_sphere_kokkos.h
action dihedral_charmm_kokkos.cpp dihedral_charmm.cpp
action dihedral_charmm_kokkos.h dihedral_charmm.h
action dihedral_charmmfsw_kokkos.cpp dihedral_charmmfsw.cpp
action dihedral_charmmfsw_kokkos.h dihedral_charmmfsw.h
action dihedral_class2_kokkos.cpp dihedral_class2.cpp
action dihedral_class2_kokkos.h dihedral_class2.h
action dihedral_fourier_kokkos.cpp dihedral_fourier.cpp
action dihedral_fourier_kokkos.h dihedral_fourier.h
action dihedral_harmonic_kokkos.cpp dihedral_harmonic.cpp
action dihedral_harmonic_kokkos.h dihedral_harmonic.h
action dihedral_multi_harmonic_kokkos.cpp dihedral_multi_harmonic.cpp
action dihedral_multi_harmonic_kokkos.h dihedral_multi_harmonic.h
action dihedral_table_cut_kokkos.cpp dihedral_table_cut.cpp
action dihedral_table_cut_kokkos.h dihedral_table_cut.h
action dihedral_table_kokkos.cpp dihedral_table.cpp
action dihedral_table_kokkos.h dihedral_table.h
action dihedral_opls_kokkos.cpp dihedral_opls.cpp
action dihedral_opls_kokkos.h dihedral_opls.h
action dihedral_hybrid_kokkos.cpp dihedral_hybrid.cpp
action dihedral_hybrid_kokkos.h dihedral_hybrid.h
action domain_kokkos.cpp
action domain_kokkos.h
action dynamical_matrix_kokkos.cpp dynamical_matrix.cpp
action dynamical_matrix_kokkos.h dynamical_matrix.h
action fft3d_kokkos.cpp fft3d.cpp
action fft3d_kokkos.h fft3d.h
action fftdata_kokkos.h fft3d.h
action fix_acks2_reaxff_kokkos.cpp fix_acks2_reaxff.cpp
action fix_acks2_reaxff_kokkos.h fix_acks2_reaxff.h
action fix_addforce_kokkos.cpp
action fix_addforce_kokkos.h
action fix_addtorque_group_kokkos.cpp fix_addtorque_group.cpp
action fix_addtorque_group_kokkos.h fix_addtorque_group.h
action fix_aveforce_kokkos.cpp
action fix_aveforce_kokkos.h
action fix_addtorque_atom_kokkos.cpp fix_addtorque_atom.cpp
action fix_addtorque_atom_kokkos.h fix_addtorque_atom.h
action fix_brownian_kokkos.cpp fix_brownian.cpp
action fix_brownian_kokkos.h fix_brownian.h
action fix_cmap_kokkos.cpp fix_cmap.cpp
action fix_cmap_kokkos.h fix_cmap.h
action fix_colvars_kokkos.cpp fix_colvars.cpp
action fix_colvars_kokkos.h fix_colvars.h
action fix_damping_cundall_kokkos.cpp fix_damping_cundall.cpp
action fix_damping_cundall_kokkos.h fix_damping_cundall.h
action fix_deform_kokkos.cpp
action fix_deform_kokkos.h
action fix_drag_kokkos.cpp fix_drag.cpp
action fix_drag_kokkos.h fix_drag.h
action fix_baoab_kokkos.cpp fix_baoab.cpp
action fix_baoab_kokkos.h fix_baoab.h
action fix_dpd_energy_kokkos.cpp fix_dpd_energy.cpp
action fix_dpd_energy_kokkos.h fix_dpd_energy.h
action fix_dt_reset_kokkos.cpp
action fix_dt_reset_kokkos.h
action fix_electron_stopping_kokkos.cpp fix_electron_stopping.cpp
action fix_electron_stopping_kokkos.h fix_electron_stopping.h
action fix_enforce2d_kokkos.cpp
action fix_enforce2d_kokkos.h
action fix_efield_kokkos.cpp
action fix_efield_kokkos.h
action fix_eos_table_rx_kokkos.cpp fix_eos_table_rx.cpp
action fix_eos_table_rx_kokkos.h fix_eos_table_rx.h
action fix_external_kokkos.cpp
action fix_external_kokkos.h
action fix_flow_gauss_kokkos.cpp fix_flow_gauss.cpp
action fix_flow_gauss_kokkos.h fix_flow_gauss.h
action fix_freeze_kokkos.cpp fix_freeze.cpp
action fix_freeze_kokkos.h fix_freeze.h
action fix_gravity_kokkos.cpp
action fix_gravity_kokkos.h
action fix_gjf_kokkos.cpp fix_gjf.cpp
action fix_gjf_kokkos.h fix_gjf.h
action fix_halt_kokkos.cpp
action fix_halt_kokkos.h
action fix_heat_kokkos.cpp
action fix_heat_kokkos.h
action fix_langevin_kokkos.cpp
action fix_langevin_kokkos.h
action fix_lineforce_kokkos.cpp
action fix_lineforce_kokkos.h
action fix_minimize_kokkos.cpp
action fix_minimize_kokkos.h
action fix_momentum_kokkos.cpp
action fix_momentum_kokkos.h
action fix_neigh_history_kokkos.cpp
action fix_neigh_history_kokkos.h
action fix_nh_kokkos.cpp
action fix_nh_kokkos.h
action fix_nh_sphere_kokkos.cpp
action fix_nh_sphere_kokkos.h
action fix_nph_kokkos.cpp
action fix_nph_kokkos.h
action fix_nph_sphere_kokkos.cpp
action fix_nph_sphere_kokkos.h
action fix_npt_kokkos.cpp
action fix_npt_kokkos.h
action fix_npt_sphere_kokkos.cpp
action fix_npt_sphere_kokkos.h
action fix_nve_asphere_noforce_kokkos.cpp fix_nve_asphere_noforce.cpp
action fix_nve_asphere_noforce_kokkos.h fix_nve_asphere_noforce.h
action fix_nve_kokkos.cpp
action fix_nve_kokkos.h
action fix_nve_limit_kokkos.cpp
action fix_nve_limit_kokkos.h
action fix_nve_sphere_kokkos.cpp
action fix_nve_sphere_kokkos.h
action fix_nve_asphere_kokkos.cpp fix_nve_asphere.cpp
action fix_nve_asphere_kokkos.h fix_nve_asphere.h
action fix_nve_noforce_kokkos.cpp
action fix_nve_noforce_kokkos.h
action fix_nvt_kokkos.cpp
action fix_nvt_kokkos.h
action fix_nvt_sphere_kokkos.cpp
action fix_nvt_sphere_kokkos.h
action fix_nvt_sllod_kokkos.cpp
action fix_nvt_sllod_kokkos.h
action fix_nvk_kokkos.cpp fix_nvk.cpp
action fix_nvk_kokkos.h fix_nvk.h
action fix_oneway_kokkos.cpp fix_oneway.cpp
action fix_oneway_kokkos.h fix_oneway.h
action fix_oxdna_lrf_kokkos.cpp fix_oxdna_lrf.cpp
action fix_oxdna_lrf_kokkos.h fix_oxdna_lrf.h
action fix_oxdna_npair_kokkos.cpp fix_oxdna_lrf.cpp
action fix_oxdna_npair_kokkos.h fix_oxdna_lrf.h
action fix_oxdna_prime_neighs_kokkos.cpp fix_oxdna_lrf.cpp
action fix_oxdna_prime_neighs_kokkos.h fix_oxdna_lrf.h
action fix_planeforce_kokkos.cpp
action fix_planeforce_kokkos.h
action fix_press_berendsen_kokkos.cpp
action fix_press_berendsen_kokkos.h
action fix_press_langevin_kokkos.cpp
action fix_press_langevin_kokkos.h
action fix_property_atom_kokkos.cpp
action fix_property_atom_kokkos.h
action fix_propel_self_kokkos.cpp fix_propel_self.cpp
action fix_propel_self_kokkos.h fix_propel_self.h
action fix_qeq_reaxff_kokkos.cpp fix_qeq_reaxff.cpp
action fix_qeq_reaxff_kokkos.h fix_qeq_reaxff.h
action fix_reaxff_bonds_kokkos.cpp fix_reaxff_bonds.cpp
action fix_reaxff_bonds_kokkos.h fix_reaxff_bonds.h
action compute_reaxff_atom_kokkos.cpp compute_reaxff_atom.cpp
action compute_reaxff_atom_kokkos.h compute_reaxff_atom.h
action fix_reaxff_species_kokkos.cpp fix_reaxff_species.cpp
action fix_reaxff_species_kokkos.h fix_reaxff_species.h
action fix_recenter_kokkos.cpp
action fix_recenter_kokkos.h
action fix_rigid_small_kokkos.cpp fix_rigid_small.cpp
action fix_rigid_small_kokkos.h fix_rigid_small.h
action fix_rigid_nh_small_kokkos.cpp fix_rigid_nh_small.cpp
action fix_rigid_nh_small_kokkos.h fix_rigid_nh_small.h
action fix_rigid_nve_small_kokkos.cpp fix_rigid_nve_small.cpp
action fix_rigid_nve_small_kokkos.h fix_rigid_nve_small.h
action fix_rigid_nvt_small_kokkos.cpp fix_rigid_nvt_small.cpp
action fix_rigid_nvt_small_kokkos.h fix_rigid_nvt_small.h
action fix_rigid_npt_small_kokkos.cpp fix_rigid_npt_small.cpp
action fix_rigid_npt_small_kokkos.h fix_rigid_npt_small.h
action fix_rigid_nph_small_kokkos.cpp fix_rigid_nph_small.cpp
action fix_rigid_nph_small_kokkos.h fix_rigid_nph_small.h
action fix_rx_kokkos.cpp fix_rx.cpp
action fix_rx_kokkos.h fix_rx.h
action fix_setforce_kokkos.cpp
action fix_setforce_kokkos.h
action fix_settorque_atom_kokkos.cpp fix_settorque_atom.cpp
action fix_settorque_atom_kokkos.h fix_settorque_atom.h
action fix_shake_kokkos.cpp fix_shake.cpp
action fix_shake_kokkos.h fix_shake.h
action fix_shardlow_kokkos.cpp fix_shardlow.cpp
action fix_shardlow_kokkos.h fix_shardlow.h
action fix_spring_kokkos.cpp
action fix_spring_kokkos.h
action fix_spring_rg_kokkos.cpp fix_spring_rg.cpp
action fix_spring_rg_kokkos.h fix_spring_rg.h
action fix_spring_self_kokkos.cpp
action fix_spring_self_kokkos.h
action fix_store_force_kokkos.cpp
action fix_store_force_kokkos.h
action fix_temp_berendsen_kokkos.cpp
action fix_temp_berendsen_kokkos.h
action fix_temp_csld_kokkos.cpp fix_temp_csld.cpp
action fix_temp_csld_kokkos.h fix_temp_csld.h
action fix_temp_csvr_kokkos.cpp fix_temp_csvr.cpp
action fix_temp_csvr_kokkos.h fix_temp_csvr.h
action fix_temp_rescale_kokkos.cpp
action fix_temp_rescale_kokkos.h
action fix_ti_spring_kokkos.cpp fix_ti_spring.cpp
action fix_ti_spring_kokkos.h fix_ti_spring.h
action fix_viscous_kokkos.cpp
action fix_viscous_kokkos.h
action fix_viscous_nonlinear_kokkos.cpp fix_viscous_nonlinear.cpp
action fix_viscous_nonlinear_kokkos.h fix_viscous_nonlinear.h
action fix_viscous_sphere_kokkos.cpp fix_viscous_sphere.cpp
action fix_viscous_sphere_kokkos.h fix_viscous_sphere.h
action fix_wall_flow_kokkos.cpp fix_wall_flow.cpp
action fix_wall_flow_kokkos.h fix_wall_flow.h
action fix_wall_gran_kokkos.cpp fix_wall_gran.cpp
action fix_wall_gran_kokkos.h fix_wall_gran.h
action fix_wall_gran_old.cpp fix_wall_gran.cpp
action fix_wall_gran_old.h fix_wall_gran.h
action fix_wall_harmonic_kokkos.cpp
action fix_wall_harmonic_kokkos.h
action fix_wall_harmonic_outside_kokkos.cpp
action fix_wall_harmonic_outside_kokkos.h
action fix_wall_lj126_kokkos.cpp
action fix_wall_lj126_kokkos.h
action fix_wall_lj1043_kokkos.cpp
action fix_wall_lj1043_kokkos.h
action fix_wall_lj93_kokkos.cpp
action fix_wall_lj93_kokkos.h
action fix_wall_morse_kokkos.cpp
action fix_wall_morse_kokkos.h
action fix_wall_piston_kokkos.cpp fix_wall_piston.cpp
action fix_wall_piston_kokkos.h fix_wall_piston.h
action fix_wall_reflect_kokkos.cpp
action fix_wall_reflect_kokkos.h
action fix_wall_region_kokkos.cpp
action fix_wall_region_kokkos.h
action grid3d_kokkos.cpp fft3d.h
action grid3d_kokkos.h fft3d.h
action group_kokkos.h
action improper_class2_kokkos.cpp improper_class2.cpp
action improper_class2_kokkos.h improper_class2.h
action improper_cvff_kokkos.cpp improper_cvff.cpp
action improper_cvff_kokkos.h improper_cvff.h
action improper_harmonic_kokkos.cpp improper_harmonic.cpp
action improper_harmonic_kokkos.h improper_harmonic.h
action improper_hybrid_kokkos.cpp improper_hybrid.cpp
action improper_hybrid_kokkos.h improper_hybrid.h
action kissfft_kokkos.h kissfft.h
action kokkos_base_fft.h fft3d.h
action kokkos_base.h
action kokkos_few.h
action kokkos_type.h
action kokkos.cpp
action kokkos.h
action math_extra_kokkos.h
action math_special_kokkos.cpp
action math_special_kokkos.h
action meam_dens_final_kokkos.h meam_dens_final.cpp
action meam_dens_init_kokkos.h meam_dens_init.cpp
action meam_force_kokkos.h meam_force.cpp
action meam_funcs_kokkos.h meam_funcs.cpp
action meam_impl_kokkos.h meam_impl.cpp
action meam_kokkos.h meam.h
action meam_setup_done_kokkos.h meam_setup_done.cpp
action memory_kokkos.h
action mf_oxdna_kokkos.h mf_oxdna.h
action min_cg_kokkos.cpp
action min_cg_kokkos.h
action min_fire_kokkos.cpp
action min_fire_kokkos.h
action min_kokkos.cpp
action min_kokkos.h
action min_linesearch_kokkos.cpp
action min_linesearch_kokkos.h
action min_quickmin_kokkos.cpp
action min_quickmin_kokkos.h
action min_sd_kokkos.cpp
action min_sd_kokkos.h
action mliap_data_kokkos.cpp mliap_data.cpp
action mliap_data_kokkos.h mliap_data.h
action mliap_descriptor_kokkos.h mliap_descriptor.h
action mliap_descriptor_so3_kokkos.cpp mliap_descriptor_so3.cpp
action mliap_descriptor_so3_kokkos.h mliap_descriptor_so3.h
action mliap_model_kokkos.h mliap_model.h
action mliap_model_linear_kokkos.cpp mliap_model_linear.cpp
action mliap_model_linear_kokkos.h mliap_model_linear.h
action mliap_model_python_kokkos.cpp mliap_model_linear.cpp
action mliap_model_python_kokkos.h mliap_model_linear.h
action mliap_so3_kokkos.cpp mliap_so3.cpp
action mliap_so3_kokkos.h mliap_so3.h
action mliap_unified_kokkos.cpp mliap_unified.cpp
action mliap_unified_kokkos.h mliap_unified.h
action modify_kokkos.cpp
action modify_kokkos.h
action nbin_kokkos.cpp
action nbin_kokkos.h
action nbin_ssa_kokkos.cpp nbin_ssa.cpp
action nbin_ssa_kokkos.h nbin_ssa.h
action neigh_bond_kokkos.cpp
action neigh_bond_kokkos.h
action neigh_list_kokkos.cpp
action neigh_list_kokkos.h
action neighbor_kokkos.cpp
action neighbor_kokkos.h
action npair_copy_kokkos.cpp
action npair_copy_kokkos.h
action npair_halffull_kokkos.cpp
action npair_halffull_kokkos.h
action npair_kokkos.cpp
action npair_kokkos.h
action npair_skip_kokkos.cpp
action npair_skip_kokkos.h
action npair_ssa_kokkos.cpp npair_half_bin_newton_ssa.cpp
action npair_ssa_kokkos.h npair_half_bin_newton_ssa.h
action npair_trim_kokkos.cpp
action npair_trim_kokkos.h
action pack_kokkos.h pack.h
action pair_adp_kokkos.cpp pair_adp.cpp
action pair_adp_kokkos.h pair_adp.h
action pair_atm_kokkos.cpp pair_atm.cpp
action pair_atm_kokkos.h pair_atm.h

action pair_bondval_kokkos.cpp pair_bondval.cpp
action pair_bondval_kokkos.h pair_bondval.h
action pair_bondval_vec_kokkos.cpp pair_bondval_vec.cpp
action pair_bondval_vec_kokkos.h pair_bondval_vec.h

action pair_brownian_kokkos.cpp pair_brownian.cpp
action pair_brownian_kokkos.h pair_brownian.h
action pair_born_gauss_kokkos.cpp pair_born_gauss.cpp
action pair_born_gauss_kokkos.h pair_born_gauss.h
action pair_born_coul_wolf_kokkos.cpp pair_born_coul_wolf.cpp
action pair_born_coul_wolf_kokkos.h pair_born_coul_wolf.h
action pair_buck_coul_cut_kokkos.cpp
action pair_buck_coul_cut_kokkos.h
action pair_buck_coul_long_kokkos.cpp pair_buck_coul_long.cpp
action pair_buck_coul_long_kokkos.h pair_buck_coul_long.h
action pair_beck_kokkos.cpp pair_beck.cpp
action pair_beck_kokkos.h pair_beck.h
action pair_born_coul_long_kokkos.cpp pair_born_coul_long.cpp
action pair_born_coul_long_kokkos.h pair_born_coul_long.h
action pair_born_kokkos.cpp
action pair_born_kokkos.h
action pair_buck_kokkos.cpp
action pair_buck_kokkos.h
action pair_colloid_kokkos.cpp pair_colloid.cpp
action pair_colloid_kokkos.h pair_colloid.h
action pair_buck_mdf_kokkos.cpp pair_buck_mdf.cpp
action pair_buck_mdf_kokkos.h pair_buck_mdf.h
action pair_buck6d_coul_gauss_dsf_kokkos.cpp pair_buck6d_coul_gauss_dsf.cpp
action pair_buck6d_coul_gauss_dsf_kokkos.h pair_buck6d_coul_gauss_dsf.h
action pair_buck6d_coul_gauss_long_kokkos.cpp pair_buck6d_coul_gauss_long.cpp
action pair_buck6d_coul_gauss_long_kokkos.h pair_buck6d_coul_gauss_long.h
action pair_coul_ctip_kokkos.cpp pair_coul_ctip.cpp
action pair_coul_ctip_kokkos.h pair_coul_ctip.h
action pair_coul_cut_global_kokkos.cpp pair_coul_cut_global.cpp
action pair_coul_cut_global_kokkos.h pair_coul_cut_global.h
action pair_coul_cut_kokkos.cpp
action pair_coul_cut_kokkos.h
action pair_coul_cut_soft_gapsys_kokkos.cpp pair_coul_cut_soft_gapsys.cpp
action pair_coul_cut_soft_gapsys_kokkos.h pair_coul_cut_soft_gapsys.h
action pair_coul_debye_kokkos.cpp
action pair_coul_debye_kokkos.h
action pair_coul_diel_kokkos.cpp pair_coul_diel.cpp
action pair_coul_diel_kokkos.h pair_coul_diel.h
action pair_coul_dsf_kokkos.cpp
action pair_coul_dsf_kokkos.h
action pair_coul_esp_kokkos.cpp pair_coul_esp.cpp
action pair_coul_esp_kokkos.h pair_coul_esp.h
action pair_coul_long_kokkos.cpp pair_coul_long.cpp
action pair_coul_long_kokkos.h pair_coul_long.h
action pair_coul_slater_long_kokkos.cpp pair_coul_slater_long.cpp
action pair_coul_slater_long_kokkos.h pair_coul_slater_long.h
action pair_coul_wolf_kokkos.cpp
action pair_coul_wolf_kokkos.h
action pair_coul_shield_kokkos.cpp pair_coul_shield.cpp
action pair_coul_shield_kokkos.h pair_coul_shield.h
action pair_cosine_squared_kokkos.cpp pair_cosine_squared.cpp
action pair_cosine_squared_kokkos.h pair_cosine_squared.h
action pair_dpd_coul_slater_long_kokkos.cpp pair_dpd_coul_slater_long.cpp
action pair_dpd_coul_slater_long_kokkos.h pair_dpd_coul_slater_long.h
action pair_dpd_ext_kokkos.cpp pair_dpd_ext.cpp
action pair_dpd_ext_kokkos.h pair_dpd_ext.h
action pair_dpd_ext_tstat_kokkos.cpp pair_dpd_ext_tstat.cpp
action pair_dpd_ext_tstat_kokkos.h pair_dpd_ext_tstat.h
action pair_dpd_fdt_energy_kokkos.cpp pair_dpd_fdt_energy.cpp
action pair_dpd_fdt_energy_kokkos.h pair_dpd_fdt_energy.h
action pair_dpd_kokkos.cpp pair_dpd.cpp
action pair_dpd_kokkos.h pair_dpd.h
action pair_dpd_tstat_kokkos.cpp pair_dpd_tstat.cpp
action pair_dpd_tstat_kokkos.h pair_dpd_tstat.h
action pair_eam_alloy_kokkos.cpp pair_eam_alloy.cpp
action pair_eam_alloy_kokkos.h pair_eam_alloy.h
action pair_eam_fs_kokkos.cpp pair_eam_fs.cpp
action pair_eam_fs_kokkos.h pair_eam_fs.h
action pair_eam_he_kokkos.cpp pair_eam_he.cpp
action pair_eam_he_kokkos.h pair_eam_he.h
action pair_eam_kokkos.cpp pair_eam.cpp
action pair_eam_kokkos.h pair_eam.h
action pair_edip_kokkos.cpp pair_edip.cpp
action pair_edip_kokkos.h pair_edip.h
action pair_edip_multi_kokkos.cpp pair_edip_multi.cpp
action pair_edip_multi_kokkos.h pair_edip_multi.h
action pair_exp6_rx_kokkos.cpp pair_exp6_rx.cpp
action pair_exp6_rx_kokkos.h pair_exp6_rx.h
action pair_gauss_kokkos.cpp pair_gauss.cpp
action pair_gauss_kokkos.h pair_gauss.h
action pair_gran_hooke_history_kokkos.cpp pair_gran_hooke_history.cpp
action pair_gran_hooke_history_kokkos.h pair_gran_hooke_history.h
action pair_gw_kokkos.cpp pair_gw.cpp
action pair_gw_kokkos.h pair_gw.h
action pair_gw_zbl_kokkos.cpp pair_gw_zbl.cpp
action pair_gw_zbl_kokkos.h pair_gw_zbl.h
action pair_gauss_cut_kokkos.cpp pair_gauss_cut.cpp
action pair_gauss_cut_kokkos.h pair_gauss_cut.h
action pair_hybrid_kokkos.cpp
action pair_hybrid_kokkos.h
action pair_hybrid_overlay_kokkos.cpp
action pair_hybrid_overlay_kokkos.h
action pair_hybrid_scaled_kokkos.cpp
action pair_hybrid_scaled_kokkos.h
action pair_harmonic_cut_kokkos.cpp pair_harmonic_cut.cpp
action pair_harmonic_cut_kokkos.h pair_harmonic_cut.h
action pair_kokkos.h
action pair_lj_charmm_coul_charmm_implicit_kokkos.cpp pair_lj_charmm_coul_charmm_implicit.cpp
action pair_lj_charmm_coul_charmm_implicit_kokkos.h pair_lj_charmm_coul_charmm_implicit.h
action pair_lj_charmm_coul_charmm_kokkos.cpp pair_lj_charmm_coul_charmm.cpp
action pair_lj_charmm_coul_charmm_kokkos.h pair_lj_charmm_coul_charmm.h
action pair_lj_charmm_coul_long_kokkos.cpp pair_lj_charmm_coul_long.cpp
action pair_lj_charmm_coul_long_kokkos.h pair_lj_charmm_coul_long.h
action pair_lj_charmmfsw_coul_long_kokkos.cpp pair_lj_charmmfsw_coul_long.cpp
action pair_lj_charmmfsw_coul_long_kokkos.h pair_lj_charmmfsw_coul_long.h
action pair_lj_class2_coul_cut_kokkos.cpp pair_lj_class2_coul_cut.cpp
action pair_lj_class2_coul_cut_kokkos.h pair_lj_class2_coul_cut.h
action pair_lj_class2_coul_cut_soft_kokkos.cpp pair_lj_class2_coul_cut_soft.cpp
action pair_lj_class2_coul_cut_soft_kokkos.h pair_lj_class2_coul_cut_soft.h
action pair_lj_class2_coul_cut_soft_gapsys_kokkos.cpp pair_lj_class2_coul_cut_soft_gapsys.cpp
action pair_lj_class2_coul_cut_soft_gapsys_kokkos.h pair_lj_class2_coul_cut_soft_gapsys.h
action pair_lj_class2_coul_long_kokkos.cpp pair_lj_class2_coul_long.cpp
action pair_lj_class2_coul_long_kokkos.h pair_lj_class2_coul_long.h
action pair_lj_class2_coul_long_soft_kokkos.cpp pair_lj_class2_coul_long_soft.cpp
action pair_lj_class2_coul_long_soft_kokkos.h pair_lj_class2_coul_long_soft.h
action pair_lj_class2_kokkos.cpp pair_lj_class2.cpp
action pair_lj_class2_kokkos.h pair_lj_class2.h
action pair_lj_cut_coul_cut_kokkos.cpp
action pair_lj_cut_coul_cut_kokkos.h
action pair_lj_cut_coul_debye_kokkos.cpp pair_lj_cut_coul_debye.cpp
action pair_lj_cut_coul_debye_kokkos.h pair_lj_cut_coul_debye.h
action pair_lj_cut_coul_dsf_kokkos.cpp pair_lj_cut_coul_dsf.cpp
action pair_lj_cut_coul_dsf_kokkos.h pair_lj_cut_coul_dsf.h
action pair_lj_cut_coul_esp_kokkos.cpp pair_lj_cut_coul_esp.cpp
action pair_lj_cut_coul_esp_kokkos.h pair_lj_cut_coul_esp.h
action pair_lj_cut_coul_wolf_kokkos.cpp pair_lj_cut_coul_wolf.cpp
action pair_lj_cut_coul_wolf_kokkos.h pair_lj_cut_coul_wolf.h
action pair_lj_cut_coul_long_kokkos.cpp pair_lj_cut_coul_long.cpp
action pair_lj_cut_coul_long_kokkos.h pair_lj_cut_coul_long.h
action pair_lj_charmmfsw_coul_charmmfsh_kokkos.cpp pair_lj_charmmfsw_coul_charmmfsh.cpp
action pair_lj_charmmfsw_coul_charmmfsh_kokkos.h pair_lj_charmmfsw_coul_charmmfsh.h
action pair_lj_expand_sphere_kokkos.cpp pair_lj_expand_sphere.cpp
action pair_lj_expand_sphere_kokkos.h pair_lj_expand_sphere.h
action pair_lj_relres_kokkos.cpp pair_lj_relres.cpp
action pair_lj_relres_kokkos.h pair_lj_relres.h
action pair_gran_hertz_history_kokkos.cpp pair_gran_hertz_history.cpp
action pair_gran_hertz_history_kokkos.h pair_gran_hertz_history.h
action pair_gran_hooke_kokkos.cpp pair_gran_hooke.cpp
action pair_gran_hooke_kokkos.h pair_gran_hooke.h
action pair_sw_mod_kokkos.cpp pair_sw_mod.cpp
action pair_sw_mod_kokkos.h pair_sw_mod.h
action pair_tersoff_mod_c_kokkos.cpp pair_tersoff_mod_c.cpp
action pair_tersoff_mod_c_kokkos.h pair_tersoff_mod_c.h
action pair_born_coul_dsf_kokkos.cpp pair_born_coul_dsf.cpp
action pair_born_coul_dsf_kokkos.h pair_born_coul_dsf.h
action pair_born_coul_dsf_cs_kokkos.cpp pair_born_coul_dsf_cs.cpp
action pair_born_coul_dsf_cs_kokkos.h pair_born_coul_dsf_cs.h
action pair_coul_slater_cut_kokkos.cpp pair_coul_slater_cut.cpp
action pair_coul_slater_cut_kokkos.h pair_coul_slater_cut.h
action pair_lj_smooth_linear_kokkos.cpp pair_lj_smooth_linear.cpp
action pair_lj_smooth_linear_kokkos.h pair_lj_smooth_linear.h
action pair_nm_cut_split_kokkos.cpp pair_nm_cut_split.cpp
action pair_nm_cut_split_kokkos.h pair_nm_cut_split.h
action pair_born_coul_long_cs_kokkos.cpp pair_born_coul_long_cs.cpp
action pair_born_coul_long_cs_kokkos.h pair_born_coul_long_cs.h
action pair_born_coul_wolf_cs_kokkos.cpp pair_born_coul_wolf_cs.cpp
action pair_born_coul_wolf_cs_kokkos.h pair_born_coul_wolf_cs.h
action pair_buck_coul_long_cs_kokkos.cpp pair_buck_coul_long_cs.cpp
action pair_buck_coul_long_cs_kokkos.h pair_buck_coul_long_cs.h
action pair_coul_long_cs_kokkos.cpp pair_coul_long_cs.cpp
action pair_coul_long_cs_kokkos.h pair_coul_long_cs.h
action pair_coul_wolf_cs_kokkos.cpp pair_coul_wolf_cs.cpp
action pair_coul_wolf_cs_kokkos.h pair_coul_wolf_cs.h
action pair_lj_class2_coul_long_cs_kokkos.cpp pair_lj_class2_coul_long_cs.cpp
action pair_lj_class2_coul_long_cs_kokkos.h pair_lj_class2_coul_long_cs.h
action pair_lj_cut_coul_long_cs_kokkos.cpp pair_lj_cut_coul_long_cs.cpp
action pair_lj_cut_coul_long_cs_kokkos.h pair_lj_cut_coul_long_cs.h
action pair_coul_cut_soft_kokkos.cpp pair_coul_cut_soft.cpp
action pair_coul_cut_soft_kokkos.h pair_coul_cut_soft.h
action pair_coul_long_soft_kokkos.cpp pair_coul_long_soft.cpp
action pair_coul_long_soft_kokkos.h pair_coul_long_soft.h
action pair_lj_charmm_coul_long_soft_kokkos.cpp pair_lj_charmm_coul_long_soft.cpp
action pair_lj_charmm_coul_long_soft_kokkos.h pair_lj_charmm_coul_long_soft.h
action pair_lj_class2_soft_kokkos.cpp pair_lj_class2_soft.cpp
action pair_lj_class2_soft_kokkos.h pair_lj_class2_soft.h
action pair_lj_class2_soft_gapsys_kokkos.cpp pair_lj_class2_soft_gapsys.cpp
action pair_lj_class2_soft_gapsys_kokkos.h pair_lj_class2_soft_gapsys.h
action pair_lj_cut_coul_cut_soft_kokkos.cpp pair_lj_cut_coul_cut_soft.cpp
action pair_lj_cut_coul_cut_soft_kokkos.h pair_lj_cut_coul_cut_soft.h
action pair_lj_cut_coul_cut_soft_gapsys_kokkos.cpp pair_lj_cut_coul_cut_soft_gapsys.cpp
action pair_lj_cut_coul_cut_soft_gapsys_kokkos.h pair_lj_cut_coul_cut_soft_gapsys.h
action pair_lj_cut_coul_long_soft_kokkos.cpp pair_lj_cut_coul_long_soft.cpp
action pair_lj_cut_coul_long_soft_kokkos.h pair_lj_cut_coul_long_soft.h
action pair_lj_cut_soft_kokkos.cpp pair_lj_cut_soft.cpp
action pair_lj_cut_soft_kokkos.h pair_lj_cut_soft.h
action pair_lj_cut_soft_gapsys_kokkos.cpp pair_lj_cut_soft_gapsys.cpp
action pair_lj_cut_soft_gapsys_kokkos.h pair_lj_cut_soft_gapsys.h
action pair_morse_soft_kokkos.cpp pair_morse_soft.cpp
action pair_morse_soft_kokkos.h pair_morse_soft.h
action pair_lj_cut_tip4p_cut_kokkos.cpp pair_lj_cut_tip4p_cut.cpp
action pair_lj_cut_tip4p_cut_kokkos.h pair_lj_cut_tip4p_cut.h
action pair_lj_cut_tip4p_long_kokkos.cpp pair_lj_cut_tip4p_long.cpp
action pair_lj_cut_tip4p_long_kokkos.h pair_lj_cut_tip4p_long.h
action pair_lj_cut_tip4p_long_soft_kokkos.cpp pair_lj_cut_tip4p_long_soft.cpp
action pair_lj_cut_tip4p_long_soft_kokkos.h pair_lj_cut_tip4p_long_soft.h
action pair_lj_switch3_coulgauss_long_kokkos.cpp pair_lj_switch3_coulgauss_long.cpp
action pair_lj_switch3_coulgauss_long_kokkos.h pair_lj_switch3_coulgauss_long.h
action pair_lj_cut_dipole_cut_kokkos.cpp pair_lj_cut_dipole_cut.cpp
action pair_lj_cut_dipole_cut_kokkos.h pair_lj_cut_dipole_cut.h
action pair_lj_cut_kokkos.cpp
action pair_lj_cut_kokkos.h
action pair_lj_cut_sphere_kokkos.cpp pair_lj_cut_sphere.cpp
action pair_lj_cut_sphere_kokkos.h pair_lj_cut_sphere.h
action pair_lj_mdf_kokkos.cpp pair_lj_mdf.cpp
action pair_lj_mdf_kokkos.h pair_lj_mdf.h
action pair_lj_pirani_kokkos.cpp pair_lj_pirani.cpp
action pair_lj_pirani_kokkos.h pair_lj_pirani.h
action pair_lj_expand_coul_long_kokkos.cpp pair_lj_expand_coul_long.cpp
action pair_lj_expand_coul_long_kokkos.h pair_lj_expand_coul_long.h
action pair_lj_expand_kokkos.cpp
action pair_lj_expand_kokkos.h
action pair_lj_gromacs_coul_gromacs_kokkos.cpp pair_lj_gromacs_coul_gromacs.cpp
action pair_lj_gromacs_coul_gromacs_kokkos.h pair_lj_gromacs_coul_gromacs.h
action pair_lj_gromacs_kokkos.cpp pair_lj_gromacs.cpp
action pair_lj_gromacs_kokkos.h pair_lj_gromacs.h
action pair_lj_sf_dipole_sf_kokkos.cpp pair_lj_sf_dipole_sf.cpp
action pair_lj_sf_dipole_sf_kokkos.h pair_lj_sf_dipole_sf.h
action pair_lj_smooth_kokkos.cpp pair_lj_smooth.cpp
action pair_lj_smooth_kokkos.h pair_lj_smooth.h
action pair_lj_spica_coul_long_kokkos.cpp pair_lj_spica_coul_long.cpp
action pair_lj_spica_coul_long_kokkos.h pair_lj_spica_coul_long.h
action pair_lj_spica_kokkos.cpp pair_lj_spica.cpp
action pair_lj_spica_kokkos.h pair_lj_spica.h
action pair_lennard_mdf_kokkos.cpp pair_lennard_mdf.cpp
action pair_lennard_mdf_kokkos.h pair_lennard_mdf.h
action pair_meam_kokkos.cpp pair_meam.cpp
action pair_meam_kokkos.h pair_meam.h
action pair_meam_ms_kokkos.cpp pair_meam_ms.cpp
action pair_meam_ms_kokkos.h pair_meam_ms.h
action pair_mesomem_dipole_kokkos.cpp pair_mesomem_dipole.cpp
action pair_mesomem_dipole_kokkos.h pair_mesomem_dipole.h
action pair_mie_cut_kokkos.cpp pair_mie_cut.cpp
action pair_mie_cut_kokkos.h pair_mie_cut.h
action pair_mm3_switch3_coulgauss_long_kokkos.cpp pair_mm3_switch3_coulgauss_long.cpp
action pair_mm3_switch3_coulgauss_long_kokkos.h pair_mm3_switch3_coulgauss_long.h
action pair_mliap_kokkos.cpp pair_mliap.cpp
action pair_mliap_kokkos.h pair_mliap.h
action pair_momb_kokkos.cpp pair_momb.cpp
action pair_momb_kokkos.h pair_momb.h
action pair_morse_kokkos.cpp
action pair_morse_kokkos.h
action pair_morse_smooth_linear_kokkos.cpp pair_morse_smooth_linear.cpp
action pair_morse_smooth_linear_kokkos.h pair_morse_smooth_linear.h
action pair_multi_lucy_rx_kokkos.cpp pair_multi_lucy_rx.cpp
action pair_multi_lucy_rx_kokkos.h pair_multi_lucy_rx.h
action pair_nb3b_harmonic_kokkos.cpp pair_nb3b_harmonic.cpp
action pair_nb3b_harmonic_kokkos.h pair_nb3b_harmonic.h
action pair_nb3b_screened_kokkos.cpp pair_nb3b_screened.cpp
action pair_nb3b_screened_kokkos.h pair_nb3b_screened.h
action pair_nm_cut_kokkos.cpp pair_nm_cut.cpp
action pair_nm_cut_kokkos.h pair_nm_cut.h
action pair_nm_cut_coul_cut_kokkos.cpp pair_nm_cut_coul_cut.cpp
action pair_nm_cut_coul_cut_kokkos.h pair_nm_cut_coul_cut.h
action pair_nm_cut_coul_long_kokkos.cpp pair_nm_cut_coul_long.cpp
action pair_nm_cut_coul_long_kokkos.h pair_nm_cut_coul_long.h
action pair_oxdna_coaxstk_kokkos.cpp pair_oxdna_coaxstk.cpp
action pair_oxdna_coaxstk_kokkos.h pair_oxdna_coaxstk.h
action pair_oxdna_excv_kokkos.cpp pair_oxdna_excv.cpp
action pair_oxdna_excv_kokkos.h pair_oxdna_excv.h
action pair_oxdna_hbond_kokkos.cpp pair_oxdna_hbond.cpp
action pair_oxdna_hbond_kokkos.h pair_oxdna_hbond.h
action pair_oxdna_hbond_kokkos_impl.h pair_oxdna_hbond.h
action pair_oxdna_stk_kokkos.cpp pair_oxdna_stk.cpp
action pair_oxdna_stk_kokkos.h pair_oxdna_stk.h
action pair_oxdna_xstk_kokkos.cpp pair_oxdna_xstk.cpp
action pair_oxdna_xstk_kokkos.h pair_oxdna_xstk.h
action pair_oxdna2_coaxstk_kokkos.cpp pair_oxdna2_coaxstk.cpp
action pair_oxdna2_coaxstk_kokkos.h pair_oxdna2_coaxstk.h
action pair_oxdna2_dh_kokkos.cpp pair_oxdna2_dh.cpp
action pair_oxdna2_dh_kokkos.h pair_oxdna2_dh.h
action pair_oxdna2_excv_kokkos.h pair_oxdna_excv_kokkos.h
action pair_oxrna2_excv_kokkos.h pair_oxdna_excv_kokkos.h
action pair_oxrna2_hbond_kokkos.h pair_oxdna_hbond_kokkos.h
action pair_oxrna2_stk_kokkos.cpp pair_oxrna2_stk.cpp
action pair_oxrna2_stk_kokkos.h pair_oxrna2_stk.h
action pair_oxrna2_xstk_kokkos.cpp pair_oxrna2_xstk.cpp
action pair_oxrna2_xstk_kokkos.h pair_oxrna2_xstk.h
action pair_oxdna3_coaxstk_kokkos.h pair_oxdna2_coaxstk_kokkos.h
action pair_oxdna3_excv_kokkos.cpp pair_oxdna_excv_kokkos.cpp
action pair_oxdna3_excv_kokkos.h pair_oxdna_excv_kokkos.h
action pair_oxdna3_hbond_kokkos.cpp pair_oxdna_hbond_kokkos.cpp
action pair_oxdna3_hbond_kokkos.h pair_oxdna_hbond_kokkos.h
action pair_oxdna3_stk_kokkos.cpp pair_oxdna_stk_kokkos.cpp
action pair_oxdna3_stk_kokkos.h pair_oxdna_stk_kokkos.h
action pair_oxdna3_xstk_kokkos.cpp pair_oxdna3_xstk.cpp
action pair_oxdna3_xstk_kokkos.h pair_oxdna3_xstk.h
action pair_oxrna2_dh_kokkos.h pair_oxrna2_dh.h
action pair_pace_extrapolation_kokkos.cpp pair_pace_extrapolation.cpp
action pair_pace_extrapolation_kokkos.h pair_pace_extrapolation.h
action pair_pedone_kokkos.cpp pair_pedone.cpp
action pair_pedone_kokkos.h pair_pedone.h
action pair_pod_kokkos.cpp pair_pod.cpp
action pair_pod_kokkos.h pair_pod.h
action pair_pace_kokkos.cpp pair_pace.cpp
action pair_pace_kokkos.h pair_pace.h
action pair_reaxff_kokkos.cpp pair_reaxff.cpp
action pair_reaxff_kokkos.h pair_reaxff.h
action pair_snap_kokkos_impl.h pair_snap.cpp
action pair_snap_kokkos.cpp pair_snap.cpp
action pair_snap_kokkos.h pair_snap.h
action pair_soft_kokkos.cpp
action pair_soft_kokkos.h
action pair_sw_angle_table_kokkos.cpp pair_sw_angle_table.cpp
action pair_sw_angle_table_kokkos.h pair_sw_angle_table.h
action pair_sw_kokkos.cpp pair_sw.cpp
action pair_sw_kokkos.h pair_sw.h
action pair_table_kokkos.cpp
action pair_table_kokkos.h
action pair_table_rx_kokkos.cpp pair_table_rx.cpp
action pair_table_rx_kokkos.h pair_table_rx.h
action pair_tersoff_kokkos.cpp pair_tersoff.cpp
action pair_tersoff_kokkos.h pair_tersoff.h
action pair_ufm_kokkos.cpp pair_ufm.cpp
action pair_ufm_kokkos.h pair_ufm.h
action pair_tersoff_mod_kokkos.cpp pair_tersoff_mod.cpp
action pair_tersoff_mod_kokkos.h pair_tersoff_mod.h
action pair_tersoff_zbl_kokkos.cpp pair_tersoff_zbl.cpp
action pair_tersoff_zbl_kokkos.h pair_tersoff_zbl.h
action pair_threebody_table_kokkos.cpp pair_threebody_table.cpp
action pair_threebody_table_kokkos.h pair_threebody_table.h
action pair_tip4p_cut_kokkos.cpp pair_tip4p_cut.cpp
action pair_tip4p_cut_kokkos.h pair_tip4p_cut.h
action pair_tip4p_kokkos.h
action pair_tip4p_long_kokkos.cpp pair_tip4p_long.cpp
action pair_tip4p_long_kokkos.h pair_tip4p_long.h
action pair_tip4p_long_soft_kokkos.cpp pair_tip4p_long_soft.cpp
action pair_tip4p_long_soft_kokkos.h pair_tip4p_long_soft.h
action pair_uf3_kokkos.cpp pair_uf3.cpp
action pair_uf3_kokkos.h pair_uf3.h
action pair_vashishta_kokkos.cpp pair_vashishta.cpp
action pair_vashishta_kokkos.h pair_vashishta.h
action pair_vashishta_table_kokkos.cpp pair_vashishta_table.cpp
action pair_vashishta_table_kokkos.h pair_vashishta_table.h
action pair_wf_cut_kokkos.cpp pair_wf_cut.cpp
action pair_wf_cut_kokkos.h pair_wf_cut.h
action pair_yukawa_kokkos.cpp
action pair_yukawa_kokkos.h
action pair_yukawa_colloid_kokkos.cpp pair_yukawa_colloid.cpp
action pair_yukawa_colloid_kokkos.h pair_yukawa_colloid.h
action pair_ylz_kokkos.cpp pair_ylz.cpp
action pair_ylz_kokkos.h pair_ylz.h
action pair_zbl_kokkos.cpp
action pair_zbl_kokkos.h
action pair_zero_kokkos.cpp
action pair_zero_kokkos.h
action pppm_kokkos.cpp pppm.cpp
action pppm_kokkos.h pppm.h
action pppm_tip4p_kokkos.cpp pppm_tip4p.cpp
action pppm_tip4p_kokkos.h pppm_tip4p.h
action rand_pool_wrap_kokkos.cpp
action rand_pool_wrap_kokkos.h
action region_block_kokkos.cpp
action region_block_kokkos.h
action region_cone_kokkos.cpp
action region_cone_kokkos.h
action region_cylinder_kokkos.cpp
action region_cylinder_kokkos.h
action region_ellipsoid_kokkos.cpp
action region_ellipsoid_kokkos.h
action region_plane_kokkos.cpp
action region_plane_kokkos.h
action region_prism_kokkos.cpp
action region_prism_kokkos.h
action region_remap_kokkos.h
action region_sphere_kokkos.cpp
action region_sphere_kokkos.h
action remap_kokkos.cpp remap.cpp
action remap_kokkos.h remap.h
action sna_kokkos_impl.h sna.cpp
action sna_kokkos.h sna.h
action third_order_kokkos.cpp dynamical_matrix.cpp
action third_order_kokkos.h dynamical_matrix.h
action transpose_helper_kokkos.h
action variable_kokkos.cpp
action variable_kokkos.h
action verlet_kokkos.cpp
action verlet_kokkos.h

# Install cython pyx file only if non-KOKKOS version is present
action mliap_model_python_couple_kokkos.pyx mliap_model_python_couple.pyx
action mliap_unified_couple_kokkos.pyx mliap_unified_couple.pyx

# edit 2 Makefile.package files to include/exclude package info

if (test $1 = 1 || test $1 = 2) then
  echo "The KOKKOS package no longer supports the legacy build system. Please build LAMMPS with CMake instead."
  exit 1

elif (test $1 = 0) then

  if (test -e ../Makefile.package) then
    sed -i -e 's/[^ \t]*kokkos[^ \t]* //g' ../Makefile.package
    sed -i -e 's/[^ \t]*KOKKOS[^ \t]* //g' ../Makefile.package
  fi

  if (test -e ../Makefile.package.settings) then
    sed -i -e '/CXX\ =\ \$(CC)/d' ../Makefile.package.settings
    sed -i -e '/^[ \t]*include.*kokkos.*$/d' ../Makefile.package.settings
  fi

fi
