.. include:: Commands_html.rst

Compute styles
==============

An alphabetic list of all LAMMPS :doc:`compute <compute>` commands.
Some styles have accelerated versions.  This is indicated by additional
letters in parenthesis: g = GPU, i = INTEL, k = KOKKOS, o = OPENMP, t =
OPT.

.. table_from_list::
   :columns: 4

   * :doc:`ackland/atom (o) <compute_ackland_atom>`
   * :doc:`adf <compute_adf>`
   * :doc:`aggregate/atom <compute_cluster_atom>`
   * :doc:`angle <compute_angle>`
   * :doc:`angle/local <compute_angle_local>`
   * :doc:`angmom/chunk <compute_angmom_chunk>`
   * :doc:`ave/sphere/atom (ko) <compute_ave_sphere_atom>`
   * :doc:`basal/atom <compute_basal_atom>`
   * :doc:`body/local <compute_body_local>`
   * :doc:`bond <compute_bond>`
   * :doc:`bond/local <compute_bond_local>`
   * :doc:`born/matrix <compute_born_matrix>`
   * :doc:`centro/atom (ko) <compute_centro_atom>`
   * :doc:`centroid/stress/atom <compute_stress_atom>`
   * :doc:`chunk/atom <compute_chunk_atom>`
   * :doc:`chunk/spread/atom <compute_chunk_spread_atom>`
   * :doc:`cluster/atom <compute_cluster_atom>`
   * :doc:`cna/atom (o) <compute_cna_atom>`
   * :doc:`cnp/atom (o) <compute_cnp_atom>`
   * :doc:`com (k) <compute_com>`
   * :doc:`com/chunk <compute_com_chunk>`
   * :doc:`composition/atom (ko) <compute_composition_atom>`
   * :doc:`contact/atom (o) <compute_contact_atom>`
   * :doc:`continuum/chunk <compute_continuum_chunk>`
   * :doc:`coord/atom (ko) <compute_coord_atom>`
   * :doc:`count/type <compute_count_type>`
   * :doc:`damage/atom <compute_damage_atom>`
   * :doc:`dihedral <compute_dihedral>`
   * :doc:`dihedral/local <compute_dihedral_local>`
   * :doc:`dilatation/atom <compute_dilatation_atom>`
   * :doc:`dipole <compute_dipole>`
   * :doc:`dipole/chunk <compute_dipole_chunk>`
   * :doc:`dipole/tip4p <compute_dipole>`
   * :doc:`dipole/tip4p/chunk <compute_dipole_chunk>`
   * :doc:`displace/atom <compute_displace_atom>`
   * :doc:`dpd <compute_dpd>`
   * :doc:`dpd/atom <compute_dpd_atom>`
   * :doc:`edpd/temp/atom <compute_edpd_temp_atom>`
   * :doc:`efield/atom <compute_efield_atom>`
   * :doc:`efield/wolf/atom <compute_efield_wolf_atom>`
   * :doc:`entropy/atom (ko) <compute_entropy_atom>`
   * :doc:`erotate/asphere (k) <compute_erotate_asphere>`
   * :doc:`erotate/rigid <compute_erotate_rigid>`
   * :doc:`erotate/sphere (k) <compute_erotate_sphere>`
   * :doc:`erotate/sphere/atom (ko) <compute_erotate_sphere_atom>`
   * :doc:`event/displace <compute_event_displace>`
   * :doc:`fabric <compute_fabric>`
   * :doc:`fep <compute_fep>`
   * :doc:`fep/ta <compute_fep_ta>`
   * :doc:`force/tally <compute_tally>`
   * :doc:`fragment/atom <compute_cluster_atom>`
   * :doc:`frenkel <compute_frenkel>`
   * :doc:`gaussian/grid/local (k) <compute_gaussian_grid_local>`
   * :doc:`global/atom <compute_global_atom>`
   * :doc:`group/group <compute_group_group>`
   * :doc:`gyration (k) <compute_gyration>`
   * :doc:`gyration/chunk <compute_gyration_chunk>`
   * :doc:`gyration/shape <compute_gyration_shape>`
   * :doc:`gyration/shape/chunk <compute_gyration_shape_chunk>`
   * :doc:`hbond/local <compute_hbond_local>`
   * :doc:`heat/flux <compute_heat_flux>`
   * :doc:`heat/flux/tally <compute_tally>`
   * :doc:`heat/flux/virial/tally <compute_tally>`
   * :doc:`hexorder/atom (ko) <compute_hexorder_atom>`
   * :doc:`hma <compute_hma>`
   * :doc:`improper <compute_improper>`
   * :doc:`improper/local <compute_improper_local>`
   * :doc:`inertia (k) <compute_inertia>`
   * :doc:`inertia/chunk <compute_inertia_chunk>`
   * :doc:`ke (k) <compute_ke>`
   * :doc:`ke/atom (ko) <compute_ke_atom>`
   * :doc:`ke/atom/eff <compute_ke_atom_eff>`
   * :doc:`ke/eff <compute_ke_eff>`
   * :doc:`ke/rigid <compute_ke_rigid>`
   * :doc:`mbar <compute_mbar>`
   * :doc:`mliap <compute_mliap>`
   * :doc:`momentum <compute_momentum>`
   * :doc:`msd <compute_msd>`
   * :doc:`msd/chunk <compute_msd_chunk>`
   * :doc:`msd/nongauss <compute_msd_nongauss>`
   * :doc:`nbond/atom <compute_nbond_atom>`
   * :doc:`omega/chunk <compute_omega_chunk>`
   * :doc:`orientorder/atom (ko) <compute_orientorder_atom>`
   * :doc:`pace <compute_pace>`
   * :doc:`pace/atom <compute_pace>`
   * :doc:`pair <compute_pair>`
   * :doc:`pair/local <compute_pair_local>`
   * :doc:`pe <compute_pe>`
   * :doc:`pe/atom <compute_pe_atom>`
   * :doc:`pe/mol/tally <compute_tally>`
   * :doc:`pe/tally <compute_tally>`
   * :doc:`plasticity/atom <compute_plasticity_atom>`
   * :doc:`pod/atom <compute_pod_atom>`
   * :doc:`podd/atom <compute_pod_atom>`
   * :doc:`pod/local <compute_pod_atom>`
   * :doc:`pod/global <compute_pod_atom>`
   * :doc:`pressure <compute_pressure>`
   * :doc:`pressure/alchemy <compute_pressure_alchemy>`
   * :doc:`pressure/uef <compute_pressure_uef>`
   * :doc:`property/atom <compute_property_atom>`
   * :doc:`property/chunk <compute_property_chunk>`
   * :doc:`property/grid <compute_property_grid>`
   * :doc:`property/local <compute_property_local>`
   * :doc:`ptm/atom <compute_ptm_atom>`
   * :doc:`rattlers/atom <compute_rattlers_atom>`
   * :doc:`rdf (o) <compute_rdf>`
   * :doc:`reaxff/atom (k) <compute_reaxff_atom>`
   * :doc:`reduce <compute_reduce>`
   * :doc:`reduce/chunk <compute_reduce_chunk>`
   * :doc:`reduce/region <compute_reduce>`
   * :doc:`reduce/sphere/atom <compute_reduce_sphere_atom>`
   * :doc:`rheo/property/atom <compute_rheo_property_atom>`
   * :doc:`rigid/atom <compute_rigid_atom>`
   * :doc:`rigid/local <compute_rigid_local>`
   * :doc:`saed <compute_saed>`
   * :doc:`slcsa/atom <compute_slcsa_atom>`
   * :doc:`slice <compute_slice>`
   * :doc:`smd/contact/radius <compute_smd_contact_radius>`
   * :doc:`smd/damage <compute_smd_damage>`
   * :doc:`smd/hourglass/error <compute_smd_hourglass_error>`
   * :doc:`smd/internal/energy <compute_smd_internal_energy>`
   * :doc:`smd/plastic/strain <compute_smd_plastic_strain>`
   * :doc:`smd/plastic/strain/rate <compute_smd_plastic_strain_rate>`
   * :doc:`smd/rho <compute_smd_rho>`
   * :doc:`smd/tlsph/defgrad <compute_smd_tlsph_defgrad>`
   * :doc:`smd/tlsph/dt <compute_smd_tlsph_dt>`
   * :doc:`smd/tlsph/num/neighs <compute_smd_tlsph_num_neighs>`
   * :doc:`smd/tlsph/shape <compute_smd_tlsph_shape>`
   * :doc:`smd/tlsph/strain <compute_smd_tlsph_strain>`
   * :doc:`smd/tlsph/strain/rate <compute_smd_tlsph_strain_rate>`
   * :doc:`smd/tlsph/stress <compute_smd_tlsph_stress>`
   * :doc:`smd/triangle/vertices <compute_smd_triangle_vertices>`
   * :doc:`smd/ulsph/effm <compute_smd_ulsph_effm>`
   * :doc:`smd/ulsph/num/neighs <compute_smd_ulsph_num_neighs>`
   * :doc:`smd/ulsph/strain <compute_smd_ulsph_strain>`
   * :doc:`smd/ulsph/strain/rate <compute_smd_ulsph_strain_rate>`
   * :doc:`smd/ulsph/stress <compute_smd_ulsph_stress>`
   * :doc:`smd/vol <compute_smd_vol>`
   * :doc:`snap <compute_sna_atom>`
   * :doc:`sna/atom <compute_sna_atom>`
   * :doc:`sna/grid (k) <compute_sna_atom>`
   * :doc:`sna/grid/local (k) <compute_sna_atom>`
   * :doc:`snad/atom <compute_sna_atom>`
   * :doc:`snav/atom <compute_sna_atom>`
   * :doc:`sph/e/atom <compute_sph_e_atom>`
   * :doc:`sph/rho/atom <compute_sph_rho_atom>`
   * :doc:`sph/t/atom <compute_sph_t_atom>`
   * :doc:`spin <compute_spin>`
   * :doc:`stress/atom <compute_stress_atom>`
   * :doc:`stress/cartesian <compute_stress_cartesian>`
   * :doc:`stress/cylinder <compute_stress_curvilinear>`
   * :doc:`stress/mop <compute_stress_mop>`
   * :doc:`stress/mop/profile <compute_stress_mop>`
   * :doc:`stress/spherical <compute_stress_curvilinear>`
   * :doc:`stress/tally <compute_tally>`
   * :doc:`tdpd/cc/atom <compute_tdpd_cc_atom>`
   * :doc:`temp (k) <compute_temp>`
   * :doc:`temp/asphere <compute_temp_asphere>`
   * :doc:`temp/body <compute_temp_body>`
   * :doc:`temp/chunk <compute_temp_chunk>`
   * :doc:`temp/com (k) <compute_temp_com>`
   * :doc:`temp/cs <compute_temp_cs>`
   * :doc:`temp/deform (k) <compute_temp_deform>`
   * :doc:`temp/deform/eff <compute_temp_deform_eff>`
   * :doc:`temp/drude <compute_temp_drude>`
   * :doc:`temp/eff <compute_temp_eff>`
   * :doc:`temp/partial (k) <compute_temp_partial>`
   * :doc:`temp/profile (k) <compute_temp_profile>`
   * :doc:`temp/ramp (k) <compute_temp_ramp>`
   * :doc:`temp/region (k) <compute_temp_region>`
   * :doc:`temp/region/eff <compute_temp_region_eff>`
   * :doc:`temp/rotate <compute_temp_rotate>`
   * :doc:`temp/sphere (k) <compute_temp_sphere>`
   * :doc:`temp/tspin <compute_temp_tspin>`
   * :doc:`temp/uef <compute_temp_uef>`
   * :doc:`ti <compute_ti>`
   * :doc:`torque/chunk <compute_torque_chunk>`
   * :doc:`vacf <compute_vacf>`
   * :doc:`vacf/chunk <compute_vacf_chunk>`
   * :doc:`vcm/chunk <compute_vcm_chunk>`
   * :doc:`viscosity/cos <compute_viscosity_cos>`
   * :doc:`voronoi/atom <compute_voronoi_atom>`
   * :doc:`xrd <compute_xrd>`
