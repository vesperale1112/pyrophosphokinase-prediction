# PyMOL inspection script: Flexible-sidechain Vina ablation (ASN55 + ARG92) vs 3IP0 crystal
# Run from this directory: cd results/docking/best_poses_flex && pymol inspect_flex_ablation.pml
reinitialize
bg_color white
load ../../../data/raw/3IP0_protein_clean.pdb, ref_3IP0_prot
load ../../../data/raw/HHS_crystal.pdb, ref_HHS_crystal
color gray80, ref_3IP0_prot
color yellow, ref_HHS_crystal
show sticks, ref_HHS_crystal
util.cnc ref_HHS_crystal
show sticks, ref_3IP0_prot and resi 42+43+45+53+55+89+92+95+123
distance hbond_ref_3ip0, ref_HHS_crystal, ref_3IP0_prot and resi 42+43+55+92+95, mode=2

# Reference pre-flex AF3 receptor (showing Apo-flipped ASN 55 before induced fit)
load ../../../data/selected_for_docking/alphafold3/alphafold3_sel05_best_pocket_rmsd.pdb, af3_sel05_preflex_prot
color wheat, af3_sel05_preflex_prot
show sticks, af3_sel05_preflex_prot and resi 55+92

# ctrl_3IP0_holo: 3IP0_holo_control | rigid=0.5988A -> flex=0.3312A (ASN55 NATIVE->NATIVE)
load ctrl_3IP0_holo__3IP0_holo_control_flex_complex.pdb, flex_ctrl_3IP0_holo
color cyan, flex_ctrl_3IP0_holo and resn HHS
show sticks, flex_ctrl_3IP0_holo and resn HHS
util.cnc flex_ctrl_3IP0_holo and resn HHS
show sticks, flex_ctrl_3IP0_holo and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_ctrl_3IP0_holo, flex_ctrl_3IP0_holo and resn HHS, flex_ctrl_3IP0_holo and resi 42+43+55+92+95, mode=2

# ctrl_1HKA_apo: 1HKA_apo_control | rigid=5.0704A -> flex=4.9945A (ASN55 FLIPPED->NATIVE)
load ctrl_1HKA_apo__1HKA_apo_control_flex_complex.pdb, flex_ctrl_1HKA_apo
color salmon, flex_ctrl_1HKA_apo and resn HHS
show sticks, flex_ctrl_1HKA_apo and resn HHS
util.cnc flex_ctrl_1HKA_apo and resn HHS
show sticks, flex_ctrl_1HKA_apo and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_ctrl_1HKA_apo, flex_ctrl_1HKA_apo and resn HHS, flex_ctrl_1HKA_apo and resi 42+43+55+92+95, mode=2

# alphafold3: alphafold3_sel05_best_pocket_rmsd | rigid=4.3117A -> flex=0.8247A (ASN55 FLIPPED->NATIVE)
load alphafold3__alphafold3_sel05_best_pocket_rmsd_flex_complex.pdb, flex_alphafold3
color marine, flex_alphafold3 and resn HHS
show sticks, flex_alphafold3 and resn HHS
util.cnc flex_alphafold3 and resn HHS
show sticks, flex_alphafold3 and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_alphafold3, flex_alphafold3 and resn HHS, flex_alphafold3 and resi 42+43+55+92+95, mode=2

# bioemu2_static: bioemu2_static_sel04_best_pocket_rmsd | rigid=3.8275A -> flex=1.2236A (ASN55 FLIPPED->NATIVE)
load bioemu2_static__bioemu2_static_sel04_best_pocket_rmsd_flex_complex.pdb, flex_bioemu2_static
color tv_green, flex_bioemu2_static and resn HHS
show sticks, flex_bioemu2_static and resn HHS
util.cnc flex_bioemu2_static and resn HHS
show sticks, flex_bioemu2_static and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_bioemu2_static, flex_bioemu2_static and resn HHS, flex_bioemu2_static and resi 42+43+55+92+95, mode=2

# bioemu2: bioemu2_sel05_best_pocket_rmsd | rigid=4.3718A -> flex=4.0839A (ASN55 NATIVE->NATIVE)
load bioemu2__bioemu2_sel05_best_pocket_rmsd_flex_complex.pdb, flex_bioemu2
color orange, flex_bioemu2 and resn HHS
show sticks, flex_bioemu2 and resn HHS
util.cnc flex_bioemu2 and resn HHS
show sticks, flex_bioemu2 and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_bioemu2, flex_bioemu2 and resn HHS, flex_bioemu2 and resi 42+43+55+92+95, mode=2

# atmos: atmos_sel07_best_pocket_rmsd | rigid=4.7648A -> flex=1.3215A (ASN55 NATIVE->NATIVE)
load atmos__atmos_sel07_best_pocket_rmsd_flex_complex.pdb, flex_atmos
color magenta, flex_atmos and resn HHS
show sticks, flex_atmos and resn HHS
util.cnc flex_atmos and resn HHS
show sticks, flex_atmos and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_atmos, flex_atmos and resn HHS, flex_atmos and resi 42+43+55+92+95, mode=2

# af_cluster: af_cluster_sel06_best_pocket_rmsd | rigid=6.0422A -> flex=2.2257A (ASN55 FLIPPED->NATIVE)
load af_cluster__af_cluster_sel06_best_pocket_rmsd_flex_complex.pdb, flex_af_cluster
color slate, flex_af_cluster and resn HHS
show sticks, flex_af_cluster and resn HHS
util.cnc flex_af_cluster and resn HHS
show sticks, flex_af_cluster and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_af_cluster, flex_af_cluster and resn HHS, flex_af_cluster and resi 42+43+55+92+95, mode=2

# idpfold2: idpfold2_sel01_cluster_medoid_c1 | rigid=6.5173A -> flex=3.968A (ASN55 FLIPPED->FLIPPED)
load idpfold2__idpfold2_sel01_cluster_medoid_c1_flex_complex.pdb, flex_idpfold2
color forest, flex_idpfold2 and resn HHS
show sticks, flex_idpfold2 and resn HHS
util.cnc flex_idpfold2 and resn HHS
show sticks, flex_idpfold2 and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_idpfold2, flex_idpfold2 and resn HHS, flex_idpfold2 and resi 42+43+55+92+95, mode=2

# alphaflow: alphaflow_sel04_best_pocket_rmsd | rigid=9.237A -> flex=3.8893A (ASN55 FLIPPED->NATIVE)
load alphaflow__alphaflow_sel04_best_pocket_rmsd_flex_complex.pdb, flex_alphaflow
color sand, flex_alphaflow and resn HHS
show sticks, flex_alphaflow and resn HHS
util.cnc flex_alphaflow and resn HHS
show sticks, flex_alphaflow and resi 42+43+45+53+55+89+92+95+123
distance hbond_flex_alphaflow, flex_alphaflow and resn HHS, flex_alphaflow and resi 42+43+55+92+95, mode=2

hide lines
hide cartoon
show cartoon, ref_3IP0_prot
set cartoon_transparency, 0.55
disable flex_*
disable hbond_*
enable ref_3IP0_prot
enable ref_HHS_crystal
enable hbond_ref_3ip0
enable af3_sel05_preflex_prot
enable flex_alphafold3
enable hbond_flex_alphafold3
zoom ref_HHS_crystal, 8
center ref_HHS_crystal
