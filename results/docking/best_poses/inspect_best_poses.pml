# PyMOL inspection script for Stage 4 AutoDock Vina best poses vs 3IP0 crystal ground truth
reinitialize
bg_color white
load ../../../data/raw/3IP0_protein_clean.pdb, ref_3IP0_prot
load ../../../data/raw/HHS_crystal.pdb, ref_HHS_crystal
color gray80, ref_3IP0_prot
color yellow, ref_HHS_crystal
show sticks, ref_HHS_crystal
util.cnc ref_HHS_crystal
select pocket_motif_ref, ref_3IP0_prot and resi 8+42+43+44+45+46+53+55+89+92+95+97+121+123
show sticks, pocket_motif_ref
distance hbond_ref_3ip0, ref_HHS_crystal, ref_3IP0_prot and resi 42+43+55+92+95, mode=2

# ctrl_3IP0_holo: 3IP0_holo_control | aff=-8.197 kcal/mol | rmsd=0.5988 A
load ctrl_3IP0_holo__3IP0_holo_control_complex.pdb, pose_ctrl_3IP0_holo
color cyan, pose_ctrl_3IP0_holo and resn HHS
show sticks, pose_ctrl_3IP0_holo and resn HHS
util.cnc pose_ctrl_3IP0_holo and resn HHS
show sticks, pose_ctrl_3IP0_holo and resi 42+43+45+53+55+89+92+95+123
distance hbond_ctrl_3IP0_holo, pose_ctrl_3IP0_holo and resn HHS, pose_ctrl_3IP0_holo and resi 42+43+55+92+95, mode=2

# ctrl_1HKA_apo: 1HKA_apo_control | aff=-6.11 kcal/mol | rmsd=5.0704 A
load ctrl_1HKA_apo__1HKA_apo_control_complex.pdb, pose_ctrl_1HKA_apo
color salmon, pose_ctrl_1HKA_apo and resn HHS
show sticks, pose_ctrl_1HKA_apo and resn HHS
util.cnc pose_ctrl_1HKA_apo and resn HHS
show sticks, pose_ctrl_1HKA_apo and resi 42+43+45+53+55+89+92+95+123
distance hbond_ctrl_1HKA_apo, pose_ctrl_1HKA_apo and resn HHS, pose_ctrl_1HKA_apo and resi 42+43+55+92+95, mode=2

# alphafold3: alphafold3_sel06_best_pocket_rmsd | aff=-7.551 kcal/mol | rmsd=4.0048 A
load alphafold3__alphafold3_sel06_best_pocket_rmsd_complex.pdb, pose_alphafold3
color marine, pose_alphafold3 and resn HHS
show sticks, pose_alphafold3 and resn HHS
util.cnc pose_alphafold3 and resn HHS
show sticks, pose_alphafold3 and resi 42+43+45+53+55+89+92+95+123
distance hbond_alphafold3, pose_alphafold3 and resn HHS, pose_alphafold3 and resi 42+43+55+92+95, mode=2

# bioemu2_static: bioemu2_static_sel09_max_fpocket_vol | aff=-7.557 kcal/mol | rmsd=1.5943 A
load bioemu2_static__bioemu2_static_sel09_max_fpocket_vol_complex.pdb, pose_bioemu2_static
color tv_green, pose_bioemu2_static and resn HHS
show sticks, pose_bioemu2_static and resn HHS
util.cnc pose_bioemu2_static and resn HHS
show sticks, pose_bioemu2_static and resi 42+43+45+53+55+89+92+95+123
distance hbond_bioemu2_static, pose_bioemu2_static and resn HHS, pose_bioemu2_static and resi 42+43+55+92+95, mode=2

# bioemu2: bioemu2_sel06_best_pocket_rmsd | aff=-7.448 kcal/mol | rmsd=3.6671 A
load bioemu2__bioemu2_sel06_best_pocket_rmsd_complex.pdb, pose_bioemu2
color orange, pose_bioemu2 and resn HHS
show sticks, pose_bioemu2 and resn HHS
util.cnc pose_bioemu2 and resn HHS
show sticks, pose_bioemu2 and resi 42+43+45+53+55+89+92+95+123
distance hbond_bioemu2, pose_bioemu2 and resn HHS, pose_bioemu2 and resi 42+43+55+92+95, mode=2

# atmos: atmos_sel05_best_pocket_rmsd | aff=-7.265 kcal/mol | rmsd=4.0769 A
load atmos__atmos_sel05_best_pocket_rmsd_complex.pdb, pose_atmos
color magenta, pose_atmos and resn HHS
show sticks, pose_atmos and resn HHS
util.cnc pose_atmos and resn HHS
show sticks, pose_atmos and resi 42+43+45+53+55+89+92+95+123
distance hbond_atmos, pose_atmos and resn HHS, pose_atmos and resi 42+43+55+92+95, mode=2

# af_cluster: af_cluster_sel04_best_pocket_rmsd | aff=-7.686 kcal/mol | rmsd=3.5658 A
load af_cluster__af_cluster_sel04_best_pocket_rmsd_complex.pdb, pose_af_cluster
color slate, pose_af_cluster and resn HHS
show sticks, pose_af_cluster and resn HHS
util.cnc pose_af_cluster and resn HHS
show sticks, pose_af_cluster and resi 42+43+45+53+55+89+92+95+123
distance hbond_af_cluster, pose_af_cluster and resn HHS, pose_af_cluster and resi 42+43+55+92+95, mode=2

# idpfold2: idpfold2_sel04_best_pocket_rmsd | aff=-6.519 kcal/mol | rmsd=3.9431 A
load idpfold2__idpfold2_sel04_best_pocket_rmsd_complex.pdb, pose_idpfold2
color forest, pose_idpfold2 and resn HHS
show sticks, pose_idpfold2 and resn HHS
util.cnc pose_idpfold2 and resn HHS
show sticks, pose_idpfold2 and resi 42+43+45+53+55+89+92+95+123
distance hbond_idpfold2, pose_idpfold2 and resn HHS, pose_idpfold2 and resi 42+43+55+92+95, mode=2

# alphaflow: alphaflow_sel05_best_pocket_rmsd | aff=-6.417 kcal/mol | rmsd=1.2104 A
load alphaflow__alphaflow_sel05_best_pocket_rmsd_complex.pdb, pose_alphaflow
color sand, pose_alphaflow and resn HHS
show sticks, pose_alphaflow and resn HHS
util.cnc pose_alphaflow and resn HHS
show sticks, pose_alphaflow and resi 42+43+45+53+55+89+92+95+123
distance hbond_alphaflow, pose_alphaflow and resn HHS, pose_alphaflow and resi 42+43+55+92+95, mode=2

hide lines
hide cartoon
show cartoon, ref_3IP0_prot
set cartoon_transparency, 0.55
disable pose_*
disable hbond_*
enable ref_3IP0_prot
enable ref_HHS_crystal
enable hbond_ref_3ip0
enable pose_ctrl_3IP0_holo
enable hbond_ctrl_3IP0_holo
enable pose_bioemu2_static
enable hbond_bioemu2_static
zoom ref_HHS_crystal, 8
center ref_HHS_crystal
