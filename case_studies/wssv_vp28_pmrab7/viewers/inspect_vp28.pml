# WSSV VP28 trimer — one-click PyMOL view
# From this directory:
#   pymol inspect_vp28.pml
#
# enable cluspro_g113
# enable cluspro_k131
# enable hdock_model1
# enable egcg_loop

load ../structures/vp28_trimer_ABC_clean.pdb, vp28
load ../structures/cluspro_balanced_rank0_G113_Q114.pdb, cluspro_g113
load ../structures/cluspro_electrostatic_rank00_K131_D164.pdb, cluspro_k131
load ../structures/hdock_model1.pdb, hdock_model1
load ../structures/ligands/patch_A_loop127_egcg_out.pdbqt, egcg_loop
load ../structures/ligands/patch_A_loop127_kaempferol_out.pdbqt, kaempferol_loop
load ../structures/ligands/patch_A_loop127_rutin_out.pdbqt, rutin_loop
load ../structures/ligands/patch_B_DEDE_rutin_out.pdbqt, rutin_dede
load ../structures/ligands/patch_B_DEDE_egcg_out.pdbqt, egcg_dede

hide everything
show cartoon, vp28
color gray80, vp28

select mab_c33, vp28 and chain A+B+C and resi 98-105
select v4_consensus, vp28 and chain A+B+C and resi 105+145
select v2_outer, vp28 and chain A+B+C and resi 113+127+129+131+164+166+167+170
select cavity, vp28 and chain A+B+C and resi 139+154+156
select glue_i44, vp28 and chain A+B+C and resi 44

color skyblue, mab_c33
color marine, v4_consensus
color orange, v2_outer
color tv_red, cavity
color violet, glue_i44
show sticks, mab_c33 or v4_consensus or v2_outer or cavity or glue_i44

disable cluspro_g113
disable cluspro_k131
disable hdock_model1
disable egcg_loop
disable kaempferol_loop
disable rutin_loop
disable rutin_dede
disable egcg_dede

zoom vp28
orient vp28
bg_color white
set cartoon_transparency, 0.15
