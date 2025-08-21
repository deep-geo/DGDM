print ">>> PYMOL START"
bg_color white
set ray_opaque_background, on

# Load structures
load /root/autodl-tmp/dgm_drug/data/protein/target_nowat.pdb, prot
load /root/autodl-tmp/dgm_drug/runs/R1_dock/ASPIRIN_mut2_out_1.pdb, lig

# Sanity prints
print "Objects:", cmd.get_object_list()
print "prot atoms:", cmd.count_atoms("prot")
print "lig  atoms:", cmd.count_atoms("lig")

# Style
as cartoon, prot
color teal, prot
set cartoon_transparency, 0.15, prot
hide everything, lig
as sticks, lig
util.cbag lig
set stick_radius, 0.18, lig

# View & write
zoom lig, 12
ray 1400,1000
png /root/autodl-tmp/dgm_drug/results/figure_pose_r1.png, 1400, 1000, 300, 1
print ">>> PNG WRITTEN"
quit
