reinitialize
load molecular_docking/receptors/prepared/MDH1_7RM9_Dimer_Final.pdbqt, receptor
load molecular_docking/structural_visualization/CHEMBL4096306_Top_Pose.pdbqt, ligand

hide everything
show cartoon, receptor
color gray70, receptor

show spheres, ligand
set sphere_scale, 0.30, ligand
color marine, ligand

select pocket, byres (receptor within 4.0 of ligand)
show sticks, pocket
color wheat, pocket

hide sticks, hydro
hide spheres, hydro

label pocket and name CA, "%s%s" % (resn,resi)

bg_color white
set label_color, black
set label_size, 14

orient ligand or pocket
zoom ligand or pocket, 5

set ray_opaque_background, on
ray 1600, 1200

png molecular_docking/structural_visualization/CHEMBL4096306_PyMOL.png, dpi=300
save molecular_docking/structural_visualization/CHEMBL4096306_Complex.pse
