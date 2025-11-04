"""
renum_heat_maps.py

Changes heat map residues 1-144 to 403-546
"""
import glob

def renum_resids(infile, outfile, offset):
    with open(infile, "r") as fin:
        with open(outfile, "w") as fout:
            for line in fin:
                if line.startswith("alter"):
                    line_list = line.split(" ")
                    old_idx = int(line_list[2])
                    new_idx = old_idx + offset
                    line_list[2] = str(new_idx)
                    for entry in line_list:
                        fout.write(entry + " ")
                else:
                    fout.write(line)
                    

#pml_files = []
#for file in glob.glob("*.pml"):
#    pml_files.append(file)
#for file in pml_files:
#    print(file)
#    print(file[:-4])
#    #renum_resids(file, file[:-4] + "_renum.pml", 402)
#    renum_resids(file, file[:-4] + ".pml", 402)

renum_resids("2V1A_FMN/water_struct/residues/150_170_Deg_heat_map.pml","2V1A_FMN/water_struct/residues/150_170_Deg_heat_map_renum.pml", 402)