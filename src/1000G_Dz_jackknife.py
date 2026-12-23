import argparse
import sys 
sys.path.insert(1, '/home/alouette/projects/ctb-sgravel/alouette/Dz_sweep_final/simulation_review/src')
from moment_chr_pipeline import *
import os
import pandas as pd 
import numpy as np

parser = argparse.ArgumentParser(
                    prog='Dz_moment_jackknife_pipeline',
                    description='place_holder'
                   )
parser.add_argument('-c', '--chromosome', dest = "chr", help = "The chromosome to parse LD.", required = True)
parser.add_argument('-s', '--super_pop', dest = "super_pop", help = "Super population to sample.", required = False, default = None)
parser.add_argument('-p', '--pop', dest = "pop", help = "Population to sample.", required = False, default = None)
parser.add_argument('-j', '--jackknife_pop', dest = "jackknife_pop", help = "Population to jackknife.", required = False, default = None)
args = parser.parse_args()

chromosome = args.chr
super_pop = args.super_pop
pop = args.pop
jackknife_pop = args.jackknife_pop
threshold = 1000
save_path = "/home/alouette/projects/ctb-sgravel/alouette/Dz_sweep_final/simulation_review/src/jackknife_output_deCODE"
zarr_master_path = "/home/alouette/projects/ctb-sgravel/data/30x1000G_biallelic_strict_masked/zarrFormat/"
zarr_path = os.path.join(zarr_master_path, chromosome)
panel_file = "/home/alouette/projects/ctb-sgravel/alouette/1000Genome/population_panel/integrated_call_samples_v3.20130502.2504.ALL.panel"
window_path = "/home/alouette/projects/ctb-sgravel/alouette/CAAPA2_data/scanning_windows_deCODE"
window_df = pd.read_csv(os.path.join(window_path, chromosome + "_windows_0.04cM.bed"), sep = "\t" )
window_df = window_df[window_df.chr == chromosome].sort_values(by = ["chr", "window_start"]).reset_index(drop = True)
window_list = list(zip(window_df.window_start.tolist(), window_df.window_end.tolist()))

# large centromere region
if chromosome == "chr8":
    window_list.remove((43739196, 46863989))
if chromosome == "chr11":
    window_list.remove((50681067, 56478947))

n_windows = len(window_list)
D2_list = initialize_list(n_windows, float)
Dz_list = initialize_list(n_windows, float)
D_list = initialize_list(n_windows, float)
pi2_list = initialize_list(n_windows, float)
#pi_list = initialize_list(n_windows, float)
pair_count_list = initialize_list(n_windows, int)


for i in range(n_windows): 
    pos_start = window_list[i][0]
    pos_end = window_list[i][1]
    D2_pw, Dz_pw, pi2_pw, D_pw = window_LD_stats(zarr_path, pos_start = pos_start, pos_end = pos_end, panel_file = panel_file, super_pop = super_pop, jackknife_pop = jackknife_pop, distance_constrained = threshold)
    for arr, stats in zip([D2_list, Dz_list, D_list, pi2_list], [D2_pw, Dz_pw, D_pw, pi2_pw]):
        arr[i] = np.sum(stats)
    if D2_pw is None:
        pair_count_list[i] = 0
    else:
        pair_count_list[i] = len(D2_pw)


LD_dict = {"D2_pw": D2_list, "Dz_pw": Dz_list, "D_pw": D_list, "pi2_pw": pi2_list, "pair_count": pair_count_list, "windows": window_list, "params": {"chr": chromosome, "super_pop": (super_pop or "ALL"), "pop": (pop or "NA"), "jackknife_pop": (jackknife_pop or "NA")}}

np.save(os.path.join(save_path, ".".join((chromosome, super_pop, "jackknife", jackknife_pop, "filtered.dict.npy"))), LD_dict, allow_pickle = True)
