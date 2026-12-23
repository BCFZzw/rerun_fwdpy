import argparse
import sys 
sys.path.insert(1, '/home/alouette/projects/ctb-sgravel/alouette/Dz_sweep_final/simulation_review/src')
from moment_chr_pipeline import *
import os
import pandas as pd 
import numpy as np

parser = argparse.ArgumentParser(
                    prog='Dz_moment_chromosome_pipeline',
                    description='place_holder'
                   )
parser.add_argument('-c', '--chromosome', dest = "chr", help = "The chromosome to parse LD.", required = True)
parser.add_argument('-s', '--super_pop', dest = "super_pop", help = "Super population to sample.", required = False, default = None)
parser.add_argument('-p', '--pop', dest = "pop", help = "Population to sample.", required = False, default = None)
parser.add_argument('-j', '--jackknife', dest = "jackknife_pop", help = "Population to remove in jackknife resampling.", required = False, default = None)
parser.add_argument('-o', '--out', dest = "outfile", required = False, default = "sigDz")
args = parser.parse_args()

chromosome = args.chr
super_pop = args.super_pop
pop = args.pop
jackknife_pop = args.jackknife_pop
outfile = args.outfile
threshold = 1000
save_path = "/home/alouette/projects/ctb-sgravel/alouette/Dz_sweep_final/simulation_review/src/output_new"
zarr_master_path = "/home/alouette/projects/ctb-sgravel/data/30x1000G_biallelic_strict_masked/zarrFormat/"
zarr_path = os.path.join(zarr_master_path, chromosome)
panel_file = "/home/alouette/projects/ctb-sgravel/alouette/1000Genome/population_panel/integrated_call_samples_v3.20130502.2504.ALL.panel"
window_path = "/home/alouette/projects/ctb-sgravel/alouette/CAAPA2_data/scanning_windows_HapMapII"
window_df = pd.read_csv(os.path.join(window_path, chromosome + "_windows_0.04cM.bed"), sep = "\t" )
window_df = window_df[window_df.chr == chromosome].sort_values(by = ["chr", "window_start"]).reset_index(drop = True)
window_list = list(zip(window_df.window_start.tolist(), window_df.window_end.tolist()))


### for deCODE, there are windows that are too large to process, skip for now?

# large centromere region for decode
#if chromosome == "chr8":
#    window_list.remove((43739196, 46863989))
#if chromosome == "chr11":
#    window_list.remove((50681067, 56478947))



LD_filtered_dict = record_moments_LD(zarr_path, window_list, panel_file = panel_file, threshold = threshold, super_pop = super_pop, pop = pop)




np.save(os.path.join(save_path, ".".join((chromosome, outfile, "filtered.dict.npy"))), LD_filtered_dict, allow_pickle = True)
