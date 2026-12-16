#!/usr/bin/env python3

import os
from pathlib import Path
import pandas as pd
import subprocess



def get_pool_dicts(exp_design):
    
    """
    Get file2pool_dict indicating which input file belongs to which pool and
    pool2dim dict indicating which  pool belongs to which dimension
        


    Parameters
    ----------
    exp_design : str
       Name of file encoding experimental design. The experimental design file 
       should have columns, Filename, Poolname and Pooldimension.

    Returns
    -------
    file2pool_dict: dict
        indicating which input file belongs to which pool
    pool2dim_dict: dict
        indicating which  pool belongs to which dimension

    """
    
    exp_design_ = pd.read_csv(exp_design, index_col=0)

    file2pool_dict = {Path(i).stem.split(".")[0]:exp_design_.loc[i,"Poolname"] for i in exp_design_.index.unique()}
    
    exp_design_ = pd.read_csv(exp_design, index_col=2)

    pool2dim_dict = {i:exp_design_.loc[i,"Poolname"].unique().tolist() for i in exp_design_.index.unique()}

    return file2pool_dict, pool2dim_dict
    
def get_input_files(experiment):
    """
    
    
    Parameters
    ----------
    experiment : LibraryExperiment
        Object holding input parameters.

    Returns
    -------
    paths : list of strings
        paths of input files
    names : list of strings
        names of input files

    """    

    exp_design = pd.read_csv(experiment.exp_design)
    assert all(exp_design.columns == ["Filename", "Poolname", "Pooldimension"]), \
        "Please provide an experimental design file with columns: Filename, Poolname, Pooldimension"
    names = [Path(i).stem.split(".")[0] for i in exp_design["Filename"]]
    paths = [os.path.join(experiment.input_dir, i) for i in exp_design["Filename"]]
    #assert len(paths) != 0, "No input files found in " + str(experiment.input_dir)

    return paths, names




def set_up_tmpdir():
    """´
    Set up temp directory and clean up previous results.

    
    Returns
    -------
    None.

    """
    
    
    if not os.path.exists("temp"):
        os.makedirs("temp")
    


def run_tnseeker(input_dir,cores,map_quality,seq_quality,gb_ref,tn_seq,tn_mismatch,name,genome=None,input_dir_2=None):
    
    """
    Calls tnseeker to map transposon insertions to a genome, and annotates them.
    tnseeker writes its results to the directory ./name, which must not exist yet
    (otherwise tnseeker would write them to another directory).

    Returns
    -------
    str
        path of tnseeker's insertion table, ./name/all_insertions_name.csv
    """

    if None in (input_dir, gb_ref, tn_seq):
        raise ValueError("To run tnseeker, please provide --input_dir, --gb_ref and --tn_seq "
                         "(or the insertion table of an earlier run with --tnseeker_output_path)!")
    output_dir = os.path.join(os.getcwd(), str(name))
    if os.path.isdir(output_dir) and os.listdir(output_dir):
        raise FileExistsError(f"{output_dir} already exists. Please choose another --name, or provide "
                              f"its all_insertions_{name}.csv with --tnseeker_output_path!")

    command = ["tnseeker",
               "--no-essentiality",
               "-p", str(cores),
               "-n", str(name),
               "-r", str(input_dir),
               "-a", str(gb_ref),
               "-T", str(tn_seq),
               "--transposon-mismatches", str(tn_mismatch),
               "--min-phred", str(seq_quality),
               "--min-quality", str(map_quality),
               # buffer overflow = no intergenic regions: insertions outside genes get no gene name
               "--intergenic-margin", "100000"]
    if genome is not None:
        command += ["-g", str(genome)]
    if input_dir_2 is not None:
        command += ["-2", str(input_dir_2)]
    subprocess.run(command, check=True)

    tnseeker_output_path = os.path.join(output_dir, f"all_insertions_{name}.csv")
    if not os.path.isfile(tnseeker_output_path):
        raise FileNotFoundError(f"tnseeker did not write {tnseeker_output_path}")
    return tnseeker_output_path
