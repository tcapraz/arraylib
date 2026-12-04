#!/usr/bin/env python3

import subprocess
import os
from importlib.metadata import version
from tnseeker.extras.helper_functions import bowtie2parser

from arraylib.io import txt_writer


def parse_bowtie2_output(experiment):
    """
    Parse output of bowtie2 and write to alignment_result.csv in 
    temp directory. Read names are those written by tnseeker's trim_reads:
    <read name>:POOL:<pool>, followed by :BC:<barcode> when a barcode was found.

    Parameters
    ----------
    experiment : LibraryExperiment
        Object holding input parameters.

    Returns
    -------
    None.

    Raises
    ------
    RuntimeError
        Reads aligned, but none of them passed tnseeker's filters.

    """
    out=[]
    aligned, accepted = 0, 0
    outfile = os.path.join("temp", "alignment_result.csv")
    align_res = experiment.alignment
    with open(align_res) as current:
        for line in current:
            line = line.split('\t')
            sam_output = bowtie2parser(line, experiment.map_quality, paired_end=experiment.paired_end)
            if "aligned_reads" in sam_output:
                aligned += 1

            if "aligned_valid_reads" in sam_output:
                name, _, barcode = line[0].partition(":BC:")
                read_id, _, pool = name.rpartition(":POOL:")
                out.append(f"{read_id},{pool},{sam_output['local']},{sam_output['orientation']},{barcode},{sam_output['contig']}\n")
                accepted += 1

            if len(out)>500000:
                txt_writer(outfile, out)
                out=[]
                        
    txt_writer(outfile, out)

    if aligned and not accepted:
        raise RuntimeError(f"{aligned} reads aligned in {align_res}, but none passed the filters of "
                           f"tnseeker {version('tnseeker')} (mapping quality >= {experiment.map_quality}, "
                           "a single possible location).")


def run_bowtie2(experiment):
    """
    Calls bowtie2 alignment from subprocess and runs alignment on 
    trimmed_sequences.fastq (and trimmed_sequences_2.fastq, the mates of
    paired-end reads). Bowtie2 writes alignments to temp/aligment.sam.

    Parameters
    ----------
    experiment : LibraryExperiment
        Object holding input parameters.


    -------
    None.

    """

    out = experiment.alignment
    seq = os.path.join("temp", "trimmed_sequences.fastq")
    reads = [seq]
    if experiment.paired_end:
        reads = ['-1', seq, '-2', os.path.join("temp", "trimmed_sequences_2.fastq")]
    subprocess.call(['bowtie2', 
                     '-x', 
                     experiment.bowtie_ref, 
                     '-q', 
                     *reads,
                     "--end-to-end", 
                     "-S", out,
                     '--no-unal',
                     '--threads', 
                     str(experiment.cores)])

