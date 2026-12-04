import pytest
from arraylib.libraryexperiment import LibraryExperiment
import os
import shutil
from arraylib.alignment import  parse_bowtie2_output
from arraylib.config import set_up_tmpdir


def test_parse_bowtie2_output(ddir,cdir):
    experiment = LibraryExperiment(8,30,10,os.path.join(str(ddir),"gb_ref/"), 
                                   os.path.join(str(ddir),"bowtie_ref/UTI89"), 
                                    "AGATGTGTATAAGAGACAG", 1, str(ddir), 
                                    os.path.join(str(ddir),"exp_design.csv"),
                                    True, "CGAGGTCTCT", "CGTACGCTGC", filter_thr=0.05, 
                                    global_filter_thr = 5, min_counts=5)
    truecontents = open(os.path.join(ddir,"alignment_result_expected.csv")).read()
    experiment.alignment = os.path.join(ddir, "test_alignment.sam")
    set_up_tmpdir()


    parse_bowtie2_output(experiment)

    contents = open(os.path.join("temp","alignment_result.csv")).read()
 
    os.remove(os.path.join("temp","alignment_result.csv"))
    assert contents == truecontents


def test_parse_bowtie2_output_none_accepted(ddir, tmp_path, monkeypatch):
    # no read of test_alignment.sam reaches a mapping quality of 50
    experiment = LibraryExperiment(8,50,10,os.path.join(str(ddir),"gb_ref/"),
                                   os.path.join(str(ddir),"bowtie_ref/UTI89"),
                                    "AGATGTGTATAAGAGACAG", 1, str(ddir),
                                    os.path.join(str(ddir),"exp_design.csv"),
                                    True, "CGAGGTCTCT", "CGTACGCTGC", filter_thr=0.05,
                                    global_filter_thr = 5, min_counts=5)
    experiment.alignment = os.path.join(ddir, "test_alignment.sam")
    monkeypatch.chdir(tmp_path)
    set_up_tmpdir()

    with pytest.raises(RuntimeError, match="none passed"):
        parse_bowtie2_output(experiment)


@pytest.mark.skipif(shutil.which("bowtie2") is None, reason="needs bowtie2")
def test_paired_end(ddir, tmp_path, monkeypatch):
    # paired-end reads give the same insertions as their read 1 alone
    paired = os.path.join(str(ddir), "paired")
    results = []
    for input_dir_2 in (None, os.path.join(paired, "reads_2")):
        experiment = LibraryExperiment(1,30,10,os.path.join(str(ddir),"gb_ref/"),
                                       os.path.join(str(ddir),"bowtie_ref/UTI89"),
                                       "AGATGTGTATAAGAGACAG", 1, os.path.join(paired, "reads_1"),
                                       os.path.join(paired, "exp_design.csv"),
                                       True, "CGAGGTCTCT", "CGTACGCTGC", filter_thr=0.05,
                                       global_filter_thr = 5, min_counts=5, input_dir_2=input_dir_2)
        monkeypatch.chdir(tmp_path)
        experiment.get_genomic_seq()
        experiment.align_genomic_seq()
        results.append(sorted(open(os.path.join("temp","alignment_result.csv")).read().splitlines()))

    single_end, paired_end = results
    assert len(single_end) == 40
    assert paired_end == single_end
