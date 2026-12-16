import pytest
from arraylib.libraryexperiment import LibraryExperiment
import os
import shutil


def get_experiment(ddir, tmp_path, use_barcodes=True):
    # exp_design.csv: test.fastq (pool A) and test2.fastq (pool B), here an empty file
    input_dir = os.path.join(str(tmp_path), "input")
    os.makedirs(input_dir)
    shutil.copy(os.path.join(str(ddir), "test.fastq"), input_dir)
    open(os.path.join(input_dir, "test2.fastq"), "w").close()
    return LibraryExperiment(1,30,10,os.path.join(str(ddir),"gb_ref/"), os.path.join(str(ddir),"bowtie_ref/UTI89"),
                             "AGATGTGTATAAGAGACAG", 1, input_dir, os.path.join(str(ddir),"exp_design.csv"),
                             use_barcodes, "CGAGGTCTCT", "CGTACGCTGC", filter_thr = 0.05,
                             global_filter_thr = 5, min_counts=5)


def test_get_genomic_seq(ddir, tmp_path, monkeypatch):
    experiment = get_experiment(ddir, tmp_path)
    truecontents = open(os.path.join(str(ddir),"trimmed_expected.fastq")).read()
    monkeypatch.chdir(tmp_path)

    experiment.get_genomic_seq()

    contents = open(os.path.join("temp","trimmed_sequences.fastq")).read()
    assert contents == truecontents


def test_get_genomic_seq_without_barcodes(ddir, tmp_path, monkeypatch):
    experiment = get_experiment(ddir, tmp_path, use_barcodes=False)
    # the same reads, without the barcode in the read name
    truecontents = open(os.path.join(str(ddir),"trimmed_expected.fastq")).read().replace(":BC:ACAGTCTCTCTTCCTTTTTT", "")
    monkeypatch.chdir(tmp_path)

    experiment.get_genomic_seq()

    contents = open(os.path.join("temp","trimmed_sequences.fastq")).read()
    assert contents == truecontents


def test_get_genomic_seq_barcode_only(ddir, tmp_path, monkeypatch):
    experiment = get_experiment(ddir, tmp_path)
    monkeypatch.chdir(tmp_path)

    experiment.get_genomic_seq(barcode_only=True)

    contents = open(os.path.join("temp","alignment_result.csv")).read()
    # the 7 reads of test.fastq hold the same barcode
    assert contents == "test,A,0,nan,ACAGTCTCTCTTCCTTTTTT,nan\n" * 7
