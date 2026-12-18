import os

import numpy as np
import pandas as pd
import pytest

from arraylib.libraryexperiment import LibraryExperiment

POOLS = {"R1": "row", "R2": "row", "C1": "col", "C2": "col"}

# raw reads per barcode and pool
#   STRONG1 / STRONG2: signal in one row and one column pool, plus a little
#                      noise that passes the global filter but not the local one
#   WEAK:              passes --min_counts (8 reads) but every CPM value is
#                      below the global threshold, so it is removed entirely
READS = {
    "AAAACCCCGGGGTTTTAAAA": {"R1": 50, "C1": 50, "R2": 5},
    "CCCCGGGGTTTTAAAACCCC": {"R2": 50, "C2": 50, "R1": 4},
    "GGGGTTTTAAAACCCCGGGG": {"R1": 2, "R2": 2, "C1": 2, "C2": 2},
}
STRONG = ["AAAACCCCGGGGTTTTAAAA", "CCCCGGGGTTTTAAAACCCC"]
WEAK = "GGGGTTTTAAAACCCCGGGG"

MIN_COUNTS = 5
GLOBAL_THR = 50000  # CPM; WEAK is ~35,000 CPM in every pool
LOCAL_THR = 0.5     # noise is ~0.1 of each strong barcode's max


def write_alignment_result(barcode_only):
    """Write temp/alignment_result.csv, one line per read, as the pipeline does."""
    os.makedirs("temp")
    with open(os.path.join("temp", "alignment_result.csv"), "w") as out:
        for i, (barcode, pools) in enumerate(READS.items()):
            for pool, n in pools.items():
                if barcode_only:
                    line = f"{pool}.fastq,{pool},0,nan,{barcode},nan\n"
                else:
                    # each barcode is its own mutant at a different coordinate
                    line = f"read,{pool},{100 * (i + 1)},+,{barcode},NC_007946.1\n"
                out.write(line * n)


def expected_filtered():
    """CPM per pool, then the global filter, then the local filter."""
    raw = pd.DataFrame(READS).T.fillna(0)[sorted(POOLS)]
    cpm = raw / raw.sum(axis=0) * 1e6
    cpm[cpm < GLOBAL_THR] = 0
    cpm = cpm[(cpm > 0).any(axis=1)]
    cpm[cpm.div(cpm.max(axis=1), axis=0) < LOCAL_THR] = 0
    return raw, cpm


@pytest.mark.parametrize("barcode_only", [True, False], ids=["barcode_only", "genome"])
def test_write_count_matrix_outputs(tmp_path, monkeypatch, barcode_only):
    design = tmp_path / "design.csv"
    pd.DataFrame({"Filename": [f"{p}.fastq" for p in POOLS],
                  "Poolname": list(POOLS),
                  "Pooldimension": list(POOLS.values())}).to_csv(design, index=False)
    monkeypatch.chdir(tmp_path)
    write_alignment_result(barcode_only)

    experiment = LibraryExperiment(1, 30, 10, None, None, None, 1, str(tmp_path), str(design),
                                   True, "CGAGGTCTCT", "CGTACGCTGC", filter_thr=LOCAL_THR,
                                   global_filter_thr=GLOBAL_THR, min_counts=MIN_COUNTS)
    experiment.write_count_matrix(barcode_only=barcode_only)

    raw, cpm = expected_filtered()
    pools = sorted(POOLS)

    # count_matrix.csv keeps raw counts for every barcode, including WEAK
    count_mat = pd.read_csv("count_matrix.csv").set_index("Barcode")[pools]
    assert sorted(count_mat.index) == sorted(READS)
    pd.testing.assert_frame_equal(count_mat.loc[raw.index], raw.astype(int),
                                  check_names=False)

    # filtered_count_matrix.csv: WEAK removed by the global filter, the noise
    # removed by the local filter, the surviving values are CPM
    filtered = pd.read_csv("filtered_count_matrix.csv").set_index("Barcode")[pools]
    assert sorted(filtered.index) == sorted(STRONG)
    assert WEAK not in filtered.index
    pd.testing.assert_frame_equal(filtered.loc[cpm.index], cpm, check_names=False)
    assert filtered.loc["AAAACCCCGGGGTTTTAAAA", "R2"] == 0
    assert filtered.loc["CCCCGGGGTTTTAAAACCCC", "R1"] == 0
    assert (np.count_nonzero(filtered.values, axis=1) == 2).all()

    # the written file is the matrix deconvolution uses
    assert sorted(experiment.filtered_count_mat["Barcode"]) == sorted(STRONG)
