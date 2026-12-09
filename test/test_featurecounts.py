import glob
import os

import sequana.featurecounts as fc

from . import test_dir

test_dir = f"{test_dir}/data"

RNASEQ_DIR_0 = f"{test_dir}/featurecounts/rnaseq_0"
RNASEQ_DIR_1 = f"{test_dir}/featurecounts/rnaseq_1"
RNASEQ_DIR_2 = f"{test_dir}/featurecounts/rnaseq_2"
RNASEQ_DIR_undef = f"{test_dir}/featurecounts/rnaseq_undef"
RNASEQ_DIR_noconsensus = f"{test_dir}/featurecounts/rnaseq_noconsensus"
RNASEQ_DIR = f"{test_dir}/featurecounts/featurecounts_ex1"
RNASEQ_NEW_1 = f"{test_dir}/featurecounts/new_rnaseq_output"


def test_file():
    RNASEQ_DIR_0 = f"{test_dir}/featurecounts/rnaseq_0"
    assert os.path.isdir(RNASEQ_DIR_0)
    assert os.path.isdir(RNASEQ_DIR_0 + "/sample1")
    assert os.path.isdir(RNASEQ_DIR_0 + "/sample1/feature_counts_0")
    print(glob.glob(RNASEQ_DIR_0 + "/sample1/feature_counts_0/*"))


def test_featurecounts():
    print(fc.get_most_probable_strand_consensus(RNASEQ_DIR_0, tolerance=0.1))

    assert fc.get_most_probable_strand_consensus(RNASEQ_DIR_0, tolerance=0.1)[0] == 0
    assert fc.get_most_probable_strand_consensus(RNASEQ_DIR_1, tolerance=0.1)[0] == 1
    assert fc.get_most_probable_strand_consensus(RNASEQ_DIR_2, tolerance=0.1)[0] == 2
    assert fc.get_most_probable_strand_consensus(RNASEQ_NEW_1, tolerance=0.1)[0] == 1

    assert fc.get_most_probable_strand_consensus(RNASEQ_DIR_undef, tolerance=0.1)[0] == -1


def test_multi_feature_counts():
    ff = fc.MultiFeatureCount(RNASEQ_DIR_0, 0.15)
    ff.plot_strandness()


def test_feature_counts():
    fc1 = fc.FeatureCount(RNASEQ_DIR + "/all_features.out")
    fc2 = fc.FeatureCount(glob.glob(RNASEQ_DIR + "/*feature.out"))

    # we sort index to avoid error in python 3.6 travis
    assert all(fc1.df[fc1.df.columns] == fc2.df[fc1.df.columns])
    assert all(fc1.rnadiff_df[fc1.rnadiff_df.columns] == fc2.rnadiff_df[fc1.rnadiff_df.columns])

    fc1._get_design_df()


def test_featurecountmerger(tmpdir):
    from sequana.featurecounts import FeatureCountMerger

    outfile = tmpdir.join("all_features.out")
    fc = FeatureCountMerger(pattern=f"{test_dir}/featurecounts/featurecounts_ex1/WT__*out")
    fc.to_tsv(output_filename=outfile)


# https://github.com/sequana/sequana/issues/925
def _write_featurecounts(filename, sample, counts):
    with open(filename, "w") as fout:
        fout.write("# Program:featureCounts\n")
        fout.write(f"Geneid\tChr\tStart\tEnd\tStrand\tLength\t{sample}\n")
        for i, count in enumerate(counts):
            fout.write(f"gene{i}\tchr1\t{i * 100 + 1}\t{i * 100 + 50}\t+\t50\t{count}\n")


def _merge(tmpdir, counts_a, counts_b, **kwargs):
    from sequana.featurecounts import FeatureCountMerger

    _write_featurecounts(tmpdir.join("a.out"), "A", counts_a)
    _write_featurecounts(tmpdir.join("b.out"), "B", counts_b)
    fc = FeatureCountMerger(fof=[str(tmpdir.join("a.out")), str(tmpdir.join("b.out"))])
    outfile = tmpdir.join("all_features.out")
    fc.to_tsv(output_filename=str(outfile), **kwargs)
    return outfile.read().splitlines()


def test_featurecountmerger_fractional_counts_are_rounded(tmpdir):
    # --fraction makes pandas read the whole column as float
    lines = _merge(tmpdir, ["8124", "379.50", "0.25"], ["4585", "141.50", "2.75"])
    assert lines[1].split("\t")[-2:] == ["8124", "4585"]
    # halves are rounded up
    assert lines[2].split("\t")[-2:] == ["380", "142"]
    assert lines[3].split("\t")[-2:] == ["0", "3"]
    # annotation columns are untouched
    assert lines[2].split("\t")[:6] == ["gene1", "chr1", "101", "150", "+", "50"]


def test_featurecountmerger_integer_counts_unchanged(tmpdir):
    lines = _merge(tmpdir, ["10", "20"], ["30", "40"])
    assert lines[1].split("\t")[-2:] == ["10", "30"]


def test_featurecountmerger_keep_fractional_counts(tmpdir):
    lines = _merge(tmpdir, ["8124", "379.50"], ["4585", "141.50"], round_counts=False)
    assert lines[2].split("\t")[-2:] == ["379.5", "141.5"]
