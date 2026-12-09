import pandas as pd

from sequana.modules_report.variant_calling import VariantCallingModule
from sequana.utils import config
from sequana.variants import VariantFile

from .. import test_dir


def test_variant_calling_module(tmpdir):
    directory = tmpdir.mkdir("test_variant_calling_module")
    config.output_dir = str(directory)
    config.sample_name = "JB409847"
    VariantCallingModule(f"{test_dir}/data/csv/JB409847.vc.csv")


def _report(tmpdir, vcf, **kwargs):
    directory = tmpdir.mkdir("report")
    config.output_dir = str(directory)
    filtered = VariantFile(f"{test_dir}/data/vcf/{vcf}").filter_vcf()
    VariantCallingModule(filtered, **kwargs)
    with open(directory / "variant_calling.html") as fin:
        return directory, fin.read()


def test_variant_calling_module_plots(tmpdir):
    _, html = _report(tmpdir, "JB409847.vcf")
    assert "Number of variants per type" in html
    assert "Variants along the genome" in html
    assert "Variants per kb" in html
    assert "Ts/Tv" in html
    assert "Variant Type Distribution" not in html  # former pie chart


def test_variant_calling_module_joint(tmpdir):
    _, html = _report(tmpdir, "joint_calling.vcf")
    assert "Variants along the genome" in html
    assert "Variants per kb" in html


def test_variant_calling_module_empty(tmpdir):
    _report(tmpdir, "empty.vcf")


def test_variant_calling_module_vcf_link(tmpdir):
    vcf_file = str(tmpdir / "report" / "filtered" / "sample.filter.vcf")
    _, html = _report(tmpdir, "JB409847.vcf", vcf_file=vcf_file)
    assert 'href="filtered/sample.filter.vcf"' in html
    assert "temp.filter.vcf" not in html


def test_transitions_transversions():
    df = pd.DataFrame(
        {
            "chr": ["a"] * 4,
            "reference": ["A", "C", "A", "AT"],
            "alternative": ["G", "T;A", "C", "GC"],
            "type": ["snp", "snp;snp", "snp", "mnp"],
        }
    )
    table = VariantCallingModule.get_rates(df, {"a": 2000, "b": 1000}).set_index("contig")
    # A>G and C>T are transitions, C>A and A>C are transversions
    assert table.loc["a", "Ts/Tv"] == "1.00"
    assert table.loc["a", "Variants per kb"] == 2.0
    assert table.loc["b", "variants"] == 0
    assert table.loc["total", "variants"] == 4


def test_variant_calling_module_annotation_plots(tmpdir):
    _, html = _report(tmpdir, "test_vcf_snpeff.vcf")
    assert "Variants per gene" in html
    assert "Amino acid changes" in html


def test_variant_calling_module_no_annotation(tmpdir):
    _, html = _report(tmpdir, "JB409847.vcf")
    assert "Variants per gene" not in html
    assert "Amino acid changes" not in html


def test_gene_counts():
    df = pd.DataFrame({"gene_name": ["a", "b", "b", "", None, "c", "b", "c"]})
    counts = VariantCallingModule.get_gene_counts(df, top=2)
    assert counts.to_dict() == {"b": 3, "c": 2}


def test_amino_acid_changes():
    effects = ["Phe75Ser", "Phe80Ser", "Ser223Ser", "Gln10*", "Gln12Ter", "Lys5fs", "Met1?", "", None]
    matrix = VariantCallingModule.get_amino_acid_changes(pd.DataFrame({"prot_effect": effects}))
    assert matrix.loc["Phe", "Ser"] == 2
    assert matrix.loc["Ser", "Ser"] == 1
    assert matrix.loc["Gln", "*"] == 2
    # frameshifts, unknown effects and missing values are not substitutions
    assert matrix.values.sum() == 5
