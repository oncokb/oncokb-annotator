import csv
import subprocess
import sys
from pathlib import Path

import pytest

import AnnotatorCore as core


def summarize(tmp_path, columns, rows):
    annotated = tmp_path / "annotated.tsv"
    clinical = tmp_path / "clinical.tsv"
    output = tmp_path / "summary.tsv"
    clinical.write_text("SAMPLE_ID\ns\n")
    with annotated.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["SAMPLE_ID"] + columns + ["ONCOGENIC", "LEVEL_1", "LEVEL_R1"])
        for row in rows:
            writer.writerow(["s"] + row + ["Oncogenic", "A", "B"])
    core.process_clinical_data([str(annotated)], str(clinical), str(output))
    with output.open() as stream:
        return next(csv.DictReader(stream, delimiter="\t"))


@pytest.mark.parametrize("original,values", [
    ([], []),
    (["Hugo_Symbol", "HGVSp_Short"], ["GENE1", ""]),
    (["Hugo_Symbol", "HGVSp_Short"], ["", "NULL"]),
])
def test_annotated_coordinates_supply_missing_labels(tmp_path, original, values):
    columns = original + core.GENOMIC_CHANGE_HEADERS + ["ONCOKB_HUGO_SYMBOL", "ONCOKB_PROTEIN_CHANGE"]
    result = summarize(tmp_path, columns, [
        values + ["1", "123", "123", "A", "T", "GENE1", "A5T"],
        values + ["1", "124", "124", "A", "T", "GENE1", "A6T"],
    ])
    assert result["SOMATIC_ONCOGENIC_MUTATIONS"] == "GENE1 A5T;GENE1 A6T"
    assert result["#MUTATIONS_WITH_SENSITIVE_THERAPEUTIC_IMPLICATIONS"] == "2"
    assert result["#MUTATIONS_WITH_RESISTANCE_THERAPEUTIC_IMPLICATIONS"] == "2"


def test_count_distinct_genomic_changes_even_with_the_same_protein_label(tmp_path):
    columns = ["Hugo_Symbol", "HGVSp_Short", "NCBI_BUILD", "Tumor_Seq_Allele1"] + core.GENOMIC_CHANGE_HEADERS
    first = ["GENE1", "p.A5T", "GRCh38", "A", "1", "123", "123", "A", "T"]
    result = summarize(tmp_path, columns, [
        first, first,  # exact duplicate
        ["GENE1", "p.A5T", "GRCh38", "T", "chr1", "123", "123", "A", "A"],  # same call
        ["GENE1", "p.A5T", "GRCh38", "A", "1", "123", "123", "A", "C"],
        ["GENE1", "p.A5T", "GRCh37", "A", "1", "123", "123", "A", "T"],
    ])
    assert result["#MUTATIONS"] == "5"
    assert result["#MUTATIONS_WITH_SENSITIVE_THERAPEUTIC_IMPLICATIONS"] == "3"
    assert result["#MUTATIONS_WITH_RESISTANCE_THERAPEUTIC_IMPLICATIONS"] == "3"


def test_keep_input_labels_and_use_coordinates_if_protein_is_missing(tmp_path):
    columns = ["Hugo_Symbol", "HGVSp_Short"] + core.GENOMIC_CHANGE_HEADERS + [
        "ONCOKB_HUGO_SYMBOL", "ONCOKB_PROTEIN_CHANGE"
    ]
    result = summarize(tmp_path, columns, [
        ["GENE1", "p.A5T", "1", "123", "123", "A", "T", "GENE1", "A5T"],
        ["", "", "1", "124", "124", "A", "T", "GENE1", ""],
    ])
    assert result["SOMATIC_ONCOGENIC_MUTATIONS"] == "GENE1 p.A5T;GENE1 1,124,124,A,T"


@pytest.mark.parametrize("header,clinical_header", [
    ("", "SAMPLE_ID"),
    ("SAMPLE_ID\tOTHER", "SAMPLE_ID"),
    ("Hugo_Symbol\tHGVSp_Short", "SAMPLE_ID"),
    ("SAMPLE_ID\tHugo_Symbol\tHGVSp_Short", "OTHER"),
])
def test_invalid_header_fails_cli_without_replacing_output(tmp_path, header, clinical_header):
    clinical = tmp_path / "clinical.tsv"
    clinical.write_text(clinical_header + "\ns\n")
    annotated = tmp_path / "annotated.tsv"
    annotated.write_text(header)
    output = tmp_path / "summary.tsv"
    output.write_text("previous report")
    result = subprocess.run([
        sys.executable, str(Path(core.__file__).with_name("ClinicalDataAnnotator.py")),
        "-i", str(clinical), "-a", str(annotated), "-o", str(output)
    ], capture_output=True, text=True)
    assert result.returncode == 2
    assert "header" in result.stderr.lower()
    assert output.read_text() == "previous report"
