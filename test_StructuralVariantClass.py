import csv
from unittest.mock import Mock

import pytest

import AnnotatorCore as core


@pytest.mark.parametrize("header", ["Class", "SV_TYPE", "SV_CLASS_NAME"])
def test_same_gene_class_survives_query_and_summary(tmp_path, monkeypatch, header):
    source = tmp_path / "input.tsv"
    annotated = tmp_path / "annotated.tsv"
    clinical = tmp_path / "clinical.tsv"
    summary = tmp_path / "summary.tsv"
    classes = ["inversion", "DUPLICATION", "TRANSLOCATION", "INSERTION", "FUSION", "DELETION", "UNKNOWN", "other"]
    source.write_text(
        "Sample_Id\tSite1_Hugo_Symbol\tSite2_Hugo_Symbol\t" + header + "\n"
        + "".join("sample\tGENE1\tGENE1\t" + kind + "\n" for kind in classes)
        + "sample\tGENE1\tGENE2\tTRANSLOCATION\n"
    )
    clinical.write_text("SAMPLE_ID\nsample\n")
    response = Mock(status_code=200)
    response.json.return_value = [{"oncogenic": "Oncogenic"}] * (len(classes) + 1)
    post = Mock(return_value=response)
    monkeypatch.setattr(core, "makeoncokbpostrequest", post)

    core.process_sv(str(source), str(annotated), "", "", {}, False)
    queries = post.call_args[0][1]
    expected = [kind.upper() for kind in classes[:-1]] + ["UNKNOWN"]
    assert [q.structuralVariantType for q in queries] == expected + ["TRANSLOCATION"]
    assert [q.functionalFusion for q in queries] == [False] * len(classes) + [True]

    core.process_clinical_data([str(annotated)], str(clinical), str(summary))
    with summary.open() as stream:
        row = next(csv.DictReader(stream, delimiter="\t"))
    assert row["SOMATIC_ONCOGENIC_MUTATIONS"].split(";") == [
        "GENE1 intragenic " + kind.lower() for kind in expected
    ] + ["GENE1-GENE2 fusion"]


def test_untyped_pairs_retain_legacy_behavior(tmp_path, monkeypatch):
    source = tmp_path / "pairs.tsv"
    source.write_text("SAMPLE_ID\tGENEA\tGENEB\ns\tGENE1\tGENE1\ns\tGENE1\tGENE2\n")
    pull = Mock(return_value=[[], []])
    monkeypatch.setattr(core, "pull_structural_variant_info", pull)
    core.process_sv(str(source), str(tmp_path / "out.tsv"), "", "", {}, False)
    assert [q.structuralVariantType for q in pull.call_args[0][0]] == ["DELETION", "UNKNOWN"]


def test_fusion_shorthand_still_means_deletion(tmp_path, monkeypatch):
    source = tmp_path / "fusion.tsv"
    source.write_text("SAMPLE_ID\tFUSION\ns\tGENE1-GENE1\ns\tGENE1-intragenic\ns\tGENE1-GENE2\n")
    pull = Mock(return_value=[[], [], []])
    monkeypatch.setattr(core, "pull_structural_variant_info", pull)
    core.process_fusion(str(source), str(tmp_path / "out.tsv"), "", "", {}, None, False)
    assert [(q.structuralVariantType, q.functionalFusion) for q in pull.call_args[0][0]] == [
        ("DELETION", False), ("DELETION", False), ("FUSION", True)
    ]
