import csv
from unittest.mock import Mock
from urllib.parse import parse_qs, urlsplit

import pytest

import AnnotatorCore as core


@pytest.mark.parametrize("status,columns,values", [
    ("Somatic", core.GENOMIC_CHANGE_HEADERS, ["1", "123", "123", "A", "T"]),
    ("Germline", core.GENOMIC_CHANGE_HEADERS, ["1", "123", "123", "A", "T"]),
    ("Somatic", ["HGVSg"], ["1:g.123A>T"]),
    ("Germline", ["HGVSg"], ["1:g.123A>T"]),
    ("Somatic", ["Hugo_Symbol", "HGVSp_Short"], ["GENE1", "p.A5T"]),
    ("Germline", ["Hugo_Symbol", "HGVSc"], ["GENE1", "c.123A>T"]),
])
@pytest.mark.parametrize("default", [core.ReferenceGenome.GRCH38, None])
def test_retry_uses_each_rows_resolved_genome(tmp_path, monkeypatch, status, columns, values, default):
    source = tmp_path / "variants.tsv"
    with source.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["SAMPLE_ID", "Mutation_Status", "NCBI_Build"] + columns)
        for build in ["", "GRCh37", "GRCh38"]:
            writer.writerow(["sample", status, build] + values)

    post = Mock(return_value=Mock(status_code=413))
    response = Mock(status_code=200)
    response.json.return_value = {"query": {"hugoSymbol": "GENE1", "alteration": "A5T", "consequence": "missense_variant"}}
    get = Mock(return_value=response)
    monkeypatch.setattr(core, "makeoncokbpostrequest", post)
    monkeypatch.setattr(core, "makeoncokbgetrequest", get)
    core.processalterationevents(str(source), str(tmp_path / "out.tsv"), "", "", {}, False, None, default, False)

    expected = [default.value if default else None, "GRCh37", "GRCh38"]
    assert [getattr(q, "referenceGenome", None) for q in post.call_args[0][1]] == expected
    urls = [urlsplit(call[0][0]) for call in get.call_args_list]
    assert [parse_qs(url.query, keep_blank_values=True).get("referenceGenome") for url in urls] == [
        [build] if build else None for build in expected
    ]
