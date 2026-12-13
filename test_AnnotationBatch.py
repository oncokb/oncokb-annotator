"""Verify the CLI never publishes an incomplete batch. All requests are synthetic."""
import csv
import runpy
import sys
from pathlib import Path
from unittest.mock import Mock

import pytest

import AnnotatorCore as core


RESULT = {'query': {'hugoSymbol': 'KIT', 'alteration': None, 'consequence': None}}
INPUTS = [
    ('Fusion', 'Fusion', 'A-B', []),
    ('StructuralVariant', 'GENE1\tGENE2\tSV_TYPE', 'A\tB\tFUSION', []),
    ('Cna', 'Hugo_Symbol\tCNA', 'KIT\t2', ['-f', 'individual']),
    ('Maf', 'Hugo_Symbol\tHGVSp_Short', 'KIT\tp.D816V', []),
    ('Maf', 'HGVSg', '1:g.123A>T', ['-q', 'HGVSg']),
    ('Maf', 'Hugo_Symbol\tHGVSc\tMutation_Status', 'KIT\tc.2447A>T\tGermline', ['-q', 'HGVSc']),
    ('Maf', '\t'.join(core.GENOMIC_CHANGE_HEADERS), '1\t123\t123\tA\tT', ['-q', 'Genomic_Change']),
]


def invoke(tmp_path, monkeypatch, route, batches):
    name, columns, values, extra = route
    source = tmp_path / 'input.tsv'
    source.write_text('SAMPLE_ID\tONCOTREE_CODE\t' + columns + '\nprivate-a\tSEM\t' + values
                      + '\nprivate-b\tNSGCT\t' + values + '\n')
    script = str(Path(__file__).with_name(name + 'Annotator.py'))
    monkeypatch.setattr(sys, 'argv', [script, '-b', 'test', '-i', str(source),
                                      '-o', str(tmp_path / 'output.tsv')] + extra)
    monkeypatch.setattr(core, 'validate_oncokb_token', lambda: None)
    monkeypatch.setattr(core, 'setoncokbapitoken', lambda token: None)
    monkeypatch.setattr(core, 'sampleidsfilter', set())

    def post(url, queries):
        expected, results = batches.pop(0)
        assert len(queries) == expected
        response = Mock(status_code=200)
        response.json.return_value = results
        return response

    monkeypatch.setattr(core, 'makeoncokbpostrequest', post)
    runpy.run_path(script, run_name='__main__')


@pytest.mark.parametrize('route', INPUTS)
@pytest.mark.parametrize('received', [1, 3])
def test_reject_wrong_count(tmp_path, monkeypatch, route, received, caplog):
    output = tmp_path / 'output.tsv'
    output.write_bytes(b'previous results')
    batches = [(2, [RESULT] * received)]
    with pytest.raises(SystemExit) as exc:
        invoke(tmp_path, monkeypatch, route, batches)
    assert exc.value.code == 2 and not batches
    assert 'Expected 2 OncoKB annotation results, received %d' % received in caplog.text
    assert 'private-' not in caplog.text
    assert output.read_bytes() == b'previous results'
    assert sorted(p.name for p in tmp_path.iterdir()) == ['input.tsv', 'output.tsv']


def test_last_batch_fails_after_output_started(tmp_path, monkeypatch):
    monkeypatch.setattr(core, 'POST_QUERIES_THRESHOLD', 1)
    batches = [(1, [RESULT]), (1, [])]
    with pytest.raises(SystemExit) as exc:
        invoke(tmp_path, monkeypatch, INPUTS[0], batches)
    assert exc.value.code == 2 and not batches
    assert list(tmp_path.iterdir()) == [tmp_path / 'input.tsv']


def test_null_placeholder_preserves_order(tmp_path, monkeypatch):
    output = tmp_path / 'output.tsv'
    output.write_bytes(b'previous results')
    invoke(tmp_path, monkeypatch, INPUTS[0], [(2, [None, RESULT])])
    with output.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert [(r['SAMPLE_ID'], r['ANNOTATED']) for r in rows] == [('private-a', 'False'), ('private-b', 'True')]


def test_empty_genomic_locations_do_not_require_results(monkeypatch):
    empty = core.GenomicChangeQuery('', '', '', '', '', '')
    valid = core.GenomicChangeQuery('1', '123', '123', 'A', 'T', 'SEM')
    response = Mock(status_code=200)
    response.json.return_value = [RESULT]
    post = Mock(return_value=response)
    monkeypatch.setattr(core, 'makeoncokbpostrequest', post)
    rows = core.pull_genomic_change_info([empty, valid, empty], False, False)
    assert post.call_args.args[1] == [valid]
    assert [row[0] for row in rows] == ['False', 'True', 'False']


def test_malformed_batch():
    response = Mock(status_code=200)
    response.json.return_value = {'error': 'private'}
    with pytest.raises(core.AnnotationResponseError, match='Expected a list'):
        core.annotation_results(response, [object()])
    response.json.side_effect = ValueError('private')
    with pytest.raises(core.AnnotationResponseError, match='Invalid JSON'):
        core.annotation_results(response, [object()])
