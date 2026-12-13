"""Audit the query actually prepared by each CLI without sending it to OncoKB."""
import csv
import logging
import runpy
import sys
from pathlib import Path

import pytest

import AnnotatorCore as core


@pytest.fixture
def requests_sent(monkeypatch):
    sent = []

    def capture(queries, *args, **kwargs):
        sent.extend(q.tumorType for q in queries)
        return [['True'] for _ in queries]

    for kind in ('protein_change', 'cna', 'structural_variant', 'genomic_change', 'hgvsg', 'hgvsc'):
        monkeypatch.setattr(core, 'pull_' + kind + '_info', capture)
    monkeypatch.setattr(core, 'validate_oncokb_token', lambda: None)
    monkeypatch.setattr(core, 'setoncokbapitoken', lambda token: None)
    monkeypatch.setattr(core, 'sampleidsfilter', set())
    return sent


def output(path):
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert all(None not in row and None not in row.values() for row in rows)
    return rows


def run_cli(tmp_path, monkeypatch, name, text, extra=(), clinical='ONCOTREE_CODE\nprivate-id\tNSGCT'):
    source = tmp_path / 'input.tsv'
    samples = tmp_path / 'clinical.tsv'
    result = tmp_path / 'output.tsv'
    source.write_text(text)
    samples.write_text('SAMPLE_ID\t' + clinical + '\n')
    script = str(Path(__file__).with_name(name + 'Annotator.py'))
    monkeypatch.setattr(sys, 'argv', [script, '-i', str(source), '-o', str(result), '-b', 'test',
                                      '-c', str(samples)] + list(extra))
    runpy.run_path(script, run_name='__main__')
    return output(result)


MAF = 'SAMPLE_ID\tONCOTREE_CODE\tHugo_Symbol\tHGVSp_Short\nprivate-id\tSEM\tKIT\tp.D816V\n'


@pytest.mark.parametrize('name,columns,values,extra', [
    ('Maf', 'Hugo_Symbol\tHGVSp_Short', 'KIT\tp.D816V', []),
    ('Cna', 'Hugo_Symbol\tCNA', 'KIT\t2', ['-f', 'individual']),
    ('Fusion', 'Fusion', 'A-B', []),
    ('StructuralVariant', 'GENE1\tGENE2\tSV_TYPE', 'A\tB\tFUSION', []),
])
@pytest.mark.parametrize('clinical_type,row_type', [('NSGCT', 'SEM'), ('SEM', 'NSGCT')])
def test_clinical_override(tmp_path, monkeypatch, requests_sent, caplog, name, columns, values, extra,
                           clinical_type, row_type):
    text = 'SAMPLE_ID\tONCOTREE_CODE\t' + columns + '\nprivate-id\t' + row_type + '\t' + values + '\n'
    with caplog.at_level(logging.WARNING):
        row, = run_cli(tmp_path, monkeypatch, name, text, extra + ['--tumor-type-audit'],
                       'ONCOTREE_CODE\nprivate-id\t' + clinical_type)
    assert requests_sent == [clinical_type]
    assert row['ONCOTREE_CODE'] == row_type
    assert row['ONCOKB_TUMOR_TYPE'] == requests_sent[0]
    assert row['ONCOKB_TUMOR_TYPE_SOURCE'] == 'clinical'
    assert row['ANNOTATED'] == 'True'
    assert 'overrides' in caplog.text and 'private-id' not in caplog.text


def test_warning_without_changing_default_columns(tmp_path, monkeypatch, requests_sent, caplog):
    row, = run_cli(tmp_path, monkeypatch, 'Maf', MAF, clinical='CANCER_TYPE\nprivate-id\tGerm Cell Tumor')
    assert requests_sent == ['Germ Cell Tumor']
    assert 'overrides' in caplog.text
    assert not set(core.TUMOR_TYPE_AUDIT_HEADERS).intersection(row)
    assert row['ONCOTREE_CODE'] == 'SEM' and row['ANNOTATED'] == 'True'


@pytest.mark.parametrize('row,clinical,default,expected,source', [
    ('sem', 'SEM', '', 'SEM', 'clinical'),
    (' SEM ', 'SEM', '', 'SEM', 'clinical'),
    ('SEM', '', 'NSGCT', 'SEM', 'input'),
    ('SEM', 'NULL', 'NSGCT', 'SEM', 'input'),
    ('NULL', None, 'SEM', 'SEM', 'default'),
    ('', None, '', '', 'unspecified'),
])
def test_no_false_override_warning(row, clinical, default, expected, source, caplog):
    assert core.resolve_tumor_type(row, clinical, default, 1) == (expected, source)
    assert 'overrides' not in caplog.text


def test_gistic_has_no_variant_tumor_column(tmp_path, monkeypatch, requests_sent):
    text = 'Hugo_Symbol\tprivate-id\tother\nKIT\t2\t-2\n'
    rows = run_cli(tmp_path, monkeypatch, 'Cna', text, ['-t', 'SEM', '--tumor-type-audit'])
    assert [row['ONCOKB_TUMOR_TYPE'] for row in rows] == requests_sent == ['NSGCT', 'SEM']
    assert [row['ONCOKB_TUMOR_TYPE_SOURCE'] for row in rows] == ['clinical', 'default']


def test_mixed_routes_and_skipped_variant(tmp_path, monkeypatch, requests_sent):
    text = ('SAMPLE_ID\tONCOTREE_CODE\tHugo_Symbol\tMutation_Status\tHGVSp_Short\tHGVSc\n'
            'a\tSEM\tKIT\tSomatic\tp.D816V\t\n'
            'b\tNSGCT\tKIT\tGermline\tp.D816V\t\n'
            'c\t\tKIT\tGermline\t\tc.2447A>T\n')
    rows = run_cli(tmp_path, monkeypatch, 'Maf', text, ['-t', 'EGCT', '--tumor-type-audit'])
    assert requests_sent == ['SEM', 'EGCT']
    assert [row['ONCOKB_TUMOR_TYPE'] for row in rows] == ['SEM', '', 'EGCT']
    assert [row['ONCOKB_TUMOR_TYPE_SOURCE'] for row in rows] == ['input', 'skipped', 'default']
    assert [row['ANNOTATED'] for row in rows] == ['True', 'False', 'True']


def test_reject_duplicate_audit_column(tmp_path, monkeypatch, requests_sent):
    with pytest.raises(ValueError, match='already present'):
        run_cli(tmp_path, monkeypatch, 'Maf', MAF.replace('ONCOTREE_CODE', 'ONCOKB_TUMOR_TYPE'), ['--tumor-type-audit'])
    assert not requests_sent


@pytest.mark.parametrize('kind,columns,values', [
    ('HGVSP_SHORT', 'HGVSp_Short', 'p.D816V'),
    ('HGVSP', 'HGVSp', 'p.Asp816Val'),
    ('HGVSG', 'HGVSg', '1:g.123A>T'),
    ('HGVSC', 'HGVSc', 'c.2447A>T'),
    ('GENOMIC_CHANGE', '\t'.join(core.GENOMIC_CHANGE_HEADERS), '1\t123\t123\tA\tT'),
])
def test_fixed_mutation_status(tmp_path, requests_sent, kind, columns, values):
    source, result = tmp_path / 'input.tsv', tmp_path / 'result.tsv'
    source.write_text('SAMPLE_ID\tHugo_Symbol\tONCOTREE_CODE\t' + columns + '\ns\tKIT\tSEM\t' + values + '\n')
    status = core.MutationStatus.GERMLINE if kind == 'HGVSC' else core.MutationStatus.SOMATIC
    core.processalterationevents(source, result, '', '', {'s': 'NSGCT'}, False,
                                 core.QueryType[kind], None, False, mutation_status=status, tumor_type_audit=True)
    row, = output(result)
    assert requests_sent == ['NSGCT']
    assert row['ONCOKB_TUMOR_TYPE'] == requests_sent[0]
    assert row['ONCOKB_TUMOR_TYPE_SOURCE'] == 'clinical'
    assert row['ANNOTATED'] == 'True'


def test_individual_cna_skipped_and_unspecified(tmp_path, monkeypatch, requests_sent, caplog):
    text = 'SAMPLE_ID\tONCOTREE_CODE\tHugo_Symbol\tCNA\nprivate-id\tSEM\tKIT\t0\nother\t\tKIT\t2\n'
    rows = run_cli(tmp_path, monkeypatch, 'Cna', text, ['-f', 'individual', '--tumor-type-audit'])
    assert requests_sent == ['']
    assert {row['SAMPLE_ID']: row['ONCOKB_TUMOR_TYPE_SOURCE'] for row in rows} == {
        'private-id': 'skipped', 'other': 'unspecified'}
    assert all(row['ONCOKB_TUMOR_TYPE'] == '' for row in rows)
    assert 'overrides' not in caplog.text
    assert 'private-id' not in caplog.text


def test_incomplete_gistic_does_not_log_sample_names(tmp_path, monkeypatch, requests_sent, caplog):
    text = 'Hugo_Symbol\tother\tprivate-id\nKIT\t2\n'
    with caplog.at_level(logging.INFO):
        row, = run_cli(tmp_path, monkeypatch, 'Cna', text, ['--tumor-type-audit'])
    assert row['ONCOKB_TUMOR_TYPE_SOURCE'] == 'unspecified'
    assert 'data row 1, column 3' in caplog.text
    assert 'private-id' not in caplog.text
