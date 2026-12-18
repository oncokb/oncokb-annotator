import csv
import runpy
import sys
from pathlib import Path
from unittest.mock import Mock

import pytest

import AnnotatorCore as core

PUBLIC = 'https://public.api.oncokb.org'
COUNTS = ['#MUTATIONS_WITH_SENSITIVE_THERAPEUTIC_IMPLICATIONS',
          '#MUTATIONS_WITH_RESISTANCE_THERAPEUTIC_IMPLICATIONS']
HIGHEST = ['HIGHEST_LEVEL', 'HIGHEST_SENSITIVE_LEVEL', 'HIGHEST_RESISTANCE_LEVEL']


@pytest.fixture(autouse=True)
def restore_settings(monkeypatch):
    for key in ('oncokb_api_url', 'oncokb_annotation_api_url', 'oncokb_api_bearer_token'):
        monkeypatch.setattr(core, key, getattr(core, key))


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def summarize(tmp_path, files):
    clinical = tmp_path / 'clinical.tsv'
    clinical.write_text('SAMPLE_ID\nA\nB\n')
    out = tmp_path / 'report.tsv'
    core.process_clinical_data([str(f) for f in files], str(clinical), str(out))
    return table(out)


@pytest.mark.parametrize('tool,header,value', [
    ('Maf', 'Hugo_Symbol\tHGVSp_Short', 'TP53\tp.Y220C'),
    ('Fusion', 'Fusion', 'ABL1-BCR'),
    ('StructuralVariant', 'GeneA\tGeneB\tClass', 'ALK\tEML4\tTRANSLOCATION'),
    ('Cna', 'Hugo_Symbol\tA', 'MYC\t2'),
])
def test_public_cli_and_summary(tmp_path, monkeypatch, tool, header, value):
    source = tmp_path / 'in.tsv'
    out = tmp_path / 'out.tsv'
    if tool != 'Cna':
        header, value = 'SAMPLE_ID\t' + header, 'A\t' + value
    source.write_text(header + '\n' + value + '\n')
    response = Mock(status_code=200, json=lambda: [{'oncogenic': 'Oncogenic', 'treatments': []}])
    session = Mock()
    session.post.return_value = response
    monkeypatch.setattr(core, 'requests_retry_session', lambda **kwargs: session)
    script = str(Path(core.__file__).with_name(tool + 'Annotator.py'))
    monkeypatch.setattr(sys, 'argv', [script, '-i', str(source), '-o', str(out), '-u', PUBLIC + '/', '-t', 'NSGCT'])
    runpy.run_path(script, run_name='__main__')
    assert session.post.call_args[0][0].startswith(PUBLIC + '/api/v1/annotate/')
    assert 'Authorization' not in session.post.call_args[1]['headers']
    row, = table(out)
    assert row['ANNOTATED'] == 'True'
    assert row['ONCOGENIC'] == 'Oncogenic'
    assert all(row[k] == 'NOT_EVALUATED' for k in HIGHEST)
    # The clinical annotator runs separately and cannot use the original base URL.
    core.setoncokbbaseurl(core.DEFAULT_ONCOKB_URL)
    sample, other = summarize(tmp_path, [out])
    assert sample['#SOMATIC_ONCOGENIC_MUTATIONS'] == '1'
    assert all(sample[k] == 'NA' for k in COUNTS)
    assert all(sample[k] == 'NOT_EVALUATED' for k in HIGHEST)
    assert other['#MUTATIONS'] == '0'


@pytest.mark.parametrize('reverse', [True, False])
def test_combined_report_marks_only_affected_sample(tmp_path, reverse):
    header = 'SAMPLE_ID\tHUGO_SYMBOL\tHGVSp_Short\tHIGHEST_LEVEL\tLEVEL_1\n'
    partial, complete = tmp_path / 'partial', tmp_path / 'complete'
    partial.write_text(header + 'A\tTP53\tp.Y220C\tNOT_EVALUATED\t\n')
    complete.write_text(header + 'A\tBRAF\tp.V600E\tLEVEL_1\tDrug\nB\tKIT\tp.D820V\t\t\n')
    a, b = summarize(tmp_path, [partial, complete] if reverse else [complete, partial])
    assert all(a[k] == 'NA' for k in COUNTS)
    assert a['HIGHEST_LEVEL'] == 'NOT_EVALUATED'
    assert 'Drug' in a['LEVEL_1']
    assert a['#MUTATIONS'] == '2'
    assert all(b[k] == '0' for k in COUNTS)
    assert b['HIGHEST_LEVEL'] == ''


@pytest.mark.parametrize('base', [core.DEFAULT_ONCOKB_URL, 'https://public.api.oncokb.org.example.com'])
def test_other_servers_keep_existing_behavior(monkeypatch, base):
    core.setoncokbbaseurl(base)
    core.setoncokbapitoken('test-token')
    session = Mock()
    monkeypatch.setattr(core, 'requests_retry_session', lambda **kwargs: session)
    core.makeoncokbgetrequest(core.oncokb_annotation_api_url)
    assert session.get.call_args[1]['headers']['Authorization'] == 'Bearer test-token'
    columns = core.get_oncokb_annotation_column_headers(False, False)
    row = core.process_oncokb_annotation({'treatments': []}, False, False, False)
    assert all(row[columns.index(k)] == '' for k in HIGHEST)


def test_public_retry_omits_credentials(monkeypatch):
    core.setoncokbbaseurl(PUBLIC)
    core.setoncokbapitoken('unused-token')
    session = Mock()
    monkeypatch.setattr(core, 'requests_retry_session', lambda **kwargs: session)
    core.makeoncokbgetrequest(core.oncokb_annotation_api_url)
    assert 'Authorization' not in session.get.call_args[1]['headers']


def test_public_null_response_keeps_missing_coverage():
    core.setoncokbbaseurl(PUBLIC)
    columns = core.get_oncokb_annotation_column_headers(False, True, combined_mode=True)
    row = core.process_oncokb_annotation(None, False, True, False, combined_mode=True)
    assert row[columns.index('ANNOTATED')] == 'False'
    assert all(row[columns.index(k)] == 'NOT_EVALUATED' for k in HIGHEST)


def test_incomplete_plot_does_not_assign_a_category(tmp_path, monkeypatch):
    # The annotator's test dependencies do not include matplotlib.
    pyplot = Mock()
    monkeypatch.setitem(sys.modules, 'matplotlib', Mock(pyplot=pyplot))
    monkeypatch.setitem(sys.modules, 'matplotlib.pyplot', pyplot)
    plots = runpy.run_path(str(Path(core.__file__).with_name('OncoKBPlots.py')))
    data = tmp_path / 'clinical.tsv'
    data.write_text('SAMPLE_ID\tCANCER_TYPE\tSOMATIC_ONCOGENIC_MUTATIONS\tHIGHEST_LEVEL\n'
                    'A\tExample\tTP53 Y220C\tNOT_EVALUATED\n')
    axis = Mock()
    plots['plotclinicalactionability'](axis, str(data), str(tmp_path / 'plot.pdf'),
                                       {'catogerycolumn': 'CANCER_TYPE', 'thresholdcat': 0})
    assert 'incomplete' in axis.text.call_args[0][2]
