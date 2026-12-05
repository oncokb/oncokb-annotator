"""Exercise the CLI, files and HTTP requests without an OncoKB token."""

import csv
import json
import runpy
import sys
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import pytest

import AnnotatorCore as core


FORMATS = {
    'maf': ('MafAnnotator.py', [], ['Hugo_Symbol', 'Tumor_Sample_Barcode', 'HGVSp_Short'],
            ['BRAF', 'S1', 'p.V600E']),
    'cna': ('CnaAnnotator.py', ['-f', 'individual'],
            ['Hugo_Symbol', 'Tumor_Sample_Barcode', 'Copy_Number_Alteration'], ['BRAF', 'S1', '2']),
    'gistic': ('CnaAnnotator.py', [], ['Hugo_Symbol', 'S1'], ['BRAF', '2']),
    'fusion': ('FusionAnnotator.py', [], ['Tumor_Sample_Barcode', 'Fusion'], ['S1', 'BRAF-RAF1']),
    'sv': ('StructuralVariantAnnotator.py', [],
           ['Tumor_Sample_Barcode', 'GeneA', 'GeneB', 'Sv_Type'], ['S1', 'BRAF', 'RAF1', 'FUSION']),
}


@pytest.fixture
def api(monkeypatch):
    state = {'calls': [], 'info': {}, 'info_status': 200, 'annotation_status': 200,
             'error': {'message': 'Unknown tumor type: BLAH'}}

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):
            pass

        def respond(self, status, body):
            self.send_response(status)
            self.send_header('Content-Type', 'application/json')
            self.end_headers()
            self.wfile.write(json.dumps(body).encode())

        def do_GET(self):
            url = urlsplit(self.path)
            state['calls'].append(('GET', url.path, parse_qs(url.query), self.headers.get('Authorization')))
            if url.path == '/api/v1/info':
                self.respond(state['info_status'], state['info'])
            else:
                self.respond(404, {})

        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers['Content-Length'])))
            state['calls'].append(('POST', self.path, body, self.headers.get('Authorization')))
            if state['annotation_status'] == 200:
                self.respond(200, [{'geneExist': True, 'variantExist': True, 'oncogenic': 'Unknown'} for _ in body])
            else:
                self.respond(state['annotation_status'], state['error'])

    server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
    thread = threading.Thread(target=server.serve_forever, kwargs={'poll_interval': 0.01}, daemon=True)
    thread.start()
    state['url'] = 'http://127.0.0.1:%s' % server.server_port
    for name in ['oncokb_api_url', 'oncokb_annotation_api_url', 'oncokb_api_bearer_token', 'sampleidsfilter']:
        monkeypatch.setattr(core, name, getattr(core, name))
    core.sampleidsfilter = None
    try:
        yield state
    finally:
        server.shutdown()
        thread.join()
        server.server_close()


def run_cli(kind, tmp_path, monkeypatch, api, default='', clinical=None, row_type=None, extra_rows=None,
            sample_filter=None, row_header='ONCOTREE_CODE'):
    script, options, headers, row = FORMATS[kind]
    headers, row = list(headers), list(row)
    if row_type is not None:
        headers.append(row_header)
        row.append(row_type)
    input_file, output_file = tmp_path / 'input.tsv', tmp_path / 'output.tsv'
    with input_file.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerows([headers, row] + (extra_rows or []))
    argv = [script, '-i', str(input_file), '-o', str(output_file), '-u', api['url'], '-b', 'test-token'] + options
    if default:
        argv.extend(['-t', default])
    if clinical is not None:
        clinical_file = tmp_path / 'clinical.tsv'
        clinical_types = clinical if isinstance(clinical, dict) else {'S1': clinical}
        with clinical_file.open('w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t')
            writer.writerow(['SAMPLE_ID', 'ONCOTREE_CODE'])
            writer.writerows(clinical_types.items())
        argv.extend(['-c', str(clinical_file)])
    if sample_filter is not None:
        filter_file = tmp_path / 'samples.txt'
        filter_file.write_text('\n'.join(sample_filter))
        argv.extend(['-s', str(filter_file)])
    monkeypatch.setattr(sys, 'argv', argv)
    runpy.run_path(str(Path(__file__).parent / script), run_name='__main__')
    return output_file


@pytest.mark.parametrize('kind', FORMATS)
@pytest.mark.parametrize('status', [400, 422])
def test_reports_server_validation_error_without_get_fallback(kind, status, tmp_path, monkeypatch, api, caplog):
    api['annotation_status'] = status
    with pytest.raises(SystemExit) as error:
        run_cli(kind, tmp_path, monkeypatch, api, default='BLAH')
    assert error.value.code == 2
    assert 'Unknown tumor type: BLAH' in caplog.text
    assert 'HTTP %s' % status in caplog.text
    assert len([c for c in api['calls'] if c[0] == 'POST']) == 1
    assert not any(c[0] == 'GET' and '/annotate/' in c[1] for c in api['calls'])
    assert not any('oncotree' in c[1] or c[1].endswith('/info') for c in api['calls'])


@pytest.mark.parametrize('kind', FORMATS)
@pytest.mark.parametrize('default', ['', 'SEM', 'NSGCT'])
def test_missing_or_valid_cancer_type_needs_no_metadata(kind, default, tmp_path, monkeypatch, api, caplog):
    output = run_cli(kind, tmp_path, monkeypatch, api, default=default)
    assert output.exists()
    posts = [c for c in api['calls'] if c[0] == 'POST']
    assert len(posts) == 1
    assert posts[0][2][0]['tumorType'] == default
    assert not any('oncotree' in c[1] or c[1].endswith('/info') for c in api['calls'])


@pytest.mark.parametrize('payload', [{}, {'error': 'Unknown type'}, {'detail': 'Unknown type'}, []])
def test_rejected_response_with_alternative_error_payload(payload, api, monkeypatch):
    api['annotation_status'] = 400
    api['error'] = payload
    core.setoncokbbaseurl(api['url'])
    with pytest.raises(core.OncoKBAPIError, match='HTTP 400'):
        core.makeoncokbpostrequest(core.oncokb_annotation_api_url + '/annotate/copyNumberAlterations', [])


def test_structured_api_error_prefers_human_readable_detail(api):
    api['annotation_status'] = 400
    api['error'] = {'message': 'error.http.400', 'detail': 'Unknown tumor type: BLAH'}
    core.setoncokbbaseurl(api['url'])
    with pytest.raises(core.OncoKBAPIError, match='Unknown tumor type: BLAH'):
        core.makeoncokbpostrequest(core.oncokb_annotation_api_url + '/annotate/copyNumberAlterations', [])
