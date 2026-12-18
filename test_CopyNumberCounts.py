import csv
from unittest.mock import Mock

import pytest

import AnnotatorCore as core


def summarize(tmp_path, annotated):
    clinical = tmp_path / 'clinical.tsv'
    clinical.write_text('SAMPLE_ID\nA\nB\n')
    report = tmp_path / 'report.tsv'
    core.process_clinical_data([str(annotated)], str(clinical), str(report))
    with report.open() as f:
        return {r['SAMPLE_ID']: int(r['#MUTATIONS']) for r in csv.DictReader(f, delimiter='\t')}


@pytest.mark.parametrize('gain_loss', [False, True])
def test_same_calls_in_both_layouts(tmp_path, monkeypatch, gain_loss):
    sent = []

    def post(url, queries):
        sent.append([(q.gene.hugoSymbol, q.copyNameAlterationType) for q in queries])
        return Mock(status_code=200, json=lambda: [None] * len(queries))

    monkeypatch.setattr(core, 'makeoncokbpostrequest', post)
    matrix = tmp_path / 'matrix.tsv'
    individual = tmp_path / 'individual.tsv'
    matrix.write_text('Hugo_Symbol\tA\tB\nMYC\t2\t0\nKIT\t0\tNA\nTP53\tNA\t0\nPTEN\t-2\t0\n')
    individual.write_text('Tumor_Sample_Barcode\tHugo_Symbol\tCopy_Number_Alteration\n'
                          'A\tMYC\t2\nB\tMYC\t0\nA\tKIT\t0\nB\tKIT\tNA\n'
                          'A\tTP53\tNA\nB\tTP53\t0\nA\tPTEN\t-2\nB\tPTEN\t0\n')
    for fmt, source in [('gistic', matrix), ('individual', individual)]:
        out = tmp_path / (fmt + '-out.tsv')
        core.process_cna_data(str(source), str(out), '', 'SEM', {}, False, gain_loss, fmt)
        assert summarize(tmp_path, out) == {'A': 2, 'B': 0}
    assert sent == [[('MYC', 'AMPLIFICATION'), ('PTEN', 'DELETION')]] * 2


@pytest.mark.parametrize('header', ['COPY_NUMBER_ALTERATION', 'GISTIC', 'CNA', 'ALTERATION'])
def test_individual_non_calls_do_not_reach_summary(tmp_path, monkeypatch, header):
    src = tmp_path / 'source.tsv'
    src.write_text('SAMPLE_ID\tHUGO_SYMBOL\t' + header + '\n'
                   + ''.join('A\tMYC\t' + value + '\n' for value in ['0', ' NA ', 'na', 'NULL', '', '0.0']))
    out = tmp_path / 'out.tsv'
    post = Mock()
    monkeypatch.setattr(core, 'makeoncokbpostrequest', post)
    core.process_cna_data(str(src), str(out), '', 'SEM', {}, False, False, 'individual')
    post.assert_not_called()
    with out.open() as f:
        assert len(list(csv.DictReader(f, delimiter='\t'))) == 6
    assert summarize(tmp_path, out) == {'A': 0, 'B': 0}


def test_old_individual_output_preserves_real_calls(tmp_path):
    old = tmp_path / 'old.tsv'
    old.write_text('SAMPLE_ID\tHUGO_SYMBOL\tCNA\tANNOTATED\n'
                   'A\tMYC\t0\nA\tMYC\tNA\nB\tKIT\t\n'
                   'A\tMYC\t1\nA\tPTEN\t-1\nA\tKIT\t2\tFalse\n')
    assert summarize(tmp_path, old) == {'A': 3, 'B': 0}


def test_mutation_with_extra_cna_column_is_still_counted(tmp_path):
    maf = tmp_path / 'maf.tsv'
    maf.write_text('SAMPLE_ID\tHUGO_SYMBOL\tHGVSp_Short\tCNA\nA\tKIT\tp.D820V\t0\n')
    assert summarize(tmp_path, maf) == {'A': 1, 'B': 0}


@pytest.mark.parametrize('header', ['ALTERATION', 'CNA'])
def test_unavailable_protein_label_does_not_discard_genomic_change(tmp_path, header):
    maf = tmp_path / 'coordinates.tsv'
    maf.write_text(f'SAMPLE_ID\tHUGO_SYMBOL\t{header}\tANNOTATED\tChromosome\tStart_Position\t'
                   'End_Position\tReference_Allele\tTumor_Seq_Allele2\n'
                   'A\tTERT\t\t\t5\t1295228\t1295228\tG\tA\n')
    assert summarize(tmp_path, maf) == {'A': 1, 'B': 0}


def test_generic_alteration_with_failed_query_still_counts(tmp_path):
    source = tmp_path / 'source.tsv'
    source.write_text('SAMPLE_ID\tHUGO_SYMBOL\tALTERATION\tANNOTATED\nA\tKIT\tNA\tFalse\n')
    assert summarize(tmp_path, source) == {'A': 1, 'B': 0}
