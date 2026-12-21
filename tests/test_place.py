from pathlib import Path

import pytest
from Bio.Seq import Seq

from mers.common import read_json, write_fasta, write_tsv
from mers.place import execute, inputs, place_one


def test_sample_locus_identifier_and_override(tmp_path: Path) -> None:
    write_fasta(tmp_path / 'q.fa', [('x|S', 'ACGT'), ('other', 'ACGT')])
    write_tsv(tmp_path / 'q.tsv', [{'sample': 'x', 'locus': 'S', 'sequence_id': ''},
                                  {'sample': 'x', 'locus': 'ORF1ab', 'sequence_id': 'other'}])
    assert [r[1] for r in inputs(tmp_path / 'q.fa', tmp_path / 'q.tsv')] == ['x|S', 'other']


@pytest.mark.parametrize('rows', [
    [{'sample': 'x', 'locus': 'Q'}],
    [{'sample': 'x', 'locus': 'S'}, {'sample': 'x', 'locus': 'S'}],
    [{'sample': 'missing', 'locus': 'S'}],
])
def test_invalid_mapping(tmp_path: Path, rows: list[dict[str, str]]) -> None:
    write_fasta(tmp_path / 'q.fa', [('x', 'ACGT')])
    write_tsv(tmp_path / 'q.tsv', rows)
    with pytest.raises(ValueError):
        inputs(tmp_path / 'q.fa', tmp_path / 'q.tsv')


def test_batch_reports_record_errors_and_missing_loci(tmp_path: Path) -> None:
    write_fasta(tmp_path / 'q.fa', [('x|S', 'Z'), ('x|ORF1ab', 'Z')])
    write_tsv(tmp_path / 'q.tsv', [{'sample': 'x', 'locus': 'S'}, {'sample': 'x', 'locus': 'ORF1ab'}])
    assert not execute(tmp_path / 'q.fa', tmp_path / 'q.tsv', tmp_path / 'out')
    report = read_json(tmp_path / 'out/report.json')
    assert len(report['errors']) == 2
    assert report['missing_loci'] == {'x': ['N']}
    with pytest.raises(ValueError, match='already exists'):
        execute(tmp_path / 'q.fa', tmp_path / 'q.tsv', tmp_path / 'out')


def test_low_coverage_withheld(tmp_path: Path) -> None:
    reference = 'ATG' + 'GCTGATAACTGTGGTGAA' * 20
    write_fasta(tmp_path / 'nextclade/S/reference.fasta', [('ref', reference)])
    for name in ('pathogen.json', 'tree.json'):
        (tmp_path / 'nextclade/S' / name).write_text('{}')
    result = place_one({'sample': 'x', 'locus': 'S'}, 'x', str(Seq(reference[:240]).reverse_complement()), tmp_path / 'query', tmp_path)
    assert result['status'] == 'rejected_qc'
    assert result['strand'] == -1
    assert result['assignment'] is None


def test_reports_all_mapping_errors(tmp_path: Path) -> None:
    write_fasta(tmp_path / 'q.fa', [('unused', 'ACGT')])
    write_tsv(tmp_path / 'q.tsv', [{'sample': 'x', 'locus': 'Q'}, {'sample': 'missing', 'locus': 'S'}])
    assert not execute(tmp_path / 'q.fa', tmp_path / 'q.tsv', tmp_path / 'out')
    error = read_json(tmp_path / 'out/report.json')['errors'][0]['error']
    assert 'Metadata requires' in error
    assert 'Missing or reused' in error
    assert 'without matching' in error


def test_repository_output_requires_ignored_destination() -> None:
    from mers.common import ROOT
    from mers.place import private_output
    with pytest.raises(ValueError, match='gitignored'):
        private_output(ROOT / 'results' / 'unsafe-case-output')
    private_output(ROOT / 'case-results' / 'private-output-test')
    with pytest.raises(ValueError, match='exact known public CDS'):
        private_output(ROOT / 'results/placement-validation/fake', 'unknown', 'S', 'ACGT')


def test_missing_input_retains_failure_report(tmp_path: Path) -> None:
    assert not execute(tmp_path / 'missing.fa', tmp_path / 'missing.tsv', tmp_path / 'out')
    assert read_json(tmp_path / 'out/report.json')['status'] == 'failed'
