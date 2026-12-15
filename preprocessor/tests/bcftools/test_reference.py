"""PharmCAT parses REF_MISMATCH on stderr. Check the actual fields, including empty ones."""
import pytest

from .helpers import fields, row, vcf


def mismatches(result):
    return [line.split('\t') for line in result.stderr.splitlines() if line.startswith('REF_MISMATCH')]


@pytest.mark.parametrize('ref,alt,gt,expected', [
    pytest.param('C', 'T', '0|1', [('T', '0|1')], id='possible-swap'),
    pytest.param('A', 'C', '0/0', [('C', '0/0')], id='complement'),
    pytest.param('C', '.', '0/0', [('.', '0/0')], id='no-alt'),
    pytest.param('C', 'T,G', '1/2', [('T', '1/0'), ('G', '0/1')], id='one-warning-per-alt'),
    pytest.param('G', 'GAT', '1', [('GAT', '1')], id='insertion'),
    pytest.param('N', 'T', '0/.', [('T', '0/.')], id='ambiguous-ref'),
    pytest.param('TC', 'T', '0/1', [('T', '0/1')], id='mismatch-after-anchor'),
])
def test_warn_preserves_wrong_ref(bcf, ref, alt, gt, expected):
    """[Required] Warning mode must leave submitted alleles available for mismatch handling.

    Count reports per split row so a multiallelic mismatch cannot look like a single candidate for a swap.
    """
    result = bcf.norm(vcf(row(5, ref, alt, gt)))
    assert fields(result, 1, 3, 4, 9) == [('5', ref, a, g) for a, g in expected]
    genome = 'TA' if ref == 'TC' else 'T'
    assert mismatches(result) == [['REF_MISMATCH', 'chr1', '5', ref, genome]] * len(expected)


@pytest.mark.parametrize('pos,expected', [
    pytest.param(5, [('A', 'T'), ('C', 'T')], id='both-mismatch'),
    pytest.param(4, [('A', 'C')], id='genome-c'),
    pytest.param(6, [('C', 'A')], id='genome-a'),
    pytest.param(100, [('A', ''), ('C', '')], id='past-contig-end'),
])
def test_runtime_probe_without_samples(bcf, pos, expected):
    """[Required] Two different REF bases at one position guarantee at least one mismatch report.

    This lets a runtime probe detect a missing or changed diagnostic before trusting an empty log. Past
    the contig end the genome field is empty and its tab still matters.
    """
    result = bcf.norm(vcf(row(pos, 'A', 'G'), row(pos, 'C', 'G'), samples=()))
    assert sorted(mismatches(result)) == [
        ['REF_MISMATCH', 'chr1', str(pos), ref, genome] for ref, genome in expected]


@pytest.mark.parametrize('alt,upper', [
    pytest.param('c', 'C', id='lowercase-c'),
    pytest.param('g', 'G', id='lowercase-g'),
    pytest.param('t[chrUn_KI270742v1:5[', 'T[chrUn_KI270742v1:5[', id='mixed-case-mate'),
    pytest.param('<Non_Ref>', '<Non_Ref>', id='symbolic-id'),
    pytest.param('*', '*', id='spanning-deletion'),
    pytest.param('.', '.', id='no-alt'),
])
def test_case_option_does_not_change_mate_or_symbolic_id(bcf, alt, upper):
    """[Required] Normalize sequence case while preserving identifiers inside ALT.

    Changing a mate contig name or symbolic ID can break the link to the original event.
    """
    # Pre-1.25 accepts wC without doing the requested case conversion.
    result = bcf.norm(vcf(row(5, 't', alt, '0/0')), check='wC')
    assert mismatches(result) == []
    expected = ('T', upper) if bcf.version >= (1, 25) else ('t', alt)
    assert fields(result, 3, 4) == [expected]


@pytest.mark.parametrize('ref,genome', [('C', 'T'), ('tg', 'TA'), ('TA', 'TA')],
    ids=['wrong-anchor', 'wrong-second-base', 'matching-multibase'])
def test_check_symbolic_ref_without_moving_event(bcf, ref, genome):
    """[Hazard] Disabling realignment with -N also suppresses mismatch warnings.

    A separate sites-only row with the original REF and no ALT checks the whole sequence.
    Use its diagnostic alone. A matching multi-base REF can be shortened in the check output.
    """
    event = vcf(row(5, ref, '<DEL>', '0/1'))
    anchored = bcf.run('norm', '-N', '-c', 'wC', '-f', bcf.ref, bcf.write(event))
    assert fields(anchored, 1, 4, 9) == [('5', '<DEL>', '0/1')]
    assert mismatches(anchored) == []

    check = vcf(row(5, ref, '.'), samples=())
    result = bcf.run('norm', '-c', 'wC', '-f', bcf.ref, '-', data=check)
    if ref == genome:
        assert mismatches(result) == []
        assert fields(result, 1, 3, 4) == [('5', 'T', '.')]
    else:
        assert mismatches(result) == [['REF_MISMATCH', 'chr1', '5', ref, genome]]


def test_lowercase_mismatch_key(bcf):
    """[Hazard] The diagnostic can retain lowercase REF while the output row uses uppercase.

    Normalize the lookup key on both sides or a reported mismatch can escape handling.
    """
    result = bcf.norm(vcf(row(5, 'c', 't', '1/1')), check='wC')
    assert mismatches(result) == [['REF_MISMATCH', 'chr1', '5', 'c', 'T']]
    assert fields(result, 3, 4) == [('C', 'T') if bcf.version >= (1, 25) else ('c', 't')]


@pytest.mark.parametrize('ref,alt', [('R', 'C'), ('T', 'K'), ('T', 'C,K'), ('N', 'K')])
def test_warn_does_not_turn_iupac_into_a_named_variant(bcf, ref, alt):
    """[Required] Preserve ambiguous bases for explicit validation by PharmCAT.

    A substituted base could make an ambiguous allele appear to match a named variant.
    """
    result = bcf.norm(vcf(row(5, ref, alt, '0/1')))
    assert fields(result, 3, 4) == [(ref, a) for a in alt.split(',')]
    if ref == 'R':
        assert 'NON_ACGTN_REF\tchr1\t5\tR' in result.stderr


def test_reference_repair_would_invent_an_allele(bcf):
    """[Hazard] Automatic REF repair leaves 0/1 in place but changes the called pair from A/C to T/C.

    Use warning mode for patient data so PharmCAT can evaluate the mismatch before changing any call.
    """
    data = vcf(row(5, 'A', 'C', '0/1'))
    assert fields(bcf.norm(data, check='ws'), 3, 4, 9) == [('T', 'C', '0/1')]
    assert fields(bcf.norm(data), 3, 4, 9) == [('A', 'C', '0/1')]


def test_soft_masked_fasta_reports_lowercase_genome_base(bcf):
    """[Hazard] With a soft-masked FASTA, bcftools 1.25 can print lowercase bases even under -c wC.

    Upper-case both column 4 (REF) and column 5 (genome base) before checking complements or swaps.
    """
    soft_ref = bcf.work / 'soft_masked.fa'
    seq = 'gatctacgtc'
    soft_ref.write_text(f'>chr1\n{seq}\n')
    result = bcf.run('norm', '-m-', '-c', 'wC', '-f', soft_ref, '-', data=vcf(row(5, 'a', 't', '0/1')))
    genome = 't' if bcf.version >= (1, 25) else 'T'
    assert mismatches(result) == [['REF_MISMATCH', 'chr1', '5', 'a', genome]]
    assert fields(result, 3, 4) == [('A', 'T') if bcf.version >= (1, 25) else ('a', 't')]
