"""Check what a split preserves and what a single projected sample field loses."""
import pytest

from .helpers import AD, ORIGIN, PS, fields, row, vcf


@pytest.mark.parametrize('gt,c,g', [
    pytest.param('0', '0', '0', id='haploid-ref'),
    pytest.param('2', '0', '1', id='haploid-g'),
    pytest.param('.', '.', '.', id='haploid-missing'),
    pytest.param('1/2', '1/0', '0/1', id='both-alts'),
    pytest.param('2|1', '0|1', '1|0', id='phased-reverse'),
    pytest.param('2/2', '0/0', '1/1', id='homozygous-g'),
    pytest.param('./1', './1', './0', id='missing-then-c'),
    pytest.param('2|.', '0|.', '1|.', id='phased-g-then-missing'),
    pytest.param('.|.', '.|.', '.|.', id='phased-missing'),
    pytest.param('0/1/2', '0/1/0', '0/0/1', id='triploid-all-alleles'),
    pytest.param('2|1/.', '0|1/.', '1|0/.', id='triploid-mixed-phase'),
])
def test_other_alt_is_projected_to_zero(bcf, gt, c, g):
    """[Hazard] Default splitting uses zero for both reference and a different ALT.

    For a G/G call the C row reads 0/0. Using that row alone could turn two G alleles into reference.
    """
    result = bcf.norm(vcf(row(5, 'T', 'C,G', gt)))
    assert fields(result, 4, 9) == [('C', c), ('G', g)]


@pytest.mark.parametrize('sibling', ['TA', '<DEL>'], ids=['sequence', 'symbolic'])
def test_split_leaves_original_allele_indexes_in_pgt(bcf, sibling):
    """[Hazard] The physical phasing string still names allele 2 on a biallelic row.

    GT is projected by allele. A scalar string containing the same original genotype survives
    verbatim, so copying PGT can contradict the new GT and refer to an absent ALT.
    """
    pgt = 'FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing genotype">'
    data = vcf(row(5, 'T', 'C,' + sibling, '1|2:1|2', fmt='GT:PGT'), headers=(pgt,))
    result = bcf.run('norm', '-m-', '--multi-overlaps', '.', bcf.write(data))
    assert fields(result, 4, 8, 9) == [
        ('C', 'GT:PGT', '1|.:1|2'), (sibling, 'GT:PGT', '.|1:1|2')]


def test_heterogeneous_ploidy_and_depths(bcf):
    """[Required] Splitting must keep each sample's ploidy, phase set and allele depths together.

    The haploid sample shares a record with a triploid sample but still has only one GT slot.
    """
    data = vcf(row(5, 'T', 'C,G', '2:8,0,5:.', '1|2:0,7,5:20', '././.:.:.', fmt='GT:AD:PS'),
               samples=('haploid', 'diploid', 'triploid'), headers=(AD, PS))
    assert fields(bcf.norm(data), 4, 8, 9, 10, 11) == [
        ('C', 'GT:AD:PS', '0:8,0:.', '1|0:0,7:20', '././.:.,.:.'),
        ('G', 'GT:AD:PS', '1:8,5:.', '0|1:0,5:20', '././.:.,.:.'),
    ]


def test_independent_calls_keep_source_depths(bcf):
    """[Required] Equal GTs can have different support for a called ALT.

    Both samples call C and G in separate records. Only the first has zero reads for C.
    Keep the measurements separate until each source has been checked. A combined C/G
    genotype with no AD would lose the only difference between the samples.
    """
    data = vcf(row(5, 'T', 'G', '0/1:8,7', '0/1:8,7', fmt='GT:AD', info='SRC=1;AI=1'),
               row(5, 'T', 'C', '0/1:12,0', '0/1:12,9', fmt='GT:AD', info='SRC=2;AI=1'),
               headers=(*ORIGIN, AD), samples=('unsupported', 'supported'))
    normalized = bcf.work / 'normalized.bcf'
    bcf.run('norm', '-m-', '--multi-overlaps', '.', '-c', 'wC', '-f', bcf.ref,
            '-Ob', '-o', normalized, bcf.write(data))
    result = bcf.run('query', '-f', r'%SRC %ALT[ %SAMPLE=%GT:%AD]\n', normalized)
    assert sorted(result.stdout.splitlines()) == [
        '1 G unsupported=0/1:8,7 supported=0/1:8,7',
        '2 C unsupported=0/1:12,0 supported=0/1:12,9',
    ]


def test_ref_swap_leaves_ad_and_pl_in_submitted_order(bcf):
    """[Hazard] Automatic repair changes GT while leaving depths and likelihoods in the old order.

    The genome base is C. After the swap, PL still favors 0/0 for the sample now called 1/1.
    A manual swap must remap AD and discard stale likelihoods even on a separately emitted row.
    """
    pl = 'FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods">'
    data = vcf(row(22, 'A', 'C', '0/0:20,0:0,60,99', fmt='GT:AD:PL'), headers=(AD, pl))
    warned = bcf.norm(data, check='wC')
    assert 'REF_MISMATCH\tchr1\t22\tA\tC' in warned.stderr
    assert fields(warned, 3, 4, 8, 9) == [('A', 'C', 'GT:AD:PL', '0/0:20,0:0,60,99')]
    repaired = bcf.norm(data, check='wsC')
    assert fields(repaired, 3, 4, 8, 9) == [('C', 'A', 'GT:AD:PL', '1/1:20,0:0,60,99')]


@pytest.mark.parametrize('ad,c,g', [
    pytest.param('.', '.', '.', id='missing-field'),
    pytest.param('.,.,.', '.,.', '.,.', id='missing-vector'),
    pytest.param('15,.,2', '15,.', '15,2', id='missing-c-depth'),
    pytest.param('10', '10', '10', id='singleton'),
])
def test_missing_and_singleton_depths(bcf, ad, c, g):
    """[Hazard] A successful split can leave a single depth on a row with two alleles.

    Check AD length and missing entries before assigning a depth to the selected ALT.
    """
    result = bcf.norm(vcf(row(5, 'T', 'C,G', '1/2:' + ad, fmt='GT:AD'), headers=(AD,)))
    assert fields(result, 4, 9) == [('C', '1/0:' + c), ('G', '0/1:' + g)]


@pytest.mark.parametrize('ad', ['10,9', '10,9,4,5'])
def test_bad_ad_cardinality_can_abort_before_resolution(bcf, ad):
    """[Hazard] Malformed depth vectors can stop normalization before PharmCAT sees the split rows.

    Report the field and locus at normalization time. The sample resolver never sees these rows.
    """
    data = vcf(row(5, 'T', 'C,G', '1/2:' + ad, fmt='GT:AD'), headers=(AD,))
    result = bcf.norm(data, fails=True)
    assert 'FMT/AD' in result.stderr and 'chr1:5' in result.stderr


@pytest.mark.parametrize('number,value,c,g', [
    pytest.param('1', '020', '20', '20', id='leading-zero'),
    pytest.param('1', '.', '.', '.', id='missing'),
    pytest.param('1', '20,30', '20,30', '20,30', id='scalar-with-two-values'),
    pytest.param('A', '20,30', '20', '30', id='per-alt'),
    pytest.param('R', '10,20,30', '10,20', '10,30', id='per-allele'),
])
def test_phase_set_follows_header_cardinality(bcf, number, value, c, g):
    """[Hazard] A phase set should identify the same block on every sibling.

    Number=A or R makes bcftools split PS by allele. Check the declaration before normalization and check
    the value too, since a scalar declaration can still carry a list.
    """
    header = PS.replace('Number=1', 'Number=' + number)
    result = bcf.norm(vcf(row(5, 'T', 'C,G', '1|2:' + value, fmt='GT:PS'), headers=(header,)))
    assert fields(result, 4, 9) == [('C', '1|0:' + c), ('G', '0|1:' + g)]


def test_truncated_sample_fields_and_absent_ps(bcf):
    """[Required] A sample can omit the trailing PS value or the entire record can omit PS.

    Both leave the sample without an explicit phase set. Never borrow PS from another sample or row.
    """
    data = vcf(row(5, 'T', 'C,G', '1|2:20', '0/1', fmt='GT:PS'),
               row(6, 'A', 'G', '0|1', '0/0'), headers=(PS,), samples=('S1', 'S2'))
    assert fields(bcf.norm(data), 4, 8, 9, 10) == [
        ('C', 'GT:PS', '1|0:20', '0/1:.'), ('G', 'GT:PS', '0|1:20', '0/0:.'),
        ('G', 'GT', '0|1', '0/0'),
    ]


@pytest.mark.parametrize('key,kind', [('PL', 'Integer'), ('GP', 'Float')])
def test_number_g_is_reindexed_by_allele(bcf, key, kind):
    """[Hazard] PL and GP entries refer to genotype combinations in the original allele order.

    Neither split vector includes the C/G entry. Copying either vector to a rebuilt multiallelic record
    would assign values to the wrong genotypes.
    """
    header = f'FORMAT=<ID={key},Number=G,Type={kind},Description="Genotype values">'
    values = '0,10,20,30,40,50' if key == 'PL' else '0,0.1,0.2,0.3,0,0.4'
    result = bcf.norm(vcf(row(5, 'T', 'C,G', '1/2:' + values, fmt='GT:' + key), headers=(header,)))
    expected = ('0,10,20', '0,30,50') if key == 'PL' else ('0,0.1,0.2', '0,0.3,0.4')
    assert fields(result, 4, 9) == [('C', '1/0:' + expected[0]), ('G', '0/1:' + expected[1])]
