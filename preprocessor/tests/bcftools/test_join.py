"""Legacy behavior of norm -m+. Keep these pins separate from the replacement core."""
import pytest

from .helpers import AD, PS, fields, row, vcf


def join(bcf, *rows, headers=(), fails=False):
    return bcf.run('norm', '-m+', '-c', 'w', '-f', bcf.ref, '-', data=vcf(*rows, headers=headers), fails=fails)


@pytest.mark.parametrize('first,second,expected', [
    pytest.param('1/.', '0/0', '1/0', id='fill-right-with-ref'),
    pytest.param('./1', '0/0', '0/1', id='fill-left-with-ref'),
    pytest.param('.|1', '1|0', '2|1', id='phased-complement'),
    pytest.param('1/.', '1/0', '1/2', id='fill-right-with-alt'),
    pytest.param('0/.', '0/1', '0/2', id='fill-after-ref'),
    pytest.param('1', './.', '1', id='haploid-before-missing'),
    pytest.param('./.', '1', '2', id='haploid-after-missing'),
    pytest.param('1', '0/0', '1/0', id='haploid-before-diploid-ref'),
    pytest.param('0|1', '0|1', '2|1', id='phased-same-right'),
    pytest.param('1|0', '1|0', '1/2', id='phased-same-left'),
    pytest.param('1|1', '0|1', '1|1', id='excess-alt-dosage'),
    pytest.param('0/0', '0|1', '0/2', id='first-row-unphased'),
    pytest.param('0|0', '0/1', '0|2', id='first-row-phased'),
])
def test_alleles_and_separators_can_be_overwritten(bcf, first, second, expected):
    """[Hazard] A join can fill a missing slot or change phase based on another row.

    Resolve the evidence per sample before deciding which alleles and separators to write.
    """
    result = join(bcf, row(5, 'T', 'C', first), row(5, 'T', 'G', second))
    assert fields(result, 3, 4, 9) == [('T', 'C,G', expected)]


def test_repeated_call_counts_twice(bcf):
    """[Hazard] Joining two copies of a heterozygous observation can report a homozygous ALT.

    Compare repeated records before combining them so agreeing copies contribute dosage only once.
    """
    repeated = row(5, 'T', 'C', '0/1')
    assert fields(join(bcf, repeated, repeated), 4, 9) == [('C', '1/1')]


def test_first_row_decides_format_and_phase_set(bcf):
    """[Hazard] A filler placed first can discard AD and PS or supply its own phase set.

    The called sample needs the phase and depths associated with its evidence, regardless of sort order.
    """
    variant = row(5, 'T', 'G', '0|1:20:12,9', fmt='GT:PS:AD')
    filler = row(5, 'T', 'C', '.|.')
    assert fields(join(bcf, filler, variant, headers=(PS, AD)), 4, 8, 9) == [('C,G', 'GT', '0|2')]
    other = row(5, 'T', 'C', '.|.:30', fmt='GT:PS')
    assert fields(join(bcf, other, variant, headers=(PS, AD)), 8, 9) == [('GT:PS', '0|2:30')]


def test_missing_ad_can_abort_join_but_absent_ad_does_not(bcf):
    """[Hazard] A dot in a declared AD field can stop a join that succeeds with GT alone.

    Treat a missing depth vector carefully when constructing filler rows or one sample can block the file.
    """
    first = row(5, 'T', 'TA', '0/1:15,12', fmt='GT:AD')
    missing = row(5, 'T', 'TG', './.:.', fmt='GT:AD')
    result = join(bcf, first, missing, headers=(AD,), fails=True)
    assert 'could not merge FORMAT tag AD' in result.stderr and 'chr1:5' in result.stderr
    result = join(bcf, first, row(5, 'T', 'TG', './.'), headers=(AD,))
    assert fields(result, 3, 4, 9) == [('T', 'TA,TG', '0/1:15,12,.')]


def test_later_depth_replaces_reference_even_if_missing(bcf):
    """[Hazard] The later row can erase a measured reference depth with a missing value.

    Preserve depths from the source that supports the displayed call.
    """
    result = join(bcf, row(5, 'T', 'C', '0/1:12,15', fmt='GT:AD'),
                  row(5, 'T', 'G', '0/0:.,.', fmt='GT:AD'), headers=(AD,))
    assert fields(result, 4, 9) == [('C,G', '0/1:.,15,.')]


def test_unobserved_genotype_likelihood_is_missing(bcf):
    """[Hazard] Neither biallelic input measured the likelihood of the combined C/G genotype.

    The joined PL vector contains a gap. Treating it as a complete set would invent evidence.
    """
    header = 'FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihood">'
    result = join(bcf, row(5, 'T', 'C', '0/1:0,10,20', fmt='GT:PL'),
                  row(5, 'T', 'G', '0/0:0,30,60', fmt='GT:PL'), headers=(header,))
    assert fields(result, 4, 9) == [('C,G', '0/1:0,10,20,30,.,60')]


def test_longest_ref_pads_each_insertion_and_keeps_unlisted_index(bcf):
    """[Required] Compare insertion alleles after extending them to the deletion's longer REF.

    In the padded ALT list, index 3 must still identify the unlisted insertion.
    """
    result = join(bcf, row(11, 'C', 'CAT', '0/1'), row(11, 'C', 'CATAT', './.'),
                  row(11, 'C', 'CATATAT', '0/1'), row(11, 'CAT', 'C', '0/0'))
    assert fields(result, 1, 3, 4, 9) == [('11', 'CAT', 'CATAT,CATATAT,CATATATAT,C', '3/1')]


@pytest.mark.parametrize('ref,first,second,expected', [
    pytest.param('T', '<*>', 'C', [('<*>,C', '0/1')], id='placeholder-with-snp'),
    pytest.param('T', 'C', '*', [('C', '0/1'), ('*', '0/0')], id='spanning-deletion-separate'),
    pytest.param('T', 'C', 'TG', [('C', '0/1'), ('TG', '0/0')], id='insertion-separate'),
    pytest.param('TC', 'CT', '<*>', [('<*>', '0/0'), ('CT', '0/1')], id='mnp-and-placeholder'),
    pytest.param('TC', 'T', 'GGG', [('T', '0/1'), ('GGG', '0/0')], id='deletion-and-replacement'),
])
def test_variant_type_controls_which_records_join(bcf, ref, first, second, expected):
    """[Hazard] A shared position can produce several output rows depending on variant type.

    Inspect every row at a target or a separately emitted allele can disappear from consideration.
    """
    result = join(bcf, row(31, ref, first, '0/1'), row(31, ref, second, '0/0'))
    assert fields(result, 4, 9) == expected


def test_sort_before_join_uses_ref_then_alt(bcf):
    """[Hazard] Sorting can place a filler ahead of a submitted call at the same position.

    The join takes fields from the first row, so input order alone cannot protect sample metadata.
    """
    data = vcf(row(11, 'CAT', 'C', '1'), row(11, 'C', 'CATAT', '0'), row(11, 'C', 'cat', '1'))
    assert fields(bcf.run('sort', '-', data=data), 3, 4) == [('C', 'CATAT'), ('C', 'cat'), ('CAT', 'C')]


def test_cohort_width_can_change_padding_for_a_haploid_call(bcf):
    """[Hazard] A diploid neighbor can make a haploid ALT appear with a second missing slot.

    Determine ploidy from the sample's original call before deciding whether the call is partial.
    """
    # Compare with haploid-after-missing above. Sample A alone gets 2 instead of 2/.
    data = vcf(row(5, 'T', 'C', './.', '0/0'), row(5, 'T', 'G', '1', '0/1'), samples=('A', 'B'))
    result = bcf.run('norm', '-m+', '-c', 'w', '-f', bcf.ref, '-', data=data)
    assert fields(result, 4, 9, 10) == [('C,G', '2/.', '0/2')]


def test_clean_dot_split_and_rejoin_control(bcf):
    """[Experiment] Check whether a clean split and join preserves these calls in isolation.

    This control helps separate the effect of splitting from the effect of adding or removing rows.
    """
    data = vcf(row(5, 'T', 'C,G', '1/2', '2|1', './1', '1/.', '0/2', '2/2'),
               samples=('A', 'B', 'C', 'D', 'E', 'F'))
    result = bcf.run('norm', '-m-', '--multi-overlaps', '.', '-c', 'wC', '-f', bcf.ref, '-', data=data)
    joined = bcf.run('norm', '-m+', '-c', 'w', '-f', bcf.ref, '-', data=result.stdout)
    assert fields(joined, 4, 9, 10, 11, 12, 13, 14) == [('C,G', '1/2', '2|1', './1', '1/.', '0/2', '2/2')]


@pytest.mark.parametrize('alts,gt,other_alt,other_gt,expected', [
    # CG goes to a set-aside line. A filler preserves the hole, a called row can overwrite it.
    pytest.param('C,CG', '1/2', 'G', './.', ('C,G', '1/.'), id='filler-keeps-missing'),
    pytest.param('C,CG', '1/2', 'G', '0/0', ('C,G', '1/0'), id='reference-fills-protected-slot'),
    pytest.param('C,CG', '1/2', 'G', '1/0', ('C,G', '1/2'), id='alt-fills-protected-slot'),
    pytest.param('C,CG', '2/2', 'G', '0/0', ('C,G', '0/0'), id='two-slots-become-ref'),
    pytest.param('C,CG', '1/2', 'C', '1/.', ('C', '1/1'), id='duplicate-inflates-dosage'),
    # Even when all siblings survive, a repeat can displace an ALT and a filler can change phase.
    pytest.param('C,G', '1/2', 'C', '1/.', ('C,G', '1/1'), id='duplicate-displaces-sibling'),
    pytest.param('C,G', '2|1', 'A', './.', ('A,C,G', '3/2'), id='unphased-filler-loses-phase'),
    pytest.param('C,G', '2|1', 'A', '.|.', ('A,C,G', '3|2'), id='phased-filler-keeps-phase'),
    pytest.param('C,G', '1/.', 'A', '0/0', ('A,C,G', '2/0'), id='reference-fills-submitted-missing'),
])
def test_join_after_dot_split(bcf, alts, gt, other_alt, other_gt, expected):
    """[Hazard] A dot left by a sibling offers no protection against a later join.

    Independent rows can fill a slot belonging to a set-aside allele, repeats can inflate dosage and even
    a missing filler can change phase. Resolve these cases using the original source.
    """
    result = bcf.run('norm', '-m-', '--multi-overlaps', '.', '-c', 'wC', '-f', bcf.ref, '-',
                     data=vcf(row(5, 'T', alts, gt)))
    siblings = fields(result, 4, 9)
    assert len(siblings) == 2
    kept = [row(5, 'T', a, g) for a, g in siblings if a != 'CG']
    data = vcf(*kept, row(5, 'T', other_alt, other_gt))
    ordered = bcf.run('sort', '-', data=data)
    joined = bcf.run('norm', '-m+', '-c', 'w', '-f', bcf.ref, '-', data=ordered.stdout)
    assert fields(joined, 4, 9) == [expected]
