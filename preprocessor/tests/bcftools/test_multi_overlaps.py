"""Can complete, tagged norm -m- projections recover GT without an unsplit genotype store?"""
from itertools import product
import os
import re

import pytest

from .helpers import AD, END, ORIGIN, PS, fields, records, row, vcf


def split(bcf, data, mode='.'):
    return bcf.run('norm', '-m-', '--multi-overlaps', mode, '-c', 'wC', '-f', bcf.ref, '-', data=data)


def recover(indexed_gts, n_alts, mode='.'):
    """Test-only inverse for one sample of one SRC, with the ALT count from before splitting.

    Compare the inverse with submitted GTs, never with a rejoin. This models inter-allele
    separators, not a leading phase indicator (see the separate VCF 4.5 test).
    """
    by_index = {}
    for index, gt in indexed_gts:
        if index in by_index:
            raise ValueError('duplicate sibling')
        by_index[index] = re.split(r'([/|])', gt)
    if set(by_index) != set(range(1, n_alts + 1)):
        raise ValueError('incomplete sibling set')
    parts = by_index[1].copy()
    if any(tokens[1::2] != parts[1::2] for tokens in by_index.values()):
        raise ValueError('different ploidy or separators')
    for slot in range(0, len(parts), 2):
        column = [by_index[i][slot] for i in range(1, n_alts + 1)]
        if all(x == '.' for x in column):
            parts[slot] = '.'
        elif all(x == '0' for x in column):
            parts[slot] = '0'
        elif column.count('1') == 1 and column.count(mode) == n_alts - 1:
            parts[slot] = str(column.index('1') + 1)
        else:
            raise ValueError('inconsistent projections')
    return ''.join(parts)


@pytest.mark.parametrize('case,expected', [
    pytest.param([(1, '1/.')], 'incomplete sibling set', id='missing-sibling'),
    pytest.param([(1, '1/.'), (1, './1')], 'duplicate sibling', id='duplicate-index'),
    pytest.param([(1, '1/.'), (3, './1')], 'incomplete sibling set', id='unexpected-index'),
    pytest.param([(1, '1/.'), (2, '.')], 'different ploidy or separators', id='different-ploidy'),
    pytest.param([(1, '1/.'), (2, '.|1')], 'different ploidy or separators', id='different-phase'),
    pytest.param([(1, '1/.'), (2, '1/.')], 'inconsistent projections', id='two-alts-in-one-slot'),
    pytest.param([(1, '0/.'), (2, './1')], 'inconsistent projections', id='mixed-ref-and-missing'),
])
def test_recovery_rejects_corrupt_projections(case, expected):
    """[Experiment] Check that the test decoder rejects incomplete or contradictory evidence.

    A missing sibling could otherwise make a called allele look unreported. These inputs are constructed
    directly to test the decoder without invoking bcftools.
    """
    with pytest.raises(ValueError, match=expected):
        recover(case, 2)


@pytest.mark.parametrize('mode,expected', [
    ('0', [('C', '1/0', '0/0', '1/.', './.', '0|1'), ('CG', '0/1', '1/1', '0/.', './.', '1|0')]),
    ('.', [('C', '1/.', './.', '1/.', './.', '.|1'), ('CG', './1', '1/1', './.', './.', '1|.')]),
], ids=['project-zero', 'project-dot'])
def test_selected_sibling_and_submitted_missing(bcf, mode, expected):
    """[Experiment] Compare a selected sibling with a genuinely missing allele under both modes.

    In dot mode samples A and C look identical on the C row. The CG row distinguishes their calls.
    """
    data = vcf(row(5, 'T', 'C,CG', '1/2', '2/2', '1/.', './.', '2|1'), samples=('A', 'B', 'C', 'D', 'E'))
    assert fields(split(bcf, data, mode), 4, 9, 10, 11, 12, 13) == expected


def test_dot_mode_leaves_unsplit_rows_intact(bcf):
    """[Required] Reference-only and biallelic rows have no other ALT to project.

    The resolver must be able to use their original ploidy, phase and missing slots directly.
    """
    data = vcf(row(5, 'T', '.', '0|.', '0/0', '0', info='SRC=1'),
               row(5, 'T', 'G', '1|.', '0/1', '1', info='SRC=2;AI=1'),
               headers=ORIGIN, samples=('A', 'B', 'C'))
    assert fields(split(bcf, data), 4, 7, 9, 10, 11) == [
        ('.', 'SRC=1', '0|.', '0/0', '0'), ('G', 'SRC=2;AI=1', '1|.', '0/1', '1')]


def test_unselected_placeholder_beside_set_aside_insertion(bcf):
    """[Hazard] Neither sample calls the placeholder, but both carry the insertion.

    If the insertion is set aside, a reference call on the placeholder would hide its dosage.
    """
    data = vcf(row(5, 'T', 'CG,<NON_REF>', '0/1', '1/1'), samples=('A', 'B'))
    assert fields(split(bcf, data), 4, 9, 10) == [
        ('CG', '0/1', '1/1'), ('<NON_REF>', '0/.', './.')]


def test_multi_digit_alt_index(bcf):
    """[Experiment] Verify that reconstruction treats ALT 10 as one allele index.

    Parsing GT one character at a time would corrupt both the selected allele and the apparent ploidy.
    """
    data = vcf(row(5, 'T', 'C,G,A,TC,TG,TA,TCC,TGG,TAA,TAC', '10|2',
                   info='SRC=1;AI=1,2,3,4,5,6,7,8,9,10'), headers=ORIGIN)
    siblings = [(int(info.split('AI=')[1]), gt) for info, gt in fields(split(bcf, data), 7, 9)]
    assert recover(siblings, 10) == '10|2'


@pytest.mark.parametrize('mode', ['.', '0'], ids=['project-dot', 'project-zero'])
@pytest.mark.parametrize('alts,total', [('C,G', 2340), ('C,G,A', 5555)], ids=['two-alts', 'three-alts'])
def test_recover_all_calls_through_ploidy_four(bcf, mode, alts, total):
    """[Experiment] Can complete sibling groups replace a separate copy of the original GT?

    Compare recovered calls with the submitted strings, including mixed phase. Reverse sibling order so
    only the original ALT index can identify each allele.
    """
    # Exhaust all allele choices including missing, and every mixture of / and | between slots.
    n = len(alts.split(','))
    alphabet = ['.', *map(str, range(n + 1))]
    calls = [''.join(tokens) for ploidy in range(1, 5)
             for tokens in product(alphabet, *(['/|', alphabet] * (ploidy - 1)))]
    assert len(calls) == total
    samples = tuple(f'S{i}' for i in range(total))
    info = 'SRC=7;AI=' + ','.join(map(str, range(1, n + 1)))
    source = bcf.write(vcf(row(5, 'T', alts, *calls, info=info), headers=ORIGIN, samples=samples))
    dest = bcf.work / 'normalized.bcf'
    bcf.run('norm', '-m-', '--multi-overlaps', mode, '-c', 'wC', '-f', bcf.ref, '-Ob', '-o', dest, source)
    assert bcf.run('query', '-l', dest).stdout.splitlines() == list(samples)
    lines = bcf.run('query', '-f', r'%SRC\t%AI[\t%GT]\n', dest).stdout.splitlines()
    siblings = [line.split('\t') for line in lines]
    assert len(siblings) == n
    assert all(s[0] == '7' and len(s) == total + 2 for s in siblings)
    for i, original in enumerate(calls, start=2):
        projections = [(int(s[1]), s[i]) for s in reversed(siblings)]
        assert recover(projections, n, mode) == original, (original, projections)


def test_moved_sibling_must_be_read_before_target_selection(bcf):
    """[Hazard] Filtering to the target first can make a deletion look like a missing allele.

    Recover the source genotype while the sibling at the neighboring position is still available.
    """
    data = vcf(row(31, 'TC', 'T,TA', '1/1', './.', '1/2', './2', info='SRC=8;AI=1,2'),
               headers=ORIGIN, samples=('A', 'B', 'C', 'D'))
    result = split(bcf, data)
    assert fields(result, 1, 3, 4, 7, 9, 10, 11, 12) == [
        ('31', 'TC', 'T', 'SRC=8;AI=1', '1/1', './.', '1/.', './.'),
        ('32', 'C', 'A', 'SRC=8;AI=2', './.', './.', './1', './1'),
    ]
    # At POS 32 alone the two distinct calls in each pair look identical.
    target = bcf.work / 'target.tsv'
    target.write_text('chr1\t32\n')
    retained = bcf.run('view', '-T', target, '-', data=result.stdout)
    assert fields(retained, 1, 9, 10, 11, 12) == [('32', './.', './.', './1', './1')]


def test_group_by_source_and_original_index_across_sort_and_duplicate_keys(bcf):
    """[Experiment] Can original indexes recover each submission when keys collide and order changes?

    Grouping by normalized position or allele text would mix distinct calls from separate source records.
    """
    # AI=2 sorts before AI=1. The third source converges on the same normalized substitution.
    data = vcf(row(21, 'AC', 'AT,GG', '2/2', '1|2', info='SRC=1;AI=1,2'),
               row(21, 'AC', 'AT,GG', '0/0', '1|.', info='SRC=2;AI=1,2'),
               row(22, 'C', 'T', '0/1', '0|0', info='SRC=3;AI=1'),
               headers=ORIGIN, samples=('A', 'B'))
    sorted_rows = bcf.run('sort', '-', data=split(bcf, data).stdout)
    groups = {}
    for r in records(sorted_rows):
        tags = dict(tag.split('=') for tag in r[7].split(';'))
        groups.setdefault(tags['SRC'], []).append((int(tags['AI']), r[9:]))
    assert [i for i, _ in groups['1']] == [2, 1]
    counts = {'1': 2, '2': 2, '3': 1}
    assert {src: [recover([(i, gts[s]) for i, gts in siblings], counts[src]) for s in range(2)]
            for src, siblings in groups.items()} == {
        '1': ['2/2', '1|2'], '2': ['0/0', '1|.'], '3': ['0/1', '0|0']}


@pytest.mark.parametrize('alt', ['<*>', '<NON_REF>', '*', '<DEL>', 'T[chr2:5['],
    ids=['star-placeholder', 'non-ref-placeholder', 'spanning-deletion', 'symbolic-deletion',
         'paired-breakend'])
def test_symbolic_or_breakend_sibling_preserves_depths_and_phase(bcf, alt):
    """[Required] A separately reported event still needs the depth for its own ALT and the correct PS.

    Verify these alongside the projected GT so that routing the sibling preserves the sample's evidence.
    """
    data = vcf(row(5, 'T', f'C,{alt}', '1|2:0,7,5:20', '0/1:8,3,0:.', info='SRC=1;AI=1,2;END=12',
                   fmt='GT:AD:PS'), headers=(*ORIGIN, END, AD, PS), samples=('A', 'B'))
    result = split(bcf, data)
    assert fields(result, 1, 4, 8, 9, 10) == [
        ('5', 'C', 'GT:AD:PS', '1|.:0,7:20', '0/1:8,3:.'),
        ('5', alt, 'GT:AD:PS', '.|1:0,5:20', '0/.:8,0:.'),
    ]
    assert fields(result, 7) == [('SRC=1;AI=1;END=12',), ('SRC=1;AI=2;END=12',)]


def test_invalid_index_is_indistinguishable_from_missing_after_split(bcf):
    """[Hazard] Dot mode makes an out-of-range index look exactly like a submitted missing allele.

    Even a complete sibling group cannot recover this error. Validate indexes before splitting.
    """
    data = vcf(row(5, 'T', 'C,G', '0/3', '0/.'), samples=('bad', 'partial'))
    error = bcf.run('view', '-c', '0', '-Ou', '-o', os.devnull, '-', data=data, fails=True)
    assert 'Incorrect allele' in error.stderr and 'bad' in error.stderr
    assert fields(split(bcf, data), 4, 9, 10) == [('C', '0/.', '0/.'), ('G', '0/.', '0/.')]


def test_vcf45_haploid_phase_needs_special_handling(bcf):
    """[Hazard] VCF 4.5 can print a leading phase indicator on a missing haploid projection.

    Counting every bar as a separator would turn one missing allele into two.
    """
    data = vcf(row(5, 'T', 'C,G', '1', '2', '1|2'), samples=('A', 'B', 'C')).replace('VCFv4.3', 'VCFv4.5')
    missing = '|.' if bcf.htslib >= (1, 22) else '.'
    assert fields(split(bcf, data), 4, 9, 10, 11) == [
        ('C', '1', missing, '1|.'), ('G', missing, '1', '.|1')]
