"""Which normalized alleles reach a target depends on both overlap mode and event extent."""
import pytest

from .helpers import END, SVLEN, fields, row, vcf


def test_exact_and_covering_alleles_need_different_target_checks(bcf):
    """[Hazard] Variant overlap alone loses records anchored at the target.

    At 22 the split substitution contributes T directly and G from the second base of GG.
    The deletion at 21 removes base 22. The preceding deletion ends at 21 and the insertion at
    21 changes no target base. At 22 itself keep even indel anchors and explicit reference calls.
    """
    data = vcf(row(20, 'GA', 'G', '0/1'),
               row(21, 'A', 'AT', '0/1'),
               row(21, 'AC', 'A', '0/1'),
               row(21, 'AC', 'AT,GG', '1|2'),
               row(22, 'C', 'CG', '0/1'),
               row(22, 'CT', 'C', '0/1'),
               row(22, 'C', '.', '0/0'))
    normalized = bcf.work / 'normalized.bcf'
    bcf.run('norm', '-m-', '--multi-overlaps', '.', '-c', 'wC', '-f', bcf.ref,
            '-Ob', '-o', normalized, bcf.write(data))
    targets = bcf.work / 'targets.tsv'
    targets.write_text('chr1\t22\n')

    def selected(mode):
        result = bcf.run('view', '-T', targets, '--targets-overlap', mode, normalized)
        return sorted(fields(result, 1, 3, 4, 9))

    upstream = [('21', 'AC', 'A', '0/1'), ('21', 'AC', 'GG', '.|1')]
    substitution = [('22', 'C', 'T', '1|.')]
    anchors = [('22', 'C', 'CG', '0/1'), ('22', 'CT', 'C', '0/1'), ('22', 'C', '.', '0/0')]
    assert selected('pos') == sorted(substitution + anchors)
    assert selected('variant') == sorted(upstream + substitution)
    assert selected('record') == sorted(upstream + substitution + anchors)


@pytest.mark.parametrize('placeholder', ['<NON_REF>', '<*>'])
def test_overlap_includes_reference_blocks_as_well_as_deletions(bcf, placeholder):
    """[Hazard] Even variant overlap can select a reference block spanning the target.

    A block and a deletion with the same END both reach the subset. Only one reports a deletion.
    """
    data = vcf(row(5, 'T', placeholder, '0/0', info='END=12'),
               row(5, 'T', '<DEL>', '0/1', info='END=12'), headers=(END,))
    targets = bcf.work / 'targets.tsv'
    targets.write_text('chr1\t10\n')
    for mode in ('record', 'variant'):
        result = bcf.run('view', '-T', targets, '--targets-overlap', mode, '-', data=data)
        assert fields(result, 1, 4, 9) == [('5', placeholder, '0/0'), ('5', '<DEL>', '0/1')]


@pytest.mark.parametrize('number', ['A', '.'], ids=['per-alt', 'variable-length'])
@pytest.mark.parametrize('alts,lengths,gt', [
    ('TA,<DEL>', '1,-7', '1|2'),
    ('<DEL>,TA', '-7,1', '2|1'),
], ids=['insertion-first', 'deletion-first'])
def test_insertion_inherits_deletion_extent(bcf, number, alts, lengths, gt):
    """[Hazard] A sibling's END makes an insertion at 5 appear to cover 10.

    Split without realignment, then normalize just the sequence sibling. Number=A selects
    the insertion length correctly but both header types leave the deletion's endpoint.
    On 1.22 a leading deletion length can extend the insertion even after END is removed.
    """
    header = SVLEN.replace('Number=A', 'Number=' + number)
    data = vcf(row(5, 'T', alts, gt, info='END=12;SVLEN=' + lengths), headers=(END, header))
    split = bcf.run('norm', '-m-', '--multi-overlaps', '.', bcf.write(data))
    insertion = bcf.run('view', '-i', 'ALT="TA"', '-', data=split.stdout)
    result = bcf.run('norm', '-c', 'wC', '-f', bcf.ref, '-', data=insertion.stdout)
    svlen = '1' if number == 'A' else lengths
    assert fields(result, 1, 3, 4, 7, 9) == [('5', 'T', 'TA', 'END=12;SVLEN=' + svlen, '1|.')]

    targets = bcf.work / 'targets.tsv'
    targets.write_text('chr1\t10\n')
    select = ('view', '-T', targets, '--targets-overlap', 'variant')
    assert fields(bcf.run(*select, '-', data=result.stdout), 1, 4) == [('5', 'TA')]
    no_end = bcf.work / 'no_end.bcf'
    bcf.run('annotate', '-x', 'INFO/END', '-Ob', '-o', no_end, '-', data=result.stdout)
    assert fields(bcf.run('view', no_end), 1, 4, 7, 9) == [('5', 'TA', 'SVLEN=' + svlen, '1|.')]
    stale_length = bcf.htslib == (1, 22) and svlen == '-7,1'
    assert fields(bcf.run(*select, no_end), 1, 4) == ([('5', 'TA')] if stale_length else [])

    cleaned = bcf.work / 'insertion.bcf'
    bcf.run('annotate', '-x', 'INFO/END,INFO/SVLEN', '-Ob', '-o', cleaned, '-', data=result.stdout)
    assert fields(bcf.run('view', cleaned), 1, 4, 7, 9) == [('5', 'TA', '.', '1|.')]
    assert fields(bcf.run(*select, cleaned), 1, 4) == []
    alone = bcf.norm(vcf(row(5, 'T', 'TA', '1|.', info='SVLEN=1'), headers=(header,)))
    assert fields(alone, 1, 4, 9) == [('5', 'TA', '1|.')]
    assert fields(bcf.run(*select, '-', data=alone.stdout), 1, 4) == []
