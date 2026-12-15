"""Coordinate and extent determine which symbolic events survive exact-POS selection."""
import pytest

from .helpers import END, ORIGIN, SVLEN, fields, row, vcf


@pytest.mark.parametrize('alt', ['<DEL>', '<DUP>', '<INS>'], ids=['deletion', 'duplication', 'insertion'])
@pytest.mark.parametrize('extent', ['.', 'END=12', 'SVLEN={length}', 'END=12;SVLEN={length}'],
    ids=['no-length', 'end-only', 'svlen-only', 'end-and-svlen'])
def test_symbolic_location(bcf, alt, extent):
    """[Hazard] A deletion can move to position 1 when the tool cannot derive its length.

    A filter for position 5 would then miss the event. Check END and SVLEN separately and together.
    """
    info = extent.format(length=-7 if alt == '<DEL>' else 7)
    data = vcf(row(5, 'T', alt, '0/1', info=info), headers=(END, SVLEN))
    # htslib 1.21 does not use SVLEN to derive the record length.
    lost = alt == '<DEL>' and (info == '.' or (info == 'SVLEN=-7' and bcf.htslib < (1, 22)))
    pos, ref = ('1', 'G') if lost else ('5', 'T')
    assert fields(bcf.norm(data), 1, 3, 4, 7, 9) == [(pos, ref, alt, info, '0/1')]


@pytest.mark.parametrize('number', ['A', '.'], ids=['per-alt', 'variable-length'])
@pytest.mark.parametrize('alts,lengths', [('<DEL>,<DUP>', '-7,7'), ('<DEL>,<DEL>', '-7,-5')],
    ids=['different-events', 'same-token-different-lengths'])
def test_distinct_events_and_shared_end(bcf, number, alts, lengths):
    """[Hazard] Two deletions can share ALT text and END while describing different lengths.

    Number=A selects each event's SVLEN. Number=. repeats the list, so retain original indexes before
    interpreting lengths or comparing records for duplicates.
    """
    header = SVLEN.replace('Number=A', 'Number=' + number)
    data = vcf(row(5, 'T', alts, '1/2', info='END=12;SVLEN=' + lengths), headers=(END, header))
    first, second = lengths.split(',') if number == 'A' else (lengths, lengths)
    assert fields(bcf.norm(data), 1, 4, 7, 9) == [
        ('5', '<DEL>', 'END=12;SVLEN=' + first, '1/0'),
        ('5', alts.split(',')[1], 'END=12;SVLEN=' + second, '0/1'),
    ]


@pytest.mark.parametrize('length,pos,ref', [('-7', '5', 'T'), ('-4', '4', 'C')])
def test_deletion_normalized_alone(bcf, length, pos, ref):
    """[Experiment] Establish the destination of each deletion without a sibling or shared END.

    In the fixture FASTA the four-base deletion can shift left one base. The seven-base deletion
    cannot. On htslib 1.21 neither length is recognized from SVLEN alone.
    """
    data = vcf(row(5, 'T', '<DEL>', '0/1', info='SVLEN=' + length), headers=(SVLEN,))
    if bcf.htslib < (1, 22):
        pos, ref = '1', 'G'
    assert fields(bcf.norm(data), 1, 3, 4, 7) == [(pos, ref, '<DEL>', 'SVLEN=' + length)]


@pytest.mark.parametrize('end', ['', 'END=12;'], ids=['svlen-only', 'shared-end'])
@pytest.mark.parametrize('number,lengths,gt,positions', [
    ('A', '-7,-4', '1|2', ('5', '4')),
    ('A', '-4,-7', '2|1', ('4', '5')),
    ('.', '-7,-4', '1|2', ('5', '5')),
    ('.', '-4,-7', '2|1', ('4', '4')),
], ids=['per-alt-long-first', 'per-alt-short-first', 'variable-long-first', 'variable-short-first'])
def test_deletion_order_and_exact_position(bcf, end, number, lengths, gt, positions):
    """[Hazard] Reordering the same phased deletions can remove both from the target.

    Positions are in original ALT order. With SVLEN alone on htslib 1.22+, Number=A matches
    the individually normalized deletions. With Number=. both follow the first length even
    though both original indexes survive. A shared END keeps both at 5 in either order.
    """
    header = SVLEN.replace('Number=A', 'Number=' + number)
    info = f'{end}SVLEN={lengths};SRC=1;AI=1,2'
    data = vcf(row(5, 'T', '<DEL>,<DEL>', gt, info=info), headers=(END, header, *ORIGIN))
    result = bcf.run('norm', '-m-', '--multi-overlaps', '.', '-c', 'wC', '-f', bcf.ref, bcf.write(data))

    if end:
        positions = ('5', '5')
    elif bcf.htslib < (1, 22):
        positions = ('1', '1')
    refs = {'1': 'G', '4': 'C', '5': 'T'}
    expected = []
    for index, (pos, length) in enumerate(zip(positions, lengths.split(',')), start=1):
        svlen = length if number == 'A' else lengths
        tags = f'{end}SVLEN={svlen};SRC=1;AI={index}'
        projected = '1|.' if length == '-7' else '.|1'
        expected.append((pos, refs[pos], '<DEL>', tags, projected))
    assert sorted(fields(result, 1, 3, 4, 7, 9)) == sorted(expected)

    targets = bcf.work / 'targets.tsv'
    targets.write_text('chr1\t5\n')
    selected = bcf.run('view', '-T', targets, '-', data=result.stdout)
    assert sorted(fields(selected, 1, 3, 4, 7, 9)) == sorted(r for r in expected if r[0] == '5')


@pytest.mark.parametrize('placeholder', ['<*>', '<NON_REF>'])
def test_reference_block_overlap_is_not_exact_position(bcf, placeholder):
    """[Required] A block spanning a target is eligible for regional extraction.

    Only the row starting at the target belongs in the exact-position pass. Confusing these steps could
    turn a block starting elsewhere into a local observation.
    """
    data = vcf(row(5, 'T', placeholder, '0/0', info='END=12'),
               row(11, 'C', 'G', '0/1'), headers=(END,))
    source = bcf.write(data, indexed=True)
    assert fields(bcf.run('view', '-r', 'chr1:11', source), 1, 4) == [('5', placeholder), ('11', 'G')]
    targets = bcf.work / 'targets.tsv'
    targets.write_text('chr1\t11\n')
    assert fields(bcf.run('view', '-T', targets, source), 1, 4) == [('11', 'G')]


@pytest.mark.parametrize('alt,info', [('.T', '.'), ('<DEL>', 'SVLEN=-7'), ('<DEL>', '.')],
    ids=['leading-dot-breakend', 'deletion-with-svlen', 'deletion-without-length'])
def test_split_without_realignment_preserves_symbolic_location(bcf, alt, info):
    """[Experiment] Can splitting alone keep symbolic alleles and breakends at the submitted position?

    The sequence sibling would still need reference validation and realignment before matching.
    """
    data = vcf(row(5, 'T', 'C,' + alt, '1|2', info=info),
               headers=(SVLEN.replace('Number=A', 'Number=.'),))
    result = bcf.run('norm', '-m-', '-', data=data)
    assert fields(result, 1, 3, 4, 7, 9) == [
        ('5', 'T', 'C', info, '1|0'), ('5', 'T', alt, info, '0|1')]
