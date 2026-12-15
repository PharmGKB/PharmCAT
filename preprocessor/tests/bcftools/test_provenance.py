"""Every source allele must remain traceable even after splitting, sorting and realignment."""
import pytest

from .helpers import AD, END, ORIGIN, PS, fields, records, row, vcf


@pytest.mark.parametrize('pos,ref,alts,gt,expected', [
    (5, 'T', '.', '0/0', [('5', 'T', '.', 'SRC=42')]),
    (5, 'T', 'G', '0/1', [('5', 'T', 'G', 'SRC=42;AI=1')]),
    (5, 'T', 'G,C,A', '3/1', [('5', 'T', 'G', 'SRC=42;AI=1'),
                               ('5', 'T', 'C', 'SRC=42;AI=2'),
                               ('5', 'T', 'A', 'SRC=42;AI=3')]),
    (12, 'A', 'ATA', '0/1', [('11', 'C', 'CAT', 'SRC=42;AI=1')]),
    (11, 'CAT', 'C,CATAT', '1|2', [('11', 'CAT', 'C', 'SRC=42;AI=1'),
                                     ('11', 'C', 'CAT', 'SRC=42;AI=2')]),
    (21, 'AC', 'AT,GG', '2/2', [('21', 'AC', 'GG', 'SRC=42;AI=2'),
                                  ('22', 'C', 'T', 'SRC=42;AI=1')]),
    (31, 'TC', 'T,TA', '1/2', [('31', 'TC', 'T', 'SRC=42;AI=1'),
                                 ('32', 'C', 'A', 'SRC=42;AI=2')]),
    (5, 'C', 'T,G', '0/2', [('5', 'C', 'T', 'SRC=42;AI=1'),
                              ('5', 'C', 'G', 'SRC=42;AI=2')]),
],
    ids=['no-alt', 'single-alt', 'three-alts', 'left-alignment', 'shared-anchor',
         'second-alt-sorts-first', 'substitution-moves-right', 'ref-mismatch'])
def test_allele_identity(bcf, pos, ref, alts, gt, expected):
    """[Required] Track every submitted ALT through changes in position, padding and row order.

    The source ordinal and original ALT index link each normalized allele to the right genotype slot. A
    row with no ALT needs only its source ordinal.
    """
    indexes = ','.join(str(i + 1) for i in range(len(alts.split(','))))
    info = 'SRC=42' if alts == '.' else f'SRC=42;AI={indexes}'
    result = bcf.norm(vcf(row(pos, ref, alts, gt, info=info), headers=ORIGIN))
    # Only the allele mapping matters. No dependence on ordering of siblings or INFO fields.
    assert sorted((p, r, a, sorted(tags.split(';'))) for p, r, a, tags in fields(result, 1, 3, 4, 7)) == sorted(
        (p, r, a, sorted(tags.split(';'))) for p, r, a, tags in expected)


@pytest.mark.parametrize('alt', ['*', '<*>', '<NON_REF>', '<DEL>', 'T[chr2:5[', '.T'],
    ids=['spanning-deletion', 'star-placeholder', 'non-ref-placeholder', 'symbolic-deletion',
         'paired-breakend', 'leading-dot-breakend'])
def test_non_sequence_sibling(bcf, alt):
    """[Hazard] A breakend can retain both identity tags while moving off the target.

    Check position, orientation and END alongside the tags or exact-position selection can lose the event.
    """
    data = vcf(row(5, 'T', f'C,{alt}', '1/2', info='SRC=1;AI=1,2;END=12'), headers=(*ORIGIN, END))
    result = bcf.norm(data)
    # Before 1.25 a leading dot can be realigned off the target, even changing breakend orientation.
    moved = alt == '.T' and bcf.version < (1, 25)
    pos, ref, second, end = ('4', 'C', 'C.', 'END=4') if moved else ('5', 'T', alt, 'END=12')
    assert sorted((r[1], r[3], r[4], set(r[7].split(';')), r[9]) for r in records(result)) == sorted([
        ('5', 'T', 'C', {'SRC=1', 'AI=1', 'END=12'}, '1/0'),
        (pos, ref, second, {'SRC=1', 'AI=2', end}, '0/1'),
    ])


@pytest.mark.parametrize('suffix', ['.bcf', '.vcf.gz'])
def test_indistinguishable_copies_and_converging_sources(bcf, suffix):
    """[Required] Keep each copy's GT, AD and PS together even when the normalized keys coincide.

    The resolver needs separate evidence from each submission to detect disagreement.
    """
    # Same ID and alleles, different calls. A text-based OLD_REC key would conflate the copies.
    data = vcf(row(5, 'T', 'C,CG', '2/2:1,0,9:11', '0|1:4,6,0:20', fmt='GT:AD:PS',
                   info='SRC=1;AI=1,2', name='rs1'),
               row(5, 'T', 'C,CG', '0/0:9,0,0:12', '1|2:0,3,6:21', fmt='GT:AD:PS',
                   info='SRC=2;AI=1,2', name='rs1'),
               row(11, 'C', 'CAT', '0/1', '.', info='SRC=3;AI=1'),
               row(12, 'A', 'ATA', '1/1', '1', info='SRC=4;AI=1'),
               headers=(*ORIGIN, AD, PS), samples=('A', 'B'))
    source = bcf.write(data, 'source' + suffix, indexed=True)
    normalized = bcf.work / 'norm.bcf'
    bcf.run('norm', '-m-', '-c', 'w', '-f', bcf.ref, '-Ob', '-o', normalized, source)
    output = bcf.work / 'sorted.bcf'
    bcf.run('sort', '-Ob', '-o', output, normalized)
    bcf.run('index', output)
    result = bcf.run('query', '-r', 'chr1:5-11', '-f',
                     r'%SRC %AI %CHROM %POS %ID %REF %ALT[ %SAMPLE=%GT:%AD:%PS]\n', output)
    assert sorted(result.stdout.splitlines()) == [
        '1 1 chr1 5 rs1 T C A=0/0:1,0:11 B=0|1:4,6:20',
        '1 2 chr1 5 rs1 T CG A=1/1:1,9:11 B=0|0:4,0:20',
        '2 1 chr1 5 rs1 T C A=0/0:9,0:12 B=1|0:0,3:21',
        '2 2 chr1 5 rs1 T CG A=0/0:9,0:12 B=0|1:0,6:21',
        '3 1 chr1 11 . C CAT A=0/1:.:. B=.:.:.',
        '4 1 chr1 11 . C CAT A=1/1:.:. B=1:.:.',
    ]


def test_case_conversion_keeps_identity(bcf):
    """[Required] Case conversion must preserve the link between each ALT and its original index.

    A change in spelling must leave the genotype associated with the same allele.
    """
    result = bcf.norm(vcf(row(5, 't', 'c,g', '1/2', info='SRC=7;AI=1,2'), headers=ORIGIN), check='wC')
    ref, c, g = ('T', 'C', 'G') if bcf.version >= (1, 25) else ('t', 'c', 'g')
    assert sorted(fields(result, 3, 4, 7)) == [(ref, c, 'SRC=7;AI=1'), (ref, g, 'SRC=7;AI=2')]


def test_old_rec_tag_tracks_splits_case_moves_and_copy_order(bcf):
    """[Required] OLD_REC must record pre-normalization alleles, survive moves and keep copy order.

    Split rows carry the 1-based ALT index, moved-without-split rows omit it, untouched rows have none,
    and identical multiallelic copies stay in submission order at both normalized coordinates.
    """
    data = vcf(
        row(5, 't', 'c,cg', '1/2', '0/0'),
        row(6, 'A', 'G', '0/1', '0/0'),
        row(12, 'A', 'ATA', '0/1', '0/0'),
        row(21, 'AC', 'AT,GG', '2/2', '1|2'),
        row(21, 'AC', 'AT,GG', '0/0', '1|.'),
        samples=('A', 'B'),
    )
    result = bcf.run('norm', '-m-', '--multi-overlaps', '.', '--old-rec-tag', 'OLD_REC',
                     '-c', 'wC', '-f', bcf.ref, '-', data=data)
    t_ref, c_alt, cg_alt = ('T', 'C', 'CG') if bcf.version >= (1, 25) else ('t', 'c', 'cg')
    assert fields(result, 1, 3, 4, 7, 9, 10) == [
        ('5', t_ref, c_alt, 'OLD_REC=chr1|5|t|c,cg|1', '1/.', '0/0'),
        ('5', t_ref, cg_alt, 'OLD_REC=chr1|5|t|c,cg|2', './1', '0/0'),
        ('6', 'A', 'G', '.', '0/1', '0/0'),
        ('11', 'C', 'CAT', 'OLD_REC=chr1|12|A|ATA', '0/1', '0/0'),
        ('21', 'AC', 'GG', 'OLD_REC=chr1|21|AC|AT,GG|2', '1/1', '.|1'),
        ('21', 'AC', 'GG', 'OLD_REC=chr1|21|AC|AT,GG|2', '0/0', '.|.'),
        ('22', 'C', 'T', 'OLD_REC=chr1|21|AC|AT,GG|1', './.', '1|.'),
        ('22', 'C', 'T', 'OLD_REC=chr1|21|AC|AT,GG|1', '0/0', '1|.'),
    ]
