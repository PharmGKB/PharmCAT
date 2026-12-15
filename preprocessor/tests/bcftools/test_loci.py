"""GRCh38 windows with local one-based POS, so no genome download or project resources are needed."""
import pytest

from .helpers import ORIGIN, fields, row, vcf


@pytest.mark.parametrize('chrom,start,sequence,pos,ref,alt,gt,expected', [
    # UGT1A1, equivalent insertion one base to the right
    ('chr2', 233760230, 'TGCCATATATATATATATAAG', 233760234, 'A', 'ATA', '0/1',
     [(233760233, 'C', 'CAT', '0/1', 'SRC=1;AI=1')]),
    # TPMT, a moved sibling projects a zero at the PGx position
    ('chr6', 18130683, 'TAGATATAACTTT', 18130686, 'AT', 'AC,GG', '2/2',
     [(18130686, 'AT', 'GG', '1/1', 'SRC=1;AI=2'), (18130687, 'T', 'C', '0/0', 'SRC=1;AI=1')]),
    # NUDT15, insertion and deletion share an anchor but have different normalized REFs
    ('chr13', 48037780, 'CCAGGAGTCGGAGTCGGAGTCGTGGTGACCAGCTGCAAGCATCCGCGTTGCGT',
     48037782, 'AGGAGTC', 'A,AGGAGTCGGAGTC', '1|2',
     [(48037782, 'AGGAGTC', 'A', '1|0', 'SRC=1;AI=1'), (48037782, 'A', 'AGGAGTC', '0|1', 'SRC=1;AI=2')]),
    # RYR1, the deletion and substitution normalize to different positions
    ('chr19', 38580038, 'CTTCTTCTTTGCT', 38580040, 'TC', 'T,TA', '1/2',
     [(38580040, 'TC', 'T', '1/0', 'SRC=1;AI=1'), (38580041, 'C', 'A', '0/1', 'SRC=1;AI=2')]),
],
    ids=['UGT1A1-left-alignment', 'TPMT-projected-reference', 'NUDT15-shared-anchor',
         'RYR1-moved-sibling'])
def test_grch38_normalized_destinations(bcf, chrom, start, sequence, pos, ref, alt, gt, expected):
    """[Required] Locate each submitted ALT after realignment against a GRCh38 sequence window.

    A shifted sibling can leave a projected zero at the target. Keep its source index so that the
    preprocessor can distinguish this from a submitted reference allele.
    """
    contigs = {chrom: sequence}
    bcf.ref = bcf.work / 'locus.fa'
    bcf.ref.write_bytes(f'>{chrom}\n{sequence}\n'.encode())
    info = 'SRC=1;AI=1,2' if ',' in alt else 'SRC=1;AI=1'
    data = vcf(row(pos - start + 1, ref, alt, gt, chrom=chrom, info=info), headers=ORIGIN, contigs=contigs)
    result = bcf.norm(data)
    assert 'REF_MISMATCH' not in result.stderr
    observed = [(int(p) + start - 1, r, a, g, t) for p, r, a, g, t in fields(result, 1, 3, 4, 9, 7)]
    assert sorted(observed) == sorted(expected)
