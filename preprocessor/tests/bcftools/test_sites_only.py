"""Feasibility tests for normalizing only sites while storing genotypes separately."""
import pytest

from .helpers import END, ORIGIN, SVLEN, records, row, vcf


@pytest.mark.parametrize('pos,ref,alt,info,expected', [
    (5, 'T', 'C,CG', '.', [('5', 'T', 'C', 'SNP'), ('5', 'T', 'CG', 'OTHER')]),
    (12, 'A', 'ATA', '.', [('11', 'C', 'CAT', 'INDEL')]),
    (21, 'AC', 'AT,GG', '.', [('21', 'AC', 'GG', 'MNP'), ('22', 'C', 'T', 'SNP')]),
    (5, 'C', 'T,G', '.', [('5', 'C', 'T', 'SNP'), ('5', 'C', 'G', 'SNP')]),
    (5, 'T', 'C,<DEL>', 'END=12', [('5', 'T', 'C', 'SNP'), ('5', 'T', '<DEL>', 'OTHER')]),
    (5, 'T', '<DUP>', 'END=12;SVLEN=7', [('5', 'T', '<DUP>', 'OTHER')]),
    (5, 'T', 'C,<NON_REF>', '.', [('5', 'T', 'C', 'SNP'), ('5', 'T', '<NON_REF>', 'REF')]),
],
    ids=['mixed-alleles', 'left-alignment', 'moved-substitution', 'ref-mismatch',
         'snp-and-deletion', 'duplication-with-length', 'snp-and-placeholder'])
def test_full_and_sites_only_destinations(bcf, pos, ref, alt, info, expected):
    """[Experiment] Could we avoid expanding every sample when normalizing a large cohort?

    Compare site fields, variant types and mismatch reports with and without sample columns. The explicit
    destinations also catch cases where both paths change in the same way.
    """
    tags = 'SRC=11;AI=' + ('1,2' if ',' in alt else '1')
    if info != '.':
        tags += ';' + info
    source = bcf.write(vcf(row(pos, ref, alt, '0/1', info=tags), headers=(*ORIGIN, END, SVLEN)))
    sites = bcf.work / 'sites.bcf'
    bcf.run('view', '-G', '-I', '-Ob', '-o', sites, source)
    full, stripped = [bcf.run('norm', '-m-', '-c', 'w', '-f', bcf.ref, path) for path in (source, sites)]
    assert all(len(r) == 8 for r in records(stripped))
    assert records(stripped) == [r[:8] for r in records(full)]
    for result in (full, stripped):
        query = bcf.run('query', '-f', r'%POS\t%REF\t%ALT\t%TYPE\n', '-', data=result.stdout)
        assert [tuple(line.split('\t')) for line in query.stdout.splitlines()] == expected
    assert [s for s in full.stderr.splitlines() if s.startswith('REF_MISMATCH')] == [
        s for s in stripped.stderr.splitlines() if s.startswith('REF_MISMATCH')]


@pytest.mark.parametrize('alt', ['<*>', '<NON_REF>'])
def test_sample_len_can_change_extent_even_when_site_text_agrees(bcf, alt):
    """[Hazard] A sample's LEN can determine how far a reference block extends.

    Dropping the sample can shorten the block and change its overlaps even when POS stays the same.
    """
    header = 'FORMAT=<ID=LEN,Number=1,Type=Integer,Description="Reference block length">'
    data = vcf(row(5, 'T', alt, '0/0:8', fmt='GT:LEN'), headers=(header,))
    full = bcf.write(data)
    stripped = bcf.run('view', '-G', '-I', full)
    # Read back the VCF, so that rlen from the original BCF cannot mask the loss of FORMAT/LEN.
    assert bcf.run('query', '-f', '%END', full).stdout.strip() == ('12' if bcf.htslib >= (1, 22) else '5')
    assert bcf.run('query', '-f', '%END', '-', data=stripped.stdout).stdout.strip() == '5'
