"""What has to be checked before normalization destroys evidence of an invalid input."""
import os

import pytest

from .helpers import AD, END, PS, SVLEN, fields, row, vcf


COUNTS = ('INFO=<ID=AC,Number=A,Type=Integer,Description="ALT count">',
          'INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">')
MARKS = tuple(f'FORMAT=<ID=PCATx{tag},Number=.,Type=String,Description="Mark">' for tag in 'SN')
STRIP = '^INFO/END,INFO/SVLEN,FORMAT/PCATxS,FORMAT/PCATxN'
STRIP_BOTH = '^INFO/END,INFO/SVLEN,^FORMAT/GT,FORMAT/AD,FORMAT/PS,FORMAT/LEN'


def count(bcf, source, fails=False):
    return bcf.run('view', '-c', '0', '-Ou', '-o', os.devnull, source, fails=fails)


@pytest.mark.parametrize('alt,gt', [('C,G', '0/3'), ('C', '2'), ('.', '0/1'), ('C', '0|2')],
    ids=['multiallelic-overflow', 'haploid-overflow', 'no-alt', 'phased-overflow'])
def test_count_finds_bad_index_in_later_sample(bcf, alt, gt):
    """[Required] Validate every sample's allele indexes before splitting.

    Even when the first GT is missing, the error must identify the later sample and the locus.
    """
    data = vcf(row(5, 'T', alt, './.', gt), samples=('good', 'bad'))
    result = count(bcf, bcf.write(data), fails=True)
    assert 'Incorrect allele' in result.stderr
    assert 'bad' in result.stderr and 'chr1:5' in result.stderr


def test_split_hides_invalid_index(bcf):
    """[Hazard] ALT 3 does not exist, yet default splitting produces two plausible 0/0 calls.

    Validate the unsplit GT or a bad index can pass downstream as reference.
    """
    result = bcf.norm(vcf(row(5, 'T', 'C,G', '0/3')))
    assert fields(result, 4, 9) == [('C', '0/0'), ('G', '0/0')]


def test_info_counts_bypass_gt_validation_even_with_sample_list(bcf):
    """[Hazard] Existing AC and AN can let a bad GT pass the allele count check.

    Remove counts first. The sample list given to annotate here leaves both samples in the output, so
    validation still needs to catch the invalid call in the unrequested sample.
    """
    data = vcf(row(5, 'T', 'C,G', '0/1', '0/3', info='AC=1,0;AN=4'),
               headers=(*COUNTS, END, SVLEN, *MARKS), samples=('good', 'bad'))
    source = bcf.write(data, indexed=True)
    count(bcf, source)
    samples = bcf.work / 'samples.txt'
    samples.write_text('good\n')
    clean = bcf.work / 'clean.bcf'
    bcf.run('annotate', '-r', 'chr1:1-20', '-S', samples, '-x', STRIP, '-Ob', '-o', clean, source)
    assert bcf.run('query', '-l', clean).stdout.splitlines() == ['good', 'bad']
    result = count(bcf, clean, fails=True)
    assert 'Incorrect allele' in result.stderr and 'bad' in result.stderr


def test_bad_counts_do_not_condemn_valid_calls_after_removal(bcf):
    """[Hazard] Stale INFO counts can also cause a valid 0/1 call to fail validation.

    Removing AC and AN lets bcftools calculate counts from the submitted genotypes.
    """
    source = bcf.write(vcf(row(5, 'T', 'C', '0/1', info='AC=3;AN=2'), headers=COUNTS))
    assert 'AC' in count(bcf, source, fails=True).stderr
    clean = bcf.work / 'clean.bcf'
    bcf.run('annotate', '-x', STRIP, '-Ob', '-o', clean, source)
    count(bcf, clean)


@pytest.mark.parametrize('alts,gt,expected', [
    pytest.param('C,C', '1/2', [('C', '1/0'), ('C', '0/1')], id='duplicate-sequence'),
    pytest.param('<*>,<*>', '1/2', [('<*>', '1/0'), ('<*>', '0/1')], id='duplicate-placeholder'),
    pytest.param('C,.', '0/2', [('C', '0/0'), ('.', '0/1')], id='trailing-dot'),
    pytest.param('.,C', '1/2', [('.', '1/0'), ('C', '0/1')], id='leading-dot'),
    pytest.param('T', '0/1', [('T', '0/1')], id='alt-equals-ref'),
    pytest.param('C,<*>', '0/2', [('C', '0/0'), ('<*>', '0/1')], id='valid-placeholder'),
    pytest.param('.', '0/0', [('.', '0/0')], id='valid-no-alt'),
])
def test_count_checks_indexes_but_not_allele_list(bcf, alts, gt, expected):
    """[Hazard] An in-range GT can still point into a malformed ALT list.

    Check for repeated alleles, ALT equal to REF and a dot mixed with real alleles before splitting. A
    lone dot and a placeholder beside a sequence allele serve as controls.
    """
    data = vcf(row(5, 'T', alts, gt))
    count(bcf, bcf.write(data))
    assert fields(bcf.norm(data), 4, 9) == expected


@pytest.mark.parametrize('alt,fmt,call,expected', [
    pytest.param('C', 'XX', '7', [('XX', '7')], id='absent-unsplit'),
    pytest.param('C,G', 'XX', '7', [('XX', '7'), ('XX', '7')], id='absent-split'),
    pytest.param('C', 'XX:GT', '7:0/1', [('XX:GT', '7:0/1')], id='gt-stays-second'),
    pytest.param('C,G', 'XX:GT', '7:1|2', [('GT:XX', '1|0:7'), ('GT:XX', '0|1:7')], id='gt-moves-first'),
])
def test_gt_presence_and_order(bcf, alt, fmt, call, expected):
    """[Hazard] Splitting can move GT to the front while leaving an unsplit row in its original order.

    Find GT by key before reading a sample or the leading XX value could be mistaken for an allele index.
    """
    header = 'FORMAT=<ID=XX,Number=1,Type=Integer,Description="Not GT">'
    data = vcf(row(5, 'T', alt, call, fmt=fmt), headers=(header,))
    assert fields(bcf.norm(data), 8, 9) == expected


def test_missing_gt_declaration_prevents_query(bcf):
    """[Hazard] A missing GT header can stop a genotype query before any record is inspected.

    Diagnose the missing declaration separately from a sample whose GT value is missing.
    """
    data = vcf(row(5, 'T', 'C', '20', fmt='PS'), headers=(PS,), declare_gt=False)
    assert 'FORMAT/GT' in bcf.run('query', '-f', r'[%GT\n]', '-', data=data, fails=True).stderr


def test_strip_info_and_reserved_format_without_losing_other_fields(bcf):
    """[Required] Check for previous PharmCAT marks before stripping reserved fields and stale counts.

    Removal must preserve phase sets and event lengths for later normalization and sample resolution.
    """
    data = vcf(row(5, 'T', 'C', '0|1:20:XA,1H:.', fmt='GT:PS:PCATxS:PCATxN', info='AC=1;AN=2'),
               row(6, 'A', '<DEL>', '1|1:30:.:UNPHASED', fmt='GT:PS:PCATxS:PCATxN',
                   info='AC=2;AN=2;END=12;SVLEN=-6'),
               row(7, 'C', '.', '0/0', info='AN=2'),
               headers=(*COUNTS, END, SVLEN, *MARKS, PS))
    result = bcf.run('annotate', '-x', STRIP, '-', data=data)
    assert fields(result, 7, 8, 9) == [
        ('.', 'GT:PS', '0|1:20'), ('END=12;SVLEN=-6', 'GT:PS', '1|1:30'), ('.', 'GT', '0/0')]
    for key in ('PCATxS', 'PCATxN', 'AC', 'AN'):
        assert f'<ID={key},' not in result.stdout
    for key in ('END', 'SVLEN', 'GT', 'PS'):
        assert f'<ID={key},' in result.stdout


def test_removal_with_no_matching_declarations(bcf):
    """[Required] Use the same removal list on minimal inputs without adding dummy headers.

    Files that already lack every removable tag must keep their phased calls intact.
    """
    data = vcf(row(5, 'T', 'C', '1|0'))
    assert fields(bcf.run('annotate', '-x', STRIP, '-', data=data), 8, 9) == [('GT', '1|0')]


def test_mark_query_with_or_returns_whole_site(bcf):
    """[Hazard] The combined filter returns unmarked samples alongside the marked sample.

    Inspect both values for each sample before naming it in a diagnostic. The single-field query is a
    control showing why a caller might expect only marked samples.
    """
    data = vcf(row(5, 'T', 'C', '0/0:.:.', '0/1:XA,1H:.', fmt='GT:PCATxS:PCATxN'),
               row(6, 'A', 'G', '0/.:.:UNPHASED', './.:.:.', fmt='GT:PCATxS:PCATxN'),
               row(7, 'C', 'T', '1/1:.:.', './.:.:.', fmt='GT:PCATxS:PCATxN'),
               headers=MARKS, samples=('A', 'B'))
    source = bcf.write(data, indexed=True)
    result = bcf.run('query', '-r', 'chr1:5-7', '-i', 'FMT/PCATxS!="." || FMT/PCATxN!="."',
                     '-f', r'[%POS %SAMPLE %PCATxS %PCATxN\n]', source)
    assert result.stdout.splitlines() == ['5 A . .', '5 B XA,1H .', '6 A . UNPHASED', '6 B . .']
    single = bcf.run('query', '-i', 'FMT/PCATxS!="."', '-f', r'[%SAMPLE %PCATxS\n]', source)
    assert single.stdout.splitlines() == ['B XA,1H']


def test_keep_mode_on_both_info_and_format(bcf):
    """[Required] Keep only END/SVLEN in INFO and GT/AD/PS/LEN in FORMAT before normalization.

    Unused tags (DP, PL, XX, PCATxS) must disappear from records and headers; a GT-less record becomes
    FORMAT='.' and passes view -c 0 so PharmCAT's record check reports it, while AD:GT stays out of order.
    """
    extra = (
        'FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
        'FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihood">',
        'FORMAT=<ID=XX,Number=1,Type=Integer,Description="Not GT">',
    )
    data = vcf(
        row(5, 'T', 'C', '0|1:10,12:22:100,0,90:20:XA', fmt='GT:AD:DP:PL:PS:PCATxS', info='AC=1;AN=2'),
        row(6, 'A', '<DEL>', '0/1:15', fmt='GT:DP', info='END=12;SVLEN=-6;AC=1'),
        row(7, 'C', 'G', '7', fmt='XX'),
        row(8, 'G', 'A', '10,12:0/1', fmt='AD:GT'),
        headers=(*COUNTS, END, SVLEN, AD, PS, *MARKS, *extra),
    )
    clean = bcf.work / 'clean.bcf'
    bcf.run('annotate', '-x', STRIP_BOTH, '-Ob', '-o', clean, '-', data=data)
    count(bcf, clean)
    result = bcf.run('view', clean)
    assert fields(result, 1, 7, 8, 9) == [
        ('5', '.', 'GT:AD:PS', '0|1:10,12:20'),
        ('6', 'END=12;SVLEN=-6', 'GT', '0/1'),
        ('7', '.', '.', '.'),
        ('8', '.', 'AD:GT', '10,12:0/1'),
    ]
    for dropped in ('AC', 'AN', 'DP', 'PL', 'XX', 'PCATxS', 'PCATxN'):
        assert f'<ID={dropped},' not in result.stdout
    for kept in ('END', 'SVLEN', 'GT', 'AD', 'PS'):
        assert f'<ID={kept},' in result.stdout


def test_view_subset_before_annotate_drops_unselected_samples(bcf):
    """[Required] Subsetting samples with view -I -R -S before annotate isolates runs from unselected samples.

    An out-of-range genotype in an unselected sample must not abort validation, while one in a selected
    sample still fails allele-index validation (view -c 0). Passing -I skips redundant AC/AN recalculation
    during subsetting.
    """
    data = vcf(row(5, 'T', 'C,G', '0/1', '0/3', info='AC=1,0;AN=4'),
               headers=(*COUNTS, END, SVLEN), samples=('good', 'bad'))
    source = bcf.write(data, indexed=True)
    bed = bcf.work / 'regions.bed'
    bed.write_text('chr1\t4\t6\n')
    good_only = bcf.work / 'good.txt'
    good_only.write_text('good\n')
    subset_good = bcf.work / 'subset_good.bcf'
    tmp_good = bcf.work / 'viewed_good.bcf'
    bcf.run('view', '-I', '-R', bed, '-S', good_only, '-Ob', '-o', tmp_good, source)
    bcf.run('annotate', '-x', STRIP_BOTH, '-Ob', '-o', subset_good, tmp_good)
    assert bcf.run('query', '-l', subset_good).stdout.splitlines() == ['good']
    count(bcf, subset_good)

    bad_only = bcf.work / 'bad.txt'
    bad_only.write_text('bad\n')
    tmp_bad = bcf.work / 'viewed_bad.bcf'
    subset_bad = bcf.work / 'subset_bad.bcf'
    bcf.run('view', '-I', '-R', bed, '-S', bad_only, '-Ob', '-o', tmp_bad, source)
    bcf.run('annotate', '-x', STRIP_BOTH, '-Ob', '-o', subset_bad, tmp_bad)
    err = count(bcf, subset_bad, fails=True)
    assert 'Incorrect allele' in err.stderr and 'bad' in err.stderr


def test_single_tag_mark_query_respects_regions_and_samples(bcf):
    """[Required] Checking PCATxS before stripping must respect both the region BED and selected samples.

    Marks outside the target region or on unselected samples must not trigger a stop.
    """
    data = vcf(row(5, 'T', 'C', '0/0:.', '0/1:XA', fmt='GT:PCATxS'),
               row(15, 'A', 'G', '0/1:DUP', '0/0:.', fmt='GT:PCATxS'),
               headers=(MARKS[0],), samples=('A', 'B'))
    source = bcf.write(data, indexed=True)
    bed = bcf.work / 'regions.bed'
    bed.write_text('chr1\t4\t6\n')
    sample_a = bcf.work / 'a.txt'
    sample_a.write_text('A\n')
    sample_b = bcf.work / 'b.txt'
    sample_b.write_text('B\n')
    assert bcf.run('query', '-R', bed, '-S', sample_a, '-i', 'FMT/PCATxS!="."',
                   '-f', r'[%POS %SAMPLE %PCATxS\n]', source).stdout == ''
    assert bcf.run('query', '-R', bed, '-S', sample_b, '-i', 'FMT/PCATxS!="."',
                   '-f', r'[%POS %SAMPLE %PCATxS\n]', source).stdout.splitlines() == ['5 B XA']


@pytest.mark.parametrize('first,second', [('A', '1'), ('1', 'A')], ids=['per-alt-first', 'scalar-first'])
def test_head_keeps_first_ps_declaration_and_reads_first_record(bcf, first, second):
    """[Required] bcftools head must match htslib's effective PS declaration and support -n 1 probing.

    Header checks rely on head returning the surviving first PS declaration, and the runtime mismatch probe
    relies on head -n 1 returning the first record on a populated BCF and headers only on an empty BCF.
    """
    h1 = PS.replace('Number=1', 'Number=' + first)
    h2 = PS.replace('Number=1', 'Number=' + second)
    populated = bcf.write(vcf(row(5, 'T', 'C', '0|1:20', fmt='GT:PS'),
                              row(6, 'A', 'G', '0|1:20', fmt='GT:PS'),
                              headers=(h1, h2)), 'populated.bcf')
    head_all = bcf.run('head', populated).stdout.splitlines()
    ps_lines = [line for line in head_all if line.startswith('##FORMAT=<ID=PS,')]
    assert len(ps_lines) == 1 and f'Number={first},' in ps_lines[0]
    first_rec = [line for line in bcf.run('head', '-n', '1', populated).stdout.splitlines()
                 if line and not line.startswith('#')]
    assert len(first_rec) == 1 and first_rec[0].startswith('chr1\t5\t')

    empty = bcf.write(vcf(headers=(PS,)), 'empty.bcf')
    empty_recs = [line for line in bcf.run('head', '-n', '1', empty).stdout.splitlines()
                  if line and not line.startswith('#')]
    assert empty_recs == []
