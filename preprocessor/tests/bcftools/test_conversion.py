"""Exercise binary intermediates, shard headers, renaming and indexed selection."""
import pytest

from .helpers import AD, END, ORIGIN, PS, SEQUENCES, SVLEN, fields, records, row, vcf


@pytest.mark.parametrize('mode', ['-Ov', '-Oz', '-Ob', '-Ou'])
def test_round_trip_retains_order_repeats_and_vector_ends(bcf, mode):
    """[Required] A format conversion must leave each sample's call and source row intact.

    BCF pads shorter vectors in a cohort. Reading that padding as missing alleles would increase ploidy.
    """
    rows = [
        row(5, 'T', 'C,G', '2:4,0,9:.', '1|.:3,2,1:9', './0/2:1,0,4:.', fmt='GT:AD:PS', info='SRC=1;AI=1,2'),
        row(5, 'T', 'C,G', '.:.:.', '2|1:0,4,3:8', '1/0|2:6,5,7:.', fmt='GT:AD:PS', info='SRC=2;AI=1,2'),
    ]
    data = vcf(*rows, headers=(*ORIGIN, PS, AD), samples=('A', 'B', 'C'))
    path = bcf.work / 'intermediate'
    bcf.run('view', mode, '-o', path, '-', data=data)
    result = bcf.run('view', path)
    assert bcf.run('query', '-l', path).stdout.splitlines() == ['A', 'B', 'C']
    assert records(result) == [line.split('\t') for line in rows]


def test_chromosome_mapping_uses_original_region_names(bcf):
    """[Required] Select regions using the input contig name before renaming it for the reference.

    A region specified only as chr1 could miss calls in a file indexed under 1.
    """
    data = vcf(row(5, 'T', 'C', '0/1', chrom='1'), row(12, 'A', 'G', '0/0', chrom='1'),
               contigs={'1': SEQUENCES['chr1']})
    path = bcf.write(data, indexed=True)
    rename = bcf.work / 'rename.tsv'
    rename.write_text('1\tchr1\n')
    result = bcf.run('annotate', '-r', '1:4-6', '--rename-chrs', rename, path)
    assert fields(result, 0, 1, 9) == [('chr1', '5', '0/1')]
    assert '##contig=<ID=chr1,' in result.stdout


@pytest.mark.parametrize('first,second', [('1', 'A'), ('A', '1')], ids=['scalar-first', 'per-alt-first'])
def test_concat_can_hide_a_conflicting_ps_declaration(bcf, first, second):
    """[Hazard] The first shard supplies the surviving PS declaration in either input order.

    Check every shard before concatenation or a wrong Number on a later phase set can escape detection.
    """
    def shard(pos, ref, number):
        header = PS.replace('Number=1', 'Number=' + number)
        return bcf.write(vcf(row(pos, ref, 'G', '0|1:7', fmt='GT:PS'), headers=(header,)),
                         f'{pos}.bcf', indexed=True)

    result = bcf.run('concat', '-a', shard(5, 'T', first), shard(6, 'A', second))
    declarations = [s for s in result.stdout.splitlines() if s.startswith('##FORMAT=<ID=PS,')]
    assert len(declarations) == 1
    assert f'Number={first},' in declarations[0]
    assert fields(result, 1, 9) == [('5', '0|1:7'), ('6', '0|1:7')]


def test_sample_export_keeps_allele_indexes_and_marks(bcf):
    """[Required] Exporting one sample must preserve the meaning of the cohort's genotype.

    Sample B still calls ALT 2 and carries both marks even after removing the only sample calling ALT 1.
    """
    headers = ('FORMAT=<ID=PCATxS,Number=.,Type=String,Description="Mark">',
               'INFO=<ID=PX,Number=.,Type=String,Description="Gene">',
               'INFO=<ID=POI,Number=0,Type=Flag,Description="Position">',
               END, SVLEN)
    data = vcf(row(5, 'T', 'C,G', '0/1:.', '0/2:XA,1H', fmt='GT:PCATxS', info='PX=X;POI'),
               row(6, 'A', '<DEL>', '0/0', '0/1', info='END=12;SVLEN=-6'),
               headers=headers, samples=('A', 'B'))
    subset = bcf.work / 'subset.bcf'
    bcf.run('view', '-s', 'B', '-Ob', '-o', subset, '-', data=data)
    result = bcf.run('annotate', '-x', '^INFO/PX,INFO/POI,INFO/END,INFO/SVLEN', subset)
    assert fields(result, 4, 7, 8, 9) == [
        ('C,G', 'PX=X;POI', 'GT:PCATxS', '0/2:XA,1H'), ('<DEL>', 'END=12;SVLEN=-6', 'GT', '0/1')]
    assert all(len(r) == 10 for r in records(result))


def test_bed_regions_use_zero_based_half_open_coords_with_rename(bcf):
    """[Required] BED intervals passed to -R use 0-based half-open input coordinates before renaming.

    The interval 1 4 5 must select 1-based position 5 only and rename its contig to chr1.
    """
    data = vcf(row(4, 'C', 'G', '0/0', chrom='1'),
               row(5, 'T', 'C', '0/1', chrom='1'),
               row(6, 'A', 'G', '1/1', chrom='1'),
               contigs={'1': SEQUENCES['chr1']})
    path = bcf.write(data, indexed=True)
    bed = bcf.work / 'regions.bed'
    bed.write_text('1\t4\t5\n')
    rename = bcf.work / 'rename.tsv'
    rename.write_text('1\tchr1\n')
    result = bcf.run('annotate', '-R', bed, '--rename-chrs', rename, path)
    assert fields(result, 0, 1, 9) == [('chr1', '5', '0/1')]
    assert '##contig=<ID=chr1,' in result.stdout


def test_single_pass_sample_export_preserves_info_format_and_indexes(bcf):
    """[Required] Exporting a sample with view -I -s keeps INFO/FORMAT/ALT indexes without adding AC/AN.

    Without -I (--no-update), bcftools view -s injects AC and AN into INFO. With -I, a single view
    pass suffices when the multisample VCF already holds only PharmCAT INFO tags.
    """
    headers = ('FORMAT=<ID=PCATxS,Number=.,Type=String,Description="Mark">',
               'INFO=<ID=PX,Number=.,Type=String,Description="Gene">',
               'INFO=<ID=POI,Number=0,Type=Flag,Description="Position">',
               END, SVLEN, AD, PS)
    data = vcf(row(5, 'T', 'C,G', '0/1:10,8,0:.:.', '0|2:9,0,11:20:XA,1H',
                   fmt='GT:AD:PS:PCATxS', info='PX=X;POI'),
               row(6, 'A', '<DEL>', '0/0', '0/1', info='END=12;SVLEN=-6'),
               headers=headers, samples=('A', 'B'))
    source = bcf.write(data, indexed=True)
    # Without -I, view -s injects AC and AN into INFO.
    with_counts = bcf.run('view', '--no-version', '-s', 'B', '-Ov', source)
    assert 'AC=0,1;AN=2' in fields(with_counts, 7)[0][0]
    # With -I (--no-update), INFO stays clean in one pass.
    result = bcf.run('view', '--no-version', '-I', '-s', 'B', '-Ov', source)
    assert fields(result, 4, 7, 8, 9) == [
        ('C,G', 'PX=X;POI', 'GT:AD:PS:PCATxS', '0|2:9,0,11:20:XA,1H'),
        ('<DEL>', 'END=12;SVLEN=-6', 'GT', '0/1'),
    ]
    assert all(len(r) == 10 for r in records(result))
