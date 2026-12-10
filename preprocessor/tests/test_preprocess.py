import os
import shutil
import tempfile
from pathlib import Path

import pytest

import helpers
from pcat import get_pgx_regions, preprocess, preprocess_multiple_files, ReportableException, run, common


def test_preprocess_vcf():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    vcf_files = [
        helpers.test_dir / 'raw.vcf.bgz',
        helpers.test_dir / 'raw_chr.vcf'
    ]

    for vcf_file in vcf_files:
        _test_preprocess(reference_fasta, pgx_regions, vcf_file)

def test_preprocess_bcf():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    vcf_files = [
        helpers.test_dir / 'raw.bcf',
        helpers.test_dir / 'raw.bcf.bgzf',
        helpers.test_dir / 'raw_chr.bcf.bgzf'
    ]

    for vcf_file in vcf_files:
        _test_preprocess(reference_fasta, pgx_regions, vcf_file)

def test_preprocess_fail():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    vcf_files = [
        helpers.test_dir / 'raw_bad_chr.vcf',
        helpers.test_dir / 'raw_bad_chr.bcf.bgzf'
    ]

    for vcf_file in vcf_files:
        with pytest.raises(ReportableException) as context:
            _test_preprocess(reference_fasta, pgx_regions, vcf_file)
        assert 'The CHROM column does not conform with either "chr##" or "##" format.' in context.value.msg


def _test_preprocess(reference_fasta: Path, pgx_regions: list, vcf_file: Path):
    preprocessed_file = helpers.test_dir / 'raw.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = 'preprocess'
        results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                             [tmp_vcf], None, basename, tmp_dir, basename, verbose=1)
        print(tmp_dir)
        files = os.listdir(tmp_dir)
        print(files)
        helpers.compare_vcf_files(preprocessed_file, tmp_dir, basename, results=results)


def test_preprocess_split_sample():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)

    vcf_file = helpers.test_dir / 'raw.vcf.bgz'
    s1_file = helpers.test_dir / 'raw.Sample_1.preprocessed.vcf'
    s2_file = helpers.test_dir / 'raw.Sample_2.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = 'preprocess'
        results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                             [tmp_vcf], None, basename, tmp_dir, basename, split_samples=True, verbose=1)

        assert len(results) == 2
        helpers.compare_vcf_files(s1_file, tmp_dir, basename, 'Sample_1', results=results)
        helpers.compare_vcf_files(s2_file, tmp_dir, basename, 'Sample_2', results=results)


def test_preprocess_concurrent():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)

    vcf_file = helpers.test_dir / 'raw.vcf.bgz'
    preprocessed_file = helpers.test_dir / 'raw.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = 'preprocess'
        results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                             [tmp_vcf], None, basename, tmp_dir, basename,
                             concurrent_mode=True, max_processes=2, verbose=1)

        assert len(results) == 1
        helpers.compare_vcf_files(preprocessed_file, tmp_dir, basename, results=results)


def test_preprocess_multi_vcf():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)

    vcf1_file = helpers.test_dir / 'raw-p1.vcf.bgz'
    vcf2_file = helpers.test_dir / 'raw-p2.vcf.bgz'
    preprocessed_file = helpers.test_dir / 'raw.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf1 = tmp_dir / vcf1_file.name
        shutil.copyfile(vcf1_file, tmp_vcf1)
        tmp_vcf2 = tmp_dir / vcf2_file.name
        shutil.copyfile(vcf2_file, tmp_vcf2)

        basename = 'multi_vcf'
        results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                             [tmp_vcf1, tmp_vcf2], None, basename, tmp_dir, basename)

        assert len(results) == 1
        helpers.compare_vcf_files(preprocessed_file, tmp_dir, basename, results=results)


def test_preprocess_multi_vcf_concurrent():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)

    vcf1_file = helpers.test_dir / 'raw-p1.vcf.bgz'
    vcf2_file = helpers.test_dir / 'raw-p2.vcf.bgz'
    preprocessed_file = helpers.test_dir / 'raw.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf1 = tmp_dir / vcf1_file.name
        shutil.copyfile(vcf1_file, tmp_vcf1)
        tmp_vcf2 = tmp_dir / vcf2_file.name
        shutil.copyfile(vcf2_file, tmp_vcf2)

        basename = 'preprocess'
        results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                             [tmp_vcf1, tmp_vcf2], None, basename, tmp_dir, basename,
                             concurrent_mode=True, max_processes=2)

        assert len(results) == 1
        helpers.compare_vcf_files(preprocessed_file, tmp_dir, basename, results=results)


def test_preprocess_multiple_files_sample_filter():
    """
    Regression test: preprocess_multiple_files() must check each file's own samples when filtering by -s/-S,
    not just the first file's samples. A directory of independent per-sample VCFs, filtered down to a sample
    that only exists in a file other than the first one, must still process that file.
    """
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)

    src_vcf = helpers.test_dir / 'raw.vcf.bgz'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        # build two independent single-sample VCFs, mimicking a directory of separate per-sample files
        file1 = tmp_dir / 'file1.vcf.bgz'
        file2 = tmp_dir / 'file2.vcf.bgz'
        run([common.BCFTOOLS_PATH, 'view', '--no-version', '-s', 'Sample_1', '-Oz', '-o', str(file1), str(src_vcf)])
        run([common.BCFTOOLS_PATH, 'view', '--no-version', '-s', 'Sample_2', '-Oz', '-o', str(file2), str(src_vcf)])

        # request only Sample_2, which only exists in the second file
        results = preprocess_multiple_files(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                                            [file1, file2], ['Sample_2'], tmp_dir, verbose=1)

        assert len(results) == 1, 'Expected file2 (which has Sample_2) to be processed, got: %s' % results


def test_preprocess_vcf_key_error():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    # the 2 entries in this VCF file are getting mapped to the same position
    # this triggers a KeyError after the first one is removed if we don't provide a default value (.pop(xxx, None))
    # they are two array assays for the same TA insertion in UGT1A1 (both heterozygous), so they are used as one record
    vcf_file= helpers.test_dir / 'keyError.vcf'
    preprocessed_file = helpers.test_dir / 'keyError.preprocessed.vcf'

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = 'keyError'
        results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                             [tmp_vcf], None, basename, tmp_dir, basename, verbose=1)
        files = os.listdir(tmp_dir)
        print('\nResult files:', files)
        helpers.compare_vcf_files(preprocessed_file, tmp_dir, basename, results=results)


def test_221():
    """
    Test for issue #221
    """
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    vcf_file= helpers.test_dir / '221.vcf'
    preprocessed_file = helpers.test_dir / '221.preprocessed.vcf'

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = '221'
        results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                             [tmp_vcf], None, basename, tmp_dir, basename, verbose=1)

        files = os.listdir(tmp_dir)
        print('\nResult files:', files)

        #copy_vcf(files, '221.preprocessed.vcf.bgz', tmp_dir, '221.preprocessed.vcf')
        helpers.compare_vcf_files(preprocessed_file, tmp_dir, basename, results=results)


def _test_240(vcf_name: str, expected_name: str):
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    vcf_file = helpers.test_dir / vcf_name
    preprocessed_file = helpers.test_dir / expected_name

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = '240'
        results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                             [tmp_vcf], None, basename, tmp_dir, basename, verbose=1)
        helpers.compare_vcf_files(preprocessed_file, tmp_dir, basename, results=results)


def test_240():
    """
    Test for issue #240: a missing genotype (./.) must not become 0/0 when the missing ALT alleles of a position are
    filled in.  Only the PGx position present in the input is expected in the output (absent positions are not added).
    """
    _test_240('240.vcf', '240.preprocessed.vcf')


def test_240_multi_sample():
    """
    Test for issue #240: missing and half-missing genotypes, unphased, in a multi-sample VCF with haploid chrX calls.
    The second position of each gene has an input ALT that sorts after the ALT that is filled in.
    """
    _test_240('240.multi.vcf', '240.multi.preprocessed.vcf')


def test_240_phased():
    """
    Test for issue #240: missing and half-missing genotypes, phased.
    """
    _test_240('240.phased.vcf', '240.phased.preprocessed.vcf')


def test_240_split():
    """
    Test for issue #240: a multi-allelic position split over two records, with samples missing in one record and
    called in the other.
    """
    _test_240('240.split.vcf', '240.split.preprocessed.vcf')


def test_split_records_that_cannot_be_combined():
    """
    A multi-allelic position split over two records, with samples that have more ALT alleles across the records than
    they have alleles.  All of their ALT alleles must be kept (PharmCAT does not call a gene with a genotype like
    this), and the other samples must be combined as usual.
    """
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    samples = ['FOUR', 'THREE', 'OK', 'THREE_2', 'HALF_MISSING_OK', 'HOM_OK', 'HALF_MISSING', 'PHASED']
    records = [
        ['chr6', '18130687', 'T', 'C', '1/1', '0/1', '1/0', '1/1', './1', '0/0', './1', '1|1'],
        ['chr6', '18130687', 'T', 'G', '1/1', '1/1', '0/1', '0/1', '0/1', '1|1', '1/1', '1|0'],
        # haploid and diploid samples on chrX
        ['chrX', '154532269', 'C', 'A', '1', '1/1', '1', '0/1', '0', '.', '0/0', '0/0'],
        ['chrX', '154532269', 'C', 'G', '1', '1/1', '0', '1/0', '0', '1', '0/0', '0/0'],
    ]
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / 'conflict.vcf'
        with open(tmp_vcf, 'w') as f:
            f.write('##fileformat=VCFv4.2\n')
            f.write('##contig=<ID=chr6>\n##contig=<ID=chrX>\n')
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n')
            for r in records:
                f.write('\t'.join(r[0:2] + ['.'] + r[2:4] + ['.', 'PASS', '.', 'GT'] + r[4:]) + '\n')

        basename = 'conflict'
        preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                   [tmp_vcf], None, basename, tmp_dir, basename)

        result = {}
        for line in helpers.read_vcf(tmp_dir / (basename + '.preprocessed.vcf.bgz'), bgzipped=True).split('\n'):
            if line.startswith('chr'):
                fields = line.split('\t')
                result[(fields[0], fields[1], fields[4])] = fields[9:]
                assert fields[6] == 'PCATxCONFLICT'
        assert result == {
            ('chr6', '18130687', 'C,G'): ['1/1/2/2', '1/2/2', '1/2', '1/1/2', '2/1', '2|2', '1/2/2', '1/1/2'],
            # always more than two alleles, which is what PharmCAT will not call
            ('chrX', '154532269', 'A,G'): ['1/2/.', '1/1/2/2', '1', '2/1', '0', '2', '0/0', '0/0'],
        }


def _preprocess_records(samples: list[str], records: list[list[str]], expected_filter: str = 'PASS',
                        fmt: str = 'GT') -> dict:
    """
    Preprocess a VCF with these records (chromosome, position, REF, ALT, then a genotype per sample, in the format
    given).
    Returns the genotypes in the result, by (chromosome, position, ALT).
    """
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / 'records.vcf'
        with open(tmp_vcf, 'w') as f:
            f.write('##fileformat=VCFv4.2\n')
            for contig in dict.fromkeys(r[0] for r in records):
                f.write('##contig=<ID=%s>\n' % contig)
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write('##FORMAT=<ID=PGT,Number=1,Type=String,Description="Phased genotype">\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n')
            for r in records:
                f.write('\t'.join(r[0:2] + ['.'] + r[2:4] + ['.', 'PASS', '.', fmt] + r[4:]) + '\n')

        basename = 'records'
        preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                   [tmp_vcf], None, basename, tmp_dir, basename)

        result = {}
        for line in helpers.read_vcf(tmp_dir / (basename + '.preprocessed.vcf.bgz'), bgzipped=True).split('\n'):
            if line.startswith('chr'):
                fields = line.split('\t')
                assert fields[6] == expected_filter
                result[(fields[0], fields[1], fields[4])] = fields[9:]
        return result


def test_split_records_keep_phasing():
    """
    A multi-allelic position split over two records, with samples that are phased in one record and not in the other.
    A sample is phased only if it is phased in every record in which it has an ALT allele; if it has none, in every
    record in which it has a called allele.  The order of the records must not matter.
    """
    # genotype for ALT C, genotype for ALT G, expected with ALT C,G
    cases = [
        ['0/0', '0|1', '0|2'],
        ['0|0', '0/1', '0/2'],
        ['0|1', '0/0', '0|1'],
        ['0/1', '0|0', '0/1'],
        ['1|0', '0/1', '1/2'],
        ['1/0', '0|1', '1/2'],
        ['0/0', '1|1', '2|2'],
        ['0|0', '1/1', '2/2'],
        ['./.', '1|0', '2|0'],
        ['.|.', '1/0', '2/0'],
        ['./.', '0|0', '0|0'],
        ['.|.', '0/0', '0/0'],
        ['0/0', '0|0', '0/0'],
        # the missing allele is filled in from the other record
        ['.|1', '0/0', '0|1'],
        ['./1', '0|0', '0/1'],
        # nothing mixed
        ['1|0', '0|1', '1|2'],
        ['1/0', '0/1', '1/2'],
        # nothing called: no way to tell
        ['.|.', './.', '.|.'],
    ]
    samples = ['S%d' % i for i in range(len(cases))]
    c_record = ['chr6', '18130687', 'T', 'C'] + [c[0] for c in cases]
    g_record = ['chr6', '18130687', 'T', 'G'] + [c[1] for c in cases]

    assert _preprocess_records(samples, [c_record, g_record]) == {
        ('chr6', '18130687', 'C,G'): [c[2] for c in cases]
    }
    # the records are sorted before they are joined
    assert _preprocess_records(samples, [g_record, c_record]) == {
        ('chr6', '18130687', 'C,G'): [c[2] for c in cases]
    }


def test_split_records_three_records():
    """
    A position split over three records: phasing and conflicts are worked out over all of them.
    """
    # genotype for ALT A, for ALT G, for ALT T, expected with ALT A,G,T
    cases = [
        ['0|1', '0/0', '0/0', '0|1'],
        ['0/0', '0|1', '0/0', '0|2'],
        ['0/0', '0/0', '0|1', '0|3'],
        ['0|1', '0|1', '0/0', '2|1'],
        # unphased in one of the records with an ALT allele
        ['0|1', '0/1', '0/0', '2/1'],
        ['0|0', '0|0', '0/1', '0/3'],
        ['1|0', '0|1', '0/0', '1|2'],
        ['0/0', '0/0', '0/0', '0/0'],
        # more ALT alleles than alleles
        ['1/1', '0/1', '0/1', '1/1/2/3'],
        ['0|1', '0|1', '1|0', '1/2/3'],
    ]
    samples = ['S%d' % i for i in range(len(cases))]
    records = [['chr19', '38451842', 'C', alt] + [c[i] for c in cases] for i, alt in enumerate(['A', 'G', 'T'])]

    assert _preprocess_records(samples, records, 'PCATxCONFLICT') == {
        ('chr19', '38451842', 'A,G,T'): [c[3] for c in cases]
    }


def test_added_alt_keeps_phasing():
    """
    When the ALT alleles of a position that are not in the input are filled in, a phased sample must stay phased even
    if another sample is not (the ALT that is filled in sorts before the one in the input).
    """
    assert _preprocess_records(['PHASED', 'UNPHASED', 'MISSING', 'PHASED_MISSING'],
                               [['chr19', '38451842', 'C', 'T', '0|1', '0/1', './.', '.|.']]) == {
        ('chr19', '38451842', 'A,G,T'): ['0|3', '0/3', './.', '.|.']
    }


def test_added_alt_keeps_ploidy():
    """
    When the ALT alleles of a position that are not in the input are filled in, a genotype with a single allele must
    stay as written on any chromosome, not gain a missing second allele (the ALT that is filled in sorts before the
    one in the input).
    """
    samples = ['REF', 'ALT', 'MISSING', 'UNPHASED', 'PHASED']
    assert _preprocess_records(samples, [['chr19', '38451842', 'C', 'T', '0', '1', '.', '0/1', '0|1']]) == {
        ('chr19', '38451842', 'A,G,T'): ['0', '3', '.', '0/3', '0|3']
    }
    assert _preprocess_records(samples, [['chr6', '18130687', 'T', 'G', '0', '1', '.', '0/1', '0|1']]) == {
        ('chr6', '18130687', 'C,G'): ['0', '2', '.', '0/2', '0|2']
    }
    # only the genotype counts, not a separator in another field
    assert _preprocess_records(samples, [['chr19', '38451842', 'C', 'T', '0:0|1', '1:0|1', '.:.', '0/1:0|1', '0|1:.']],
                               fmt='GT:PGT') == {
        ('chr19', '38451842', 'A,G,T'): ['0', '3', '.', '0/3', '0|3']
    }


def test_added_alt_does_not_depend_on_record_order():
    """
    When a position has more than one record and a sample's genotypes in them do not have the same number of alleles,
    filling in the ALT alleles that are not in the input must not change how the records are joined: the result is the
    same whichever record comes first, and the same as at a position where nothing is filled in.  This is about
    samples that are missing in every record; the others are covered by test_split_records_ploidy.
    """
    samples = ['TWO_THEN_ONE', 'ONE_THEN_TWO']
    first = ['./.', '.']
    second = ['.', './.']
    # the ALT that is filled in (A) sorts before the ones in the input
    expected = {('chr19', '38451842', 'A,G,T'): ['./.', '.']}
    assert _preprocess_records(samples, [['chr19', '38451842', 'C', 'G'] + first,
                                         ['chr19', '38451842', 'C', 'T'] + second]) == expected
    assert _preprocess_records(samples, [['chr19', '38451842', 'C', 'T'] + second,
                                         ['chr19', '38451842', 'C', 'G'] + first]) == expected
    # nothing is filled in
    assert _preprocess_records(samples, [['chr6', '18130687', 'T', 'C'] + first,
                                         ['chr6', '18130687', 'T', 'G'] + second]) == {
        ('chr6', '18130687', 'C,G'): ['./.', '.']
    }


def test_split_records_ploidy():
    """
    When a position has more than one record, a missing genotype has no say in how many alleles a sample has: the
    result has as many as the sample's called genotypes, whichever ALT comes first.  A sample whose called genotypes
    do not have the same number of alleles cannot be combined.
    """
    # genotype for the first ALT, for the second ALT, expected
    cases = [
        ['./.', '1', '2'],
        ['1', './.', '1'],
        ['.|.', '1', '2'],
        ['.', '0/1', '0/2'],
        ['0/1', '.', '0/1'],
        ['.', '0|1', '0|2'],
        ['0', '1', '2'],
        ['0/0', '0/1', '0/2'],
    ]
    samples = ['S%d' % i for i in range(len(cases))]
    for chrom, pos, ref, alts, joined in [('chr6', '18130687', 'T', ['C', 'G'], 'C,G'),
                                          ('chrX', '154532258', 'G', ['A', 'T'], 'A,T')]:
        records = [[chrom, pos, ref, alt] + [c[i] for c in cases] for i, alt in enumerate(alts)]
        assert _preprocess_records(samples, records) == {(chrom, pos, joined): [c[2] for c in cases]}
        assert _preprocess_records(samples, records[::-1]) == {(chrom, pos, joined): [c[2] for c in cases]}

    # an ALT that is filled in (A) sorts before the ones in the input
    records = [['chr19', '38451842', 'C', alt] + [c[i] for c in cases] for i, alt in enumerate(['G', 'T'])]
    expected = {('chr19', '38451842', 'A,G,T'): [c[2].replace('2', '3').replace('1', '2') for c in cases]}
    assert _preprocess_records(samples, records) == expected
    assert _preprocess_records(samples, records[::-1]) == expected

    # called genotypes that do not have the same number of alleles
    cases = [
        ['0', '0/1', '2/./.'],
        ['0/1', '0', '1/./.'],
        ['1', '0/0', '1/./.'],
        ['1', '1/1', '1/2/2'],
        ['1', '0|1', '1/2/.'],
        # no ALT allele: PharmCAT takes the position as missing
        ['0', '0/0', '0/./.'],
        # not affected
        ['0/1', '0/0', '0/1'],
        ['./.', '1', '2'],
    ]
    samples = ['S%d' % i for i in range(len(cases))]
    records = [['chr6', '18130687', 'T', alt] + [c[i] for c in cases] for i, alt in enumerate(['C', 'G'])]
    assert _preprocess_records(samples, records, 'PCATxCONFLICT') == {
        ('chr6', '18130687', 'C,G'): [c[2] for c in cases]
    }


def test_repeated_records():
    """
    A record that is given more than once is used once, not added together.  A sample that is missing in one of them
    gets the genotype of the other.  A sample that does not have the same genotype in each of them cannot be combined.
    """
    # genotype in the record, in its repeat, expected
    cases = [
        ['0/1', '0/1', '0/1'],
        ['1/0', '1/0', '1/0'],
        ['0|1', '0|1', '0|1'],
        ['1/1', '1/1', '1/1'],
        ['0/0', '0/0', '0/0'],
        ['./.', './.', './.'],
        # missing in one of them
        ['./.', '0/1', '0/1'],
        ['0|1', '.|.', '0|1'],
        ['.', '1', '1'],
        # the same alleles
        ['0/1', '1/0', '0/1'],
        ['0/1', '0|1', '0/1'],
    ]
    samples = ['S%d' % i for i in range(len(cases))]
    records = [['chr6', '18130687', 'T', 'C'] + [c[i] for c in cases] for i in range(2)]
    assert _preprocess_records(samples, records, 'PCATxDUPLICATE') == {
        ('chr6', '18130687', 'C,G'): [c[2] for c in cases]
    }
    # an ALT that is not a PGx allele
    records = [['chr6', '18130687', 'T', 'A'] + [c[i] for c in cases] for i in range(2)]
    assert _preprocess_records(samples, records, 'PCATxDUPLICATE') == {
        ('chr6', '18130687', 'A,C,G'): [c[2] for c in cases]
    }

    # not the same genotype
    cases = [
        ['0/0', '0/1', '1/./.'],
        ['0/1', '0/0', '1/./.'],
        ['0/1', '1/1', '1/1/.'],
        ['0|1', '1|0', '1/./.'],
        ['./1', '0/1', '1/./.'],
        ['1', '1/1', '1/1/.'],
        # no ALT allele: PharmCAT takes the position as missing
        ['0', '0/0', '0/./.'],
        # not affected
        ['0/1', '0/1', '0/1'],
    ]
    samples = ['S%d' % i for i in range(len(cases))]
    records = [['chr6', '18130687', 'T', 'C'] + [c[i] for c in cases] for i in range(2)]
    assert _preprocess_records(samples, records, 'PCATxCONFLICT;PCATxDUPLICATE') == {
        ('chr6', '18130687', 'C,G'): [c[2] for c in cases]
    }

    # with a record for another ALT, and given three times
    samples = ['SAME', 'MISSING', 'DIFFERENT']
    assert _preprocess_records(samples, [['chr6', '18130687', 'T', 'C', '0/1', './.', '0/1'],
                                         ['chr6', '18130687', 'T', 'G', '0/1', '0/0', '0/0'],
                                         ['chr6', '18130687', 'T', 'C', '0/1', '0/1', '0/1'],
                                         ['chr6', '18130687', 'T', 'C', '0/1', '0/1', '1/1']],
                               'PCATxCONFLICT;PCATxDUPLICATE') == {
        ('chr6', '18130687', 'C,G'): ['2/1', '0/1', '1/1/.']
    }

    # an INDEL, where combining the records changes REF and ALT
    assert _preprocess_records(['S1'], [['chr2', '233760233', 'C', 'CAT', '0/1'],
                                        ['chr2', '233760233', 'C', 'CAT', '1/1']],
                               'PCATxCONFLICT;PCATxDUPLICATE') == {
        ('chr2', '233760233', 'CATAT,CATATAT,C'): ['1/1/.']
    }


def test_split_records_conflict_indel():
    """
    A sample with more ALT alleles than alleles keeps all of them when the records are INDELs with a different REF.
    """
    assert _preprocess_records(['S1'], [['chr2', '233760233', 'C', 'CAT', '1/1'],
                                        ['chr2', '233760233', 'CAT', 'C', '0/1']], 'PCATxCONFLICT') == {
        ('chr2', '233760233', 'CATAT,CATATAT,C'): ['1/1/3']
    }


def test_reference_fill_keeps_chrx_ploidy():
    """
    A sample whose chrX genotypes are all haploid must stay haploid when absent and unspecified positions are filled in
    with reference, even if its missing genotypes are written as "./." or the last chrX record is diploid for another
    sample.  A sample whose chrX genotypes are all diploid must stay diploid.  A sample whose chrX genotypes are all
    missing and written as "." is haploid.
    """
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    lines = helpers.read_vcf(helpers.pharmcat_positions_file, bgzipped=True, skip_comments=False).split('\n')

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / 'chrx.vcf'
        chrx_idx = 0
        with open(tmp_vcf, 'w') as f:
            for line in lines:
                if line.startswith('##'):
                    f.write(line + '\n')
                elif line.startswith('#CHROM'):
                    f.write('\t'.join(line.split('\t')[0:9] + ['MALE', 'FEMALE', 'NO_CALLS']) + '\n')
                elif line.startswith('chrX\t'):
                    chrx_idx += 1
                    if chrx_idx in [3, 4]:
                        # absent positions
                        continue
                    elif chrx_idx in [1, 10]:
                        # unspecified in every sample
                        gts = ['./.', './.', '.']
                    elif chrx_idx == 20:
                        gts = ['1', '0/1', '.']
                    else:
                        gts = ['0', '0/0', '.']
                    f.write('\t'.join(line.split('\t')[0:9] + gts) + '\n')
            assert chrx_idx > 20
        # end on a record where the haploid sample is missing with a diploid-looking genotype
        with open(tmp_vcf) as f:
            content = f.read().rstrip('\n').split('\n')
        last = content[-1].split('\t')
        assert last[0] == 'chrX'
        content[-1] = '\t'.join(last[0:9] + ['./.', '0/0', '.'])
        with open(tmp_vcf, 'w') as f:
            f.write('\n'.join(content) + '\n')

        basename = 'chrx'
        preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                   [tmp_vcf], None, basename, tmp_dir, basename, absent_to_ref=True, unspecified_to_ref=True)

        male_gts = set()
        female_gts = set()
        no_calls_gts = set()
        n_chrx = 0
        result = helpers.read_vcf(tmp_dir / (basename + '.preprocessed.vcf.bgz'), bgzipped=True)
        for line in result.split('\n'):
            if line.startswith('chrX\t'):
                fields = line.split('\t')
                n_chrx += 1
                male_gts.add(fields[9])
                female_gts.add(fields[10])
                no_calls_gts.add(fields[11])
        assert n_chrx == chrx_idx
        # "./." is from the last record: a genotype is only filled in when it is unspecified in every sample
        assert male_gts == {'0', '1', './.'}
        assert female_gts == {'0/0', '0|0', '0/1'}
        assert no_calls_gts == {'0', '.'}


def test_preprocess_structural_variations():
    """
    The name of this test is not quite accurate.
    The test VCF only has structural variations, but only one is a position of interest.
    What it's really testing is that the preprocessor can handle the unsorted SV's.
    """
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = get_pgx_regions(helpers.pharmcat_positions_file)
    vcf_file= helpers.test_dir / 'structuralVariations.vcf'
    preprocessed_file = helpers.test_dir / 'structuralVariations.preprocessed.vcf'

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = 'sv'
        try:
            results = preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False,
                                 [tmp_vcf], None, basename, tmp_dir, basename, verbose=1, keep_intermediate_files=True)
        except ReportableException as e:
            #print(e)
            raise

        print(tmp_dir)
        files = os.listdir(tmp_dir)
        print(files)

        # copy_vcf(files, 'sv.normalized.vcf.bgz', tmp_dir, 'sv.normalized.vcf')
        # copy_vcf(files, 'sv.normalized.sorted.bcf.bgzf', tmp_dir, 'sv.normalized.sorted.vcf')
        # copy_vcf(files, 'sv.presort.bcf.bgzf', tmp_dir, 'sv.presort.vcf')

        helpers.compare_vcf_files(preprocessed_file, tmp_dir, basename, results=results)


def copy_vcf(files, filename: str, tmp_dir: Path, out_filename):
    """
    Helper method to help to debug.
    Copies a VCF file generated during preprocess() in tmp_dir to test_dir and makes it available as uncompressed VCF.
    """
    if not filename in files:
        return
    src = tmp_dir/filename
    out_file = helpers.test_dir/filename
    shutil.copyfile(src, out_file)

    vcf_file = helpers.test_dir/out_filename
    run([common.BCFTOOLS_PATH, 'convert', '-Ov', '-o', str(vcf_file), str(out_file)])
    os.remove(helpers.test_dir/filename)
