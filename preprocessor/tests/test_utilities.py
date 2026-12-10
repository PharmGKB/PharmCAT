import os
import random
import shutil
import tempfile
from pathlib import Path
from timeit import default_timer as timer
from typing import List

import pytest

import helpers
import pcat
import pcat.utilities as utils
from pcat import ReportableException, InappropriateVCFSuffix, InvalidURL, common


def test_run_pharmcat_reports_failure_with_no_stderr(monkeypatch):
    """
    Regression test: run_pharmcat() must raise a ReportableException when the subprocess fails, even if it
    produced no stderr output. Previously, both branches of the CalledProcessError handler were skipped in that
    case, silently swallowing the failure instead of reporting it.
    """
    monkeypatch.setattr(common, 'JAVA_PATH', 'false')
    with pytest.raises(ReportableException) as context:
        utils.run_pharmcat(Path('fake.jar'), [], 1)
    assert 'Failed to run' in context.value.msg


def test_validate_tool():
    utils.validate_tool('bcftools', 'bcftools')


def test_validate_tool_fail():
    with pytest.raises(ReportableException) as context:
        utils.validate_tool('bcftools', 'bcftools', '99')
    # print(context.value)
    assert 'use bcftools 99 or higher' in context.value.msg


def test_validate_bcftools():
    utils.validate_bcftools(None)
    assert 'bcftools' == pcat.BCFTOOLS_PATH

    utils.validate_bcftools(None, '1.18')
    assert 'bcftools' == pcat.BCFTOOLS_PATH

    with pytest.raises(ReportableException) as context:
        utils.validate_bcftools('foo/bcftools', '1.18')
    # print(context.value)
    assert 'not found' in context.value.msg
    assert 'bcftools' == pcat.BCFTOOLS_PATH

    with pytest.raises(ReportableException) as context:
        utils.validate_bcftools(None, '99')
    # print(context.value)
    assert '99 or higher' in context.value.msg


def test_validate_bgzip():
    utils.validate_bgzip(None)
    assert 'bgzip' == pcat.BGZIP_PATH

    utils.validate_bgzip(None, '1.18')
    assert 'bgzip' == pcat.BGZIP_PATH

    with pytest.raises(ReportableException) as context:
        utils.validate_bgzip('foo/bgzip')
    # print(context.value)
    assert 'not found' in context.value.msg
    assert 'bgzip' == pcat.BGZIP_PATH

    with pytest.raises(ReportableException) as context:
        utils.validate_bgzip(None, '99')
    # print(context.value)
    assert '99 or higher' in context.value.msg


def test_get_java_version():
    assert utils.get_java_version('openjdk 25.0.1-internal 2025-10-21') == '25.0.1'
    assert utils.get_java_version('openjdk version "21.0.3" 2024-04-16 LTS') == '21.0.3'


def test_validate_java():
    utils.validate_java()
    assert 'java' == pcat.JAVA_PATH

    utils.validate_java('17')
    assert 'java' == pcat.JAVA_PATH

    with pytest.raises(ReportableException) as context:
        utils.validate_java('179')
    print(context.value)
    assert 'use Java 179 or higher' in context.value.msg


def test_validate_dir():
    with pytest.raises(ReportableException) as context:
        utils.validate_dir('/does/not/exist')
    assert 'does not exist' in context.value.msg

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        utils.validate_dir(td)
        utils.validate_dir(tmp_dir)

        with pytest.raises(ReportableException) as context:
            utils.validate_dir(td + '/does/not/exist')
        assert 'does not exist' in context.value.msg

        new_dir = utils.validate_dir(td + '/does/not/exist', create_if_not_exist=True)
        assert new_dir.exists()
        assert new_dir.is_dir()

    with tempfile.NamedTemporaryFile() as tf:
        with pytest.raises(ReportableException) as context:
            utils.validate_dir(tf.name)
        assert 'is not a directory' in context.value.msg


def test_validate_file():
    with pytest.raises(ReportableException) as context:
        utils.validate_file('/does/not/exist')
    assert 'does not exist' in context.value.msg

    with tempfile.NamedTemporaryFile() as tf:
        utils.validate_file(tf.name)

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)

        with pytest.raises(ReportableException) as context:
            utils.validate_file(tmp_dir)
        assert 'is not a file' in context.value.msg


def test_find_vcf_or_bcf_files():
    vcf_files = utils.find_vcf_or_bcf_files(helpers.test_dir)
    # for vcf_file in vcf_files:
    #     print(vcf_file)
    assert len(vcf_files) > 1
    assert helpers.test_dir / 'raw.bcf.bgzf' in vcf_files
    assert helpers.test_dir / 'raw.bcf' not in vcf_files
    assert helpers.test_dir / 'raw.vcf.bgz' not in vcf_files
    assert helpers.test_dir / 'raw.vcf' not in vcf_files


def test_find_vcf_or_bcf_files_fail():
    with pytest.raises(ReportableException) as context:
        utils.find_vcf_or_bcf_files(helpers.src_dir)
    assert 'no VCF files found' in context.value.msg

    with pytest.raises(ReportableException) as context:
        utils.find_vcf_or_bcf_files(helpers.src_dir / 'bad-dir')
    # print(context.value)
    assert 'not a directory' in context.value.msg


def test_is_vcf_or_bcf_file():
    valid_paths = [
        Path('/this/dir/file.vcf'),
        Path('/this/dir/file.vcf.bgz'),
        Path('/this/dir/file.vcf.gz'),
        Path('/this/dir/file.bcf'),
        Path('/this/dir/file.bcf.bgzf'),
    ]
    for p in valid_paths:
        assert utils.is_vcf_or_bcf_file(p), str(p)
        assert utils.is_vcf_or_bcf_file(p.name), str(p)

    invalid_paths = [
        Path('/this/dir/'),
        Path('/this/dir'),
        Path('/this/dir/file.txt'),
        Path('/this/dir/file.vcf.zip'),
        Path('/this/dir/file.bcf.txt'),
        Path('/this/dir/file.bcf.bgz'),
    ]
    for p in invalid_paths:
        assert not utils.is_vcf_or_bcf_file(p), str(p)
        assert not utils.is_vcf_or_bcf_file(p.name), str(p)


def test_is_gvcf_file():
    test_vcf_file = helpers.test_dir / 'raw.vcf.bgz'
    test_gvcf_file = helpers.test_dir / 'test.g.vcf.bgz'
    test_vcf_end_file = helpers.test_dir / 'test_not_gvcf_block.vcf'
    test_gvcf_end_file = helpers.test_dir / 'test_gvcf_block.vcf'
    test_gvcf_header_file = helpers.test_dir / 'test_gvcf_block_in_header.vcf'
    test_bcf_file = helpers.test_dir / 'raw.bcf'
    test_bcf_gz_file = helpers.test_dir / 'raw.bcf.bgzf'
    with tempfile.TemporaryDirectory() as td:
        assert not utils.is_gvcf_file(test_vcf_file)
        # is gVCF as the END annotation indicates a large genomic block
        assert utils.is_gvcf_file(test_gvcf_end_file)
        # is gVCF as indicated by the 'GVCFBlock' comment in the header
        assert utils.is_gvcf_file(test_gvcf_header_file)
        # is not gVCF as the END annotation simply indicates the variant length
        assert not utils.is_gvcf_file(test_vcf_end_file)

        tmp_dir = Path(td)
        f1 = tmp_dir / 'test.g.vcf.bgz'
        shutil.copyfile(test_vcf_file, f1)
        # is VCF file, but pass due to name
        assert utils.is_gvcf_file(f1)

        f2 = tmp_dir / 'test.genomic.vcf.gz'
        shutil.move(f1, f2)
        # is VCF file, but pass due to name
        assert utils.is_gvcf_file(f2)

        f1 = tmp_dir / 'test.genomic.vcf'
        shutil.move(f2, f1)
        # is VCF file, but pass due to name
        assert utils.is_gvcf_file(f1)

        f2 = tmp_dir / 'test.g.vcf'
        shutil.move(f1, f2)
        # is VCF file, but pass due to name
        assert utils.is_gvcf_file(f2)

        f1 = tmp_dir / 'test.vcf.bgz'
        shutil.copyfile(test_gvcf_file, f1)
        # pass due to compressed content check
        assert utils.is_gvcf_file(f1)

        f2 = tmp_dir / 'test.vcf.gz'
        shutil.move(f1, f2)
        utils.run(['gunzip', str(f2)])
        f = tmp_dir / 'test.vcf'
        assert utils.is_gvcf_file(f)

        f1 = tmp_dir / 'test.bcf'
        shutil.copyfile(test_bcf_file, f1)
        # fail because it's BCF
        assert not utils.is_gvcf_file(f1)

        f1 = tmp_dir / 'test.bcf.bgzf'
        shutil.copyfile(test_bcf_gz_file, f1)
        # fail because it's BCF
        assert not utils.is_gvcf_file(f1)


def test_get_vcf_or_bcf_basename():
    valid_paths = [
        Path('/this/dir/file.vcf'),
        Path('/this/dir/file.vcf.bgz'),
        Path('/this/dir/file.vcf.gz'),
        Path('/this/dir/file.pgx_regions.vcf.gz'),
        Path('/this/dir/file.normalized.vcf.gz'),
        Path('/this/dir/file.pgx_regions.normalized.vcf.gz'),
        Path('/this/dir/file.bcf'),
        Path('/this/dir/file.bcf.bgzf'),
        Path('/this/dir/file.pgx_regions.bcf.bgzf'),
        Path('/this/dir/file.normalized.bcf.bgzf'),
        Path('/this/dir/file.pgx_regions.normalized.bcf.bgzf')
    ]
    for p in valid_paths:
        assert 'file' == utils.get_vcf_or_bcf_basename(p), str(p)
        assert 'file' == utils.get_vcf_or_bcf_basename(p.name), str(p)

    invalid_paths = [
        Path('/this/dir/file.txt'),
        Path('/this/dir/file.vcf.zip'),
        Path('/this/dir/file.bcf.gz'),
        Path('/this/dir/file.bcf.bgz')
    ]
    for invalid_path in invalid_paths:
        with pytest.raises(InappropriateVCFSuffix) as context:
            utils.get_vcf_or_bcf_basename(invalid_path)
        # print(context.value)
        assert 'Inappropriate VCF suffix' in context.value.msg
        assert str(invalid_path) in context.value.msg

        with pytest.raises(InappropriateVCFSuffix) as context:
            utils.get_vcf_or_bcf_basename(invalid_path.name)
        # print(context.value)
        assert invalid_path.name in context.value.msg


def test_read_sample_file():
    samples = utils.read_sample_file(helpers.test_dir / 'test-empty-samples.txt')
    assert samples is not None
    assert 0 == len(samples)

    samples = utils.read_sample_file(helpers.test_dir / 'test-samples.txt')
    assert samples is not None
    assert 2 == len(samples)
    assert ['SAMPLE_1', 'SAMPLE_2'] == samples


def test_read_vcf_samples():
    samples = utils.read_vcf_samples(helpers.test_dir / 'raw.Sample_1.preprocessed.vcf')
    assert samples is not None
    # print(samples)
    assert 1 == len(samples)
    assert 'Sample_1' in samples

    samples = utils.read_vcf_samples(helpers.test_dir / 'raw.vcf.bgz')
    assert samples is not None
    # print(samples)
    assert 2 == len(samples)
    assert ['Sample_1', 'Sample_2'] == samples

    samples = utils.read_vcf_samples(helpers.test_dir / 'raw.bcf')
    assert samples is not None
    # print(samples)
    assert 2 == len(samples)
    assert ['Sample_1', 'Sample_2'] == samples

    samples = utils.read_vcf_samples(helpers.test_dir / 'raw.bcf.bgzf')
    assert samples is not None
    # print(samples)
    assert 2 == len(samples)
    assert ['Sample_1', 'Sample_2'] == samples

def test_is_gz_file():
    assert utils.is_gz_file(helpers.test_dir / 'raw.vcf.bgz')
    assert utils.is_gz_file(helpers.test_dir / 'raw.bcf.bgzf')
    assert not utils.is_gz_file(helpers.test_dir / 'raw.Sample_1.preprocessed.vcf')


def test_bgzip_file():
    with tempfile.TemporaryDirectory() as td:
        tmp_file = Path(td, 'foo.txt')
        helpers.touch(tmp_file, 'hello, world')
        bgz_file = utils.bgzip_file(tmp_file, True)
        assert utils.is_gz_file(bgz_file)


def test_bgzip_file_fail():
    with pytest.raises(ReportableException) as context:
        utils.bgzip_file(Path('/no-such-file'))
    # print(context.value)
    assert 'No such file' in context.value.msg


def test_bgzip_vcf():
    vcf_file = helpers.test_dir / 'raw.Sample_1.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir: Path = Path(td)
        tmp_file = tmp_dir / 's1.vcf'
        shutil.copyfile(vcf_file, tmp_file)
        csi_file = tmp_dir / 's1.vcf.bgz.csi'
        helpers.touch(csi_file)
        tbi_file = tmp_dir / 's1.vcf.bgz.tbi'
        helpers.touch(tbi_file)
        bgz_file = utils.bgzip_vcf(tmp_file, True)
        assert utils.is_gz_file(bgz_file)
        files = os.listdir(tmp_dir)
        assert 's1.vcf.bgz.csi' not in files
        assert 's1.vcf.bgz.tbi' not in files


def test_index_vcf():
    vcf_file = Path(helpers.test_dir / 'raw.Sample_1.preprocessed.vcf')
    with tempfile.TemporaryDirectory() as td:
        tmp_dir: Path = Path(td)
        tmp_file = tmp_dir / 's1.vcf'
        shutil.copyfile(vcf_file, tmp_file)
        bgz_file = utils.bgzip_vcf(tmp_file, True)
        utils.index_vcf(bgz_file, True)
        files = os.listdir(tmp_dir)
        assert 's1.vcf.bgz.csi' in files
        assert 's1.vcf.bgz.tbi' not in files


def test_delete_vcf_and_index():
    with tempfile.TemporaryDirectory() as td:
        tmp_dir: Path = Path(td)
        vcf_file = tmp_dir / 'foo.vcf'
        assert not vcf_file.exists()
        utils.delete_vcf_and_index(vcf_file, True)

        csi_file = Path(str(vcf_file) + '.csi')
        helpers.touch(vcf_file)
        helpers.touch(csi_file)
        assert vcf_file.exists()
        assert csi_file.exists()
        utils.delete_vcf_and_index(vcf_file)
        assert not vcf_file.exists()
        assert not csi_file.exists()


@pytest.mark.skipif(not helpers.NETWORK_AVAILABLE, reason='No network')
def test_download_from_url_fail():
    with tempfile.TemporaryDirectory() as td:
        tmp_dir: Path = Path(td)
        with pytest.raises(InvalidURL) as context:
            pcat.download_from_url('https://no.such.org', tmp_dir)
        assert 'https://no.such.org' in context.value.msg


@pytest.mark.skipif(not helpers.TEST_DOWNLOAD, reason='Download disabled for tests')
def test_download_reference_fasta_and_index():
    with tempfile.TemporaryDirectory() as td:
        tmp_dir: Path = Path(td)
        ref_file = utils.download_reference_fasta_and_index(tmp_dir, verbose=1)
        files = os.listdir(tmp_dir)
        assert ref_file.name in files


@pytest.mark.skipif(not helpers.NETWORK_AVAILABLE, reason='No network')
def test_download_pharmcat_positions():
    orig_version = common.PHARMCAT_VERSION
    common.PHARMCAT_VERSION = 'nope'
    with pytest.raises(ReportableException) as context:
        with tempfile.TemporaryDirectory() as td:
            tmp_dir: Path = Path(td)
            utils.download_pharmcat_accessory_files(tmp_dir, verbose=1)
    assert 'Cannot find pharmcat_positions file' in context.value.msg
    common.PHARMCAT_VERSION = orig_version

    with tempfile.TemporaryDirectory() as td:
        tmp_dir: Path = Path(td)
        utils.download_pharmcat_accessory_files(tmp_dir, verbose=1)
        files = os.listdir(tmp_dir)
        assert common.PHARMCAT_POSITIONS_FILENAME in files
        assert ('%s.csi' % common.PHARMCAT_POSITIONS_FILENAME) in files


def test_prep_pharmcat_positions(monkeypatch):
    with tempfile.TemporaryDirectory() as td:
        tmp_dir: Path = Path(td)
        monkeypatch.chdir(tmp_dir)

        # no pharmcat_positions - should fail
        with pytest.raises(ReportableException) as context:
            utils.prep_pharmcat_positions(None, None, verbose=1)
        # print(context.value)
        assert 'Cannot find pharmcat_positions.vcf.bgz' in context.value.msg

        # add pharmcat positions to tmp_dir
        tmp_positions = tmp_dir / helpers.pharmcat_positions_file.name
        shutil.copyfile(helpers.pharmcat_positions_file, tmp_positions)
        tmp_uniallelic = tmp_dir / 'pharmcat_positions.uniallelic.vcf.bgz'

        reference_fasta: Path
        if helpers.TEST_DOWNLOAD:
            # use pharmcat_positions from cwd and download reference fasta
            start = timer()
            utils.prep_pharmcat_positions(None, None, verbose=1)
            full_time = timer() - start
            print("time for full preparation:", full_time)
            reference_fasta = tmp_dir / pcat.REFERENCE_FASTA_FILENAME
            assert reference_fasta.is_file()

            assert tmp_uniallelic.is_file()
            tmp_uniallelic.unlink()
            tmp_uniallelic_index = Path(str(tmp_uniallelic) + '.csi')
            assert tmp_uniallelic_index.is_file()
            tmp_uniallelic_index.unlink()
        else:
            # assumes that reference fasta is available next to pharmcat_positions
            reference_fasta = helpers.pharmcat_positions_file.parent / pcat.REFERENCE_FASTA_FILENAME
            assert reference_fasta.is_file(), 'Cannot find reference FASTA for testing!'

        utils.prep_pharmcat_positions(tmp_positions, reference_fasta, verbose=1)
        assert tmp_uniallelic.is_file()

        # check whether the generated uniallelic position file has the same content as the default one
        uniallelic_file_lines = helpers.read_vcf(helpers.uniallelic_pharmcat_positions_file, bgzipped=True)
        tmp_uniallelic_lines = helpers.read_vcf(tmp_uniallelic, bgzipped=True)
        assert uniallelic_file_lines == tmp_uniallelic_lines, \
            'mismatching positions between default uniallelic file vs uniallelic file generated by test'


def test_extract_pgx_regions():
    vcf_file = helpers.test_dir / 'raw.vcf.bgz'
    vcf_file1 = helpers.test_dir / 'raw-p1.vcf.bgz'
    vcf_file2 = helpers.test_dir / 'raw-p2.vcf.bgz'

    pgx_regions = pcat.get_pgx_regions(helpers.pharmcat_positions_file)

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        shutil.copyfile(pcat.CHR_RENAME_FILE, tmp_dir / pcat.CHR_RENAME_MAP_FILENAME)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)
        tmp_vcf1 = tmp_dir / vcf_file1.name
        shutil.copyfile(vcf_file1, tmp_vcf1)
        tmp_vcf2 = tmp_dir / vcf_file2.name
        shutil.copyfile(vcf_file2, tmp_vcf2)

        vcf_files: List[Path] = [tmp_vcf1, tmp_vcf2]
        samples: List[str] = ['Sample_1', 'Sample_2']
        combo_pgx_vcf_file = utils.extract_pgx_regions(vcf_files, samples, tmp_dir, 'combo_test',
                                                       pgx_regions, verbose=1)
        assert combo_pgx_vcf_file.is_file()
        index_file = utils.find_index_file(combo_pgx_vcf_file)
        assert index_file is not None
        combo_hash = helpers.md5hash(combo_pgx_vcf_file)
        print("combo:", combo_hash)

        pgx_vcf_file = utils.extract_pgx_regions([tmp_vcf], samples, tmp_dir, 'test', pgx_regions, verbose=1)
        assert pgx_vcf_file.is_file()
        single_hash = helpers.md5hash(pgx_vcf_file)
        print("single:", single_hash)

        assert combo_hash == single_hash


def test_normalize_vcf():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)

    vcf_file = helpers.test_dir / 'test.pgx_regions.vcf.bgz'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        normalized_vcf = utils.normalize_vcf(reference_fasta, tmp_vcf, tmp_dir, 'test', verbose=1)
        assert normalized_vcf.is_file()
        # shutil.copyfile(normalized_vcf, vcf_file.parent / 'test.normalized.vcf.bgz')


def test_extract_pgx_variants():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)

    vcf_file = helpers.test_dir / 'test.normalized.vcf.bgz'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        multiallelic_vcf = utils.extract_pgx_variants(helpers.pharmcat_positions_file, reference_fasta, tmp_vcf,
                                                      tmp_dir, 'test', verbose=1)
        assert multiallelic_vcf.is_file()
        # shutil.copyfile(multiallelic_vcf, vcf_file.parent / multiallelic_vcf.name)


def test_export_single_sample():
    vcf_file = helpers.test_dir / 'raw.preprocessed.vcf'
    s1_file = helpers.test_dir / 'raw.Sample_1.preprocessed.vcf'
    s2_file = helpers.test_dir / 'raw.Sample_2.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = 'test1'
        utils.export_single_sample_vcf(tmp_vcf, ['Sample_1', 'Sample_2'], tmp_dir, basename)

        helpers.compare_vcf_files(s1_file, tmp_dir, basename, 'Sample_1')
        helpers.compare_vcf_files(s2_file, tmp_dir, basename, 'Sample_2')


def test_export_single_sample_partial():
    vcf_file = helpers.test_dir / 'raw.preprocessed.vcf'
    s1_file = helpers.test_dir / 'raw.Sample_1.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = 'test_partial'
        utils.export_single_sample_vcf(tmp_vcf, ['Sample_1'], tmp_dir, basename)

        for file in os.listdir(tmp_dir):
            print(file)

        helpers.compare_vcf_files(s1_file, tmp_dir, basename, split_sample=True)
        tmp_s2: Path = tmp_dir / ('%s.Sample_2.preprocessed.vcf' % basename)
        assert not tmp_s2.is_file(), '%s found!' % tmp_s2


def test_export_single_sample_concurrent():
    vcf_file = helpers.test_dir / 'raw.preprocessed.vcf'
    s1_file = helpers.test_dir / 'raw.Sample_1.preprocessed.vcf'
    s2_file = helpers.test_dir / 'raw.Sample_2.preprocessed.vcf'
    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        tmp_vcf = tmp_dir / vcf_file.name
        shutil.copyfile(vcf_file, tmp_vcf)

        basename = 'test2'
        utils.export_single_sample_vcf(tmp_vcf, ['Sample_1', 'Sample_2'], tmp_dir, basename, concurrent_mode=True,
                                       max_processes=2)

        helpers.compare_vcf_files(s1_file, tmp_dir, basename, 'Sample_1')
        helpers.compare_vcf_files(s2_file, tmp_dir, basename, 'Sample_2')


def test_absent_and_unspecified_to_ref():
    reference_fasta: Path = helpers.get_reference_fasta(helpers.pharmcat_positions_file)
    pgx_regions = pcat.get_pgx_regions(helpers.pharmcat_positions_file)

    expected_file = helpers.pharmcat_positions_file
    with tempfile.TemporaryDirectory() as td:
        # copy the expected file to the temporary folder
        tmp_dir = Path(td)
        expected_bgz = tmp_dir / 'pharmcat_positions.vcf.gz'
        shutil.copyfile(expected_file, expected_bgz)
        raw_lines = helpers.read_vcf(expected_bgz, bgzipped=True, skip_comments=False).split('\n')

        # convert "0/0" to "0|0" to avoid irrelevant mismatching error
        expected_vcf = tmp_dir / 'random_pharmcat_positions.vcf'
        expected_lines = []
        with open(expected_vcf, 'w') as f:
            for line in raw_lines:
                if not line.startswith('#'):
                    fields = line.split('\t')
                    fields[9] = '0|0'
                    line = '\t'.join(fields)
                f.write(line + '\n')
                expected_lines.append(line)

        # create the test file by randomly knocking down positions or genotypes
        test_file = tmp_dir / 'random_absent_and_unspecified_genotypes.vcf'
        random.seed(37)
        with open(test_file, 'w') as f:
            for line in expected_lines:
                if line.startswith('#'):  # metadata and the header line
                    f.write(line + '\n')
                else:
                    fields = line.split('\t')
                    rnd_int = random.randrange(10)
                    if rnd_int == 1:  # make 10% of the positions absent
                        continue
                    if rnd_int == 2:  # convert 10% of the positions to unspecified genotypes
                        fields[9] = './.'
                        line = '\t'.join(fields)
                    f.write(line + '\n')
        test_vcf = utils.bgzip_file(test_file, True)

        # copy the necessary helper files to the temporary folder
        shutil.copyfile(pcat.CHR_RENAME_FILE, tmp_dir / pcat.CHR_RENAME_MAP_FILENAME)

        # run the utility function to convert absent positions to reference
        basename = 'test_absent_and_unspecified_to_ref'
        samples = ['PharmCAT']
        input_basename = test_vcf.name
        pcat.preprocess(helpers.pharmcat_positions_file, reference_fasta, pgx_regions, False, [test_vcf], samples,
                        input_basename, tmp_dir, basename, absent_to_ref=True, unspecified_to_ref=True)

        helpers.compare_vcf_files(expected_vcf, tmp_dir, basename)


def test_check_max_processes_windows_cap(monkeypatch):
    monkeypatch.setattr(os, 'name', 'nt')
    monkeypatch.setattr(os, 'cpu_count', lambda: 100)

    # auto-detected concurrency on a high-core-count Windows machine must be capped at 61, not crash on the
    # unset (None) request
    assert utils.check_max_processes(None) == 61
    # an explicit request above the Windows limit is also capped
    assert utils.check_max_processes(70) == 61
    # requests within the Windows limit are unaffected
    assert utils.check_max_processes(10) == 10


def test_check_max_processes_non_windows_uncapped(monkeypatch):
    monkeypatch.setattr(os, 'name', 'posix')
    monkeypatch.setattr(os, 'cpu_count', lambda: 100)

    assert utils.check_max_processes(None) == 98
    assert utils.check_max_processes(70) == 70


def test_check_max_processes_verbose_notice_for_auto_detected(monkeypatch, capsys):
    monkeypatch.setattr(os, 'name', 'posix')
    monkeypatch.setattr(os, 'cpu_count', lambda: 8)

    # verbose + validate=False (the mode used by the concurrent-processing call sites) must still report the
    # auto-detected process count, not silently skip the notice because the request was None
    result = utils.check_max_processes(None, validate=False, verbose=1)
    assert result == 6
    assert 'Using a maximum of 6 concurrent processes' in capsys.readouterr().out


def test_check_max_memory():
    assert utils.check_max_memory(None) is None
    assert utils.check_max_memory('') is None
    assert utils.check_max_memory('4M') == '4M'
    assert utils.check_max_memory('87G') == '87G'
    assert utils.check_max_memory('19m') == '19m'

    with pytest.raises(ReportableException):
        utils.check_max_memory('foo')
    with pytest.raises(ReportableException):
        utils.check_max_memory('87gb')
    with pytest.raises(ReportableException):
        utils.check_max_memory('9.7G')


def test_fill_reference():
    assert ['0/0', '0/0'] == utils._fill_reference(2, 'chr6', is_phased=False)
    assert ['0|0', '0|0'] == utils._fill_reference(2, 'chr6')
    assert ['0', '0/0'] == utils._fill_reference(2, 'chrX', [True, False], is_phased=False)


def test_get_chrx_haploid_samples():
    samples = ['HAPLOID', 'DIPLOID', 'MIXED', 'HAPLOID_MISSING', 'NO_CALLS', 'PARTIAL', 'AUTOSOME_HAPLOID',
               'NO_CALLS_HAPLOID', 'NO_CALLS_DIPLOID']
    records = [
        # only chrX counts
        ['chr1', '100', '0/0', '0/0', '0/0', '0/0', './.', '0/0', '0', '0/0', '0'],
        ['chrX', '100', '0', '0/0', '0', '0', './.', './1', '0/0', '.', './.'],
        # missing genotypes are ignored, however they are written
        ['chrX', '200', '1', '0|1', '0/1', './.', '.', '0/0', '0/0', '.', '.|.'],
        ['chrX', '300', '0', '1/1', '0', '.', '.|.', '0/0', '0/0', '.', './.'],
    ]
    with tempfile.TemporaryDirectory() as td:
        vcf_file = Path(td) / 'chrx.vcf'
        with open(vcf_file, 'w') as f:
            f.write('##fileformat=VCFv4.2\n')
            f.write('##contig=<ID=chr1>\n##contig=<ID=chrX>\n')
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n')
            for r in records:
                f.write('\t'.join(r[0:2] + ['.', 'C', 'T', '.', 'PASS', '.', 'GT'] + r[2:]) + '\n')

        bgz_file = utils.bgzip_vcf(vcf_file)
        utils.index_vcf(bgz_file)

        # with nothing but missing genotypes, a sample is only haploid if they are all written as haploid
        assert [True, False, False, True, False, False, False, True, False] == \
            utils._get_chrx_haploid_samples(bgz_file, len(samples))


def test_fix_joined_genotypes_in_separate_records():
    """
    "bcftools norm -m+" does not join SNPs with INDELs, so the ALT alleles of a sample that cannot be combined may be
    in two records.  Each gets the ALT alleles it has, filled up to more than two alleles, which PharmCAT will not
    call.  (No PharmCAT position has both SNPs and INDELs, so this cannot be tested with the preprocessor as a whole.)
    """
    header = ('##fileformat=VCFv4.2\n'
              '##contig=<ID=chr2>\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONFLICT\tOK\tHAPLOID\tPHASING\n')
    with tempfile.TemporaryDirectory() as td:
        vcf_file = Path(td) / 'joined.vcf'
        with open(vcf_file, 'w') as f:
            f.write(header)
            f.write('chr2\t100\t.\tC\tT,G\t.\tPASS\t.\tGT:DP\t1/1:9\t0/2:8\t1:7\t0/1:6\n')
            f.write('chr2\t100\t.\tCAT\tC\t.\tPCATxALT\t.\tGT:DP\t0/1:9\t0|0:8\t1:7\t0/0:6\n')
            f.write('chr2\t200\t.\tC\tT\t.\tPASS\t.\tGT:DP\t0/1:9\t0/1:8\t1:7\t0/1:6\n')
        bgz_file = utils.bgzip_vcf(vcf_file)

        # (number of alleles, [((REF, ALT), number of copies), ...]) by sample
        conflicts = {('chr2', '100'): {0: (2, [(('C', 'T'), 2), (('CAT', 'C'), 1)]), 2: (1, [(('C', 'T'), 1), (('CAT', 'C'), 1)])}}
        phasing = {('chr2', '100'): {3: True}}
        fixed = utils._fix_joined_genotypes(bgz_file, conflicts, phasing, {}, set(), Path(td) / 'fixed.vcf')
        lines = [x for x in helpers.read_vcf(fixed, bgzipped=True).split('\n') if x.startswith('chr')]
        assert lines == [
            'chr2\t100\t.\tC\tT,G\t.\tPCATxCONFLICT\t.\tGT:DP\t1/1/.:9\t0/2:8\t1/./.:7\t0|1:6',
            'chr2\t100\t.\tCAT\tC\t.\tPCATxALT;PCATxCONFLICT\t.\tGT:DP\t1/./.:9\t0|0:8\t1/./.:7\t0|0:6',
            'chr2\t200\t.\tC\tT\t.\tPASS\t.\tGT:DP\t0/1:9\t0/1:8\t1:7\t0/1:6',
        ]


def test_fix_joined_genotypes_existing_filter():
    """
    The PCATxCONFLICT filter is added to the filters a record has, and is not added again to a record that already
    has it (a VCF that has been through the preprocessor before).
    """
    header = ('##fileformat=VCFv4.2\n'
              '##contig=<ID=chr2>\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONFLICT\n')
    # existing FILTER -> expected FILTER
    filters = [
        ('.', 'PCATxCONFLICT'),
        ('PASS', 'PCATxCONFLICT'),
        ('PCATxCONFLICT', 'PCATxCONFLICT'),
        ('q10;PCATxCONFLICT', 'q10;PCATxCONFLICT'),
        ('PCATxCONFLICT;q10', 'PCATxCONFLICT;q10'),
        ('q10', 'q10;PCATxCONFLICT'),
        # a filter that only has the name in it is a different filter
        ('xPCATxCONFLICTx', 'xPCATxCONFLICTx;PCATxCONFLICT'),
    ]
    with tempfile.TemporaryDirectory() as td:
        vcf_file = Path(td) / 'joined.vcf'
        conflicts = {}
        with open(vcf_file, 'w') as f:
            f.write(header)
            for i, (existing, _) in enumerate(filters):
                pos = str(100 * (i + 1))
                f.write('chr2\t%s\t.\tC\tT,G\t.\t%s\t.\tGT\t1/1\n' % (pos, existing))
                conflicts[('chr2', pos)] = {0: (2, [(('C', 'T'), 2), (('C', 'G'), 1)])}
        bgz_file = utils.bgzip_vcf(vcf_file)

        fixed = utils._fix_joined_genotypes(bgz_file, conflicts, {}, {}, set(), Path(td) / 'fixed.vcf')
        lines = [x.split('\t') for x in helpers.read_vcf(fixed, bgzipped=True).split('\n') if x.startswith('chr')]
        assert [x[6] for x in lines] == [expected for _, expected in filters]
        assert [x[9] for x in lines] == ['1/1/2'] * len(filters)


def test_bcftools_norm_join_missing():
    """
    Pins how "bcftools norm -m+" joins genotypes when records for one position are combined, which
    extract_pgx_variants relies on to complete multi-allelic positions (#240): joined with an all-missing record, a
    genotype comes through unchanged (apart from the ALT index), whichever record comes first.

    If this fails after a bcftools upgrade, the preprocessor can no longer fill in ALT alleles with missing genotypes.
    """
    header = ('##fileformat=VCFv4.2\n'
              '##contig=<ID=chr6>\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t')
    input_gts = ['0/0', '0/1', '1/1', './.', './1', '1/.', '0|0', '0|1', '1|0', '.|.', '.|1', '1|.']
    unphased = input_gts[:6]
    phased = input_gts[6:]

    def join(input_alt: str, gts: list[str], filler: str) -> list[str]:
        """Joins a record for input_alt with filler records for the other ALT alleles (A, C, G)."""
        with tempfile.TemporaryDirectory() as td:
            vcf = Path(td) / 'join.vcf'
            with open(vcf, 'w') as f:
                f.write(header + '\t'.join('S%d' % i for i in range(len(gts))) + '\n')
                for alt in ['A', 'C', 'G']:
                    alt_gts = gts if alt == input_alt else [filler] * len(gts)
                    f.write('\t'.join(['chr6', '18130687', '.', 'T', alt, '.', 'PASS', '.', 'GT'] + alt_gts) + '\n')
            result = utils.run([common.BCFTOOLS_PATH, 'norm', '--no-version', '-m+', str(vcf)])
            records = [x.split('\t') for x in result.stdout.splitlines() if not x.startswith('#')]
            assert 1 == len(records)
            assert 'A,C,G' == records[0][4]
            return records[0][9:]

    for gts, filler in [(unphased, './.'), (phased, '.|.')]:
        # the input record is first (A), between two filler records (C) and last (G):
        # its ALT becomes allele 1, 2 and 3
        for allele, input_alt in [('1', 'A'), ('2', 'C'), ('3', 'G')]:
            assert [x.replace('1', allele) for x in gts] == join(input_alt, gts, filler)
