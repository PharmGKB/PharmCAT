__author__ = ['Binglan Li', 'Mark Woon']

import concurrent.futures
import copy
import gzip
import os
import re
import shutil
import subprocess
import tarfile
import tempfile
import textwrap
import urllib.parse
import urllib.request
from concurrent.futures import ALL_COMPLETED
from pathlib import Path
from urllib.error import HTTPError

import pandas as pd
from colorama import Fore, Style
from packaging import version

from . import common
from .exceptions import ReportableException, InappropriateVCFSuffix, InvalidURL


# chromosome names
_chr_invalid_dict = {
    "1": "chr1", "2": "chr2", "3": "chr3", "4": "chr4", "5": "chr5", "6": "chr6", "7": "chr7", "8": "chr8", "9": "chr9",
    "10": "chr10", "11": "chr11", "12": "chr12", "13": "chr13", "14": "chr14", "15": "chr15", "16": "chr16",
    "17": "chr17", "18": "chr18", "19": "chr19", "20": "chr20", "21": "chr21", "22": "chr22",
    "X": "chrX", "Y": "chrY", "M": "chrM", "MT": "chrM", "chrMT": "chrM"
}
_chr_lengths = {
    "chr1": "248956422", "chr2": "242193529", "chr3": "198295559", "chr4": "190214555", "chr5": "181538259",
    "chr6": "170805979", "chr7": "159345973", "chr8": "145138636", "chr9": "138394717", "chr10": "133797422",
    "chr11": "135086622", "chr12": "133275309", "chr13": "114364328", "chr14": "107043718", "chr15": "101991189",
    "chr16": "90338345", "chr17": "83257441", "chr18": "80373285", "chr19": "58617616", "chr20": "64444167",
    "chr21": "46709983", "chr22": "50818468", "chrX": "156040895", "chrY": "57227415", "chrM": "16569"
}
_missing_pgx_var_suffix = '.missing_pgx_var'


def get_pgx_regions(regions_file: Path):
    if regions_file.name.endswith(".bed"):
        df_regions = pd.read_csv(regions_file, sep="\t", header=None)
        df_regions = df_regions[[0, 1, 2]]
        df_regions.columns = ['CHROM', 'chromStart', 'chromEnd']
        df_regions.chromStart = df_regions.chromStart.astype(str)
        df_regions.chromEnd = df_regions.chromEnd.astype(str)
        df_regions['POS'] = df_regions['chromStart'] + '-' + df_regions['chromEnd']
        return df_regions[['CHROM', 'POS']]

    # must be pharmcat_positions.vcf.bgz
    df_positions = pd.read_csv(str(regions_file), compression='gzip', sep="\t", comment='#', header=None)
    df_positions = df_positions[[0, 1]]
    df_positions.columns = ['CHROM', 'POS']
    df_positions['CHROM'] = df_positions['CHROM'].astype('category').cat.set_categories(_chr_lengths.keys())
    pgx_regions = df_positions.groupby(['CHROM'], observed=True)['POS'].agg(_get_vcf_pos_min_max).reset_index()
    # add a special case for 'chrMT'
    idx_chr_m = pgx_regions.index[pgx_regions['CHROM'] == 'chrM']
    # pandas will no longer exclude empty columns when concatenating two DataFrames
    # thus, do not concatenate when idx_chr_m is empty, which means the 2nd DataFrame is empty
    if len(idx_chr_m > 0):
        pgx_regions = pd.concat([pgx_regions, pgx_regions.loc[idx_chr_m].assign(**{'CHROM': 'chrMT'})])
    return pgx_regions


def _get_vcf_pos_min_max(positions, flanking_bp=100):
    """ given input positions, return "<min_pos>-<max_pos>"  """
    return '-'.join([str(min(positions) - flanking_bp), str(max(positions) + flanking_bp)])



def find_uniallelic_file(pharmcat_positions: Path, must_exist: bool = True) -> Path:
    uniallelic_positions_vcf: Path = pharmcat_positions.resolve().parent / common.UNIALLELIC_VCF_FILENAME
    if must_exist and not uniallelic_positions_vcf.is_file():
        raise ReportableException('Cannot find %s' % common.UNIALLELIC_VCF_FILENAME)
    return uniallelic_positions_vcf


def find_regions_file(pharmcat_positions: Path, must_exist: bool = True) -> Path:
    regions_file: Path = pharmcat_positions.resolve().parent / common.PHARMCAT_REGIONS_FILENAME
    if must_exist and not regions_file.is_file():
        raise ReportableException('Cannot find %s' % common.PHARMCAT_REGIONS_FILENAME)
    return regions_file


def run(command: list[str]) -> subprocess.CompletedProcess:
    try:
        # 'check=True' raises a 'CalledProcessError' if the subprocess does not complete
        # 'stdout=subprocess.PIPE' print out the output/stdout from the subprocess
        return subprocess.run(command, check=True, capture_output=True, universal_newlines=True)
    except FileNotFoundError:
        raise ReportableException('Error: %s not found' % command[0])
    except subprocess.TimeoutExpired:
        raise ReportableException('Error: %s took too long' % command[0])
    except subprocess.CalledProcessError as e:
        if e.stderr:
            raise ReportableException(e.stderr)
        else:
            raise ReportableException('Error: Failed to run %s' % ' '.join(command))


def run_pharmcat(jar_location: Path, args: list[str], max_processes: int, max_memory: str | None = None,
                 verbose: int = 0):
    command: list[str] = [common.JAVA_PATH, '-cp', str(jar_location.resolve())]
    if max_memory:
        command.extend(['-Xmx' + max_memory])
    command.append('org.pharmgkb.pharmcat.BatchPharmCAT')
    command.extend(args)
    if max_processes:
        command.extend(['-cp', str(max_processes)])
    if verbose:
        command.append('-v')
    try:
        subprocess.run(command, check=True, stderr=subprocess.PIPE, universal_newlines=True)
    except FileNotFoundError:
        raise ReportableException('Error: %s not found' % command[0])
    except subprocess.TimeoutExpired:
        raise ReportableException('Error: %s took too long' % command[0])
    except subprocess.CalledProcessError as e:
        if e.stderr:
            raise ReportableException(e.stderr)
        else:
            raise ReportableException('Error: Failed to run %s' % ' '.join(command))


def validate_tool(tool_name: str, tool_path: str, min_version: str | None = None):
    """
    Validates that tool is available and meets the minimum version requirement.
    Version checking only works for samtools tools, which has standardized version info in its help text.

    :param tool_name: name of tool (used for error messages)
    :param tool_path: path to tool
    :param min_version: minimum version of tool
    :raises ReportableException if the tool cannot be found or does not meet the version requirement
    """
    try:
        help_message = subprocess.run([tool_path, '-h'], stdout=subprocess.PIPE, check=True, stderr=subprocess.PIPE,
                                      universal_newlines=True).stdout
    except FileNotFoundError:
        raise ReportableException('Error: %s not found' % tool_path)
    except subprocess.TimeoutExpired:
        raise ReportableException('Error: %s took too long' % tool_path)
    except subprocess.CalledProcessError as e:
        raise ReportableException(e.stderr if e.stderr else 'Error: Failed to run %s' % tool_path)

    if min_version is not None:
        # check that the minimum version requirement is met
        rez = re.search(r'Version: (\d+(\.\d+)*)', str(help_message), re.MULTILINE)
        if rez is not None:
            tool_version = rez.group(1)
            if version.parse(tool_version) < version.parse(min_version):
                raise ReportableException("Error: Please use %s %s or higher." % (tool_name, min_version))
        else:
            raise ReportableException(textwrap.dedent("""
            Error: Could not find the version information for %s.
            Please use %s %s or higher.
            """ % (tool_name, tool_name, min_version)))


def validate_bcftools(tool_path: str | None = None, min_version: str | None = None):
    """
    Validates that bcftools is available and meets the minimum version requirement.

    :param tool_path: path to bcftools
    :param min_version: minimum required bcftools version
    :raises ReportableException if bcftools cannot be found or does not meet the version requirement
    """
    bcftools_path: str = 'bcftools'
    if tool_path:
        bcftools_path = tool_path
    elif os.environ.get('BCFTOOLS_PATH'):
        bcftools_path = os.environ['BCFTOOLS_PATH']
    min_version = min_version if min_version else common.MIN_BCFTOOLS_VERSION
    validate_tool('bcftools', bcftools_path, min_version)
    common.BCFTOOLS_PATH = bcftools_path


def validate_bgzip(tool_path: str | None = None, min_version: str | None = None):
    """
    Validates that bgzip is available and meets the minimum version requirement.

    :param tool_path: path to bgzip
    :param min_version: minimum required bgzip version
    :raises ReportableException: if bgzip cannot be found or does not meet the version requirement
    """
    bgzip_path = 'bgzip'
    if tool_path:
        bgzip_path = tool_path
    elif os.environ.get('BGZIP_PATH'):
        bgzip_path = os.environ['BGZIP_PATH']
    bgzip_version = min_version if min_version else common.MIN_BGZIP_VERSION
    validate_tool('bgzip', bgzip_path, bgzip_version)
    common.BGZIP_PATH = bgzip_path


def get_java_version(version_string: str) -> str | None:
    """
    Extracts the Java version from the output of `java -version`.
    Supports both standard Java version strings and Bioconda's Java version string (#230).
    """
    # group 1 is for standard java version string, group 2 is for Bioconda's java version string
    rez = re.search(r'version "(\d+[\d.]*).*?"|openjdk (\d+[\d.]*)', str(version_string), re.MULTILINE)
    if rez is not None:
        return rez.group(1) or rez.group(2)
    return None

def validate_java(min_version: str | None = None):
    java_path: str = 'java'
    if os.environ.get('JAVA_HOME'):
        java_path = str(Path(os.environ['JAVA_HOME'] + '/bin/java'))
    java_version = min_version if min_version else common.MIN_JAVA_VERSION

    try:
        rez = subprocess.run([java_path, '-version'], stdout=subprocess.PIPE, check=True, stderr=subprocess.PIPE,
                             universal_newlines=True)
        # temurin outputs the version on stderr
        version_message = rez.stderr or rez.stdout
    except FileNotFoundError:
        raise ReportableException('Error: %s not found' % java_path)
    except subprocess.TimeoutExpired:
        raise ReportableException('Error: %s took too long' % java_path)
    except subprocess.CalledProcessError as e:
        raise ReportableException(e.stderr if e.stderr else 'Error: Failed to run %s' % java_path)

    if java_version is not None:
        # check that the minimum version requirement is met
        tool_version = get_java_version(version_message)
        if tool_version is not None:
            if version.parse(tool_version) < version.parse(java_version):
                raise ReportableException("Error: Please use Java %s or higher." % java_version)
        else:
            raise ReportableException(textwrap.dedent("""
            Error: Could not find the version information for Java.
            Please use Java %s or higher.
            """ % min_version))
    common.JAVA_PATH = java_path


def validate_dir(directory: Path | str, create_if_not_exist: bool = False) -> Path:
    """
    Checks that the specified directory exists.

    :param directory: directory to check for
    :param create_if_not_exist: if True and the directory does not exist, create the directory, otherwise raise error
    :raises ReportableException: if it does not exist
    """
    if isinstance(directory, str):
        directory = Path(directory)
    if directory.exists():
        if not directory.is_dir():
            raise ReportableException('%s is not a directory' % str(directory))
    else:
        if create_if_not_exist:
            directory.mkdir(parents=True, exist_ok=True)
        else:
            raise ReportableException('%s does not exist' % str(directory))
    return directory

def validate_file(file: Path | str) -> Path:
    """
    Checks that the specified file exists.

    :raises ReportableException: if it does not exist
    """
    if isinstance(file, str):
        file = Path(file)
    if not file.is_file():
        if file.exists():
            raise ReportableException("Error: %s is not a file" % file)
        else:
            raise ReportableException("Error: File '%s' does not exist" % file)
    return file


def find_vcf_or_bcf_files(vcf_dir: Path, verbose: int = 0) -> list[Path]:
    """
    Finds all VCF/BCF files in the specified directory.
    File can be compressed (either .bgz or .gz extension for VCF, .bgzf for BCF).
    If the file exists in both BCF and VCF form, pick the BCF form.
    If the file exists in both compressed and uncompressed form, pick the compressed form.

    :raises ReportableException: if no VCF/BCF files can be found
    """
    if not vcf_dir.is_dir():
        raise ReportableException('%s is not a directory' % vcf_dir)
    if verbose:
        print('Looking for VCF/BCF files in', str(vcf_dir.resolve()))
    vcf_dict: dict[str, list[str]] = {}
    for f in vcf_dir.iterdir():
        if f.is_file():
            if is_vcf_or_bcf_file(f.name):
                vcf_basename = get_vcf_or_bcf_basename(f.name)
                if vcf_basename in vcf_dict:
                    vcf_dict[vcf_basename].append(f.name)
                else:
                    vcf_dict[vcf_basename] = [f.name]
    prepped: list[str] = []
    for basename in vcf_dict.keys():
        if basename.endswith('.preprocessed'):
            tmp_name = basename[0:len(basename) - 13]
            if tmp_name in vcf_dict:
                prepped.append(basename)
    for basename in prepped:
        if verbose:
            print('* Ignoring:', ', '.join(map(str, vcf_dict[basename])), '(will preprocess again)')
        del vcf_dict[basename]
    vcf_files: list[Path] = []
    for basename in vcf_dict.keys():
        if basename.startswith('pharmcat_positions'):
            if verbose:
                print('* Ignoring:', ', '.join(map(str, vcf_dict[basename])))
            continue
        if basename.endswith(_missing_pgx_var_suffix):
            if verbose:
                print('* Ignoring:', ', '.join(map(str, vcf_dict[basename])))
            continue
        vcfs: list[str] = vcf_dict[basename]
        if len(vcfs) == 1:
            vcf_files.append(vcf_dir / vcfs[0])
        elif (basename + '.bcf.bgzf') in vcfs:
            vcf_files.append(vcf_dir / (basename + '.bcf.bgzf'))
        elif (basename + '.bcf') in vcfs:
            vcf_files.append(vcf_dir / (basename + '.bcf'))
        elif (basename + '.vcf.bgz') in vcfs:
            vcf_files.append(vcf_dir / (basename + '.vcf.bgz'))
        elif (basename + '.vcf.gz') in vcfs:
            vcf_files.append(vcf_dir / (basename + '.vcf.gz'))
        elif (basename + '.vcf') in vcfs:
            vcf_files.append(vcf_dir / (basename + '.vcf'))
    if len(vcf_files) == 0:
        raise ReportableException('Error: no VCF files found')
    return vcf_files


def find_file(filename: str, dirs: list[Path]) -> Path | None:
    """
    Looks for the filename in specified directories.
    """
    file: Path | None = None
    for d in dirs:
        f = d / filename
        if f.is_file():
            file = f
            break
    return file


def is_vcf_or_bcf_file(file: Path | str):
    return re.search('\\.((vcf(\\.b?gz)?)|(bcf(\\.bgzf)?))$', str(file)) is not None

def is_bcf_file(file: Path | str):
    return re.search('\\.bcf(\\.bgzf)?$', str(file)) is not None


def is_gvcf_file(file: Path):
    # BCF files cannot implement gVCF format
    if is_bcf_file(file):
        return False
    return re.search('\\.(g|genomic)\\.vcf(\\.b?gz)?', str(file)) or _is_gvcf_file(file)


def _is_gvcf_file(file: Path) -> bool:
    """Check the file contents to see if it is a GVCF file. """
    if is_gz_file(file):
        with gzip.open(file, mode='rt', encoding='utf-8') as in_f:
            return _check_for_gvcf(in_f)
    else:
        with open(file, mode='r', encoding='utf-8') as in_f:
            return _check_for_gvcf(in_f)


def _check_for_gvcf(in_f) -> bool:
    for line in in_f:
        if line[0] == '#':
            # a gVCF block in the header is indicative of a gVCF file
            if re.search('^##GVCFBlock', line):
                return True
            # when there are no indicative gVCF header lines, continue to check the vcf content
            else:
                continue
        else:
            line = line.rstrip('\n')
            # vcf header fields: CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	Sample
            fields: list[str] = line.split('\t')

            # according to the vcf specs, the ALT column must
            # be an unspecified allele, <NON_REF> or <*> (recommended by the VCF specs)
            v_alt = fields[4]
            if v_alt == '<NON_REF>' or v_alt == '<*>' or v_alt == '.':  # check if ALT has an unspecified allele
                # find the END annotation in the INFO column
                end_in_info = re.search(r"[;|]?END=(\d+)", fields[7])
                if end_in_info:
                    # get the starting position
                    v_start: int = int(fields[1])
                    # identify the END genomic position
                    end_pos: int = int(end_in_info.group(1))
                    # calculate the length of the variant block indicated by the END annotation in the INFO column
                    end_block = end_pos - v_start
                    # check the block length
                    # do not complicate the test by calculating the variant length (|ALT - REF|)
                    # REF in a gVCF block only annotates the starting base pair, len(REF) = 1 and len(|ALT - REF|) = 1
                    # here we only need to know if any end block is greater than 1 base pair in size
                    if end_block > 1:  # long end block - cannot be annotated by the preprocessor, indicative of gVCF
                        return True
                    elif end_block == 1:  # END is possibly just a variant annotation
                        # when the gVCF block is only of 1 basepair long, it's equivalent to a homozygous reference SNP
                        # the preprocessor can annotate ALT based on PharmCAT position vcf
                        return False
                    else:  # when end_len < 1, it is unclear what END annotation stands for
                        return False
            else:
                continue
    return False


def get_vcf_or_bcf_basename(path: Path | str) -> str:
    """
    Gets the base filename of a VCF or BCF file (can be compressed).

    :raises InappropriateVCFSuffix: if the file does not have the expected file extension
    """
    if not isinstance(path, Path):
        path = Path(path)
    match = re.search('^(.+?)((\\.pgx_regions)|(\\.normalized))*\\.((bcf(\\.bgzf)?)|(vcf(\\.b?gz)?))$', path.name)
    if not match:
        raise InappropriateVCFSuffix(path)
    return match.group(1)


def validate_samples(samples: list[str]):
    if any(',' in sample_name for sample_name in samples):
        raise ReportableException("Error: Please remove comma ',' from sample names "
                                  "(commas violate bcftools sample name convention).")


def parse_samples(sample_string: str) -> list[str]:
    samples: list[str] = []
    for sample in sample_string.split(','):
        samples.append(sample.strip())
    return samples


def read_sample_file(sample_file: Path, verbose: int = 0) -> list[str]:
    if verbose:
        print('Reading samples from', sample_file, '...')
    samples: list[str] = []
    with open(sample_file, 'r') as file:
        for line in file:
            line = line.strip()
            if line and not line.startswith("#"):
                samples.append(line)
    if len(samples) == 0:
        print(Fore.RED + "Warning: No samples found. Will use all samples listed in VCF." +
              Style.RESET_ALL)
    else:
        validate_samples(samples)
    return samples


def read_vcf_samples(vcf_file: Path, verbose: int = 0) -> list[str]:
    """
    Get a list of samples from the input VCF.

    "bcftools query <options> <input_vcf>".
    "-l" list sample names and exit.
    For bcftools common options, see running_bcftools().
    Samples are delimited by '\n' and the last line ends as 'last_sample_ID\n\n'.
    """

    if verbose:
        print('Reading samples from', vcf_file, '...')
    output = subprocess.check_output([common.BCFTOOLS_PATH, 'query', '-l', str(vcf_file)], universal_newlines=True)
    vcf_sample_list: list[str] = output.split('\n')[:-1]  # remove the black line at the end
    if len(vcf_sample_list) == 0:
        raise ReportableException('Error: No samples found in VCF.')
    validate_samples(vcf_sample_list)
    return vcf_sample_list


def is_gz_file(file: Path):
    """
    Checks whether a file is bgzip compressed.
    """
    with open(file, 'rb') as test_f:
        return test_f.read(2) == b'\x1f\x8b'


def bgzip_file(file: Path, verbose: int = 0):
    """
    bgzip the specified file.
    Will overwrite the existing .gz/.bgz file.
    """
    if verbose:
        print('  * Bgzipping', file)
    run([common.BGZIP_PATH, '-f', str(file)])
    # make sure it worked
    gz_path: Path = Path(str(file) + '.gz')
    if not gz_path.exists():
        raise ReportableException('Cannot find (b)gzipped file %s' % gz_path)
    # rename the file to use .bgz extension
    bgz_path: Path = gz_path.with_suffix('.bgz')
    # must delete existing because won't overwrite on Windows
    bgz_path.unlink(missing_ok=True)
    # use shutil.move instead of rename to deal with cross-device issues
    shutil.move(gz_path, bgz_path)
    return bgz_path


def bgzip_vcf(file: Path, verbose: int = 0) -> Path:
    """
    Make sure the file is bgzipped.
    If not, this will overwrite any existing .gz/.bgz file and delete any pre-existing .bgz indices.
    """
    if is_gz_file(file):
        return file
    file = bgzip_file(file, verbose)
    delete_index(file, '.tbi', verbose=verbose)
    delete_index(file, '.csi', verbose=verbose)
    return file


def delete_index(vcf_file: Path, suffix: str, verbose: int = 0):
    index = Path(str(vcf_file) + suffix)
    if index.exists():
        if index.is_file():
            if verbose >= 2:
                print('  * Removing pre-existing %s index' % suffix)
            index.unlink()
        else:
            raise ReportableException('Error: Cannot delete obsolete index.  %s is not a file' % index)


def find_index_file(vcf_file: Path) -> Path | None:
    csi_file = Path(str(vcf_file) + '.csi')
    if csi_file.is_file():
        return csi_file
    tbi_file = Path(str(vcf_file) + '.tbi')
    if tbi_file.is_file():
        return tbi_file
    return None


def index_vcf(vcf_file: Path, verbose: int = 0) -> Path:
    """
    Index the input vcf using bcftools, and the output index file will be written to the working directory.
    """
    if verbose >= 2:
        print('  * Generating index for %s' % vcf_file)
    run([common.BCFTOOLS_PATH, 'index', '-f', str(vcf_file)])
    csi_file = Path(str(vcf_file) + '.csi')
    if not csi_file.exists():
        raise ReportableException('Cannot find indexed .csi file %s' % csi_file)
    return csi_file


def delete_vcf_and_index(vcf_file: Path, verbose: int = 0):
    """Delete compressed vcf as well as the index file."""
    if vcf_file.is_file():
        vcf_file.unlink()
    delete_index(vcf_file, '.csi', verbose)


def download_from_url(url: str, download_dir: Path, force_update: bool = False, verbose: int = 0):
    """Download from a URL."""

    remote_basename = os.path.basename(urllib.parse.urlparse(url).path)
    if remote_basename:
        dl_file = download_dir / remote_basename
        if dl_file.exists():
            if force_update:
                dl_file.unlink()
            else:
                return dl_file

        if verbose:
            print('  Downloading from "%s"\n\tto "%s"' % (url, dl_file))
        with urllib.request.urlopen(url) as response:
            with open(dl_file, 'wb') as out_file:
                # noinspection PyTypeChecker
                shutil.copyfileobj(response, out_file)
        return dl_file
    else:
        raise InvalidURL(url)


def download_pharmcat_accessory_files(download_dir: Path | str, force_update: bool = False, verbose: int = 0) -> Path:
    if not isinstance(download_dir, Path):
        download_dir = Path(download_dir)
    pos_file = download_dir / common.PHARMCAT_POSITIONS_FILENAME
    if pos_file.exists() and not force_update:
        return pos_file

    url = 'https://github.com/PharmGKB/PharmCAT/releases/download/v%s/pharmcat_positions_%s.vcf.bgz' %\
          (common.PHARMCAT_VERSION, common.PHARMCAT_VERSION)
    try:
        dl_file = download_from_url(url, download_dir, force_update, verbose)
        # use shutil.move instead of rename to deal with cross-device issues
        shutil.move(dl_file, pos_file)
        index_vcf(pos_file)
        return pos_file
    except HTTPError as e:
        if e.status == 404:
            raise ReportableException('Cannot find pharmcat_positions file for v%s' % common.PHARMCAT_VERSION)
        raise e


def download_reference_fasta_and_index(download_dir: Path | str, force_update: bool = False,
                                       verbose: int = 0):
    """Download the human reference genome sequence GRCh38/hg38."""
    if not isinstance(download_dir, Path):
        download_dir = Path(download_dir)
    ref_file = download_dir / common.REFERENCE_FASTA_FILENAME
    if ref_file.exists() and not force_update:
        return ref_file

    tar_file = download_from_url('https://zenodo.org/record/7288118/files/GRCh38_reference_fasta.tar',
                                 download_dir, force_update, verbose)
    with tarfile.open(tar_file, 'r') as tar:
        tar.extractall(path=download_dir, filter='data')
    os.remove(tar_file)

    return ref_file


def download_pharmcat_jar(download_dir: Path | str, force_update: bool = False, verbose: int = 0):
    if not isinstance(download_dir, Path):
        download_dir = Path(download_dir)
    jar_file = download_dir / common.PHARMCAT_JAR_FILENAME
    if jar_file.exists() and not force_update:
        return jar_file

    url = 'https://github.com/PharmGKB/PharmCAT/releases/download/v%s/pharmcat-%s-all.jar' % \
          (common.PHARMCAT_VERSION, common.PHARMCAT_VERSION)
    try:
        dl_file = download_from_url(url, download_dir, force_update, verbose)
        # use shutil.move instead of rename to deal with cross-device issues
        shutil.move(dl_file, jar_file)
        return jar_file
    except HTTPError as e:
        if e.status == 404:
            raise ReportableException('Cannot find pharmcat jar file for v%s' % common.PHARMCAT_VERSION)
        raise e


def prep_pharmcat_positions(pharmcat_positions_vcf: Path | None = None,
                            reference_genome_fasta: Path | None = None,
                            force_update=False,
                            update_chr_rename_file: bool = False, verbose: int = 0):
    """
    Makes sure core PharmCAT data files are in specified locations.
    If not, will attempt to download if possible.
    This is also responsible for generating the uniallelic_positions file and the pharmcat_regions file.
    """
    if pharmcat_positions_vcf is None:
        # assume it's in the current working directory
        pharmcat_positions_vcf = Path('pharmcat_positions.vcf.bgz')
    if not pharmcat_positions_vcf.is_file():
        raise ReportableException('Cannot find %s' % pharmcat_positions_vcf)

    if reference_genome_fasta is None:
        # assume it's in the current working directory
        reference_genome_fasta = Path(common.REFERENCE_FASTA_FILENAME)
    if not reference_genome_fasta.is_file():
        download_reference_fasta_and_index(pharmcat_positions_vcf.resolve().parent, verbose=verbose)

    csi_file = Path(str(pharmcat_positions_vcf) + '.csi')
    if not csi_file.is_file():
        index_vcf(pharmcat_positions_vcf, verbose)

    uniallelic_positions_vcf: Path = find_uniallelic_file(pharmcat_positions_vcf, must_exist=False)
    if not uniallelic_positions_vcf.is_file() or force_update:
        create_uniallelic_vcf(uniallelic_positions_vcf, pharmcat_positions_vcf, reference_genome_fasta)

    regions_file: Path = find_regions_file(pharmcat_positions_vcf, must_exist=False)
    if not regions_file.is_file() or force_update:
        create_regions_file(regions_file, pharmcat_positions_vcf, verbose)

    # create chromosome mapping file
    if not common.CHR_RENAME_FILE.is_file() or update_chr_rename_file:
        if verbose:
            print('* Preparing chromosome rename file')
        with open(common.CHR_RENAME_FILE, 'w+') as f:
            for key in _chr_invalid_dict:
                f.write(key + "\t" + _chr_invalid_dict[key] + "\n")


def create_uniallelic_vcf(uniallelic_positions_vcf: Path, pharmcat_positions_vcf: Path, reference_genome_fasta: Path,
                          verbose: int = 0):
    if verbose:
        print('* Preparing uniallelic PharmCAT positions VCF')
    # convert PharmCAT PGx variants to the uniallelic format needed for extracting exact PGx positions
    # and generating an accurate missing report
    bcftools_command = [common.BCFTOOLS_PATH, 'norm', '--no-version', '-m-', '-c', 'ws', '-f',
                        str(reference_genome_fasta), '-Ob', '--write-index', '-o', str(uniallelic_positions_vcf),
                        str(pharmcat_positions_vcf)]
    run(bcftools_command)


def create_regions_file(regions_file: Path, pharmcat_positions_vcf: Path, verbose: int = 0):
    if verbose:
        print('* Preparing PharmCAT regions file')
    entries = {}
    with gzip.open(pharmcat_positions_vcf, mode='rt', encoding='utf-8') as in_f:
        for line in in_f:
            if line[0] != '#':
                fields = line.rstrip().split()
                pos = int(fields[1])
                px = fields[7]
                if px in entries:
                    if entries[px]['start'] > pos:
                        entries[px]['start'] = pos
                    elif entries[px]['end'] < pos:
                        entries[px]['end'] = pos
                else:
                    entries[px] = {'chr': fields[0], 'start': pos, 'end': pos}
    with open(regions_file, 'w+') as f:
        # no need to sort - keys are preserved in insertion order
        for px in entries:
            data = entries[px]
            entries[px]['start'] = entries[px]['start'] - 200
            entries[px]['end'] = entries[px]['end'] + 200
            f.write(data['chr'] + "\t" + str(data['start'] - 200) + "\t" + str(data['end'] + 200) + "\t" + px + "\n")


def _is_valid_chr(vcf_file: Path) -> bool:
    """
    Quick check to see if the CHROM column uses our expected chr format.
    """
    if is_bcf_file(vcf_file):
        # if BCF, use bcftools head and check contig header - ONLY CHECKING THE FIRST CONTIG HEADER!
        bcftools_command = [common.BCFTOOLS_PATH, 'head', str(vcf_file)]
        headers = run(bcftools_command).stdout
        for line in headers.splitlines():
            ##contig=<ID=chr1,assembly=hg38,species="Homo sapiens">
            got_chr = re.search('##contig=<ID=(.+?)(,.+)?>$', line)
            if got_chr is not None:
                if got_chr.group(1) in _chr_lengths:
                    return True
                elif got_chr.group(1) in _chr_invalid_dict:
                    return False
                else:
                    raise ReportableException('The CHROM column does not conform with either "chr##" or "##" format.')
        raise ReportableException('Cannot find contig header in BCF file.')

    # if VCF, ONLY CHECKING THE FIRST NON-COMMENT LINE!
    with gzip.open(vcf_file, mode='rt', encoding='utf-8') as in_f:
        for line in in_f:
            if line[0] != '#':
                fields = line.rstrip().split()
                if fields[0] in _chr_lengths:
                    return True
                elif fields[0] in _chr_invalid_dict:
                    return False
                else:
                    raise ReportableException('The CHROM column does not conform with either "chr##" or "##" format.')
    return True


def extract_pgx_regions(vcf_files: list[Path], samples: list[str],
                        output_dir: Path, output_basename: str,
                        regions_to_retain,
                        concurrent_mode: bool = False, max_processes: int = 1,
                        verbose: int = 0) -> Path:
    """
    Extracts PGx regions from input VCF file(s) into a single VCF file and rename chromosomes to match PharmCAT
    expectations.

    :return: compressed VCF file that only contains positions of interest
    """

    with tempfile.TemporaryDirectory() as td:
        tmp_dir: Path = Path(td)
        # generate sample list
        tmp_sample_file: Path = tmp_dir / 'samples.txt'
        with open(tmp_sample_file, 'w+') as w:
            for sample in samples:
                w.write('%s\n' % sample)

        pgx_region_vcf_file: Path = output_dir / (output_basename + '.pgx_regions.bcf.bgzf')
        if len(vcf_files) == 1:
            # this should create pgx_region_vcf_file
            _extract_pgx_regions(vcf_files[0], tmp_sample_file, output_dir, output_basename, regions_to_retain, verbose)
        else:
            # generate files to be concatenated
            tmp_files: list[Path] = []
            if concurrent_mode:
                with concurrent.futures.ProcessPoolExecutor(
                        max_workers=check_max_processes(max_processes, validate=False)) as e:
                    futures = []
                    for vcf_file in vcf_files:
                        futures.append(e.submit(_extract_pgx_regions, vcf_file, tmp_sample_file, output_dir,
                                                get_vcf_or_bcf_basename(vcf_file), regions_to_retain, verbose))
                    concurrent.futures.wait(futures, return_when=ALL_COMPLETED)
                    for future in futures:
                        tmp_files.append(future.result())
            else:
                for vcf_file in vcf_files:
                    tmp_files.append(_extract_pgx_regions(vcf_file, tmp_sample_file, output_dir,
                                                          get_vcf_or_bcf_basename(vcf_file), regions_to_retain, verbose))
            # write file names to txt file for bcftools
            tmp_file_list = tmp_dir / 'regions.txt'
            with open(tmp_file_list, 'w+') as w:
                for tf in tmp_files:
                    w.write(str(tf) + "\n")

            # concatenate vcfs
            if verbose:
                print('Concatenating PGx VCFs')
            bcftools_command = [common.BCFTOOLS_PATH, 'concat', '--no-version', '-a', '-f', str(tmp_file_list), '-Ob',
                                '--write-index', '-o', str(pgx_region_vcf_file)]
            run(bcftools_command)

        return pgx_region_vcf_file


def _extract_pgx_regions(vcf_file: Path, sample_file: Path, output_dir: Path, output_basename: str | None,
                         pgx_regions, verbose: int = 0) -> Path:
    """
    Does the actual work to extract PGx regions from input VCF file(s) into a single VCF file and
    rename chromosomes to match PharmCAT expectations.

    "bcftools annotate <options> <vcf_file>".
    "--rename-chrs" renames chromosomes according to the map in chr_rename_map.tsv.
    """
    if output_basename is None:
        output_basename = get_vcf_or_bcf_basename(vcf_file)

    print('Processing %s...' % vcf_file)
    # make sure vcf is bgzipped and indexed
    bgz_file = bgzip_vcf(vcf_file, verbose)
    idx_file = find_index_file(bgz_file)
    if idx_file is None:
        try:
            index_vcf(bgz_file, verbose)
        except ReportableException as e:
            if e.msg.startswith('[E::hts_idx_push] Unsorted positions on sequence'):
                print(Fore.RED +
                      '  * WARNING: Input VCF is not sorted by position!')
                print('             This is usually an indication of an underlying problem.' +
                      Style.RESET_ALL)
                if verbose:
                    print('  * Presorting %s' % bgz_file)
                sorted_bgzf: Path = bgz_file.parent / (output_basename + '.presort.bcf.bgzf')
                try:
                    run([common.BCFTOOLS_PATH, 'sort', '-Ob', '--write-index', '-o', str(sorted_bgzf), str(bgz_file)])
                    bgz_file = sorted_bgzf
                except ReportableException as e:
                    raise ReportableException('bcftools cannot process the input VCF file:\n' + str(e))
            else:
                raise

    # validate chromosome formats
    if _is_valid_chr(bgz_file):
        # format the pgx regions to be extracted
        pgx_regions = ",".join(pgx_regions.apply(lambda row: ':'.join(row.values.astype(str)), axis=1))
    else:
        # format pgx regions
        pgx_regions = ",".join(pgx_regions.apply(lambda row: ':'.join(row.values.astype(str)), axis=1)
                               .replace({'chr': ''}, regex=True))

    # extract pgx regions and modify chromosome names if necessary
    if verbose:
        print('  * Extracting PGx regions and normalizing chromosome names')
    pgx_regions_vcf = output_dir / (output_basename + '.pgx_regions.bcf.bgzf')
    run([common.BCFTOOLS_PATH, 'annotate', '--no-version', '-S', str(sample_file),
         '--rename-chrs', str(common.CHR_RENAME_FILE), '-r', pgx_regions, '-i', 'ALT="."', '-k',
         '-Ob', '--write-index', '-o', str(pgx_regions_vcf), str(bgz_file)])
    return pgx_regions_vcf


def normalize_vcf(reference_genome: Path, vcf_file: Path, output_dir: Path, output_basename: str | None,
                  verbose: int = 0):
    """
    Normalize the input VCF against the human reference genome sequence GRCh38/hg38.

    "bcftools norm <options> <vcf_file>". For bcftools common options, see running_bcftools().
    "-m +|-" joins bi-allelic sites into multi-allelic records (+)
        and converts multi-allelic records into uniallelic format (-).
    "-f <reference_genome_fasta>" reference sequence. Supplying this option turns on left-alignment and normalization.
    "-c ws" when incorrect or missing REF allele is encountered, warn (w) and set/fix(s) bad sites.  's' will swap
    alleles and update GT and AC counts. Importantly, 's' will NOT fix strand issues in a VCF.
    """
    if output_basename is None:
        output_basename = get_vcf_or_bcf_basename(vcf_file)
    normalized_vcf = output_dir / (output_basename + '.normalized.vcf.bgz')
    bcftools_command = [common.BCFTOOLS_PATH, 'norm', '--no-version', '-m-', '-c', 'ws',
                        '-Oz', '--write-index', '-o', str(normalized_vcf),
                        '-f', str(reference_genome), str(vcf_file)]
    if verbose:
        print('  * Normalizing VCF')
    run(bcftools_command)
    return normalized_vcf


def _get_phased_samples(fields: list[str]) -> bytes:
    """
    Determines whether each sample's genotype in a record is phased (1) or not (0).
    """
    genotypes = fields[9:] if fields[8] == 'GT' else [x.split(':', 1)[0] for x in fields[9:]]
    return bytes('|' in x for x in genotypes)


def _get_haploid_samples(fields: list[str]) -> bytes:
    """
    Determines whether each sample's genotype in a record is haploid (1) or not (0).
    """
    return bytes(_is_haploid(x.split(':', 1)[0]) for x in fields[9:])


def _keep_first_ploidy(pos_haploid: dict, chr_pos: tuple[str, str], fields: list[str]):
    """
    Keeps whether each sample's genotype is haploid in the record that "bcftools sort" puts first of the records for a
    position: it sorts the records for a position by REF and then ALT.
    """
    alleles = (fields[3].upper(), fields[4].upper())
    known = pos_haploid.get(chr_pos)
    if known is None or alleles < known[0]:
        pos_haploid[chr_pos] = (alleles, _get_haploid_samples(fields))


def _is_homozygous_ref(gt_field) -> bool | None:
    """
    Determines if all calls are homozygous reference.
    Returns False if any sample is not '1', '1/1', or '1|1',
    None if gt_field is empty, True otherwise.
    """
    if not gt_field:
        return None
    for x in gt_field:
        if x in ['1', '1/1', '1|1']:
            return False
    return True


def _is_haploid(gt_field) -> bool:
    """
    Determine whether the genotypes are haploid or diploid
    :param gt_field: genotype field of a sample
    :return:
    """
    if '/' in gt_field:
        return False
    elif '|' in gt_field:
        return False
    else:
        return True


def _is_repeated_record(input_records: dict, fields: list[str]) -> bool:
    """
    Checks if a record with the same position, REF and ALT has been seen before.  If so, its genotypes are kept in
    input_records for _merge_repeated_records.

    :param input_records: input_records[(chromosome, position, REF, ALT)] = [genotypes of each repeat, ...]
    """
    key = (fields[0], fields[1], fields[3], fields[4])
    if key not in input_records:
        input_records[key] = []
        return False
    input_records[key].append(fields[9:] if fields[8] == 'GT' else [x.split(':', 1)[0] for x in fields[9:]])
    return True


def _merge_repeated_records(vcf_file: Path, repeats: dict) -> dict:
    """
    Merges the genotypes of the records that are given more than once into the first of them, which is the only one
    in the VCF file: a sample that is missing in it gets the genotype of the first repeat in which it is called.

    A sample with a genotype in a repeat that is not the same cannot be merged.  Genotypes are the same if they have
    the same alleles; if both are phased, they must also be in the same order.

    :param vcf_file: the (uncompressed) VCF file, which is updated
    :param repeats: repeats[(chromosome, position, REF, ALT)] = [genotypes of each repeat, ...]
    :return: differing[(chromosome, position)][sample index][(REF, ALT)] = the most copies of ALT in any of the records
    """
    differing = {}
    merged_file = vcf_file.with_name(vcf_file.name + '.merged')
    with open(vcf_file) as in_f, open(merged_file, 'w') as out_f:
        for line in in_f:
            if line[0] != '#':
                key = line.split('\t', 5)
                key = (key[0], key[1], key[3], key[4])
                if key in repeats:
                    fields = line.rstrip('\n').split('\t')
                    samples = set()
                    for genotypes in repeats[key]:
                        for i, repeat in enumerate(genotypes):
                            sample_fields = fields[9 + i].split(':')
                            if repeat == sample_fields[0]:
                                continue
                            gt = re.split('[/|]', sample_fields[0])
                            repeat_gt = re.split('[/|]', repeat)
                            if all(a == '.' for a in repeat_gt):
                                continue
                            if all(a == '.' for a in gt):
                                sample_fields[0] = repeat
                                fields[9 + i] = ':'.join(sample_fields)
                            elif sorted(gt) != sorted(repeat_gt) or ('|' in sample_fields[0] and '|' in repeat):
                                samples.add(i)
                                alt_copies = differing.setdefault(key[0:2], {}).setdefault(i, {})
                                alt_copies[key[2:4]] = max(alt_copies.get(key[2:4], 0),
                                                         sum(a not in ('0', '.') for a in gt),
                                                         sum(a not in ('0', '.') for a in repeat_gt))
                    print(Fore.RED +
                          '  * WARNING: "%s:%s REF=%s ALT=%s" is given %d times.  %s'
                          % (key + (len(repeats[key]) + 1,
                                    'They have the same genotypes and are used as one.' if not samples else
                                    '%d sample%s do%s not have the same genotype in each of them, and PharmCAT will '
                                    'not call the gene for %s.'
                                    % (len(samples), '' if len(samples) == 1 else 's',
                                       'es' if len(samples) == 1 else '', 'it' if len(samples) == 1 else 'them'))) +
                          Style.RESET_ALL)
                    line = '\t'.join(fields) + '\n'
            out_f.write(line)
    shutil.move(merged_file, vcf_file)
    return differing


# how a sample's genotype in a record is phased; these are bit flags so that records can be combined
_NOT_PHASEABLE = 0  # a single allele
_PHASED = 1
_UNPHASED = 2
_PHASED_MISSING = 4
_UNPHASED_MISSING = 8
# maps a combination of the flags above to whether it has both a phased and an unphased genotype
_IS_MIXED_PHASING = bytes(1 if x & (_PHASED | _PHASED_MISSING) and x & (_UNPHASED | _UNPHASED_MISSING) else 0
                          for x in range(256))
# for the smallest number of alleles of a sample's called genotypes: a missing genotype (0) does not count
_MISSING_TO_MAX = bytes([255]) + bytes(range(1, 256))


def _check_split_records(vcf_file: Path, positions: set[tuple[str, str]], differing: dict) -> tuple[dict, dict, dict]:
    """
    Check the samples at positions with more than one record for what goes wrong when "bcftools norm -m+" joins the
    records.

    Conflicts: a sample with more ALT alleles across the records than it has alleles (e.g. "1/1" for one ALT and "0/1"
    for another); bcftools drops the ALT alleles there is no room for.  Also a sample whose called genotypes do not
    have the same number of alleles (e.g. "0" for one ALT and "0/1" for another), and a sample that does not have the
    same genotype in a record that is given more than once (see _merge_repeated_records).

    Ploidy: a sample with a missing genotype that does not have as many alleles as its called genotypes (e.g. "./."
    for one ALT and "1" for another).  bcftools goes by the first record.  Instead, a missing genotype has no say: the
    sample has as many alleles as its called genotypes.

    Phasing: a sample that is phased in one record and unphased in another.  bcftools goes by the first record.
    Instead, the sample is only phased if it is phased in every record in which it has an ALT allele (or, if it has
    none, in every record in which it has a called allele).

    :param vcf_file: the (uncompressed) VCF file with a record per ALT allele
    :param positions: the (chromosome, position) of the positions to check
    :param differing: differing from _merge_repeated_records
    :return: conflicts[(chromosome, position)][sample index] = (number of alleles, [((REF, ALT), number of copies), ...]),
        phasing[(chromosome, position)][sample index] = whether the sample is phased and
        ploidy[(chromosome, position)][sample index] = number of alleles
    """
    samples: list[str] = []
    # records[(chromosome, position)] = [((REF, ALT), number of copies each sample has, how each sample is phased,
    # number of alleles each sample has, the same but 0 if the genotype is missing), ...]
    records: dict[tuple[str, str], list[tuple[str, bytes, bytes, bytes, bytes]]] = {}
    # (number of ALT alleles, number of alleles, how it is phased, whether it is missing) of a sample's genotype;
    # there are only a few different genotypes
    gt_info: dict[str, tuple[int, int, int, bool]] = {}
    with open(vcf_file) as in_f:
        for line in in_f:
            if line[0] == '#':
                if line.startswith('#CHROM'):
                    samples = line.rstrip('\n').split('\t')[9:]
                continue
            chr_pos = tuple(line.split('\t', 2)[0:2])
            if chr_pos not in positions:
                continue
            fields = line.rstrip('\n').split('\t')
            pos_records = records.setdefault(chr_pos, [])
            # the same REF and ALT again is a duplicate record, which is not something to combine
            if any(r[0] == (fields[3], fields[4]) for r in pos_records):
                continue
            genotypes = fields[9:] if fields[8] == 'GT' else [x.split(':', 1)[0] for x in fields[9:]]
            for x in set(genotypes):
                if x not in gt_info:
                    gt = re.split('[/|]', x)
                    if len(gt) == 1:
                        phase = _NOT_PHASEABLE
                    elif all(a == '.' for a in gt):
                        phase = _UNPHASED_MISSING if '/' in x else _PHASED_MISSING
                    else:
                        phase = _UNPHASED if '/' in x else _PHASED
                    gt_info[x] = (sum(a not in ('0', '.') for a in gt), len(gt), phase, all(a == '.' for a in gt))
            pos_records.append(((fields[3], fields[4]), bytes(gt_info[x][0] for x in genotypes),
                                bytes(gt_info[x][2] for x in genotypes),
                                bytes(gt_info[x][1] for x in genotypes),
                                bytes(0 if gt_info[x][3] else gt_info[x][1] for x in genotypes)))

    conflicts = {}
    phasing = {}
    ploidy = {}
    for chr_pos, pos_records in records.items():
        if len(pos_records) < 2 and chr_pos not in differing:
            continue
        totals = list(map(sum, zip(*[r[1] for r in pos_records])))
        # the most and the fewest alleles of each sample's genotypes, and of its called genotypes
        most = bytes(map(max, zip(*[r[3] for r in pos_records])))
        fewest = bytes(map(min, zip(*[r[3] for r in pos_records])))
        most_called = bytes(map(max, zip(*[r[4] for r in pos_records])))
        fewest_called = bytes(map(min, zip(*[r[4].translate(_MISSING_TO_MAX) for r in pos_records])))
        # a sample that is missing in every record has as many alleles as in the first one
        num_alleles = [m or n for m, n in zip(most_called, pos_records[0][3])]
        pos_conflicts = {}
        for reason, indexes in [
            ('there are more ALT alleles than the sample has alleles.  All of them will be kept, and PharmCAT will '
             'not call the gene.',
             [i for i, (total, n) in enumerate(zip(totals, num_alleles))
              if total > n and most_called[i] in (0, fewest_called[i])]),
            ('the sample does not have the same number of alleles in each of them.  PharmCAT will not call the gene '
             'if the sample has an ALT allele, and will take the position as missing if it has none.',
             [i for i, (m, f) in enumerate(zip(most_called, fewest_called)) if m and m != f]),
        ]:
            if indexes:
                pos_conflicts.update((i, (num_alleles[i], [(r[0], r[1][i]) for r in pos_records if r[1][i]]))
                                     for i in indexes)
                conflict_samples = [samples[i] for i in indexes]
                print(Fore.RED +
                      '  * WARNING: the records at %s:%s cannot be combined for %d sample%s (%s%s): %s'
                      % (chr_pos[0], chr_pos[1], len(conflict_samples), '' if len(conflict_samples) == 1 else 's',
                         ', '.join(conflict_samples[0:5]), ', ...' if len(conflict_samples) > 5 else '', reason) +
                      Style.RESET_ALL)
        for i, most_alt_copies in differing.get(chr_pos, {}).items():
            alt_copies = {r[0]: r[1][i] for r in pos_records}
            alt_copies.update((alt, max(n, alt_copies.get(alt, 0))) for alt, n in most_alt_copies.items())
            pos_conflicts[i] = (num_alleles[i], [(alt, n) for alt, n in alt_copies.items() if n])
        if pos_conflicts:
            conflicts[chr_pos] = pos_conflicts

        # a missing genotype with another number of alleles than the called genotypes
        uneven = [i for i, (n, m, f) in enumerate(zip(most_called, most, fewest))
                  if n and (m != n or f != n) and i not in pos_conflicts]
        if uneven:
            ploidy[chr_pos] = {i: most_called[i] for i in uneven}

        # combine how each sample is phased in each record, to find the samples that are both phased and unphased
        combined = 0
        for r in pos_records:
            combined |= int.from_bytes(r[2], 'big')
        mixed = combined.to_bytes(len(pos_records[0][2]), 'big').translate(_IS_MIXED_PHASING)
        if 1 in mixed or uneven:
            pos_phasing = {}
            # bcftools also goes by the first record for a sample that has a single allele in it
            for i in sorted({i for i, x in enumerate(mixed) if x and i not in pos_conflicts}.union(uneven)):
                has_say = [r[2][i] for r in pos_records if r[1][i] and r[2][i] in (_PHASED, _UNPHASED)] or \
                          [r[2][i] for r in pos_records if r[2][i] in (_PHASED, _UNPHASED)]
                if has_say:
                    pos_phasing[i] = all(x == _PHASED for x in has_say)
            if pos_phasing:
                phasing[chr_pos] = pos_phasing
    return conflicts, phasing, ploidy


def _fix_joined_genotypes(vcf_file: Path, conflicts: dict, phasing: dict, ploidy: dict,
                          repeated: set[tuple[str, str]], output_file: Path) -> Path:
    """
    Fix the genotypes that "bcftools norm -m+" does not join as needed (see _check_split_records).

    Conflicts: the genotype is replaced with every ALT allele in the input (e.g. "1/1/2"), because the joined genotype
    has dropped some of them.  PharmCAT does not call a gene that has a genotype with more than two alleles, so the
    genotype is filled up to that with missing alleles if need be (e.g. "1/2/." for a haploid sample).  A sample
    without an ALT allele gets "0/./.", which PharmCAT takes as a missing position.

    Ploidy: missing alleles are removed from or added to the genotype.

    Phasing: the genotype is made phased or unphased.

    A record for a position that has a record that is given more than once gets the PCATxDUPLICATE filter.

    :param vcf_file: the VCF file with joined records, bgzipped or not
    :param conflicts: conflicts from _check_split_records
    :param phasing: phasing from _check_split_records
    :param ploidy: ploidy from _check_split_records
    :param repeated: the (chromosome, position) of the positions with a record that is given more than once
    :param output_file: the (uncompressed) VCF file to write to
    :return: the bgzipped output file
    """
    with (gzip.open(vcf_file, mode='rt', encoding='utf-8') if is_gz_file(vcf_file) else open(vcf_file)) as in_f, \
            open(output_file, 'w') as out_f:
        for line in in_f:
            if line[0] != '#':
                chr_pos = tuple(line.split('\t', 2)[0:2])
                pos_conflicts = conflicts.get(chr_pos)
                pos_phasing = phasing.get(chr_pos)
                pos_ploidy = ploidy.get(chr_pos)
                if pos_conflicts or pos_phasing or pos_ploidy or chr_pos in repeated:
                    fields = line.rstrip('\n').split('\t')
                    if pos_ploidy:
                        for i, num_alleles in pos_ploidy.items():
                            sample_fields = fields[9 + i].split(':')
                            alleles = re.split('[/|]', sample_fields[0])
                            while len(alleles) > num_alleles and '.' in alleles:
                                alleles.remove('.')
                            alleles += ['.'] * (num_alleles - len(alleles))
                            sample_fields[0] = ('|' if '|' in sample_fields[0] else '/').join(alleles)
                            fields[9 + i] = ':'.join(sample_fields)
                    if pos_phasing:
                        for i, is_phased in pos_phasing.items():
                            sample_fields = fields[9 + i].split(':')
                            sample_fields[0] = sample_fields[0].replace('/', '|') if is_phased \
                                else sample_fields[0].replace('|', '/')
                            fields[9 + i] = ':'.join(sample_fields)
                    if pos_conflicts:
                        alts = fields[4].split(',')
                        # tells PharmCAT where the genotypes with more than two alleles come from
                        if fields[6] in ('.', 'PASS'):
                            fields[6] = 'PCATxCONFLICT'
                        elif 'PCATxCONFLICT' not in fields[6].split(';'):
                            fields[6] += ';PCATxCONFLICT'
                        for i, (num_alleles, alt_copies) in pos_conflicts.items():
                            # SNPs and INDELs are not joined, so a record may only have some of the ALT alleles;
                            # the joined record has the longest REF, and what it adds to a REF is added to its ALT
                            joined_alts = [(alt + fields[3][len(ref):], copies) for (ref, alt), copies in alt_copies
                                           if fields[3].startswith(ref)]
                            alleles = [str(alts.index(alt) + 1) for alt, copies in joined_alts if alt in alts
                                       for _ in range(copies)] if alt_copies else ['0']
                            if alleles:
                                # PharmCAT only refuses a genotype with more than two alleles
                                alleles += ['.'] * (max(num_alleles, 2) + 1 - len(alleles))
                                sample_fields = fields[9 + i].split(':')
                                sample_fields[0] = '/'.join(alleles)
                                fields[9 + i] = ':'.join(sample_fields)
                    if chr_pos in repeated:
                        if fields[6] in ('.', 'PASS'):
                            fields[6] = 'PCATxDUPLICATE'
                        elif 'PCATxDUPLICATE' not in fields[6].split(';'):
                            fields[6] += ';PCATxDUPLICATE'
                    line = '\t'.join(fields) + '\n'
            out_f.write(line)
    return bgzip_vcf(output_file)


def _get_chrx_haploid_samples(vcf_file: Path, n_sample: int) -> list[bool]:
    """
    Determine which samples have a single copy of chrX.

    A sample is haploid if every chrX genotype it has is haploid (e.g. "0" or "1").  Missing genotypes (e.g. "." or
    "./.") are ignored, and a sample with a mix of haploid and diploid genotypes is treated as diploid.  This is the
    same rule the Named Allele Matcher uses to decide if a sample is haploid on chrX.

    A sample with nothing but missing genotypes on chrX is haploid if every one of them is written as haploid (".").
    A sample with no chrX genotypes at all is treated as diploid.

    :param vcf_file: the indexed VCF file to read chrX genotypes from
    :param n_sample: the number of samples in the VCF file
    :return: a list of whether each sample is haploid on chrX
    """
    has_haploid: list[bool] = [False] * n_sample
    has_diploid: list[bool] = [False] * n_sample
    has_missing_haploid: list[bool] = [False] * n_sample
    has_missing_diploid: list[bool] = [False] * n_sample
    with tempfile.TemporaryDirectory() as td:
        # written to a file and read line by line to keep memory use down with large numbers of samples
        gt_file: Path = Path(td) / 'chrX_genotypes.tsv'
        run([common.BCFTOOLS_PATH, 'query', '-r', 'chrX', '-f', '[%GT\t]\n', '-o', str(gt_file), str(vcf_file)])
        with open(gt_file) as in_f:
            for line in in_f:
                for i, gt in enumerate(line.rstrip('\t\n').split('\t')):
                    if '/' in gt or '|' in gt:
                        if gt.strip('./|'):
                            has_diploid[i] = True
                        else:
                            has_missing_diploid[i] = True
                    elif gt != '.':
                        has_haploid[i] = True
                    else:
                        has_missing_haploid[i] = True
    return [(has_haploid[i] and not has_diploid[i]) if (has_haploid[i] or has_diploid[i])
            else (has_missing_haploid[i] and not has_missing_diploid[i]) for i in range(n_sample)]


def _fill_reference(n: int, chromosome: str,
                    sample_haploidy: list[bool] = None, is_phased: bool = True) -> list[str]:
    # check whether haploid counts are present for chromosome X
    if chromosome == 'chrX' and sample_haploidy is None:
        raise ReportableException('Cannot find sample haploid counts for the input sex chromosome')
    # update genotypes
    g = '0|0' if is_phased else '0/0'
    if chromosome == 'chrX':
        updated_genotypes = ['0' if x else g for x in sample_haploidy]
    else:
        updated_genotypes = [g] * n

    return updated_genotypes


def extract_pgx_variants(pharmcat_positions: Path, reference_fasta: Path, vcf_file: Path,
                         output_dir: Path, output_basename: str,
                         absent_to_ref: bool = False, unspecified_to_ref: bool = False,
                         custom_regions: bool = False, verbose: int = 0) -> Path:
    """
    Extract specific pgx positions that are present in the PharmCAT PGx VCF.
    Generate a report of PGx positions that are missing in the input VCF.

    "bcftools isec <options> <vcf_file>". For bcftools common options, see running_bcftools().
    "-c none" only records with the same CHR, POS, REF and ALT are considered identical
    "-C" outputs positions present only in the first file but missing in the others.
    "-n=2" positions shared by both inputs
    "-i 'TYPE=snp'" to include only SNPs
    "-w" lists input files to output given as 1-based indices.
        "-w1" extracts and writes records only present in the first file (the reference PGx positions).
    """

    with tempfile.TemporaryDirectory() as td:
        tmp_dir = Path(td)
        uniallelic_positions_vcf: Path = find_uniallelic_file(pharmcat_positions)

        if verbose:
            print('  * Retaining PGx positions, regardless of alleles')
        if custom_regions:
            selected_positions_only_bgz: Path = vcf_file
        else:
            # extracting PGx positions from input using "bcftools view" - must be in VCF format
            selected_positions_only_bgz: Path = tmp_dir / (output_basename + '.selected_positions_or_regions.vcf.bgz')
            run([common.BCFTOOLS_PATH, 'view', '--no-version', '-T', str(uniallelic_positions_vcf), '-Oz',
                 '--write-index', '-o', str(selected_positions_only_bgz), str(vcf_file)])

        # add in missing multi-allelic variants as '.|.'
        # bcftools will take care of the rest (sorting, normalization, etc.)
        #
        # first create a dictionary of PharmCAT PGx positions
        # the ref_pos_static (dict) will be used to static dictionary of PharmCAT PGx positions
        # the ref_pos_dynamic (dict) will be used to retain only PGx pos in the input
        ref_pos_dynamic = {}
        with gzip.open(uniallelic_positions_vcf, mode='rt', encoding='utf-8') as in_f:
            for line in in_f:
                # skip headers
                if line[0] == '#':
                    continue
                # read the file
                line = line.rstrip('\n')
                fields = line.split('\t')
                # ref_pos_dynamic: a nested dictionary
                # ref_pos_dynamic[(chr, pos)][(ref, alt)] = all fields except GT
                # initiate the dictionary if the first key pair doesn't exist yet
                if (fields[0], fields[1]) not in ref_pos_dynamic.keys():
                    ref_pos_dynamic[(fields[0], fields[1])] = {}
                ref_pos_dynamic[(fields[0], fields[1])][(fields[3], fields[4])] = fields[0:9]
        # deep copy the ref_pos_dynamic to have a consistent reference of PharmCAT PGx positions
        ref_pos_static = copy.deepcopy(ref_pos_dynamic)

        # record PGx positions in the input VCF
        input_pos = []  # positions present in the input VCF
        input_pos_phased = {}  # whether each sample's genotype is phased (1) or not (0)
        # (REF, ALT) of the record that sorts first, and whether each sample's genotype in it is haploid (1) or not (0)
        input_pos_haploid = {}
        # positions with more than one record in the input VCF
        split_pos = set()
        # the records in the input VCF, to find the ones that are given more than once
        input_records = {}
        # this dictionary saves genetic variants concurrent at PGx positions
        dict_non_pgx_records = {}
        if verbose:
            print('  * Updating VCF header and PGx position annotations')
        updated_pgx_pos_vcf: Path = tmp_dir / (output_basename + '.updated_pgx_positions.vcf')
        with open(updated_pgx_pos_vcf, 'w') as out_f:
            # get header of samples from merged vcf, add in new contig info
            with gzip.open(selected_positions_only_bgz, mode='rt', encoding='utf-8') as in_f:
                for line in in_f:
                    # process header lines, skip contig
                    if line[0:8] == '##contig':
                        continue  # skip contig info in the original vcf
                    # process header lines, except lines about contig
                    elif line[0:2] == '##':
                        out_f.write(line)
                    # process the sample line, add PGx-related lines
                    elif line[0:6] == '#CHROM':
                        for key in _chr_lengths:
                            out_f.write('##contig=<ID=' + key + ',length=' +
                                        _chr_lengths[key] + ',assembly=GRCh38.p13,species="Homo sapiens">\n')
                        out_f.write('##INFO=<ID=PX,Number=.,Type=String,Description="Gene">\n')
                        out_f.write('##INFO=<ID=POI,Number=0,Type=Flag,Description="Position of Interest but not'
                                    ' part of an allele definition">\n')
                        out_f.write('##FILTER=<ID=PCATxREF,Description="Reference allele does not match PharmCAT '
                                    'reference alleles">\n')
                        out_f.write('##FILTER=<ID=PCATxALT,Description="Alternate alleles do not match PharmCAT '
                                    'alternate alleles">\n')
                        out_f.write('##FILTER=<ID=PCATxINDEL,Description="Unexpected format for INDELs">\n')
                        out_f.write('##FILTER=<ID=PCATxCONFLICT,Description="Records for the position cannot be '
                                    'combined for every sample">\n')
                        out_f.write('##FILTER=<ID=PCATxDUPLICATE,Description="Position has a record that is given '
                                    'more than once">\n')
                        out_f.write(line)
                        # get the number of samples
                        line = line.rstrip('\n')
                        fields: list[str] = line.split('\t')
                        n_sample = len(fields) - 9
                        # set up a list to denote the number chrX in samples
                        sample_is_chrx_haploid: list[bool] = _get_chrx_haploid_samples(selected_positions_only_bgz,
                                                                                       n_sample)
                    # scan the genotype data
                    else:
                        line = line.rstrip('\n')
                        fields = line.split('\t')
                        input_chr_pos = (fields[0], fields[1])

                        # match chromosome positions
                        if input_chr_pos in ref_pos_static:
                            '''
                            match REF and ALT alleles

                            SNPs:
                                1. Matching REF and ALT: retain and update the rsID and FORMAT/PGx gene name
                                2. Matching REF and ALT=. or <*>: homozygous reference SNPs, retain,
                                    update rsID and FORMAT/PGx gene name
                                3. Matching REF and mismatching ALT
                                    3.1. There is another matching ALT: retain it in the same line
                                    3.2. There is no other matching ALT: label "FILTER/PCATxALT"
                            INDELs
                                1. Matching REF and ALT: retain and update the rsID and FORMAT/PGx gene name
                                2. Matching REF and mismatching ALT: retain as non-PGx record
                                3. Matching REF and ALT=<*>: uncertain nucleotide changes, warn and ignore
                            '''

                            # check whether the position has unspecified alt '<*>' or is homozygous reference
                            is_all_samples_homozygous_ref = None
                            if fields[4] in ['.', '<*>']:
                                is_nonspecific_alt: bool = True
                            else:
                                is_nonspecific_alt: bool = False
                                #is_all_samples_homozygous_ref = _is_homozygous_ref(fields[9:])

                            # list out REF alleles at a position
                            ref_alleles = [x[0] for x in ref_pos_static[input_chr_pos].keys()]
                            alt_alleles = [x[1] for x in ref_pos_static[input_chr_pos].keys()]
                            # check if the PharmCAT PGx variant is a SNP
                            len_ref: list[int] = [len(i) for i in ref_alleles]
                            len_alt: list[int] = [len(i) for i in alt_alleles]
                            is_snp: bool = (len_ref == len_alt)

                            # a tuple variable for ref and alt alleles in this VCF record
                            input_ref_alt = (fields[3], fields[4])

                            # update id when the id is not in the input
                            ref_id = list(set([x[2] for x in ref_pos_static[input_chr_pos].values()]))
                            input_id = fields[2].split(';')
                            updated_id = ';'.join(set(ref_id + input_id)) if fields[2] != '.' else ';'.join(ref_id)

                            # update info
                            ref_info = list(set([x[7] for x in ref_pos_static[input_chr_pos].values()]))
                            if fields[7] != '.' and fields[7] not in ref_info:
                                ref_info.append(fields[7])
                            updated_info = ';'.join(ref_info)

                            # check whether all genotypes are unspecified
                            is_all_unspecified = all([x.split(':')[0] in ['.|.', './.', '.'] for x in fields[9:]])
                            # if so, added to the list of positions with only unspecified genotypes
                            if is_all_unspecified and unspecified_to_ref:
                                fields[9:] = _fill_reference(n_sample, input_chr_pos[0], sample_is_chrx_haploid)

                            # positions with matching REF and ALT
                            if input_ref_alt in ref_pos_static[input_chr_pos]:
                                if _is_repeated_record(input_records, fields):
                                    split_pos.add(input_chr_pos)
                                    continue
                                # record input PGx positions in a list
                                # use this to fill up multi-allelic ALT later
                                if input_chr_pos not in input_pos:
                                    input_pos.append(input_chr_pos)
                                    # only needed if the position will be completed with its other ALT alleles
                                    if len(ref_pos_static[input_chr_pos]) > 1:
                                        input_pos_phased[input_chr_pos] = _get_phased_samples(fields)
                                else:
                                    split_pos.add(input_chr_pos)
                                if len(ref_pos_static[input_chr_pos]) > 1:
                                    _keep_first_ploidy(input_pos_haploid, input_chr_pos, fields)

                                # update id
                                fields[2] = updated_id
                                # update info
                                fields[7] = updated_info

                                # concat and write to the output file
                                out_f.write('\t'.join(fields) + '\n')
                                # elimination: remove the dictionary item so that the variant won't be matched again
                                if input_chr_pos in ref_pos_dynamic:
                                    ref_pos_dynamic[input_chr_pos].pop(input_ref_alt, None)
                                    # remove a position if all of its alts are present in the input
                                    if ref_pos_dynamic[input_chr_pos] == {}:
                                        del ref_pos_dynamic[input_chr_pos]
                            # SNPs - homozygous reference
                            elif is_snp and is_nonspecific_alt and (fields[3] in ref_alleles):
                                # if all ALT alleles are presented elsewhere in the input vcf, skip to the next
                                if input_chr_pos not in ref_pos_dynamic:
                                    continue
                                else:
                                    # fill up all ALT alleles info
                                    alt_alleles = [x[1] for x in ref_pos_dynamic[input_chr_pos].keys()]
                                    for i in range(len(alt_alleles)):
                                        # update contents, concatenate cols from input and from the ref PGx VCF
                                        fields[2] = updated_id
                                        fields[3] = ref_alleles[i]
                                        fields[4] = alt_alleles[i]
                                        fields[7] = updated_info
                                        # concat and write to the output file
                                        out_f.write('\t'.join(fields) + '\n')

                                        # for hom ref SNPs, remove the position from the dict for record
                                        if input_chr_pos in ref_pos_dynamic:
                                            ref_pos_dynamic[input_chr_pos].pop((ref_alleles[i], alt_alleles[i]), None)
                                            # remove a position if all of its alts are present in the input
                                            if ref_pos_dynamic[input_chr_pos] == {}:
                                                del ref_pos_dynamic[input_chr_pos]
                            # SNPs - mismatching ALT
                            elif is_snp and (fields[3] in ref_alleles):
                                if _is_repeated_record(input_records, fields):
                                    split_pos.add(input_chr_pos)
                                    continue
                                # record input PGx positions in a list
                                # use this to fill up multi-allelic ALT later
                                if input_chr_pos not in input_pos:
                                    input_pos.append(input_chr_pos)
                                    input_pos_phased[input_chr_pos] = _get_phased_samples(fields)
                                else:
                                    split_pos.add(input_chr_pos)
                                _keep_first_ploidy(input_pos_haploid, input_chr_pos, fields)
                                # update info
                                fields[7] = updated_info
                                # write to output
                                out_f.write('\t'.join(fields) + '\n')
                            # INDELs with an unspecified allele, ALT="<*>"
                            elif not is_snp and is_nonspecific_alt:
                                print(Fore.RED +
                                      '  * WARNING: ignore \"%s:%s REF=%s ALT=%s\" which is not a valid GT format '
                                      'for INDELs'
                                      % (fields[0], fields[1], fields[3], fields[4]) +
                                      Style.RESET_ALL)
                                # update filter
                                fields[6] = 'PCATxINDEL'
                                # save the line in the dictionary for non-PGx variants
                                dict_non_pgx_records[input_chr_pos] = '\t'.join(fields)
                            # flag if the variant doesn't match PharmCAT ALT
                            elif fields[3] in ref_alleles:
                                for i in range(len(ref_alleles)):
                                    print(Fore.RED +
                                          '  * WARNING: \"%s:%s REF=%s ALT=%s\" does not match PharmCAT expectation '
                                          'of ALT at "%s:%s REF=%s ALT=%s"'
                                          % (fields[0], fields[1], fields[3], fields[4],
                                             fields[0], fields[1], ref_alleles[i], alt_alleles[i]) +
                                          Style.RESET_ALL)
                                # update filter
                                fields[6] = 'PCATxALT'
                                # save the line in the dictionary for non-PGx variants
                                dict_non_pgx_records[input_chr_pos] = '\t'.join(fields)
                            # flag if the variant doesn't match PharmCAT REF
                            else:
                                for i in range(len(ref_alleles)):
                                    print(Fore.RED +
                                          '  * WARNING: \"%s:%s REF=%s ALT=%s\" does not match PharmCAT expectation '
                                          'of REF at "%s:%s REF=%s ALT=%s"'
                                          % (fields[0], fields[1], fields[3], fields[4],
                                             fields[0], fields[1], ref_alleles[i], alt_alleles[i]) +
                                          Style.RESET_ALL)
                                # update filter
                                fields[6] = 'PCATxREF'
                                # save the line in the dictionary for non-PGx variants
                                dict_non_pgx_records[input_chr_pos] = '\t'.join(fields)
                        elif custom_regions:
                            out_f.write(line + '\n')
            # complete lines of multi-allelic loci or absent positions
            # ref_pos_dynamic dictionary contains the PGx positions that are not present in the input VCF
            for key_chr_pos in ref_pos_dynamic:
                for val in ref_pos_dynamic[key_chr_pos].values():
                    # complete multi-allelic loci
                    if key_chr_pos in input_pos:
                        # fill with missing genotypes, not reference: when "bcftools norm -m+" joins the records for
                        # a position, a called allele (including reference) replaces a missing one, so the genotype
                        # from the input is kept as is.  A reference genotype here would turn a missing call in the
                        # input into a reference call (#240).
                        # This depends on how bcftools >= 1.21 joins genotypes (see test_bcftools_norm_join_missing).
                        # The filler has the same ploidy and phasing as each sample's genotype in the
                        # input, because bcftools goes by the first of the records it joins for those.
                        is_haploid = input_pos_haploid[key_chr_pos][1] if key_chr_pos in input_pos_haploid else None
                        is_phased = input_pos_phased.get(key_chr_pos)
                        filler = ['.' if is_haploid and is_haploid[i]
                                  else '.|.' if is_phased and is_phased[i]
                                  else './.' for i in range(n_sample)]
                        line = '\t'.join(val + filler)
                        out_f.write(line + '\n')
                    # add absent positions back in as homozygous reference
                    elif absent_to_ref:
                        # differentiate autosomes and sex chromosomes
                        updated_reference = _fill_reference(n_sample, key_chr_pos[0], sample_is_chrx_haploid)
                        line = '\t'.join(val + updated_reference)
                        out_f.write(line + '\n')
                    else:
                        continue

        # look for samples whose genotypes will not be joined as needed when the records for a position are joined
        repeats = {k: v for k, v in input_records.items() if v}
        differing_repeats = _merge_repeated_records(updated_pgx_pos_vcf, repeats) if repeats else {}
        repeated_pos = {k[0:2] for k in repeats}
        conflicting_genotypes, mixed_phasing, uneven_ploidy = \
            _check_split_records(updated_pgx_pos_vcf, split_pos, differing_repeats) if split_pos else ({}, {}, {})

        # sort vcf
        if verbose:
            print('  * Sorting by chromosomal location...')
        sorted_bgz: Path = tmp_dir / (output_basename + '.sorted.bcf.bgzf')
        run([common.BCFTOOLS_PATH, 'sort', '-Ob', '--write-index', '-o', str(sorted_bgz),
             str(updated_pgx_pos_vcf)])

        # make sure the output complies with the multi-allelic format
        if verbose:
            print('  * Enforcing multi-allelic variant representation...')
        # must be in VCF format
        fix_genotypes = bool(conflicting_genotypes or mixed_phasing or uneven_ploidy or repeated_pos)
        # not compressed if the genotypes are to be fixed, so that the file is only compressed once
        normed_bgz: Path = tmp_dir / (output_basename + ('.normed.vcf' if fix_genotypes else '.normed.vcf.bgz'))
        run([common.BCFTOOLS_PATH, 'norm', '--no-version', '-m+', '-c', 'ws', '-f', str(reference_fasta),
             '-Ov' if fix_genotypes else '-Oz', '-o', str(normed_bgz), str(sorted_bgz)])
        if fix_genotypes:
            normed_bgz = _fix_joined_genotypes(normed_bgz, conflicting_genotypes, mixed_phasing, uneven_ploidy,
                                               repeated_pos, tmp_dir / (output_basename + '.fixed.vcf'))

        filtered_bgz: Path = output_dir / (output_basename + '.multiallelic.vcf.bgz')

        # sort non-PGx variants according to genomic positions
        pos_list = ref_pos_static.keys()
        non_pgx_records = [dict_non_pgx_records[key] for key in pos_list if key in dict_non_pgx_records]
        # if there are non-PGx variants at PGx positions, need to put back the non-PGx variants into VCF
        if len(non_pgx_records) >= 1:
            # insert lines of concurrent non-PGx variants after the PGx positions
            filtered_vcf: Path = output_dir / (output_basename + '.multiallelic.vcf')
            with open(filtered_vcf, 'w') as out_f:
                if verbose:
                    print('  * Adding back non-PGx variants at PGx positions...')
                chrs = list(_chr_lengths.keys())
                with gzip.open(normed_bgz, mode='rt', encoding='utf-8') as in_f:
                    for line in in_f:
                        # print all header lines
                        if line[0] == '#':
                            out_f.write(line)
                        # print the rest if there are no more non-PGx variants
                        elif len(non_pgx_records) == 0:
                            out_f.write(line)
                        # scan the genotype data
                        else:
                            # put back non-PGx variants before the next PGx position
                            line = line.rstrip('\n')
                            fields = line.split('\t')
                            while len(non_pgx_records):
                                non_pgx_fields = non_pgx_records[0].split('\t')
                                if chrs.index(fields[0]) > chrs.index(non_pgx_fields[0]):
                                    out_f.write(non_pgx_records[0] + '\n')
                                    non_pgx_records.pop(0)
                                elif chrs.index(fields[0]) == chrs.index(non_pgx_fields[0]) \
                                        and int(fields[1]) > int(non_pgx_fields[1]):
                                    out_f.write(non_pgx_records[0] + '\n')
                                    non_pgx_records.pop(0)
                                else:
                                    break
                            # output original line
                            out_f.write(line + '\n')
                    # print the rest of the non-PGx variants
                    while len(non_pgx_records):
                        out_f.write(non_pgx_records[0] + '\n')
                        non_pgx_records.pop(0)
            # bgzip
            bgzip_vcf(filtered_vcf, verbose)
        else:
            # use shutil.move instead of rename to deal with cross-device issues
            shutil.move(normed_bgz, filtered_bgz)

        # report missing positions in the input VCF
        # this includes positions that are absent or full of unspecified genotypes
        if len(ref_pos_dynamic):
            _print_missing_positions(pharmcat_positions, ref_pos_dynamic, output_dir, output_basename)

        return filtered_bgz


def _print_missing_positions(pharmcat_positions: Path, ref_pos_dynamic, output_dir: Path, output_basename: str) -> Path:
    # report missing positions or positions with all unspecified genotypes in the input VCF
    missing_pos_file: Path = output_dir / (output_basename + _missing_pgx_var_suffix + '.vcf')
    print(Fore.RED +
          "  * Cataloging %d missing positions in %s" % (len(ref_pos_dynamic), missing_pos_file) +
          Style.RESET_ALL)
    with open(missing_pos_file, 'w') as out_f:
        # get VCF header from pharmcat_positions
        with gzip.open(pharmcat_positions, mode='rt', encoding='utf-8') as in_f:
            for line in in_f:
                # process header lines
                if line[0:2] == '##':
                    out_f.write(line)
                # process the sample line, add PGx-related lines
                elif line[0:6] == '#CHROM':
                    line = line.rstrip('\n')
                    fields: list[str] = line.split('\t')
                    fields[-1] = 'Missing'
                    out_f.write('\t'.join(fields) + '\n')
                else:
                    break
        # output positions that were not detected in the input VCF
        for input_ref_alt in ref_pos_dynamic.values():
            for val in input_ref_alt.values():
                line = '\t'.join(val + ['0|0'])
                out_f.write(line + '\n')
    return missing_pos_file


def _export_single_sample(vcf_file: Path, output_dir: Path, output_basename: str, sample: str,
                          multisample: bool) -> Path:
    """
    Create the final PharmCAT-ready VCF file.

    "bcftools view <options> <input_vcf>". For bcftools common options, see running_bcftools().
    "--force-samples" only warns about unknown subset samples
    """
    if output_basename:
        if multisample:
            output_file_name = output_dir / (output_basename + '.' + sample + '.preprocessed.vcf')
        else:
            output_file_name = output_dir / (output_basename + '.preprocessed.vcf')
    else:
        output_file_name = output_dir / (sample + '.preprocessed.vcf')

    print('Generating PharmCAT-ready VCF for', sample)
    tmp_file: Path = output_file_name.parent / ('tmp.' + sample + '.vcf')
    run([common.BCFTOOLS_PATH, 'view', '--no-version', '-s', sample, '-Ov',
         '-o', str(tmp_file), str(vcf_file)])
    run([common.BCFTOOLS_PATH, 'annotate', '--no-version', '-x', '^INFO/PX', '-s', sample, '-Ov',
         '-o', str(output_file_name), str(tmp_file)])
    tmp_file.unlink()
    return output_file_name


def export_single_sample_vcf(vcf_file: Path, samples: list[str], output_dir: Path, output_basename: str,
                             concurrent_mode: bool = False, max_processes: int = 1) -> list[Path]:
    """
    Write final PharmCAT-ready VCF for each sample.
    """
    is_multisample = len(samples) > 1
    results: list[Path] = []
    if concurrent_mode:
        with concurrent.futures.ProcessPoolExecutor(max_workers=check_max_processes(max_processes, validate=False))\
                as executor:
            futures = []
            for sample in samples:
                futures.append(executor.submit(_export_single_sample, vcf_file, output_dir, output_basename,
                                               sample, is_multisample))
            concurrent.futures.wait(futures, return_when=ALL_COMPLETED)
            for f in concurrent.futures.as_completed(futures):
                results.append(f.result())
    else:
        for sample in samples:
            results.append(_export_single_sample(vcf_file, output_dir, output_basename, sample, is_multisample))
    return results


def check_max_processes(requested_max_processes: int | None, validate: bool = True, verbose: int = 0) -> int:
    if os.cpu_count() == 1:
        if validate:
            if requested_max_processes is None:
                print('Only 1 CPU, cannot use concurrent mode')
            elif requested_max_processes > 1:
                print('Warning: only 1 CPU, cannot use concurrent mode')
        return 1
    max_processes: int = 1
    if requested_max_processes is None:
        # don't default to concurrent mode unless more than 2 CPU
        if os.cpu_count() == 3:
            max_processes = 2
        elif os.cpu_count() > 3:
            max_processes = max(2, os.cpu_count() - 2)
    else:
        max_processes = requested_max_processes
        if requested_max_processes < 1:
            max_processes = 1
            if validate:
                raise ReportableException('Cannot ask for less than 1 concurrent process')
        elif requested_max_processes > os.cpu_count():
            max_processes = max(2, os.cpu_count() - 2)
            if validate:
                print('Warning: request %s max processes, but only %s CPUs available.' %
                      (requested_max_processes, os.cpu_count()))
                print('Will use a maximum of %s concurrent processes.' % max_processes)

    if os.name == 'nt' and max_processes > 61:
        # Windows has a max of 61 workers: https://docs.python.org/3/library/concurrent.futures.html#processpoolexecutor
        if validate:
            print("Warning:", max_processes, "processes requested, but python on Windows is limited to 61")
        max_processes = 61

    if verbose and not validate and requested_max_processes != max_processes:
        print('Using a maximum of %s concurrent processes' % max_processes)
    return max_processes


def check_max_memory(requested_max_memory: str | None) -> str | None:
    max_memory = requested_max_memory
    if max_memory is None or max_memory == '':
        if os.environ.get('JAVA_MAX_HEAP'):
            max_memory = os.environ['JAVA_MAX_HEAP']
        else:
            return None

    if not re.match('^\\d+[GgMm]$', max_memory):
        raise ReportableException("Max memory value is not in expected format: " + max_memory)
    return max_memory
