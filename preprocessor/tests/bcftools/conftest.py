import os
from pathlib import Path
import re
import shutil
import subprocess

import pytest

from .helpers import Bcftools, SEQUENCES


@pytest.fixture(scope='session')
def installation():
    requested = os.environ.get('BCFTOOLS', 'bcftools')
    binary = shutil.which(requested)
    if not binary:
        pytest.fail(f'Cannot find {requested}. Set BCFTOOLS to the executable path.')
    binary = str(Path(binary).resolve())
    result = subprocess.run([binary, '--version'], capture_output=True, text=True, check=True, timeout=10)
    print(f'{binary}\n{result.stdout}')
    versions = re.findall(r'^(?:bcftools|Using htslib) (\d+)\.(\d+)', result.stdout, re.MULTILINE)
    assert len(versions) == 2, result.stdout
    return binary, tuple(map(int, versions[0])), tuple(map(int, versions[1]))


@pytest.fixture
def bcf(installation, tmp_path):
    # One FASTA line per contig. Write its byte offsets to avoid requiring samtools or network access.
    ref = tmp_path / 'reference.fa'
    with ref.open('wb') as fasta, ref.with_suffix('.fa.fai').open('w', newline='\n') as index:
        for chrom, seq in SEQUENCES.items():
            fasta.write(f'>{chrom}\n'.encode())
            size = len(seq)
            index.write(f'{chrom}\t{size}\t{fasta.tell()}\t{size}\t{size + 1}\n')
            fasta.write((seq + '\n').encode())
    return Bcftools(*installation, ref, tmp_path)
