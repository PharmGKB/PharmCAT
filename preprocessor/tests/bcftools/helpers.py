"""Tiny VCF fixtures. Keep repeated records and columns in file order."""
from dataclasses import dataclass
from pathlib import Path
import subprocess


# chr1:5 T, 11 CATATATAT, 21 ACT, 31 TC. chr2 deliberately has a different first base.
SEQUENCES = {
    'chr1': 'GATCTACGTC' 'CATATATATG' 'ACTCAAGTCC' 'TCGACTACTG' 'ACGTNACGTG',
    'chr2': 'AAGGTTCCTA' 'GGTTCCAACC',
}

GT = 'FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
AD = 'FORMAT=<ID=AD,Number=R,Type=Integer,Description="Depths">'
PS = 'FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">'
END = 'INFO=<ID=END,Number=1,Type=Integer,Description="End">'
SVLEN = 'INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length">'
ORIGIN = (
    'INFO=<ID=SRC,Number=1,Type=Integer,Description="Original record">',
    'INFO=<ID=AI,Number=A,Type=Integer,Description="Original ALT index">',
)


def row(pos, ref, alt, *samples, info='.', fmt='GT', chrom='chr1', name='.'):
    fields = [chrom, str(pos), name, ref, alt, '.', 'PASS', info]
    if samples:
        fields.extend([fmt, *samples])
    return '\t'.join(fields)


def vcf(*rows, headers=(), samples=('S1',), contigs=SEQUENCES, declare_gt=True):
    lines = ['##fileformat=VCFv4.3']
    lines.extend(f'##contig=<ID={name},length={len(seq)}>' for name, seq in contigs.items())
    if samples and declare_gt:
        lines.append('##' + GT)
    lines.extend('##' + h for h in headers)
    columns = '#CHROM POS ID REF ALT QUAL FILTER INFO'.split()
    if samples:
        columns.extend(['FORMAT', *samples])
    for record in rows:
        assert len(record.split('\t')) == len(columns), record
    return '\n'.join([*lines, '\t'.join(columns), *rows, ''])


def records(result):
    return [line.split('\t') for line in result.stdout.splitlines() if line and not line.startswith('#')]


def fields(result, *indexes):
    return [tuple(record[i] for i in indexes) for record in records(result)]


@dataclass
class Bcftools:
    binary: str
    version: tuple[int, int]
    htslib: tuple[int, int]
    ref: Path
    work: Path

    def run(self, *args, data=None, fails=False):
        # Binary outputs always go to files. Keep stderr separate, including on success.
        result = subprocess.run([self.binary, *args], input=data, capture_output=True, text=True,
                                cwd=self.work, timeout=30)
        assert (result.returncode > 0 if fails else result.returncode == 0), (
            result.args, result.returncode, result.stderr, result.stdout)
        return result

    def norm(self, data, check='w', **kwargs):
        return self.run('norm', '-m-', '-c', check, '-f', self.ref, '-', data=data, **kwargs)

    def write(self, data, name='input.bcf', indexed=False):
        path = self.work / name
        mode = '-Oz' if name.endswith('.gz') else '-Ob'
        self.run('view', mode, '-o', path, '-', data=data)
        if indexed:
            self.run('index', path)
        return path
