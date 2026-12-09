"""
Subprocess wrappers for BAM/bigWig/bigBed genomic file operations.

These functions shell out to samtools, wigToBigWig, and bedToBigBed.
They carry no class state and are extracted from ZoneNorm to make
subprocess orchestration independently testable.
"""
import os
import subprocess


def count_bam_reads(bam_file: str, subprocess_cores: int = 1, chromosome: str = "",
                    unique_reads: bool = True, filter_strand: str = "") -> int:
    """Use samtools view -c to count reads in *bam_file*."""
    command = ["samtools", "view", "-c", "-@", str(subprocess_cores)]
    require_flag = 0
    exclude_flag = 4

    if unique_reads:
        command.extend(["-q", "1"])

    if filter_strand == "forward":
        exclude_flag = exclude_flag | 16
    elif filter_strand == "reverse":
        require_flag = require_flag | 16

    if exclude_flag:
        command.extend(["-F", str(exclude_flag)])
    if require_flag:
        command.extend(["-f", str(require_flag)])

    command.append(bam_file)

    if isinstance(chromosome, str) and chromosome:
        if len(chromosome.split(" ")) != 1:
            raise ValueError("chromosome must be set a string with one chromosome")
        command.append(chromosome)

    result = subprocess.run(command, capture_output=True, text=True, check=True)
    return int(result.stdout.strip())


def wig_to_bigwig(wig_file: str, chrom_sizes_file: str, subprocess_verbose=None) -> None:
    """Convert *wig_file* to bigWig using wigToBigWig."""
    if not os.path.exists(chrom_sizes_file):
        raise FileNotFoundError(f'Could not find chrom_sizes_file "{chrom_sizes_file}"')
    sample_name = wig_file.split(os.sep)[-1].replace(".wig", "")
    subprocess.run(["wigToBigWig", wig_file, chrom_sizes_file, f"{sample_name}.bw"],
                   stdout=subprocess_verbose)


def save_bigbed(bed_file: str, chrom_sizes_file: str, subprocess_verbose=None) -> None:
    """Convert *bed_file* to bigBed using bedToBigBed."""
    bigbed_file = f"{os.path.splitext(bed_file)[0]}.bb"
    subprocess.run(["bedToBigBed", bed_file, chrom_sizes_file, bigbed_file],
                   stdout=subprocess_verbose)
