import click
from pathlib import Path

try:
    from .commands import run_command
    from .constants import ECOLI_REFERENCE
except ImportError:
    from commands import run_command
    from constants import ECOLI_REFERENCE

bwa_ref = ECOLI_REFERENCE

                                                   
                                                       
range_dict = {
    "V3": {
        "primer": (341, 518),
        "region": (433, 497),
    },
    "V4": {
        "primer": (515, 806),
        "region": (576, 682),
    },
    "V5": {
        "region": (822, 879),
                          
    },
    "V6": {
        "primer": (928, 1046),
        "region": (986, 1043),
                          
    }
}


def _is_primary_valid_alignment(flag, sequence, qualities):
    # Core function: accept only primary mapped alignments with sequence and quality values.
    excluded_flags = 0x4 | 0x100 | 0x200 | 0x800
    return not (flag & excluded_flags) and sequence != "*" and qualities != "*"


def filter(dedup_fq, samplename, outdir):
    import gzip
    from collections import defaultdict

    # Core function: align deduplicated UMI sequences to the E. coli 16S reference and export valid reads.

    sam_file = f"{outdir}/{samplename}_dedup.align.sam"
    cmd = ["bwa", "mem", "-v", "2", str(bwa_ref), str(dedup_fq), "-o", sam_file]
    run_command(cmd)

    table = str.maketrans("ATGCatgc", "TACGtacg")
    out_file = f"{outdir}/{samplename}_ecoli_mapped.fq.gz"
    all_umi_counter = defaultdict(set)
    valid_umi_counter = defaultdict(set)

    with open(sam_file) as fh,\
        gzip.open(out_file, "wt") as fh_out:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith('@'):
                continue

            tmp = line.split("\t")

            header = tmp[0]
            barcode, umi, _ = header.split("_", 2)
            flag = int(tmp[1])
            seq = tmp[9]
            qual = tmp[10]
            all_umi_counter[barcode].add(umi)
            # Optimization: use SAM flags to exclude unmapped, secondary, supplementary, and QC-fail records.
            is_reverse = bool(flag & 0x10)
            if _is_primary_valid_alignment(flag, seq, qual):
                # Optimization: count valid primary-alignment UMIs written to the downstream FASTQ separately.
                valid_umi_counter[barcode].add(umi)
                # Optimization: reverse-complement only reverse-strand records and preserve forward orientation.
                if is_reverse:
                    seq = seq.translate(table)[::-1]
                    qual = qual[::-1]
                fh_out.write(f"@{header}\n{seq}\n+\n{qual}\n")

    summary_file =  f"{outdir}/{samplename}_summary.tsv.gz"
    with gzip.open(summary_file, "wt") as fh_out:
        fh_out.write("barcode\tumi3\n")
        for k, v in all_umi_counter.items():
            fh_out.write(f"{k}\t{len(v)}\n")

    valid_summary_file = f"{outdir}/{samplename}_valid_summary.tsv.gz"
    with gzip.open(valid_summary_file, "wt") as fh_out:
        fh_out.write("barcode\tumi3\n")
        for k, v in valid_umi_counter.items():
            fh_out.write(f"{k}\t{len(v)}\n")

    bam_file =  f"{outdir}/{samplename}_dedup.align.bam"
    cmd = ["samtools", "view", "-bS", sam_file, "-o", bam_file]
    run_command(cmd)
    Path(sam_file).unlink()

    cmd = ["samtools", "flagstat", bam_file]
    with open(f"{outdir}/{samplename}_flagstat.txt", "w") as flagstat_fh:
        run_command(cmd, stdout=flagstat_fh)

@click.command()
@click.option("--dedup-fq", type=click.Path(exists=True, readable=True, dir_okay=False), required=True)
@click.option("--samplename", required=True)
@click.option("--outdir", type=click.Path(file_okay=False), required=True)
def main(dedup_fq, samplename, outdir):
    Path(outdir).mkdir(parents=True, exist_ok=True)
    filter(dedup_fq, samplename, Path(outdir))


if __name__ == '__main__':
    main()
