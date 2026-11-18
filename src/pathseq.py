from pathlib import Path
import sys
import click

try:
    from .commands import command_prefix
    from .utils import add_tags_to_bam, check_ref_data, run_command
except ImportError:
    from commands import command_prefix
    from utils import add_tags_to_bam, check_ref_data, run_command

__PATH__ = Path(__file__).expanduser().resolve().parent

def run_pathseq(
    fq: str, samplename: str, outdir: str, threads: int = 4, barcodes_file: str=None,
    ref_files: dict = None, gatk_path: str = "gatk", java_options: str = "-Xmx16g"):
    # Core function: add cell tags, run GATK PathSeq, and export a genus-level cell matrix.
    outdir = Path(outdir).expanduser().resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    gatk = command_prefix(gatk_path)
    filter_bwa_image = ref_files["pathseq"]["pathseq_host.fa.img"]
    kmer_file = ref_files["pathseq"]["pathseq_host.bfi"]
    microbe_dict = ref_files["pathseq"]["pathseq_microbe.dict"]
    microbe_bwa_image = ref_files["pathseq"]["pathseq_microbe.fa.img"]
    taxonomy_file = ref_files["pathseq"]["pathseq_taxonomy.db"]

    bam = f"{outdir}/{samplename}_16s.bam"
    run_command(gatk + ["FastqToSam", "-F1", fq, "-O", bam, "-SM", samplename,
                 "-RG", samplename], cwd=outdir)

    outbam = f"{outdir}/{samplename}_16s_with_tags.bam"
    add_tags_to_bam(bam, outbam)

    score_output = f"{outdir}/{samplename}_score_output.tsv"
    score_metrics = f"{outdir}/{samplename}_score_metrics.txt"
    output = f"{outdir}/{samplename}_pathseq.bam"
    cmd = gatk + ["PathSeqPipelineSpark", "--java-options", java_options, "--input", outbam,
           "--filter-bwa-image", filter_bwa_image, "--kmer-file", kmer_file,
           "--microbe-dict", microbe_dict, "--microbe-bwa-image", microbe_bwa_image,
           "--taxonomy-file", taxonomy_file, "--output", output, "--scores-output", score_output,
           "--score-metrics", score_metrics, "--min-clipped-read-length", "60",
           "--is-host-aligned", "false", "--filter-duplicates", "false",
           "--min-score-identity", "0.7", "--skip-quality-filters", "true",
           "--spark-master", f"local[{threads}]"]
    run_command(cmd, cwd=outdir)

    if barcodes_file:
        # Core function: use INVADEseq to associate PathSeq hits with barcodes and UMIs.
        cmd = [sys.executable, str(__PATH__ / "INVADEseq.py"), outbam, samplename,
               barcodes_file, output, score_output, "gex.readname", "gex.unmap_cbub.bam",
               "gex.unmap_cbub.fasta", "gex.list", "gex.raw.readnamepath", "gex.genus.cell",
               "gex.genus.csv", "gex.validate.csv"]
        run_command(cmd, cwd=outdir)

        import pandas as pd
        df = pd.read_csv(f"{outdir}/gex.genus.csv", sep=",")
        df.barcode = df.barcode.str.replace('.*_', '', regex=True)
        df = df.set_index('barcode').T
        df.index.name = "Genus"
        df = df.astype(float)    
        df.to_csv(f"{outdir}/feature_genus_cells.tsv", sep="\t")
        df.sum(axis=1).to_frame(name="Sum").sort_values(by="Sum", ascending=False).to_csv(f"{outdir}/feature_genus_cells_sum.tsv", sep="\t")

@click.command()
@click.option("--fq", required=True, help="Input fastq file")
@click.option("--samplename", required=True, help="Sample name")
@click.option("--barcode", required=True, help="Barcode")
@click.option("--outdir", required=True, help="Output directory")
@click.option("--ref-data", type=click.Path(exists=True, file_okay=False), required=True)
@click.option("--threads", type=click.IntRange(min=1), default=4, show_default=True)
@click.option("--gatk-path", default="gatk", show_default=True)
@click.option("--java-options", default="-Xmx16g", show_default=True)
def main(fq, samplename, barcode, outdir, ref_data, threads, gatk_path, java_options):
    refs = check_ref_data(Path(ref_data), ["pathseq"], gatk_path)
    run_pathseq(fq, samplename, outdir, threads, barcode, refs, gatk_path, java_options)

if __name__ == "__main__":
    main()
