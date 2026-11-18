from pathlib import Path

import click

try:
    from .commands import run_command
    from .constants import (
        DADA2_TRIM_LEFT,
        DADA2_TRUNC_LENGTH,
        TAXONOMY_LEVELS,
        VSEARCH_IDENTITY,
        VSEARCH_MIN_CONSENSUS,
    )
    from .utils import check_ref_data, convert_meta, export_feature, prepare_qiime_format_data
except ImportError:
    from commands import run_command
    from constants import (
        DADA2_TRIM_LEFT,
        DADA2_TRUNC_LENGTH,
        TAXONOMY_LEVELS,
        VSEARCH_IDENTITY,
        VSEARCH_MIN_CONSENSUS,
    )
    from utils import check_ref_data, convert_meta, export_feature, prepare_qiime_format_data


def _run_commands(commands, cwd):
    # Optimization: execute QIIME2 commands individually so failures identify the exact step.
    for command in commands:
        run_command(command, cwd=cwd)


def run_qiime(out_file, samplename, outdir, threads, barcodes_file, ref_files, methods=None):
    # Core function: perform EMP import, demultiplexing, DADA2 denoising, tree building, and taxonomy assignment.
    if methods is None:
        methods = ["classify-sklearn", "classify-consensus-vsearch"]

    qiime_dir = Path(outdir) / "qiime"
    qiime_dir.mkdir(parents=True, exist_ok=True)
    prepare_qiime_format_data(out_file, qiime_dir)

    commands = [
        # Core function: use the defined DADA2 truncation settings to generate an ASV table and representatives.
        ["qiime", "tools", "import", "--type", "EMPSingleEndSequences", "--input-path", "data",
         "--output-path", "emp-single-end-sequences.qza"],
        ["qiime", "demux", "emp-single", "--i-seqs", "emp-single-end-sequences.qza",
         "--m-barcodes-file", "sample_metadata.tsv", "--m-barcodes-column", "barcode-sequence",
         "--p-no-golay-error-correction", "--o-per-sample-sequences", "demux.qza",
         "--o-error-correction-details", "demux-details.qza"],
        ["qiime", "demux", "summarize", "--i-data", "demux.qza", "--o-visualization", "demux.qzv"],
        ["qiime", "dada2", "denoise-single", "--i-demultiplexed-seqs", "demux.qza", "--p-trim-left", str(DADA2_TRIM_LEFT),
         "--p-trunc-len", str(DADA2_TRUNC_LENGTH), "--p-n-threads", str(threads), "--o-representative-sequences",
         "rep-seqs.qza", "--o-table", "table.qza", "--o-denoising-stats", "denoising-stats.qza"],
        ["qiime", "metadata", "tabulate", "--m-input-file", "denoising-stats.qza",
         "--o-visualization", "stats-dada2.qzv"],
        ["qiime", "feature-table", "summarize", "--i-table", "table.qza", "--o-visualization",
         "table.qzv", "--m-sample-metadata-file", "sample_metadata.tsv"],
        ["qiime", "feature-table", "tabulate-seqs", "--i-data", "rep-seqs.qza", "--o-visualization", "rep-seqs.qzv"],
        ["qiime", "metadata", "tabulate", "--m-input-file", "denoising-stats.qza", "--o-visualization", "denoising-stats.qzv"],
        ["qiime", "phylogeny", "align-to-tree-mafft-fasttree", "--i-sequences", "rep-seqs.qza",
         "--o-alignment", "aligned-rep-seqs.qza", "--o-masked-alignment", "masked-aligned-rep-seqs.qza",
         "--o-tree", "unrooted-tree.qza", "--o-rooted-tree", "rooted-tree.qza", "--p-n-threads", str(threads)],
        ["qiime", "tools", "export", "--input-path", "rep-seqs.qzv", "--output-path", f"{samplename}_export_rep-seqs"],
        ["qiime", "tools", "export", "--input-path", "table.qza", "--output-path", f"{samplename}_export_table"],
        ["biom", "convert", "-i", f"{samplename}_export_table/feature-table.biom", "-o",
         f"{samplename}_export_table/feature-table.tsv", "--to-tsv"],
    ]
    _run_commands(commands, qiime_dir)

    if "classify-sklearn" in methods:
        method_dir = qiime_dir / "classify-sklearn"
        method_dir.mkdir(exist_ok=True)
        classifier = ref_files["sklearn"]["gg_2022_10_backbone_full_length.nb.qza"]
        _run_commands([
            ["qiime", "feature-classifier", "classify-sklearn", "--i-classifier", str(classifier),
             "--i-reads", "../rep-seqs.qza", "--o-classification", "taxonomy.qza"],
            ["qiime", "metadata", "tabulate", "--m-input-file", "taxonomy.qza", "--o-visualization", "taxonomy.qzv"],
            ["qiime", "taxa", "barplot", "--i-table", "../table.qza", "--i-taxonomy", "taxonomy.qza",
             "--m-metadata-file", "../sample_metadata.tsv", "--o-visualization", "taxa-bar-plots.qzv"],
            ["qiime", "tools", "export", "--input-path", "taxonomy.qzv", "--output-path", f"{samplename}_taxonomy"],
            ["qiime", "tools", "export", "--input-path", "taxa-bar-plots.qzv", "--output-path", f"{samplename}_taxa-bar-plots"],
        ], method_dir)
        _export_method(qiime_dir, method_dir, samplename, barcodes_file)

    if "classify-consensus-vsearch" in methods:
        # Core function: classify against SILVA with the defined identity and consensus thresholds.
        method_dir = qiime_dir / "classify-consensus-vsearch"
        method_dir.mkdir(exist_ok=True)
        refs = ref_files["vsearch"]
        _run_commands([
            ["qiime", "feature-classifier", "classify-consensus-vsearch", "--i-query", "../rep-seqs.qza",
             "--i-reference-reads", str(refs["silva-138-99-seqs.qza"]), "--i-reference-taxonomy",
             str(refs["silva-138-99-tax.qza"]), "--p-perc-identity", str(VSEARCH_IDENTITY), "--p-min-consensus", str(VSEARCH_MIN_CONSENSUS),
             "--p-threads", str(threads), "--o-search-results", "search-results.qza", "--o-classification", "taxonomy.qza"],
            ["qiime", "metadata", "tabulate", "--m-input-file", "taxonomy.qza", "--o-visualization", "taxonomy.qzv"],
            ["qiime", "taxa", "barplot", "--i-table", "../table.qza", "--i-taxonomy", "taxonomy.qza",
             "--m-metadata-file", "../sample_metadata.tsv", "--o-visualization", "taxa-bar-plots.qzv"],
            ["qiime", "tools", "export", "--input-path", "taxonomy.qzv", "--output-path", f"{samplename}_taxonomy"],
            ["qiime", "tools", "export", "--input-path", "taxa-bar-plots.qzv", "--output-path", f"{samplename}_taxa-bar-plots"],
        ], method_dir)
        _export_method(qiime_dir, method_dir, samplename, barcodes_file)


def _export_method(qiime_dir, method_dir, samplename, barcodes_file):
    # Core function: normalize taxonomy and export abundance matrices at each taxonomic rank.
    meta_tsv = method_dir / f"{samplename}_taxonomy/metadata.tsv"
    normalized_meta = method_dir / "metadata.tsv"
    convert_meta(meta_tsv, normalized_meta)
    feature_table = qiime_dir / f"{samplename}_export_table/feature-table.tsv"
    export_feature(feature_table, normalized_meta, method_dir, barcodes_file,
                   TAXONOMY_LEVELS)


@click.command("run qiime")
@click.option("--fq", type=click.Path(exists=True, readable=True), required=True)
@click.option("--samplename", required=True)
@click.option("--outdir", type=click.Path(file_okay=False), required=True)
@click.option("--threads", type=click.IntRange(min=1), default=8, show_default=True)
@click.option("--barcode", "barcodes_file", type=click.Path(exists=True, readable=True, dir_okay=False))
@click.option("--ref-data", type=click.Path(exists=True, file_okay=False), required=True)
@click.option(
    "--methods",
    type=click.Choice(["classify-consensus-vsearch", "classify-sklearn"]),
    multiple=True,
    default=("classify-consensus-vsearch",),
    show_default=True,
)
def qiime(fq, samplename, outdir, threads, barcodes_file, ref_data, methods):
    refs = check_ref_data(Path(ref_data), methods, "gatk")
    run_qiime(fq, samplename, Path(outdir), threads, barcodes_file, refs, list(methods))


if __name__ == "__main__":
    qiime()
