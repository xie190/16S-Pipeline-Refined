from __future__ import annotations

from pathlib import Path
from typing import Mapping, Optional

import click

from src.constants import (
    DEFAULT_METHOD,
    DEFAULT_READ_STRUCTURE,
    DEFAULT_REVERSE_PRIMER,
    DEFAULT_WHITELIST,
    QIIME_METHODS,
    SUPPORTED_METHODS,
    TOOL_NAME,
    TOOL_VERSION,
    TSO_SEQUENCE,
)
from src.errors import PipelineError
from src.models import PipelineConfig
from src.paths import SamplePaths


def prepare_run(config: PipelineConfig):
    # Core function: validate inputs, external dependencies, and reference data before producing results.
    from src.validation import (
        check_dependencies,
        check_ref_data,
        validate_fastq_pairs,
        validate_sample_name,
    )

    validate_sample_name(config.sample_name)
    validate_fastq_pairs(config.fq1, config.fq2)
    check_dependencies(config.methods)
    return check_ref_data(config.reference_dir, config.methods, config.gatk_path)


def run_debarcode_step(
    config: PipelineConfig, paths: SamplePaths, sample_summary: SampleSummary
) -> Path:
    # Core function: extract barcodes/UMIs and filter primers and target sequences by product type.
    from src.utils import (
        CutadaptDiscard,
        contain_sequence,
        debarcode,
        reverse_complement,
        startswith_primer,
    )

    debarcode(
        config.fq1,
        config.fq2,
        paths.debarcode_dir,
        config.threads,
        config.sample_name,
        config.whitelist,
        config.read_structure,
    )
    sample_summary.barcode_summary(paths.debarcode_file("summary.txt"))

    read2 = paths.debarcode_file("r2.fq.gz")
    startswith_primer(
        read2,
        config.sample_name,
        paths.debarcode_dir,
        config.reverse_primer,
        config.threads,
    )
    sample_summary.primer_summary(paths.debarcode_file("primer.json"), "primer")
    filtered_fastq = paths.debarcode_file("with_primer_r2.fq.gz")

    if config.forward_primer:
        forward_primer_rc = reverse_complement(config.forward_primer)
        sequence = f"{forward_primer_rc};o={len(forward_primer_rc) // 2};e=0.2"
        summary_key = "sequence"
        discard = CutadaptDiscard.DISCARD_UNTRIMMED
        action = "none"
    else:
        sequence = TSO_SEQUENCE
        summary_key = "tso"
        discard = CutadaptDiscard.DISCARD_NONE
        action = "trim"

    contain_sequence(
        filtered_fastq,
        config.sample_name,
        paths.debarcode_dir,
        sequence,
        config.threads,
        action=action,
        discard=discard,
    )
    sample_summary.primer_summary(paths.debarcode_file("16S.json"), summary_key)
    return paths.debarcode_file("16S.fq.gz")


def run_dedup_step(config: PipelineConfig, paths: SamplePaths, fastq: Path) -> Path:
    # Core function: create a read-name-sorted BAM and perform UMI clustering and deduplication.
    from loguru import logger
    from src.dedup import dedup
    from src.summary_debarcode import summary as summarize_debarcode
    from src.utils import fq2bam

    fq2bam(fastq, config.sample_name, paths.debarcode_dir, config.threads)
    sorted_bam = paths.debarcode_file("sorted.bam")
    output_fastq = paths.dedup_file("dedup.fq.gz")
    detail_file = paths.dedup_file("detail.tsv.gz")
    filter_file = paths.dedup_file("filter.tsv.gz")

    logger.info("dedupe...")
    dedup(sorted_bam, output_fastq, detail_file, filter_file)
    summarize_debarcode(
        detail_file, filter_file, paths.dedup_file("summary.tsv.gz")
    )
    return output_fastq


def run_alignment_step(
    config: PipelineConfig,
    paths: SamplePaths,
    sample_summary: SampleSummary,
    fastq: Path,
) -> Path:
    # Core function: align against the 16S reference, retain valid sequences, and summarize alignment quality.
    from src.ecoli import filter as filter_ecoli_alignment

    filter_ecoli_alignment(fastq, config.sample_name, paths.align_dir)
    sample_summary.structure_summary(paths.align_file("flagstat.txt"))
    return paths.align_file("ecoli_mapped.fq.gz")


def resolve_barcodes(
    config: PipelineConfig, paths: SamplePaths, aligned_fastq: Path
) -> Path:
    # Core function: use the supplied cell barcodes or extract them from the valid FASTQ when absent.
    from loguru import logger
    from src.utils import extract_barcode

    if config.barcodes_file:
        return config.barcodes_file
    logger.warning("barcode_file is not provided, get barcode from fastq")
    output = paths.root / "barcodes.tsv.gz"
    extract_barcode(aligned_fastq, output)
    return output


def run_classification_step(
    config: PipelineConfig,
    paths: SamplePaths,
    aligned_fastq: Path,
    barcodes_file: Path,
    reference_files: Mapping,
) -> None:
    # Core function: run QIIME2 and/or PathSeq microbial classification with the selected methods.
    if QIIME_METHODS & set(config.methods):
        from src.qiime import run_qiime

        run_qiime(
            out_file=aligned_fastq,
            samplename=config.sample_name,
            outdir=paths.root,
            threads=config.threads,
            barcodes_file=barcodes_file,
            ref_files=reference_files,
            methods=config.methods,
        )
    if "pathseq" in config.methods:
        from src.pathseq import run_pathseq

        run_pathseq(
            fq=aligned_fastq,
            samplename=config.sample_name,
            outdir=paths.root / "pathseq",
            threads=config.threads,
            barcodes_file=barcodes_file,
            ref_files=reference_files,
            gatk_path=config.gatk_path,
            java_options=config.java_options,
        )


def run_pipeline(config: PipelineConfig) -> None:
    # Core function: run validation, filtering, deduplication, alignment, and classification in order.
    from src.utils import SampleSummary

    reference_files = prepare_run(config)
    paths = SamplePaths(config.output_root / config.sample_name, config.sample_name)
    paths.create_directories()
    sample_summary = SampleSummary(paths.summary_json)

    filtered_fastq = run_debarcode_step(config, paths, sample_summary)
    deduplicated_fastq = run_dedup_step(config, paths, filtered_fastq)
    aligned_fastq = run_alignment_step(
        config, paths, sample_summary, deduplicated_fastq
    )
    barcodes_file = resolve_barcodes(config, paths, aligned_fastq)
    run_classification_step(
        config, paths, aligned_fastq, barcodes_file, reference_files
    )


@click.command(
    TOOL_NAME, context_settings={"help_option_names": ["-h", "--help"]}
)
@click.version_option(version=TOOL_VERSION, prog_name=TOOL_NAME)
@click.option(
    "--fq1",
    type=click.Path(exists=True, readable=True, dir_okay=False),
    multiple=True,
    required=True,
)
@click.option(
    "--fq2",
    type=click.Path(exists=True, readable=True, dir_okay=False),
    multiple=True,
    required=True,
)
@click.option("--samplename", required=True)
@click.option("--forward_primer", hidden=True)
@click.option(
    "--reverse_primer",
    required=True,
    default=DEFAULT_REVERSE_PRIMER,
    show_default=True,
)
@click.option(
    "--barcode",
    "barcodes_file",
    type=click.Path(exists=True, readable=True, dir_okay=False),
)
@click.option(
    "--outdir",
    type=click.Path(
        exists=True,
        path_type=Path,
        resolve_path=True,
        writable=True,
        file_okay=False,
    ),
    default=".",
    show_default=True,
)
@click.option("--threads", type=click.IntRange(min=1), default=8, show_default=True)
@click.option(
    "--ref_data",
    type=click.Path(exists=True, readable=True, file_okay=False),
    required=True,
)
@click.option(
    "--methods",
    type=click.Choice(SUPPORTED_METHODS),
    multiple=True,
    default=(DEFAULT_METHOD,),
    show_default=True,
)
@click.option("--gatk_path", default="gatk", show_default=True)
@click.option(
    "--whitelist",
    type=click.Path(exists=True, readable=True, dir_okay=False),
    default=str(DEFAULT_WHITELIST),
    hidden=True,
)
@click.option("--rs", default=DEFAULT_READ_STRUCTURE, hidden=True)
@click.option("--java_options", default="-Xmx16g", show_default=True)
def run(
    fq1,
    fq2,
    samplename,
    forward_primer,
    reverse_primer,
    outdir,
    whitelist,
    rs,
    barcodes_file,
    ref_data,
    threads,
    methods,
    gatk_path,
    java_options,
):
    config = PipelineConfig.create(
        fq1=fq1,
        fq2=fq2,
        sample_name=samplename,
        forward_primer=forward_primer,
        reverse_primer=reverse_primer,
        output_root=outdir,
        whitelist=whitelist,
        read_structure=rs,
        barcodes_file=barcodes_file,
        reference_dir=ref_data,
        threads=threads,
        methods=methods,
        gatk_path=gatk_path,
        java_options=java_options,
    )
    try:
        run_pipeline(config)
    except PipelineError as error:
        raise click.ClickException(str(error)) from error


if __name__ == "__main__":
    run()
