                                  

import sys
from pathlib import Path

import click
import pandas as pd

from src.commands import run_command
from src.constants import PACKAGE_DIR, TAXONOMY_LEVELS
from src.utils import export_feature


def export_qiime_method(
    qiime_dir: Path,
    result_dir: Path,
    method: str,
    sample_name: str,
    barcodes_file: Path,
) -> None:
    # Core function: re-export cell matrices for a selected method from existing QIIME2 results.
    source = qiime_dir / method
    if not source.exists():
        return
    destination = result_dir / "qiime" / method
    destination.mkdir(parents=True, exist_ok=True)
    export_feature(
        qiime_dir / f"{sample_name}_export_table/feature-table.tsv",
        source / "metadata.tsv",
        destination,
        barcodes_file,
        TAXONOMY_LEVELS,
    )


def export_pathseq(
    source: Path, destination: Path, sample_name: str, barcodes_file: Path
) -> None:
    # Core function: regenerate a genus-level cell matrix from existing PathSeq results.
    if not source.exists():
        return
    destination.mkdir(parents=True, exist_ok=True)
    command = [
        sys.executable,
        str(PACKAGE_DIR / "INVADEseq.py"),
        source / f"{sample_name}_16s_with_tags.bam",
        sample_name,
        barcodes_file,
        source / f"{sample_name}_pathseq.bam",
        source / f"{sample_name}_score_output.tsv",
        "gex.readname",
        "gex.unmap_cbub.bam",
        "gex.unmap_cbub.fasta",
        "gex.list",
        "gex.raw.readnamepath",
        "gex.genus.cell",
        "gex.genus.csv",
        "gex.validate.csv",
    ]
    run_command(command, cwd=destination)

    table = pd.read_csv(destination / "gex.genus.csv")
    table.barcode = table.barcode.str.replace(".*_", "", regex=True)
    table = table.set_index("barcode").T
    table.index.name = "Genus"
    table = table.astype(float)
    table.to_csv(destination / "feature_genus_cells.tsv", sep="\t")
    table.sum(axis=1).to_frame(name="Sum").sort_values(
        by="Sum", ascending=False
    ).to_csv(destination / "feature_genus_cells_sum.tsv", sep="\t")


def export_results(
    source_root: Path,
    sample_name: str,
    barcodes_file: Path,
    result_root: Path,
) -> None:
    # Core function: coordinate QIIME2 and PathSeq result exports.
    qiime_dir = source_root / "qiime"
    if qiime_dir.exists():
        for method in ("classify-consensus-vsearch", "classify-sklearn"):
            export_qiime_method(
                qiime_dir, result_root, method, sample_name, barcodes_file
            )
    export_pathseq(
        source_root / "pathseq", result_root / "pathseq", sample_name, barcodes_file
    )


@click.command()
@click.option("--outdir", type=click.Path(exists=True, file_okay=False), required=True)
@click.option("--samplename", required=True)
@click.option(
    "--barcodes_file",
    type=click.Path(exists=True, readable=True, dir_okay=False),
    required=True,
)
@click.option("--result_dir", type=click.Path(file_okay=False), default="")
def export_cell_feature(outdir, samplename, barcodes_file, result_dir=""):
    source_root = Path(outdir)
    result_root = Path(result_dir) if result_dir else source_root
    result_root.mkdir(parents=True, exist_ok=True)
    export_results(source_root, samplename, Path(barcodes_file), result_root)


if __name__ == "__main__":
    export_cell_feature()
