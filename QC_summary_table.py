                                         

import json
from dataclasses import dataclass
from pathlib import Path
from typing import List, Tuple

import click
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class QCMetrics:
    sample_name: str
    raw_reads: int
    raw_bases: float
    clean_reads: int
    clean_bases: float
    clean_ratio: float
    q20: float
    q30: float
    gc_content: float
    positive_cells: int
    number_of_reads: int
    mean_read_pairs_per_cell: int
    total_umis_detected: int
    median_umi_counts_per_cell: int
    fraction_reads_in_cells: float
    sequencing_saturation: float
    valid_barcodes: float
    q30_bases_in_barcode: float
    q30_bases_in_umi: float


@dataclass(frozen=True)
class QCPaths:
    input_root: Path
    sample_name: str

    @property
    def fastp_json(self) -> Path:
        return self.input_root / "fastp" / self.sample_name / f"{self.sample_name}_fastp.json"

    @property
    def sample_root(self) -> Path:
        return self.input_root / "16s" / self.sample_name

    @property
    def phylum_table(self) -> Path:
        return self.sample_root / "qiime" / "classify-consensus-vsearch" / "feature_phylum_cells.tsv"

    @property
    def dedup_summary(self) -> Path:
        return self.sample_root / "deduplicate" / f"{self.sample_name}_summary.tsv.gz"

    @property
    def barcode_summary(self) -> Path:
        return self.sample_root / "debarcode" / f"{self.sample_name}_summary.txt"

    def quality_table(self, read: str) -> Path:
        return self.sample_root / "debarcode" / f"{self.sample_name}_{read}_qual_stat.csv"

    @property
    def output_csv(self) -> Path:
        return self.input_root / f"{self.sample_name}_QC_summary_table.csv"


def read_fastp_metrics(path: Path) -> Tuple[int, float, int, float, float, float, float, float]:
    with path.open() as handle:
        summary = json.load(handle)["summary"]
    before = summary["before_filtering"]
    after = summary["after_filtering"]
    return (
        int(before["total_reads"] / 2),
        before["total_bases"] / 1e9,
        int(after["total_reads"] / 2),
        after["total_bases"] / 1e9,
        after["total_bases"] / before["total_bases"] * 100,
        after["q20_rate"] * 100,
        after["q30_rate"] * 100,
        after["gc_content"] * 100,
    )


def read_cell_metrics(path: Path) -> Tuple[List[str], int, int, int]:
    # Core function: remove unassigned phyla and count positive cells and UMIs.
    table = pd.read_csv(path, sep="\t")
    table = table[~table["Phylum"].isin(["Unassigned", "Unassigned_p"])]
    umi_counts = table.iloc[:, 1:].sum(axis=0)
    positive = umi_counts[umi_counts > 0]
    median = int(round(np.median(positive))) if len(positive) else 0
    return positive.index.tolist(), len(positive), int(umi_counts.sum()), median


def read_dedup_metrics(path: Path, positive_cells: List[str]) -> Tuple[float, float]:
    # Core function: calculate the fraction of reads in cells and sequencing saturation.
    table = pd.read_csv(path, sep="\t")
    reads_sum = table["reads"].sum()
    reads_in_cells = table[table["barcode"].isin(positive_cells)]["reads"].sum()
    fraction = reads_in_cells / reads_sum * 100 if reads_sum > 0 else 0
    saturation = 1 - table["umi_dedup"].sum() / reads_sum if reads_sum > 0 else 0
    return fraction, saturation * 100


def read_valid_barcode_rate(path: Path) -> float:
    total_num = None
    valid_num = None
    with path.open() as handle:
        for line in handle:
            if line.startswith("total_num:"):
                total_num = int(line.strip().split(":")[1])
            elif line.startswith("valid_num:"):
                valid_num = int(line.strip().split(":")[1])
    if total_num and valid_num is not None:
        return valid_num / total_num * 100
    return 0


def read_quality_matrix(path: Path) -> np.ndarray:
    return pd.read_csv(path).iloc[:, 1:].values


def calculate_q30_rates(read1: np.ndarray, read2: np.ndarray) -> Tuple[float, float]:
    # Core function: calculate Q30 rates for the defined 17-bp barcode and 12-bp UMI regions.
    barcode_numerator = read1[0:17, 31:41].sum() + read2[0:17, 31:41].sum()
    barcode_denominator = read1[0:17, 0:41].sum() + read2[0:17, 0:41].sum()
    umi_numerator = read1[17:29, 31:41].sum() + read2[17:29, 31:41].sum()
    umi_denominator = read1[17:29, 0:41].sum() + read2[17:29, 0:41].sum()
    barcode_rate = barcode_numerator / barcode_denominator * 100 if barcode_denominator > 0 else 0
    umi_rate = umi_numerator / umi_denominator * 100 if umi_denominator > 0 else 0
    return barcode_rate, umi_rate


def collect_metrics(paths: QCPaths) -> QCMetrics:
    # Core function: aggregate fastp, classification, deduplication, barcode, and base-quality metrics.
    raw_reads, raw_bases, clean_reads, clean_bases, clean_ratio, q20, q30, gc = read_fastp_metrics(paths.fastp_json)
    positive_cells, positive_count, total_umis, median_umis = read_cell_metrics(paths.phylum_table)
    fraction, saturation = read_dedup_metrics(paths.dedup_summary, positive_cells)
    valid_barcodes = read_valid_barcode_rate(paths.barcode_summary)
    barcode_q30, umi_q30 = calculate_q30_rates(
        read_quality_matrix(paths.quality_table("r1")),
        read_quality_matrix(paths.quality_table("r2")),
    )
    mean_reads = int(round(clean_reads / positive_count)) if positive_count > 0 else 0
    return QCMetrics(
        paths.sample_name,
        raw_reads,
        raw_bases,
        clean_reads,
        clean_bases,
        clean_ratio,
        q20,
        q30,
        gc,
        positive_count,
        clean_reads,
        mean_reads,
        total_umis,
        median_umis,
        fraction,
        saturation,
        valid_barcodes,
        barcode_q30,
        umi_q30,
    )


def output_rows(metrics: QCMetrics):
    return (
        ("Sample_name", metrics.sample_name),
        ("Raw_reads", str(metrics.raw_reads)),
        ("Raw_bases(G)", f"{metrics.raw_bases:.2f}"),
        ("Clean_reads", str(metrics.clean_reads)),
        ("Clean_bases(G)", f"{metrics.clean_bases:.2f}"),
        ("Clean_ratio(%)", f"{metrics.clean_ratio:.2f}"),
        ("Q20(%)", f"{metrics.q20:.2f}"),
        ("Q30(%)", f"{metrics.q30:.2f}"),
        ("GC_content(%)", f"{metrics.gc_content:.2f}"),
        ("16S_Number_of_Positive_Cells", str(metrics.positive_cells)),
        ("16S_Number_of_Reads", str(metrics.number_of_reads)),
        ("16S_Mean_Read_Pairs_per_Cell", str(metrics.mean_read_pairs_per_cell)),
        ("16S_Total_UMIs_Detected", str(metrics.total_umis_detected)),
        ("16S_Median_UMI_Counts_per_Cell", str(metrics.median_umi_counts_per_cell)),
        ("16S_Fraction_Reads_in_Cells(%)", f"{metrics.fraction_reads_in_cells:.2f}"),
        ("16S_Sequencing_Saturation(%)", f"{metrics.sequencing_saturation:.2f}"),
        ("16S_Valid_Barcodes(%)", f"{metrics.valid_barcodes:.2f}"),
        ("16S_Q30_Bases_in_Barcode(%)", f"{metrics.q30_bases_in_barcode:.2f}"),
        ("16S_Q30_Bases_in_UMI(%)", f"{metrics.q30_bases_in_umi:.2f}"),
    )


def write_metrics(metrics: QCMetrics, output: Path) -> None:
    with output.open("w", encoding="utf-8") as handle:
        for header, value in output_rows(metrics):
            handle.write(f"{header},{value}\n")


@click.command()
@click.option("--samplename", required=True, help="Sample name")
@click.option("--input_folder", type=click.Path(exists=True, file_okay=False), required=True)
def main(samplename: str, input_folder: str) -> None:
    paths = QCPaths(Path(input_folder), samplename)
    write_metrics(collect_metrics(paths), paths.output_csv)


if __name__ == "__main__":
    main()
