import gzip
from collections import Counter, defaultdict
from contextlib import ExitStack

import click
import pysam
from loguru import logger
from umi_tools import UMIClusterer

try:
    from .constants import UMI_EDIT_DISTANCE, UMI_N50_RATIO
except ImportError:
    from constants import UMI_EDIT_DISTANCE, UMI_N50_RATIO

clusterer = UMIClusterer(cluster_method="directional")


def cal_n50(counts: Counter) -> int:
    # Core function: return the UMI read count at which cumulative reads reach 50 percent.
    total = sum(counts.values())
    cumulative = 0
    for _umi, value in counts.most_common():
        cumulative += value
        if cumulative >= total / 2:
            return value
    return 0


def _open_text(path, stack: ExitStack):
                                         
    opener = gzip.open if str(path).endswith(".gz") else open
    return stack.enter_context(opener(path, "wt"))


def _quality_score(qualities) -> tuple:
    # Core function: rank representative sequences deterministically by mean and minimum quality.
    if not qualities:
        return (0.0, 0)
    return (sum(qualities) / len(qualities), min(qualities))


def _select_cluster_record(cluster, sequence_counts, representative_records):
    # Optimization: select the most frequent sequence across the full corrected UMI cluster.
    cluster_counts = Counter()
    best_record_by_sequence = {}

    for member_umi in cluster:
        cluster_counts.update(sequence_counts[member_umi])
        for sequence, record in representative_records[member_umi].items():
            previous = best_record_by_sequence.get(sequence)
            if previous is None or _quality_score(record[1]) > _quality_score(previous[1]):
                best_record_by_sequence[sequence] = record

    sequence = max(
        cluster_counts,
        key=lambda value: (
            cluster_counts[value],
            *_quality_score(best_record_by_sequence[value][1]),
            value,
        ),
    )
    return best_record_by_sequence[sequence]


def _flush_barcode(
    barcode,
    reads_counter,
    sequence_counts,
    representative_records,
    out_fh,
    detail_fh,
    filter_fh,
):
    # Core function: perform directional UMI clustering, filtering, and output for one barcode.
    if barcode is None or not reads_counter:
        return

    umi_counts = dict(reads_counter)
    final_umis = clusterer(umi_counts, threshold=UMI_EDIT_DISTANCE)

    corrected_counts = Counter()
    clusters_by_representative = {}
    for cluster in final_umis:
        representative = cluster[0]
        clusters_by_representative[representative] = cluster
        corrected_counts[representative] = sum(umi_counts[member] for member in cluster)

        if detail_fh:
            for member in cluster[1:]:
                detail_fh.write(
                    f"{barcode}\t{representative.decode()}:{umi_counts[representative]}\t"
                    f"{member.decode()}:{umi_counts[member]}\n"
                )
            # Core function: record the representative UMI so the detail table covers the complete cluster.
            detail_fh.write(
                f"{barcode}\t{representative.decode()}:{umi_counts[representative]}\t"
                f"{representative.decode()}:{umi_counts[representative]}\n"
            )
    # Optimization: apply the same N50 threshold to every barcode, including the final barcode.
    filter_threshold = max(cal_n50(corrected_counts) * UMI_N50_RATIO, 1)

    for umi, read_num in corrected_counts.most_common():
        if filter_fh:
            filter_fh.write(f"{barcode}\t{umi.decode()}\t{read_num}\t{filter_threshold:.2f}\n")
        # Core function: output only UMIs whose read counts are strictly greater than the threshold.
        if read_num > filter_threshold:
            name, qualities, sequence = _select_cluster_record(
                clusters_by_representative[umi], sequence_counts, representative_records
            )
            quality_string = "".join(chr(value + 33) for value in qualities)
            out_fh.write(f"@{name}\n{sequence}\n+\n{quality_string}\n")


def dedup(bam_file, out_file, detail_file, filter_file):
    # Core function: stream a name-sorted BAM by barcode and write representative molecules to FASTQ.
    default_verbosity = pysam.set_verbosity(0)
    try:
        bam = pysam.AlignmentFile(bam_file, "rb", check_sq=False)
    finally:
        pysam.set_verbosity(default_verbosity)

    invalid_read_names = 0
    with ExitStack() as stack:
        stack.callback(bam.close)
        out_fh = _open_text(out_file, stack)
        detail_fh = _open_text(detail_file, stack) if detail_file else None
        filter_fh = _open_text(filter_file, stack) if filter_file else None

        if detail_fh:
            detail_fh.write("barcode\tumi\tumi_raw\n")
        if filter_fh:
            filter_fh.write("barcode\tumi\tnum\tthreshold\n")

        reads_counter = Counter()
        sequence_counts = defaultdict(Counter)
        representative_records = defaultdict(dict)
        # Optimization: retain sequence counts and best-quality representatives instead of all read objects.
        previous_barcode = None

        for read in bam:
            if not read.query_name:
                invalid_read_names += 1
                continue
            parts = read.query_name.split("_", maxsplit=2)
            if len(parts) != 3 or not parts[0] or not parts[1]:
                # Optimization: count and skip malformed read names instead of aborting the sample.
                invalid_read_names += 1
                continue

            barcode, umi_text, _original_name = parts
            umi = umi_text.encode()

            if previous_barcode is not None and barcode != previous_barcode:
                _flush_barcode(
                    previous_barcode,
                    reads_counter,
                    sequence_counts,
                    representative_records,
                    out_fh,
                    detail_fh,
                    filter_fh,
                )
                reads_counter = Counter()
                sequence_counts = defaultdict(Counter)
                representative_records = defaultdict(dict)

            previous_barcode = barcode
            sequence = read.query_sequence
            qualities = tuple(read.query_qualities or ())
            reads_counter[umi] += 1
            sequence_counts[umi][sequence] += 1

            candidate = (read.query_name, qualities, sequence)
            previous = representative_records[umi].get(sequence)
            if previous is None or _quality_score(qualities) > _quality_score(previous[1]):
                representative_records[umi][sequence] = candidate

        _flush_barcode(
            previous_barcode,
            reads_counter,
            sequence_counts,
            representative_records,
            out_fh,
            detail_fh,
            filter_fh,
        )

    if invalid_read_names:
        logger.warning("Skipped {} reads with invalid query names", invalid_read_names)


@click.command()
@click.option("--bam", "-b", type=click.Path(exists=True, readable=True), required=True)
@click.option("--out", "-o", required=True)
@click.option("--detail", "-d", default=None)
@click.option("--filter", "-f", default=None)
def main(bam: str, out: str, detail: str, filter: str):
    dedup(bam, out, detail, filter)


if __name__ == "__main__":
    main()
