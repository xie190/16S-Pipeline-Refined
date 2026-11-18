import json
import shutil
import subprocess
from pathlib import Path

import click
import dnaio

from src.constants import FASTP_INSPECTION_READS, LEGACY_FASTP_ADAPTER, LEGACY_FASTP_PATH


def _resolve_fastp():
    # Optimization: prefer the fixed fastp path, then search PATH if it is unavailable.
    return str(LEGACY_FASTP_PATH) if LEGACY_FASTP_PATH.is_file() else shutil.which("fastp")


def _representative_read_length(lengths, configured_length):
    # Optimization: use the fifth-percentile length so one short read cannot lower the threshold.
    if not lengths:
        return configured_length
    ordered = sorted(lengths)
    percentile_index = max(0, int(len(ordered) * 0.05) - 1)
    return min(configured_length, ordered[percentile_index])


@click.command()
@click.option("--fq1", type=click.Path(exists=True, readable=True, dir_okay=False), required=True)
@click.option("--fq2", type=click.Path(exists=True, readable=True, dir_okay=False), required=True)
@click.option("--outfq1", type=click.Path(dir_okay=False), required=True)
@click.option("--outfq2", type=click.Path(dir_okay=False), required=True)
@click.option("--out_json", type=click.Path(dir_okay=False), required=True)
@click.option("--out_html", type=click.Path(dir_okay=False), required=True)
@click.option("--params", default="{}", show_default=True, help="JSON object containing extra fastp options")
@click.option("--chemistry", default="")
@click.option("--pipline", default="")
def run_fastp(fq1, fq2, outfq1, outfq2, out_json, out_html, chemistry, pipline, params):
    # Core function: assemble experiment-specific parameters and run paired-end FASTQ QC.
    try:
        params = json.loads(params)
    except json.JSONDecodeError as exc:
        raise click.BadParameter(f"invalid JSON: {exc}", param_hint="--params") from exc
    if not isinstance(params, dict):
        raise click.BadParameter("must be a JSON object", param_hint="--params")

    configured_length = int(params.get("length_required", 60))
    observed_lengths = []
    # Optimization: inspect the first N R1 lengths instead of repeatedly resetting the value to 60.
    with dnaio.open(file1=fq1, file2=fq2) as reads:
        for count, pair in enumerate(reads, start=1):
            observed_lengths.append(len(pair[0].sequence))
            if count >= FASTP_INSPECTION_READS:
                break

    if chemistry in ["DD_V2", "DDV2", "DDV1", "10X_3_V3.1", "DDVS"]:
        params["unqualified_percent_limit"] = 80
        if chemistry in ["DD_V2", "DDV2"]:
            params["n_base_limit"] = 10
    elif chemistry in ["MM", "MM-D"]:
        params["unqualified_percent_limit"] = 60

    params["length_required"] = _representative_read_length(
        observed_lengths, configured_length
    )
    if pipline == "seekoneFFPE":
        params["length_required"] = 40
        adapter_fasta = params.get("adapter_fasta")
        if not adapter_fasta:
            if LEGACY_FASTP_ADAPTER.is_file():
                params["adapter_fasta"] = str(LEGACY_FASTP_ADAPTER)
            else:
                raise click.BadParameter(
                    "seekoneFFPE requires adapter_fasta in --params because the legacy adapter file is unavailable",
                    param_hint="--params",
                )

    fastp = _resolve_fastp()
    if fastp is None:
        raise click.ClickException("fastp was not found in PATH")

    for output in (outfq1, outfq2, out_json, out_html):
        Path(output).parent.mkdir(parents=True, exist_ok=True)

    command = [fastp, "-i", fq1, "-I", fq2, "-o", outfq1, "-O", outfq2,
               "-j", out_json, "-h", out_html]
    for key, value in params.items():
        option = f"--{key}"
        if value is False:
            continue
        command.append(option)
        # Optimization: generate both valueless Boolean switches and value-bearing fastp options correctly.
        if value not in ("", None, True):
            command.append(str(value))

    click.echo(subprocess.list2cmdline(command), err=True)
    subprocess.run(command, check=True)


if __name__ == "__main__":
    run_fastp()
