                   

import re
import shutil
import subprocess
from pathlib import Path
from typing import Dict, Iterable, Mapping

from loguru import logger

try:
    from .commands import command_prefix
    from .constants import QIIME_METHODS
    from .errors import DependencyError, InputDataError, ReferenceDataError
except ImportError:
    from commands import command_prefix
    from constants import QIIME_METHODS
    from errors import DependencyError, InputDataError, ReferenceDataError


SAFE_SAMPLE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")


def validate_sample_name(sample_name: str) -> None:
    if SAFE_SAMPLE_NAME.fullmatch(sample_name) is None:
        logger.warning(
            "Sample name {!r} contains non-standard characters; continuing for legacy compatibility",
            sample_name,
        )


def validate_fastq_pairs(fq1: Iterable[Path], fq2: Iterable[Path]) -> None:
    read1 = tuple(fq1)
    read2 = tuple(fq2)
    if len(read1) != len(read2):
        raise InputDataError("fq1 and fq2 must have the same number of files")
    overlap = set(read1) & set(read2)
    if overlap:
        raise InputDataError(f"fq1 and fq2 have overlapping files: {sorted(overlap)}")


def check_dependencies(methods: Iterable[str]) -> None:
    # Optimization: check required programs before analysis so missing tools fail early.
    required = {"bwa", "cutadapt", "samtools"}
    if QIIME_METHODS & set(methods):
        required.update({"biom", "qiime"})
    missing = sorted(program for program in required if shutil.which(program) is None)
    if missing:
        raise DependencyError(
            f"Required executables are not available in PATH: {', '.join(missing)}"
        )


def check_gatk(gatk_path: str) -> None:
    result = subprocess.run(
        command_prefix(gatk_path) + ["--version"], text=True, check=False, capture_output=True
    )
    if result.returncode != 0:
        raise DependencyError(result.stderr.strip() or f"Unable to execute {gatk_path}")
    if "4.6.1" not in result.stdout:
        message = f"GATK version 4.6.1 is required, but {result.stdout.strip()} is installed"
        logger.error(message)
        raise DependencyError(message)


def _require_files(directory: Path, names: Iterable[str]) -> Dict[str, Path]:
    result = {}
    for name in names:
        path = directory / name
        if not path.exists():
            raise ReferenceDataError(f"Reference data file {path} does not exist")
        result[name] = path
    return result


def check_ref_data(
    reference_dir: Path, methods: Iterable[str], gatk_path: str
) -> Mapping[str, Mapping[str, Path]]:
    # Core function: validate method-specific reference files and return a unified path mapping.
    root = Path(reference_dir).expanduser().resolve()
    selected = set(methods)
    references = {}

    if "pathseq" in selected:
        check_gatk(gatk_path)
        references["pathseq"] = _require_files(
            root / "pathseq",
            (
                "pathseq_host.bfi",
                "pathseq_host.fa.img",
                "pathseq_microbe.dict",
                "pathseq_microbe.fa.img",
                "pathseq_taxonomy.db",
            ),
        )
    if "classify-sklearn" in selected:
        references["sklearn"] = _require_files(
            root / "sklearn", ("gg_2022_10_backbone_full_length.nb.qza",)
        )
    if "classify-consensus-vsearch" in selected:
        references["vsearch"] = _require_files(
            root / "vsearch", ("silva-138-99-seqs.qza", "silva-138-99-tax.qza")
        )
    return references
