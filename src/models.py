             

from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Sequence, Tuple


@dataclass(frozen=True)
class PipelineConfig:
                            

    fq1: Tuple[Path, ...]
    fq2: Tuple[Path, ...]
    sample_name: str
    forward_primer: Optional[str]
    reverse_primer: str
    output_root: Path
    whitelist: Path
    read_structure: str
    barcodes_file: Optional[Path]
    reference_dir: Path
    threads: int
    methods: Tuple[str, ...]
    gatk_path: str
    java_options: str

    @classmethod
    def create(
        cls,
        fq1: Sequence[str],
        fq2: Sequence[str],
        sample_name: str,
        forward_primer: Optional[str],
        reverse_primer: str,
        output_root: Path,
        whitelist: str,
        read_structure: str,
        barcodes_file: Optional[str],
        reference_dir: str,
        threads: int,
        methods: Sequence[str],
        gatk_path: str,
        java_options: str,
    ) -> "PipelineConfig":
        return cls(
            fq1=tuple(Path(value) for value in fq1),
            fq2=tuple(Path(value) for value in fq2),
            sample_name=sample_name,
            forward_primer=forward_primer,
            reverse_primer=reverse_primer,
            output_root=Path(output_root),
            whitelist=Path(whitelist),
            read_structure=read_structure,
            barcodes_file=Path(barcodes_file) if barcodes_file else None,
            reference_dir=Path(reference_dir),
            threads=threads,
            methods=tuple(methods),
            gatk_path=gatk_path,
            java_options=java_options,
        )
