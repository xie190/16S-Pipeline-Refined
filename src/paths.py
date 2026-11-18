                  

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class SamplePaths:
                               

    root: Path
    sample_name: str

    @property
    def debarcode_dir(self) -> Path:
        return self.root / "debarcode"

    @property
    def dedup_dir(self) -> Path:
        return self.root / "deduplicate"

    @property
    def align_dir(self) -> Path:
        return self.root / "align"

    @property
    def summary_json(self) -> Path:
        return self.root / "summary.json"

    def debarcode_file(self, suffix: str) -> Path:
        return self.debarcode_dir / f"{self.sample_name}_{suffix}"

    def dedup_file(self, suffix: str) -> Path:
        return self.dedup_dir / f"{self.sample_name}_{suffix}"

    def align_file(self, suffix: str) -> Path:
        return self.align_dir / f"{self.sample_name}_{suffix}"

    def create_directories(self) -> None:
        for directory in (self.root, self.debarcode_dir, self.dedup_dir, self.align_dir):
            directory.mkdir(parents=True, exist_ok=True)
