                       

from pathlib import Path


PACKAGE_DIR = Path(__file__).resolve().parent
TOOL_NAME = "16S-Pipeline-Refined"
TOOL_VERSION = "1.0.0"
SCUTIL_PATH = PACKAGE_DIR / "scutil"
DEFAULT_WHITELIST = PACKAGE_DIR / "barcode" / "P3CB.barcode.txt.gz"
ECOLI_REFERENCE = PACKAGE_DIR / "E_coli" / "bwa" / "ecoli.fa"

DEFAULT_METHOD = "classify-consensus-vsearch"
QIIME_METHODS = frozenset({"classify-consensus-vsearch", "classify-sklearn"})
SUPPORTED_METHODS = tuple(sorted(QIIME_METHODS | {"pathseq"}))

DADA2_TRIM_LEFT = 0
DADA2_TRUNC_LENGTH = 120
VSEARCH_IDENTITY = 0.96
VSEARCH_MIN_CONSENSUS = 0.7

UMI_EDIT_DISTANCE = 1
UMI_N50_RATIO = 0.02
MIN_SEQUENCE_LENGTH = 100
FASTP_INSPECTION_READS = 10_000
LEGACY_FASTP_PATH = Path("/PROJ2/FLOAT/fengshuyan/fastp/bin/fastp")
LEGACY_FASTP_ADAPTER = Path("/PROJ2/DATA/utils/files/fastp_adapter.fa")

DEFAULT_REVERSE_PRIMER = "TCACGRCACGAGCTGACGAC"
DEFAULT_READ_STRUCTURE = "17C12M+T"
TSO_SEQUENCE = "CCCATATAAGAAA;o=10;e=0.1"

TAXONOMY_LEVELS = ("Genus", "Family", "Order", "Class", "Phylum")
