import re
import json
from enum import Enum
from pathlib import Path
from typing import Sequence, Union

import dnaio
import pysam
import xopen
from loguru import logger

try:
    from .commands import run_command
    from .constants import MIN_SEQUENCE_LENGTH, SCUTIL_PATH, TAXONOMY_LEVELS
    from .validation import check_dependencies, check_gatk, check_ref_data
except ImportError:
    from commands import run_command
    from constants import MIN_SEQUENCE_LENGTH, SCUTIL_PATH, TAXONOMY_LEVELS
    from validation import check_dependencies, check_gatk, check_ref_data

class CutadaptDiscard(Enum):
    DISCARD_TRIMMED = "--discard-trimmed"
    DISCARD_UNTRIMMED = "--discard-untrimmed"
    DISCARD_NONE = ""


def reverse_complement(sequence: str) -> str:
                     
    complement = {
        'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C',
        'R': 'Y', 'Y': 'R', 'S': 'S', 'W': 'W',
        'K': 'M', 'M': 'K', 'B': 'V', 'V': 'B',
        'D': 'H', 'H': 'D', 'N': 'N'
    }
    
                 
    reverse_comp = ''.join(complement.get(base, 'N') for base in reversed(sequence))
    
    return reverse_comp

def debarcode(
    fq1: Sequence[Union[str, Path]],
    fq2: Sequence[Union[str, Path]],
    outdir: Union[str, Path],
    threads: int,
    samplename: str,
    wl: Union[str, Path] = "",
    rs: str = "17C12M+T",
) -> None:
    # Core function: call scutil to extract and correct barcodes and UMIs from paired-end reads.
    logger.info("extract barcode...")
    cmd = [str(SCUTIL_PATH), "--fq1", *fq1, "--fq2", *fq2, "--rs", rs,
           "-w", wl, "-t", str(threads), "-o", f"{outdir}/{samplename}_"]
    run_command(cmd)

def trim_primer(fq1:str, fq2:str, samplename:str, outdir:str, forward_primer:str, reverse_primer:str, threads:int):
    forward_primer_rc = reverse_complement(forward_primer)
    reverse_primer_rc = reverse_complement(reverse_primer)
    with_primer_fq1 = outdir/f"{samplename}_with_primer_r1.fq.gz"
    with_primer_fq2 = outdir/f"{samplename}_with_primer_r2.fq.gz"
    primer_json = outdir/f"{samplename}_primer.json"
    cmd = ["cutadapt", "-a", f"{forward_primer}...{reverse_primer_rc}", "-A",
           f"^{reverse_primer}...{forward_primer_rc}", "--action", "none", "--trimmed-only",
           "-j", str(threads), "--json", str(primer_json), "-o", str(with_primer_fq1),
           "-p", str(with_primer_fq2), str(fq1), str(fq2)]
    run_command(cmd, capture_output=True)

def startswith_primer(fq:str, samplename:str, outdir:str, primer:str, threads:int,):
    # Core function: retain reads matching the reverse primer at the start position.
    with_primer_fq = outdir/f"{samplename}_with_primer_r2.fq.gz"
    primer_json = outdir/f"{samplename}_primer.json"
    cmd = ["cutadapt", "-g", primer, "--trimmed-only", "-j", str(threads), "--json",
           str(primer_json), "-o", str(with_primer_fq), str(fq)]
    run_command(cmd, capture_output=True)

def contain_sequence(
    fq:str, samplename:str, outdir:str, sequence:str, threads:int, action:str="none",
    minimum_length:int=MIN_SEQUENCE_LENGTH, discard:CutadaptDiscard=CutadaptDiscard.DISCARD_NONE
):
    # Core function: filter or trim target 16S/TSO sequences according to product type.
    with_sequence_fq = outdir/f"{samplename}_16S.fq.gz"
    primer_json = outdir/f"{samplename}_16S.json"
    cmd = ["cutadapt", "-a", sequence, "--action", action]
    if discard.value:
        cmd.append(discard.value)
    cmd.extend(["--minimum-length", str(minimum_length), "-j", str(threads), "--json",
                str(primer_json), "-o", str(with_sequence_fq), str(fq)])
    run_command(cmd, capture_output=True)

def fq2bam(fq:str, samplename:str, outdir:Path, threads:int):
    # Core function: convert FASTQ to BAM and sort by read name for streaming barcode deduplication.
    bam_file =  outdir/f"{samplename}.bam"
    run_command(["samtools", "import", "-s", str(fq), "-@", str(threads), "-o", str(bam_file)])

    sorted_bam_file = outdir/f"{samplename}_sorted.bam"
    run_command(["samtools", "sort", "-n", "-@", str(threads), str(bam_file), "-o", str(sorted_bam_file)])

def extract_barcode(fq: str, barcode_file:str):
    barcode_set = set()
    with dnaio.open(fq) as fh,\
        xopen.xopen(barcode_file, "w") as fh_out:
        for record in fh:
            barcode = record.name.split("_", 1)[0]
            if barcode not in barcode_set:
                fh_out.write(barcode + "\n")
                barcode_set.add(barcode)

def prepare_qiime_format_data(fq: str, outdir:Path, barcode_file:str=None):
    # Core function: generate QIIME2 EMP single-end sequences, barcode FASTQ, and sample metadata.
    # Optimization: deduplicate barcodes in insertion order for reproducible metadata and matrices.
    barcodes = {}
    data_dir = outdir / 'data'
    data_dir.mkdir(parents=True, exist_ok=True)

    qiime_fastq = f"{data_dir}/sequences.fastq.gz"
    qiime_barcodes_fastq = f"{data_dir}/barcodes.fastq.gz"
    qiime_meta = f"{outdir}/sample_metadata.tsv"

    if barcode_file:
        with xopen.xopen(barcode_file) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                if line.startswith("#"):
                    continue
                barcodes.setdefault(line, None)

    with dnaio.open(fq) as fh,\
        dnaio.open(qiime_fastq, qiime_barcodes_fastq,  mode="w") as fh_out:
        for record in fh:
            barcode = record.name.split("_", 1)[0]
            if barcode_file:
                if barcode in barcodes:
                    qiime_barcode_record = dnaio.SequenceRecord(
                        record.name,
                        barcode,
                        record.qualities[:len(barcode)]
                    )
                    fh_out.write(record, qiime_barcode_record)
            else:
                qiime_barcode_record = dnaio.SequenceRecord(
                        record.name,
                        barcode,
                        record.qualities[:len(barcode)]
                )
                barcodes.setdefault(barcode, None)
                fh_out.write(record, qiime_barcode_record)

    with open(qiime_meta, "w") as fh_out:
        fh_out.write("sample-id\tbarcode-sequence\n")
        for barcode in barcodes:
            fh_out.write(f"{barcode}\t{barcode}\n")


class SampleSummary:

    def __init__(self, filepath:str):
        self.filepath = filepath
        self.data = {}

    def save(self):
        with open(self.filepath, "w") as fh:
            json.dump(self.data, fh, indent=4)

    def barcode_summary(self, summary_file:str):
        data = {}
        with open(summary_file) as fh:
            total_num = 0
            valid_num = 0
            for line in fh:
                line = line.strip()
                if line:
                    if line.startswith("total_num"):
                        total_num = int(line.strip().split(":")[-1])
                    if line.startswith("valid_num"):
                        valid_num = int(line.strip().split(":")[-1])
            data["input"] = total_num
            data["with_barcode"] = valid_num
            if data["input"]:
                data["valid_barcode"] = round(data["with_barcode"] / data["input"], 5)
            self.data["barcode"] = data
        self.save()

    def primer_summary(self, summary_file:str, key:str=""):
        data = {}
        with open(summary_file) as fh:
            tmp = json.load(fh)
            data["input"] = tmp["read_counts"]["input"]
            data["output"] = tmp["read_counts"]["output"]
                                                                             
                                                                                    
            if tmp["read_counts"].get("read1_with_adapter"):
                data["r1_adapter"] = tmp["read_counts"]["read1_with_adapter"]
                data["valid_r1_adapter"] = round(data["r1_adapter"] / data["input"], 5)
            if tmp["read_counts"].get("read2_with_adapter"):
                data["r2_adapter"] = tmp["read_counts"]["read2_with_adapter"]
                data["valid_r2_adapter"] = round(data["r2_adapter"] / data["input"], 5)
            if key:
                self.data[key] = data
            else:
                self.data["adapter"] = data
        self.save()

    def host_summary(self, summary_file:str):
        data = {}
        with open(summary_file) as fh:
            total = 0
            unmapped_num = 0
            for line in fh:
                line = line.strip()
                if "Number of input reads |" in line:
                    total = int(line.split("|")[-1])
                if "Number of reads unmapped: too many mismatches |" in line:
                    unmapped_num += int(line.split("|")[-1])
                if "Number of reads unmapped: too short |" in line:
                    unmapped_num += int(line.split("|")[-1])
                if "Number of reads unmapped: other |" in line:
                    unmapped_num += int(line.split("|")[-1])
            data["input"] = total
            data["umapped"] = unmapped_num
            data["valid_host"] = 0 if not total else round(1 - unmapped_num/total, 5)
            self.data["host"] = data
        self.save()

    def structure_summary(self, summary_file:str):
        data = {}
        with open(summary_file) as fh:
            total = 0
            primary = 0
            mapped = 0
            primary_mapped = 0
            for line in fh:
                line = line.strip()
                if line.endswith("in total (QC-passed reads + QC-failed reads)"):
                    total = int(line.split("+")[0])

                if line.endswith(" primary"):
                    primary = int(line.split("+")[0])

                if re.search(r"\d+ mapped \(", line):
                    mapped =  int(line.split("+")[0])

                if re.search(r"\d+ primary mapped \(", line):
                    primary_mapped =  int(line.split("+")[0])

            data["total"] = total
            data["primary"] = primary
            data["mapped"] = mapped
            data["primary_mapped"] = primary_mapped
            data["valid_mapped"] = 0 if not total else round(mapped/total, 5)
            self.data["structure"] = data
        self.save()


def add_tags_to_bam(input_bam, output_bam):
    # Core function: parse CB/UB values from read names and write the BAM tags required by PathSeq.
    with pysam.AlignmentFile(input_bam, "rb", check_sq=False) as infile,\
         pysam.AlignmentFile(output_bam, "wb", template=infile) as outfile:

        for read in infile:
                       
            try:
                read_id_parts = read.query_name.split('_', 3)
                cb_tag = read_id_parts[0]                     
                ub_tag = read_id_parts[1]                
                original_query_name = read_id_parts[-1]  

                           
                read.set_tag('CB', cb_tag)
                read.set_tag('UB', ub_tag)

                              
                read.query_name = original_query_name

                                 
                outfile.write(read)
            except IndexError:
                print(f"Warning: Could not parse read ID {read.query_name}. Skipping this read.")
                continue

def convert_meta(meta_tsv:str, new_meta_tsv:str):
    # Optimization: tolerate empty or incomplete taxonomy and label missing ranks as Unassigned_*.
    with open(meta_tsv) as fh_in,\
        open(new_meta_tsv, "w") as fh_out:
        _header = fh_in.readline()
        fh_out.write(
            '\t'.join(['Feature ID', 'Domain', 'Phylum', 'Class', 'Order', 'Family', 'Genus', 'Species', 'Consensus']) + "\n"
        )
        unassigned_taxon = "\t".join(["Unassigned"] * 7)
        for line in fh_in:
            if line.startswith("#"):
                continue
            tmp = line.rstrip("\n").split("\t")
            if len(tmp) < 3:
                logger.warning("Skip malformed taxonomy row: {}", line.rstrip())
                continue
            taxonomy = tmp[1].strip()
            if not taxonomy or taxonomy == "Unassigned":
                fh_out.write(f"{tmp[0]}\t{unassigned_taxon}\t{tmp[-1]}\n")
            else:
                d = {}
                for item in taxonomy.split(";"):
                    item = item.strip()
                    if "__" in item:
                        rank, value = item.split("__", 1)
                        if rank in "dpcofgs" and value:
                            d[rank] = value
                taxon = "\t".join(
                    d.get(k, f"Unassigned_{k}") for k in "dpcofgs"
                )
                fh_out.write(f"{tmp[0]}\t{taxon}\t{tmp[-1]}\n")

def export_feature(feature_table_tsv:str, new_meta_tsv:str, outdir:str, barcodes_file:str, levels=None):
    # Core function: aggregate ASV abundance by taxonomic rank and export cell-by-taxon matrices.
    import pandas as pd
    if levels is None:
        levels = TAXONOMY_LEVELS
    feature_table = pd.read_table(feature_table_tsv, skiprows=1)
        # Optimization: read barcodes once and preserve their order instead of using an unordered set.
    meta_table = pd.read_table(new_meta_tsv)
    data = pd.merge(feature_table.loc[:,"#OTU ID"], meta_table, left_on="#OTU ID", right_on="Feature ID", how="left")
    abundance = feature_table.drop(columns=["#OTU ID"])
    barcodes = None
    if barcodes_file:
        requested = []
        seen = set()
        with xopen.xopen(barcodes_file) as fh:
            for line in fh:
                barcode = line.strip()
                if barcode and not barcode.startswith("#") and barcode not in seen:
                    requested.append(barcode)
                    seen.add(barcode)
                                   
        barcodes = [barcode for barcode in requested if barcode in abundance.columns]

    for level in levels:
        df_l = abundance.groupby(data[level], dropna=False, sort=True).sum()
        df_l.index.name = level

        df_l.to_csv(f"{outdir}/feature_{level.lower()}.tsv", sep="\t")
        df_l.sum(axis=1).to_frame(name="Sum").sort_values(by="Sum", ascending=False).to_csv(f"{outdir}/feature_{level.lower()}_sum.tsv", sep="\t")

        df_l_without_Unassigned = df_l.loc[~df_l.index.isin(["Unassigned", f"Unassigned_{level.lower()[0]}"])]
        df_l_without_Unassigned.to_csv(f"{outdir}/feature_{level.lower()}_without_Unassigned.tsv", sep="\t")
        df_l_without_Unassigned.sum(axis=1).to_frame(name="Sum").sort_values(by="Sum", ascending=False).to_csv(f"{outdir}/feature_{level.lower()}_without_Unassigned_sum.tsv", sep="\t")
        
        if barcodes is not None:
            df_l.loc[:, barcodes].to_csv(f"{outdir}/feature_{level.lower()}_cells.tsv", sep="\t")
            tmp_df = df_l.loc[:, barcodes].sum(axis=1).to_frame(name="Sum").sort_values(by="Sum", ascending=False)
            tmp_df.loc[tmp_df["Sum"] > 0, :].to_csv(f"{outdir}/feature_{level.lower()}_cells_sum.tsv", sep="\t")

            df_l_without_Unassigned.loc[:, barcodes].to_csv(f"{outdir}/feature_{level.lower()}_cells_without_Unassigned.tsv", sep="\t")
            tmp_df_without_Unassigned = df_l_without_Unassigned.loc[:, barcodes].sum(axis=1).to_frame(name="Sum").sort_values(by="Sum", ascending=False)
            tmp_df_without_Unassigned.loc[tmp_df_without_Unassigned["Sum"] > 0, :].to_csv(f"{outdir}/feature_{level.lower()}_cells_without_Unassigned_sum.tsv", sep="\t")

                                                                                             
                         
                                                                  

                                              
                                                                                                                       
                                                  

                                 
                                          
                                                              
                                                                                                                                          

                                                  
                                   
                                            
                                                                
                                                                                                                                            

                       
                              
                                                
                             
                                                
                                                         
                                                                                         
                                                                                                                                                                     
                                                                                           
                                                                                                                                                                       
