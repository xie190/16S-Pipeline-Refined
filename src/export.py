import click

try:
    from .utils import convert_meta, export_feature
except ImportError:
    from utils import convert_meta, export_feature


def export_table(qiime_dir:str, samplename:str, barcodes_file:str):
    meta_tsv = f"{qiime_dir}/classify-sklearn/{samplename}_taxonomy/metadata.tsv"
    new_meta_tsv = f"{qiime_dir}/classify-sklearn/metadata.tsv"
    convert_meta(meta_tsv, new_meta_tsv)
    feature_table_tsv =  f"{qiime_dir}/{samplename}_export_table/feature-table.tsv"
    export_feature(feature_table_tsv, new_meta_tsv, f"{qiime_dir}/classify-sklearn", barcodes_file)

    meta_tsv = f"{qiime_dir}/classify-consensus-vsearch/{samplename}_taxonomy/metadata.tsv"
    new_meta_tsv = f"{qiime_dir}/classify-consensus-vsearch/metadata.tsv"
    convert_meta(meta_tsv, new_meta_tsv)
    feature_table_tsv =  f"{qiime_dir}/{samplename}_export_table/feature-table.tsv"
    export_feature(feature_table_tsv, new_meta_tsv, f"{qiime_dir}/classify-consensus-vsearch", barcodes_file)


@click.command("export table")
@click.option("--qiime_dir", type=str, required=True, help="qiime dir")
@click.option("--samplename", type=str, required=True, help="samplename")
@click.option("--barcode", "barcodes_file", type=click.Path(exists=True, readable=True, dir_okay=False), required=False, help="barcode")
def export(qiime_dir, samplename, barcodes_file):
    export_table(qiime_dir, samplename, barcodes_file)

if __name__ == "__main__":
    export()
