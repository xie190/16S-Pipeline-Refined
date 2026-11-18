import click

def summary(detail, filter, output):
    # Core function: summarize raw, corrected, and filtered UMIs and read counts by barcode.
    import pandas as pd

    detail_df = pd.read_table(detail)
    if detail_df.empty:
        result = pd.DataFrame(columns=["reads", "umi_raw", "umi_dedup", "umi_filter"])
        result.index.name = "barcode"
        result.to_csv(output, sep='\t', index=True)
        return
    detail_df[['umi', 'umi_num']] = detail_df['umi'].str.split(':', expand=True)
    detail_df[['umi_raw', 'umi_raw_num']] = detail_df['umi_raw'].str.split(':', expand=True)
    detail_df['umi_num'] = detail_df['umi_num'].astype(int)
    detail_df['umi_raw_num'] = detail_df['umi_raw_num'].astype(int)

                                                                                                                                                       
    summary_df = detail_df.groupby("barcode").agg({'umi_raw_num': [('reads', 'sum')], 'umi_raw': [('umi_raw', 'nunique')], 'umi': [('umi_dedup', 'nunique')]})
    summary_df.columns = summary_df.columns.droplevel(0)

    filter_df = pd.read_table(filter)
                                                                                                          
    df_n50 = filter_df.loc[filter_df['num']>filter_df['threshold'], ].groupby('barcode').agg({'umi': 'nunique'})
                                                         
    df_n50.rename(columns={'umi': 'umi_filter'}, inplace=True)

    result = summary_df.join(df_n50, how="left")
    result.fillna(0, inplace=True)
                                                 
    result['umi_filter'] = result['umi_filter'].astype(int)

    result.to_csv(output, sep='\t', index=True)

@click.command("deduplicate summary")
@click.option("--detail", type=click.Path(exists=True, readable=True), help="detail file")
@click.option("--filter", type=click.Path(exists=True, readable=True), help="filter file")
@click.option("--output", help="output name, tsv format")
def run_summary(detail, filter, output):
    summary(detail, filter, output)

if __name__ == "__main__":
    run_summary()
