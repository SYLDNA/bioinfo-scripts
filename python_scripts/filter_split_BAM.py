import argparse 
import os
import logging
import pandas as pd
import pysam


# class TestArguments:
#     def __init__(self, mode):
#         self.input_bam = "inputs/DNA_merge_sorted_downsampled.bam"
#         self.metadata = "inputs/metadata.tsv"
#         if mode == "filter":
#             self.group_by = None
#             self.output_prefix = "output/filtered_bam/DNA_merge_sorted_downsampled" 
#         if mode == "split":
#             self.group_by = ['celltype', 'target']
#             self.output_prefix = "output/splitted_bams/DNA_merge_sorted_downsampled" 


def filter_bam(args):
    # Load Input Bam file
    in_bam = pysam.AlignmentFile(args.input_bam, "rb")
    
    # Initiate output BAM file
    fp_out = args.output_prefix + ".filtered.bam"
    out_bam = pysam.AlignmentFile(fp_out, "wb", template = in_bam)
    
    # Filter the input BAM according to the barcode whitelist, 
    # and write out the filtered reads into the output BAM
    df_meta = pd.read_csv(args.metadata, sep = "\t")
    whitelist_barcodes = df_meta['barcode'].values
    for read in in_bam.fetch():
        # Extract the barcode from BAM file
        barcode = read.query_name.query_name.split('_')[-2]
        # Write out the read if the barcode is in the whitelist
        if barcode in whitelist_barcodes:
            _ = out_bam.write(read)
        
    out_bam.close()


def split_bam(args):
    # Load in metadata file
    df_meta = pd.read_csv(args.metadata, sep = "\t")
    
    # Validate the columns for groupby 
    groupby_cols = args.group_by
    all_cols = df_meta.columns
    if not set(groupby_cols).issubset(all_cols):
        invalid_cols = set(groupby_cols) - set(all_cols)
        logging.error((f"Error: {invalid_cols} given by `--group-by` arguments can not be found in the metadata!" +
            " Please check names of the columns in your metadata file!"))
        logging.info("Exit.")
        exit(1)
    
    # Assign group for each barcode
    df_meta['group_label'] = df_meta[groupby_cols].apply(lambda lst: '.'.join([str(x) for x in lst]), axis = 1)
    
    # Set barcode as the index of the dataframe
    df_meta.set_index('barcode', inplace = True)

    # Load Input Bam file
    in_bam = pysam.AlignmentFile(args.input_bam, "rb")
    
    # Initiate output BAM files for each group
    out_dir = os.path.dirname(args.output_prefix)
    if out_dir != '':
        if not os.path.exists(out_dir):
            os.makedirs(out_dir)
    
    out_bams = {}
    all_groups = set(df_meta.group_label.values)
    for group_label in all_groups:
        fp_out = args.output_prefix + '.' + group_label + '.bam'
        out_bams[group_label] = pysam.AlignmentFile(fp_out, "wb", template = in_bam)
    
    # Assign the reads to the output BAMS according to their barcodes
    for read in in_bam.fetch():
        # Extract the barcode from BAM file
        barcode = read.query_name.split('_')[-2]
        # Write out the read if the barcode is in the whitelist
        if barcode in df_meta.index:
            group_label = df_meta.loc[barcode, 'group_label']
            out_bam = out_bams[group_label]
            _ = out_bam.write(read)
    
    # Close output BAMs
    for out_bam in out_bams.values():
        out_bam.close()
        
    return


def main():
    # Initiate a parser
    parser = argparse.ArgumentParser()

    # Add arugments
    parser.add_argument("-i", "--input-bam", type = str, metavar = "<FILE_PATH>", required = True,
                        help = "The path of the input BAM file, which must be indexed first." )
    parser.add_argument("-m", "--barcode-meta", dest = "metadata", 
                        type = str, metavar = "<FILE_PATH>", required = True,
                        help = ("The path of the metadata file that describes the annotation information for each barcode (eg. /input/path/metadata.tsv).\n"
                                "The file must at least contains a columns called 'barcode'."))
    parser.add_argument("--group-by", nargs = '+', type = str, default = None,
                        help = "List of columns (separated by space) used to classify barcodes into sub-groups. (eg. `--group-by celltype target`)")
    parser.add_argument("-o", "--output-prefix", type = str, metavar = "<PREFIX>", required = True,
                        help = ("Prefix of the output path (eg. /path/to/output/sample_name). For filter mode, <PREFIX>.filtered.bam will be automatically generated.\n" +
                                "For split mode, a seires of <PREFIX>.<GROUP_NAME>.bam will bed automatically generated."))

    # parse arguments 
    args = parser.parse_args()
    if args.group_by is None:
        filter_bam(args)
    else:
        split_bam(args)
    logging.info("Done.")
    
if __name__ == "__main__":     
	main()

# args = TestArguments(mode = "filter")
# filter_bam(args)

# args = TestArguments(mode = "split")
# split_bam(args)