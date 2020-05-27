import argparse
import data_utils


def ids2full(args):
    print(args)
    data_utils.download_metadata_from_ids(args.input_file, args.output_prefix)


def summary2full(args):
    print(args)
    data_utils.download_metadata_from_summary(args.input_files, args.output_prefix)


def summary_metadata(args):
    #print args.query_org
    data_utils.download_sra_summary("({}[ORGN]) AND (transcriptomic[SRC])".format(args.query_org),
                                    args.output_prefix)

def fetch_metadata(args):
    if not args.query_org: # len(args.query_org) == 0:
        data_utils.download_sra_metadata("(Arabidopsis thaliana[ORGN]) AND (transcriptomic[SRC])",
                                         "Athaliana_sra")
        #data_utils.download_sra_metadata("(Arabidopsis[ORGN]) AND (transcriptomic[SRC])",
        #                                 "Arabidopsis_sra")
    else:
        print(args.query_org)
        data_utils.download_sra_metadata(
            "({}[ORGN]) AND (transcriptomic[SRC])".format(args.query_org),
            args.output_prefix,
            args.write_esearch_results)

def main():
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(
        help="""Use summary/fetch to download summary or download full data.
                Use s2f to fetch data from summary
                Use i2f to fetch from a list of ids""")
    #
    parser_summary = subparsers.add_parser('summary', help='Download metadata summary')
    parser_summary.add_argument("query_org", help="Query organism")
    parser_summary.add_argument("output_prefix", help="Prefix to output file")
    parser_summary.set_defaults(func=summary_metadata)
    #
    parser_fetch = subparsers.add_parser('fetch', help='Fetch complete metadata')
    parser_fetch.add_argument("query_org", help="Query organism")
    parser_fetch.add_argument("output_prefix", help="Prefix to output file")
    parser_fetch.add_argument("-w", "--write_esearch_results",
                              action='store_true',
                              help="Indicator if esearch results should be written out")
    parser_fetch.set_defaults(func=fetch_metadata)
    #
    parser_s2f = subparsers.add_parser('s2f', help='Fetch from summary as input')
    parser_s2f.add_argument("output_prefix", help="Prefix to output file")
    parser_s2f.add_argument("input_files", nargs='+', help="List of input files")
    parser_s2f.set_defaults(func=summary2full)
    #
    parser_i2f = subparsers.add_parser('i2f', help='Fetch from entrez ids as input')
    parser_i2f.add_argument("input_file", help="Input files with list of enterz ids")
    parser_i2f.add_argument("output_prefix", help="Prefix to output file")
    parser_i2f.set_defaults(func=ids2full)
    args = parser.parse_args()
    args.func(args)
    #main(args.query_org, args.output_prefix, args.write_esearch_results)

if __name__ == '__main__':
    #print sys.argv[1:]
    main()
