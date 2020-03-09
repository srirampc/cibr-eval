import argparse
import data_utils as DU


def merge_dfs(csv_file, json_files):
    pdf = DU.pandas_to_csv(json_files)
    pdf.to_csv(csv_file, encoding='utf-8')

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("out_csv_file",
                        help="Output CSV file")
    parser.add_argument("pandas_json_files", nargs='+',
                        help="List of pandas data frames to be merged in json format")
    args = parser.parse_args()
    print(args.out_csv_file, args.pandas_json_files)
    merge_dfs(args.out_csv_file, args.pandas_json_files)

if __name__ == '__main__':
    main()
