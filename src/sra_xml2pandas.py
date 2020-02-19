import argparse
import data_utils as DU

def xml2pandas(outfn, infns):
    #print fnames
    pdfx = DU.xml_to_dfs(infns)
    if outfn.endswith("json"):
        pdfx.to_json(outfn)
    elif outfn.endswith("csv"):
        pdfx.to_csv(outfn)
    elif outfn.endswith("xlsx"):
        pdfx.to_excel(outfn)
    else:
        print("Output type not supported") 

def main():
    #fnames = sys.argv[1:]
    parser = argparse.ArgumentParser()
    parser.add_argument("output_file", help="Ouput Data Frame")
    parser.add_argument("input_files", nargs='+', help="Input XML Files")
    args = parser.parse_args()
    if len(args.input_files) >= 1:
        print("OUTPUT : ", args.output_file)
        print("INPUT : ", args.input_files)
        xml2pandas(args.output_file, args.input_files)
    else:
        #main("Arabidopsis_sra_1.json", ["Arabidopsis_sra_1.xml"])
        #main("Arabidopsis_sra_2.json", ["Arabidopsis_sra_2.xml"])
        xml2pandas("Arabidopsis_sra.json", ["Arabidopsis_sra_1.xml",
                                            "Arabidopsis_sra_2.xml"])
    #main("Athaliana_sra.json", ["Athaliana_sra_1.xml",
    #                            "Athaliana_sra_2.xml"])

if __name__ == '__main__':
    main()
