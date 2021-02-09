import sklearn
import argparse
import json
import sys
import sklearn.metrics as skm
import pandas as pd
import numpy as np


def as_float(value):
    try:
        rx = float(value)
        return rx
    except ValueError:
        return 0.0
    
def compute_aupr_df(gs_df, predict_df):
    #print(gs_df.columns, gs_df.shape, predict_df.columns, predict_df.shape)
    combo_df = gs_df.merge(predict_df, how='outer', on = ["TF", "TARGET"])
    combo_df.fillna(0.0, inplace=True)
    i_shape = [gs_df.shape, predict_df.shape, combo_df.shape]
    i_rpr = [
        #skm.roc_auc_score(gs_df.twt, np.abs(predict_df.pwt.to_numpy())),
        #skm.average_precision_score(gs_df.twt, np.abs(predict_df.pwt.to_numpy())),
        skm.roc_auc_score(combo_df.twt, np.abs(combo_df.pwt.to_numpy())),
        skm.average_precision_score(combo_df.twt, np.abs(combo_df.pwt.to_numpy()))
        ] 
    
    gs_df = gs_df.loc[gs_df.TF != gs_df.TARGET]
    predict_df = predict_df.loc[predict_df.TF != predict_df.TARGET]
    combo_df = gs_df.merge(predict_df, how='outer', on = ["TF", "TARGET"])
    combo_df.fillna(0.0, inplace=True)
    u_shape = [gs_df.shape, predict_df.shape, combo_df.shape]
    u_rpr = [
        #skm.roc_auc_score(gs_df.twt, np.abs(predict_df.pwt.to_numpy())),
        #skm.average_precision_score(gs_df.twt, np.abs(predict_df.pwt.to_numpy())),
        skm.roc_auc_score(combo_df.twt, np.abs(combo_df.pwt.to_numpy())),
        skm.average_precision_score(combo_df.twt, np.abs(combo_df.pwt.to_numpy()))
        ]
    return i_shape + i_rpr + u_shape + u_rpr


def compute_aupr(gs_file, predict_file):
    gs_df = pd.read_csv(gs_file, sep="\t", names=["TF", "TARGET", "twt"])
    predict_df = pd.read_csv(predict_file, sep="\t", names=["TF", "TARGET", "pwt"] )
    return compute_aupr_df(gs_df, predict_df)

def aracne_convert(network_file, gs_file): 
    with open(gs_file) as gsx:
        glines = [x.strip().split() for x in gsx]

    tf_lst = list(dict.fromkeys([x[0] for x in glines]))
    gene_lst = list(dict.fromkeys([x[1] for x in glines]))

    df = pd.read_csv(network_file, sep="\t")
    df.rename(columns={'Regulator': 'TF', 'Target' : 'TARGET', 'MI': 'pwt'}, inplace=True)
    t1 = df.loc[df['TF'].isin(tf_lst)]
    odf = t1.loc[t1['TARGET'].isin(gene_lst)]
    #print(odf.columns, odf.shape)
    #odf.to_csv(out_cmp_file, "\t", index=False, header=False)
    return odf

def grnboost_convert(network_file, gs_file):
    with open(gs_file) as gsx:
        glines = [x.strip().split() for x in gsx]

    tf_lst = list(dict.fromkeys([x[0] for x in glines]))
    gene_lst = list(dict.fromkeys([x[1] for x in glines]))

    df = pd.read_csv(network_file, sep="\t", names=["TF", "TARGET", "pwt"])
    #print(df.columns, df.shape)
    t1 = df.loc[df['TF'].isin(tf_lst)]
    odf = t1.loc[t1['TARGET'].isin(gene_lst)]
    #print(odf.columns, odf.shape)
    #odf.to_csv(out_cmp_file, "\t", index=False, header=False)
    return odf

def tsv_convert(network_file, gs_file):
    gene_wt = {}
    with open(network_file) as ifx:
        rlines = [lx.strip().split() for lx in ifx]
        gene_wt = {(x[0], x[1]): as_float(x[2]) for x in rlines}
    net_edges = []
    counts1 = 0
    counts2 = 0
    with open(gs_file) as gsfx:
        for line in gsfx:
            elts = line.strip().split()
            tf = elts[0]
            gene = elts[1]
            if (tf, gene) in gene_wt:
                counts1 += 1
                wt = gene_wt[(tf, gene)]
                net_edges.append((tf, gene, wt))
            elif (gene, tf) in gene_wt:
                counts1 += 1
                wt = gene_wt[(gene, tf)]
                net_edges.append((tf, gene, wt))
            else:
                counts2 += 1
    odf = pd.DataFrame(data=net_edges, columns=["TF", "TARGET", "pwt"])
    #print(odf.columns, odf.shape)
    #odf.to_csv(out_cmp_file, "\t", index=False, header=False)
    return odf


def clr_convert(network_file, gs_file):
    with open(gs_file) as gsx:
        glines = [x.strip().split() for x in gsx]

    tf_lst = list(dict.fromkeys([x[0] for x in glines]))
    gene_lst = list(dict.fromkeys([x[1] for x in glines]))

    df = pd.read_csv(network_file, sep="\t")
    vals = df.loc[tf_lst,gene_lst].to_numpy().flatten()
    tfnames = [item for item in tf_lst for i in range(len(gene_lst))]
    genenames = gene_lst * len(tf_lst)

    odf = pd.DataFrame(data={'TF': tfnames, 'TARGET': genenames, 'pwt': vals})
    #odf.to_csv(out_cmp_file, "\t", index=False, header=False)
    return odf

def mrnet_convert(network_file, gs_file):
    with open(gs_file) as gsx:
        glines = [x.strip().split() for x in gsx]

    tf_lst = list(dict.fromkeys([x[0] for x in glines]))
    gene_lst = list(dict.fromkeys([x[1] for x in glines]))

    df = pd.read_csv(network_file, sep=" ")
    vals = df.loc[tf_lst,gene_lst].to_numpy().flatten()
    tfnames = [item for item in tf_lst for i in range(len(gene_lst))]
    genenames = gene_lst * len(tf_lst)

    odf = pd.DataFrame(data={'TF': tfnames, 'TARGET': genenames, 'pwt': vals})
    #odf.to_csv(out_cmp_file, "\t", index=False, header=False)
    return odf



CONVERT_METHOD_DICT = {
    'aracne'  : tsv_convert,
    'arboreto' : tsv_convert,
    'clr'     : clr_convert,
    #'grnboost' : grnboost_convert,
    'inferlator' : tsv_convert,
    'mrnet' : mrnet_convert,
    'tinge' : tsv_convert,
}

def plot_method_roc(gs_file, predict_fxentry, plot=False):
    method_name = predict_fxentry["method"]
    method_label = predict_fxentry["label"]
    predict_file = predict_fxentry["file"]
    if method_name in CONVERT_METHOD_DICT:
       roc_fn = CONVERT_METHOD_DICT[method_name]
       gs_df = pd.read_csv(gs_file, sep="\t", names=["TF", "TARGET", "twt"])
       odf = roc_fn(predict_file, gs_file)
       print(method_label, compute_aupr_df(gs_df, odf))



def main(out_format, split, sim_json, histogram):
    with open(sim_json) as jfptr:
        jsx = json.load(jfptr)
    gs_file = jsx['DATA_DIR'] + "/" + jsx['TRUE_NET']
    for idx, file_entry in enumerate(jsx['REVNET_FILES']):
        pfx_entry = {}
        pfx_entry["method"] = file_entry["method"]
        pfx_entry["label"] = file_entry["label"]
        pfx_entry["file"] = jsx['DATA_DIR'] +  "/" + file_entry["file"]
        plot_method_roc(gs_file, pfx_entry)

if __name__ == "__main__":
    #    f1 = sys.argv[1]
    #    f2 = sys.argv[2]
    PROG_DESC = """ ROC/PR of Real Networks"""
    PARSER = argparse.ArgumentParser(description=PROG_DESC)
    PARSER.add_argument("-g", "--img", default='none', choices=['png', 'pdf', 'none'],
                        help="""Output image options """)
    PARSER.add_argument("-s", "--split", action='store_true',
                        help="""Should PC and ROC be seprate figures""")
    PARSER.add_argument("-f", "--sim_json", default="ecoli_options.json",
                       help="Simulated Input Files")
    PARSER.add_argument("-t", "--histogram", action='store_true',
                        help="""Should generate a histogram file ?""")
    ARGS = PARSER.parse_args()
    print("""
       ARG : Output Image Format : %s
       ARG : Should ROC/PR : %s 
       ARG : JSON File : %s 
       ARG : Histogram : %s""" % (ARGS.img, ARGS.split, ARGS.sim_json, ARGS.histogram))
    main(ARGS.img, ARGS.split, ARGS.sim_json, ARGS.histogram)
 
