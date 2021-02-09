import sys
import pandas as pd

network_file = sys.argv[1]
gs_file = sys.argv[2]
out_cmp_file = sys.argv[3]

with open(gs_file) as gsx:
    glines = [x.strip().split() for x in gsx]

tf_lst = list(dict.fromkeys([x[0] for x in glines]))
gene_lst = list(dict.fromkeys([x[1] for x in glines]))

df = pd.read_csv(network_file, sep="\t")
vals = df.loc[tf_lst,gene_lst].to_numpy().flatten()
tfnames = [item for item in tf_lst for i in range(len(gene_lst))]
genenames = gene_lst * len(tf_lst)

odf = pd.DataFrame(data={'TF': tfnames, 'TARGET': genenames, 'wt': vals})
odf.to_csv(out_cmp_file, "\t", index=False, header=False)

