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
t1 = df.loc[df['Regulator'].isin(tf_lst)]
odf = t1.loc[t1['Target'].isin(gene_lst)]
print(odf.columns, odf.shape)
odf.to_csv(out_cmp_file, "\t", index=False, header=False)

