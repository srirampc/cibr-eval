import sklearn
import sys
import sklearn.metrics as skm
import pandas as pd
import numpy as np
 
f1 = sys.argv[1]
f2 = sys.argv[2]
df1 = pd.read_csv(f1, sep="\t", names=["TF","TARGET","wt"])
df2 = pd.read_csv(f2, sep="\t", names=["TF","TARGET", "wt"] )
 
print( skm.roc_auc_score(df1.wt, np.abs(df2.wt.to_numpy())),
       skm.average_precision_score(df1.wt, np.abs(df2.wt.to_numpy())))

