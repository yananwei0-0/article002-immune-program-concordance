"""Supplementary analysis, separate from the source release."""
from pathlib import Path
import hashlib
import os
import numpy as np
import pandas as pd
from scipy import stats

REPO = Path(__file__).resolve().parents[2]
if not all(os.environ.get(name) for name in ("R02_CPTAC","R02_OUT")):
    raise SystemExit("Set R02_CPTAC to the prepared CPTAC results and R02_OUT to a new working directory.")
BASE = Path(os.environ["R02_CPTAC"]).resolve(strict=True)
OUT = Path(os.environ["R02_OUT"]).resolve()
if OUT == BASE or OUT.is_relative_to(REPO):
    raise SystemExit("Choose R02_OUT outside the repository and separate from R02_CPTAC.")
OUT.mkdir(parents=True,exist_ok=True)
KEY = ['cancer','program','comparison_layer']
ID = 'normalized_case_id'
K = ['cancer',ID]
CTX = ['estimate_tumor_purity','estimate_immune_score','cibersort_t_cell','cibersort_myeloid']
SEED = 20261216
B = 4000
P = 9999
SPECS = {'M1_purity':[0],'M2_immune':[1],'M3_purity_immune':[0,1],
         'M4_purity_T_myeloid':[0,2,3],'M5_all':[0,1,2,3]}
FILES = {}
def sha(path):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def audit(path,check=None):
    path = Path(path)
    digest = sha(path)
    if check is not None and digest != check:
        raise ValueError(f'input changed: {path}')
    FILES[str(path)] = digest
    return path
def read(path):
    return pd.read_csv(audit(path))
def source(s):
    return read(BASE/f'cptac_{s}_v2.csv')
def save(df,name):
    df.to_csv(OUT/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
def manifest(name):
    save(pd.DataFrame(list(FILES.items()),columns=['filename','sha256']),name+'_inputs')
def bh(v):
    x = v.dropna()
    return pd.Series(stats.false_discovery_control(x.to_numpy()),index=x.index) if len(x) else x
def testable(x,y):
    return len(x)>=20 and min(np.unique(x).size,np.unique(y).size)>=3
def corr(x,y):
    if not testable(x,y):
        return np.nan,np.nan
    return tuple(stats.spearmanr(x,y))
def brief(df,group,cols):
    rows=[]
    for key,d in df.groupby(group,sort=False):
        rec=dict(zip(group, key if isinstance(key,tuple) else [key]))
        for field in cols:
            x=d[field].dropna()
            rec.update({field+'_n':len(x),field+'_median':x.median(),field+'_positive':(x>0).sum(),
                        field+'_min':x.min(),field+'_max':x.max()})
        rows.append(rec)
    return pd.DataFrame(rows)
