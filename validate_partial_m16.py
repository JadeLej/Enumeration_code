import numpy as np
import glob, os
from itertools import permutations, product

BASE = "Enum_Weighing_Designs"
STEM = "W_D_rows(16)_weight(14)_columns(6)"
COLPERMS = list(permutations(range(6)))
COLSIGNS = list(product([1,-1], repeat=6))

def load_matrix(path):
    M = np.loadtxt(path, dtype=int)
    return M.reshape(16,6) if M.ndim==1 else M

def row_canon(M):
    R = M.astype(np.int64)
    nz = R != 0
    first = np.argmax(nz, axis=1)
    s = np.sign(R[np.arange(R.shape[0]), first]); s[s==0]=1
    R = R * s[:,None]
    return R[np.lexsort(R.T[::-1])]

def canonical(M):
    best = None
    for cp in COLPERMS:
        Mc = M[:, list(cp)]
        for sg in COLSIGNS:
            key = row_canon(Mc * np.array(sg)).tobytes()
            if best is None or key < best:
                best = key
    return best

def blocks(W):
    O = np.vstack([W,-W]).astype(float); n,k=O.shape
    inter = np.array([O[:,i]*O[:,j] for i in range(k) for j in range(i+1,k)]).T
    quad = O**2; model=np.hstack([inter,quad])
    st=model.std(0,ddof=1); st=np.where(st==0,1.0,st)
    Xs=(model-model.mean(0))/st
    C=np.nan_to_num(np.corrcoef(Xs,rowvar=False)); ni=inter.shape[1];nq=quad.shape[1]
    return (np.abs(C[:ni,:ni])[np.triu_indices(ni,1)],
            np.abs(C[:ni,ni:]).flatten(),
            np.abs(C[ni:,ni:])[np.triu_indices(nq,1)])

def gm_triple(W):
    ii,iq,qq=blocks(W)
    g=lambda v: 0.0 if len(v)==0 else float(np.sqrt(v.mean()*np.sqrt((v**2).mean())))
    return (round(g(ii),9),round(g(iq),9),round(g(qq),9))

def rich(W):
    ii,iq,qq=blocks(W); k=lambda v:tuple(np.round(np.sort(v),6)); return (k(ii),k(iq),k(qq))

gt_files = sorted(glob.glob(os.path.join(BASE,STEM,"*.txt")))
gt = [(f, load_matrix(f)) for f in gt_files]
gt_gm = [gm_triple(M) for _,M in gt]
order = sorted(range(len(gt)), key=lambda i: gt_gm[i])
top10_idx = order[:10]
top10 = [(gt[i][0], gt[i][1], rich(gt[i][1]), canonical(gt[i][1])) for i in top10_idx]

print("Definitive top-10 recall by full-group isomorphism test:\n")
print(f"{'rank':>4}  " + "  ".join(f'p{p:>2}' for p in [2,5,10]))
results = {2:[],5:[],10:[]}
for pct in [2,5,10]:
    pfiles = sorted(glob.glob(os.path.join(BASE,f"{STEM}_partial{pct}","*.txt")))
    pdesigns = [load_matrix(f) for f in pfiles]
    prich = [rich(M) for M in pdesigns]
    for rank,(f,M,rsig,canon) in enumerate(top10, start=1):
        cand = [pdesigns[j] for j in range(len(pdesigns)) if prich[j]==rsig]
        found = any(canonical(c)==canon for c in cand)
        results[pct].append(found)
for rank in range(10):
    row = "  ".join(' Y ' if results[p][rank] else ' . ' for p in [2,5,10])
    print(f"{rank+1:>4}   {row}")
print()
for p in [2,5,10]:
    print(f"partial{p:>2}: top-10 recall = {100*sum(results[p])/10:.1f}%  "
          f"({sum(results[p])}/10 recovered)")
