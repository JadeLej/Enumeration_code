import numpy as np

def qrs_mod_p(p):
    return set((a * a) % p for a in range(1, p))

def paley_conference_skew(p):
    n = p + 1
    qrs = qrs_mod_p(p)
    C = np.zeros((n, n), dtype=int)
    C[0, 1:] = 1
    C[1:, 0] = -1
    for i in range(1, n):
        for j in range(1, n):
            if i != j:
                diff = (j - i) % p
                C[i, j] = 1 if diff in qrs else -1
    return C

def build_large_dsd(k):
    C = paley_conference_skew(47)
    Ck = C[:, :k]
    return np.vstack([Ck, -Ck])

def load_large_omars(k):
    path = f"Enum_Weighing_Designs_BWM_iso/W_D_rows(48)_weight(44)_columns({k})/0.txt"
    W = np.loadtxt(path, max_rows=48, dtype=int)
    return np.vstack([W, -W])

def model_matrix(design):
    n, k = design.shape
    cols = [np.ones((n, 1)), design.astype(float)]
    inter = np.array([design[:, i] * design[:, j] for i in range(k) for j in range(i+1, k)]).T
    cols.append(inter.astype(float))
    cols.append((design.astype(float)) ** 2)
    return np.hstack(cols)

def efficiencies(design):
    X = model_matrix(design)
    n, p = X.shape
    XtX = X.T @ X
    rank = np.linalg.matrix_rank(XtX)
    if rank < p:
        return {"D": None, "A": None, "G": None, "n": n, "p": p, "rank": rank}
    sign, logdet = np.linalg.slogdet(XtX)
    if sign <= 0:
        return {"D": None, "A": None, "G": None, "n": n, "p": p, "rank": rank}
    D_eff = float(np.exp((logdet - p * np.log(n)) / p) * 100)
    inv = np.linalg.inv(XtX)
    A_eff = float(p / (n * np.trace(inv)) * 100)
    v_design = np.einsum('ij,jk,ik->i', X, inv, X)
    G_eff = float(p / (n * v_design.max()) * 100)
    return {"D": D_eff, "A": A_eff, "G": G_eff, "n": n, "p": p, "rank": rank}

def block_summaries(design):
    n, k = design.shape
    inters = np.array([design[:, i] * design[:, j] for i in range(k) for j in range(i+1, k)]).T.astype(float)
    quads = (design.astype(float)) ** 2
    model = np.hstack([inters, quads])
    means = model.mean(axis=0)
    stds = model.std(axis=0, ddof=1)
    stds_safe = np.where(stds == 0, 1.0, stds)
    Xs = (model - means) / stds_safe
    n_inter = inters.shape[1]
    n_quad = quads.shape[1]
    C_ii = np.corrcoef(Xs[:, :n_inter], rowvar=False)
    corr_ii = np.abs(C_ii[np.triu_indices(n_inter, k=1)])
    C_iq_full = np.corrcoef(np.hstack([Xs[:, :n_inter], Xs[:, n_inter:]]), rowvar=False)
    corr_iq = np.abs(C_iq_full[:n_inter, n_inter:].flatten())
    C_qq = np.corrcoef(Xs[:, n_inter:], rowvar=False)
    corr_qq = np.abs(C_qq[np.triu_indices(n_quad, k=1)])
    corr_ii = corr_ii[~np.isnan(corr_ii)]
    corr_iq = corr_iq[~np.isnan(corr_iq)]
    corr_qq = corr_qq[~np.isnan(corr_qq)]
    return {
        "II_max": float(corr_ii.max()) if len(corr_ii) else 0.0,
        "II_avg": float(corr_ii.mean()) if len(corr_ii) else 0.0,
        "IQ_max": float(corr_iq.max()) if len(corr_iq) else 0.0,
        "IQ_avg": float(corr_iq.mean()) if len(corr_iq) else 0.0,
        "QQ_max": float(corr_qq.max()) if len(corr_qq) else 0.0,
        "QQ_avg": float(corr_qq.mean()) if len(corr_qq) else 0.0,
    }

def fmt(v, digits=2):
    return f"{v:.{digits}f}" if v is not None else "N/A"

def fmt_pct(v):
    return f"{v:.2f}%" if v is not None else "N/A"

def report(label, design):
    e = efficiencies(design)
    b = block_summaries(design)
    print(f"  {label} ({design.shape[0]} x {design.shape[1]})")
    print(f"    n={e['n']}, p={e['p']}, rank={e['rank']}")
    print(f"    D-eff = {fmt_pct(e['D'])}    A-eff = {fmt_pct(e['A'])}    G-eff = {fmt_pct(e['G'])}")
    print(f"    II Max = {fmt(b['II_max'], 3)}    II Avg = {fmt(b['II_avg'], 3)}")
    print(f"    IQ Max = {fmt(b['IQ_max'], 3)}    IQ Avg = {fmt(b['IQ_avg'], 3)}")
    print(f"    QQ Max = {fmt(b['QQ_max'], 3)}    QQ Avg = {fmt(b['QQ_avg'], 3)}")

print("=" * 70)
print("DSD vs OMARS at n=96 (full second-order model)")
print("=" * 70)

for k in [4, 6, 8]:
    print(f"\n--- k = {k} ---")
    dsd = build_large_dsd(k)
    omars = load_large_omars(k)
    report(f"DSD   (from Paley(48), keep first {k} columns)", dsd)
    report(f"OMARS (BWM_iso catalog)", omars)

print("\n" + "=" * 70)
print("SUMMARY TABLE")
print("=" * 70)
print(f"\n{'':14}{'DSD':>30}{'OMARS':>30}")
print(f"{'k':>4} {'metric':>9}  {'D':>6} {'A':>6} {'G':>6} {'IIMax':>6} {'IQMax':>6} {'QQMax':>6} "
      f"  {'D':>6} {'A':>6} {'G':>6} {'IIMax':>6} {'IQMax':>6} {'QQMax':>6}")
print("-" * 110)
for k in [4, 6, 8]:
    dsd = build_large_dsd(k)
    omars = load_large_omars(k)
    e_d = efficiencies(dsd); b_d = block_summaries(dsd)
    e_o = efficiencies(omars); b_o = block_summaries(omars)
    print(f"{k:>4}            "
          f"  {fmt(e_d['D']):>6} {fmt(e_d['A']):>6} {fmt(e_d['G']):>6} "
          f"{b_d['II_max']:>6.3f} {b_d['IQ_max']:>6.3f} {b_d['QQ_max']:>6.3f} "
          f"  {fmt(e_o['D']):>6} {fmt(e_o['A']):>6} {fmt(e_o['G']):>6} "
          f"{b_o['II_max']:>6.3f} {b_o['IQ_max']:>6.3f} {b_o['QQ_max']:>6.3f}")
