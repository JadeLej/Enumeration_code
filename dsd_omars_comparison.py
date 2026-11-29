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

def build_dsd_from_paley(p_conf, k, add_center=True):
    C = paley_conference_skew(p_conf)
    Ck = C[:, :k]
    DSD = np.vstack([Ck, -Ck])
    if add_center:
        DSD = np.vstack([DSD, np.zeros((1, k), dtype=int)])
    return DSD

def foldover(W):
    return np.vstack([W, -W])

def build_omars_small(W):
    omars = foldover(W)
    return np.vstack([omars, np.zeros((1, W.shape[1]), dtype=W.dtype)])

def model_matrix(design, include_2fi=True, include_quad=True):
    n, k = design.shape
    cols = [np.ones((n, 1))]
    cols.append(design.astype(float))
    if include_2fi:
        inter = np.array([design[:, i] * design[:, j] for i in range(k) for j in range(i+1, k)]).T
        cols.append(inter.astype(float))
    if include_quad:
        cols.append((design.astype(float)) ** 2)
    return np.hstack(cols)

def efficiencies(design, include_2fi, include_quad):
    X = model_matrix(design, include_2fi=include_2fi, include_quad=include_quad)
    n, p = X.shape
    if n < p:
        return {"D": None, "A": None, "G": None, "n": n, "p": p, "rank": np.linalg.matrix_rank(X)}
    XtX = X.T @ X
    rank = np.linalg.matrix_rank(XtX)
    if rank < p:
        return {"D": None, "A": None, "G": None, "n": n, "p": p, "rank": rank}
    sign, logdet = np.linalg.slogdet(XtX)
    if sign <= 0:
        return {"D": None, "A": None, "G": None, "n": n, "p": p, "rank": rank}
    D_eff = float(np.exp((logdet - p * np.log(n)) / p) * 100)
    try:
        inv = np.linalg.inv(XtX)
        A_eff = float(p / (n * np.trace(inv)) * 100)
        v_design = np.einsum('ij,jk,ik->i', X, inv, X)
        G_eff = float(p / (n * v_design.max()) * 100)
    except np.linalg.LinAlgError:
        A_eff = None; G_eff = None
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
    C_ii = np.corrcoef(Xs[:, :n_inter], rowvar=False)
    corr_ii = np.abs(C_ii[np.triu_indices(n_inter, k=1)])
    C_iq_full = np.corrcoef(np.hstack([Xs[:, :n_inter], Xs[:, n_inter:]]), rowvar=False)
    corr_iq = np.abs(C_iq_full[:n_inter, n_inter:].flatten())
    C_qq = np.corrcoef(Xs[:, n_inter:], rowvar=False)
    n_quad = quads.shape[1]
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

def report(label, design, include_2fi, include_quad):
    eff = efficiencies(design, include_2fi=include_2fi, include_quad=include_quad)
    blk = block_summaries(design)
    Dstr = f"{eff['D']:.2f}" if eff['D'] is not None else "N/A"
    Astr = f"{eff['A']:.2f}" if eff['A'] is not None else "N/A"
    Gstr = f"{eff['G']:.2f}" if eff['G'] is not None else "N/A"
    print(f"  {label}")
    print(f"    n={eff['n']}, p={eff['p']}, rank={eff['rank']}")
    print(f"    D={Dstr}%  A={Astr}%  G={Gstr}%")
    print(f"    II Max={blk['II_max']:.3f}  II Avg={blk['II_avg']:.3f}")
    print(f"    IQ Max={blk['IQ_max']:.3f}  IQ Avg={blk['IQ_avg']:.3f}")
    print(f"    QQ Max={blk['QQ_max']:.3f}  QQ Avg={blk['QQ_avg']:.3f}")

print("=" * 60)
print("SMALL COMPARISONS (mains + quadratics model)")
print("=" * 60)

for k in [6, 8, 10, 12]:
    m = k
    w = m - 2
    print(f"\n--- k = {k}, n = {2*k+1} ---")
    if k == 12:
        dsd = build_dsd_from_paley(p_conf=11, k=12, add_center=True)
        print("  (DSD k=12 built from order-12 Paley conference matrix)")
    else:
        dsd = np.loadtxt(f"Enum_Weighing_Designs_iso/DSD_{k}.csv",
                         delimiter=',', skiprows=1, dtype=int)
    W = np.loadtxt(f"Enum_Weighing_Designs_iso/W_D_rows({m})_weight({w})_columns({m})/0.txt",
                   max_rows=m, dtype=int)
    omars = build_omars_small(W)
    report(f"DSD   ({dsd.shape[0]} x {dsd.shape[1]})", dsd,
           include_2fi=False, include_quad=True)
    report(f"OMARS ({omars.shape[0]} x {omars.shape[1]})", omars,
           include_2fi=False, include_quad=True)

print("\n" + "=" * 60)
print("LARGE COMPARISONS (full second-order model)")
print("=" * 60)

for k in [8, 12]:
    print(f"\n--- k = {k}, n = 96 ---")
    dsd_large = build_dsd_from_paley(p_conf=47, k=k, add_center=False)
    W = np.loadtxt(f"Enum_Weighing_Designs_BWM_iso/W_D_rows(48)_weight(44)_columns({k})/0.txt",
                   max_rows=48, dtype=int)
    omars_large = foldover(W)
    report(f"DSD   ({dsd_large.shape[0]} x {dsd_large.shape[1]})", dsd_large,
           include_2fi=True, include_quad=True)
    report(f"OMARS ({omars_large.shape[0]} x {omars_large.shape[1]})", omars_large,
           include_2fi=True, include_quad=True)
