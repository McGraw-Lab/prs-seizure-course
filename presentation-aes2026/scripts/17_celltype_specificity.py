"""Cell-type expression specificity from the Siletti et al."""
import h5py, numpy as np, pandas as pd, pathlib, time
OUT = pathlib.Path("/path/to/project/outputs/immune_prs"); REF = pathlib.Path("/path/to/reference/siletti"); log = open(OUT / "17_log.txt", "w"); rng = np.random.default_rng(17)
def L(*a): s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n"); log.flush()
def cats(h, col): g = h["obs"][col]; c = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in g["categories"][:]]); return c[g["codes"][:]]
PC = set(pd.read_csv("/path/to/project/outputs/magma_gge/setup/gene_id_table.tsv", sep="\t").query("protein_coding == True").ensembl)
def var_table(h): v = h["var"]; name = np.array([x.decode() for x in v["feature_name"]["categories"][:]])[v["feature_name"]["codes"][:]] if isinstance(v["feature_name"], h5py.Group) else np.array([x.decode() for x in v["feature_name"][:]]); ens = np.array([x.decode() for x in v["_index"][:]]); return pd.DataFrame({"symbol": name, "ensembl": ens, "biotype": np.where(np.isin(ens, list(PC)), "protein_coding", "other")})
sums, counts = {}, {}
def add(group, rows_data, rows_idx, rows_ptr, ngenes):
    # rows_*: CSR pieces for a block of cells; CP10k normalisation per cell, then accumulate the sum per group
    n = len(rows_ptr) - 1; tot = np.add.reduceat(rows_data, rows_ptr[:-1]) if n else np.array([]); tot[np.diff(rows_ptr) == 0] = 1
    cell = np.repeat(np.arange(n), np.diff(rows_ptr)); scaled = rows_data / tot[cell] * 1e4
    for g in np.unique(group):
        m = group[cell] == g; s = np.bincount(rows_idx[m], weights=scaled[m], minlength=ngenes); sums[g] = sums.get(g, 0) + s; counts[g] = counts.get(g, 0) + int((group == g).sum())
# ---- non-neurons: sequential pass ------------------------------------------------------------------------------------------------
t0 = time.time(); h = h5py.File(REF / "nonneurons.h5ad", "r"); V = var_table(h); ngenes = len(V); X = h["X"]; indptr = X["indptr"][:]; sc = cats(h, "supercluster_term"); ct = cats(h, "cell_type")
grp = sc.copy(); grp[ct == "central nervous system macrophage"] = "CNS macrophage"; L("non-neurons:", len(grp), "cells; groups:", dict(zip(*np.unique(grp, return_counts=True))))
BLOCK = 20000
for a in range(0, len(grp), BLOCK):
    b = min(a + BLOCK, len(grp)); p0, p1 = indptr[a], indptr[b]; d = X["data"][p0:p1]; i = X["indices"][p0:p1]; ptr = indptr[a:b + 1] - p0; add(grp[a:b], d, i, ptr, ngenes)
    if (a // BLOCK) % 10 == 0: L(f"  non-neurons {b}/{len(grp)} cells, {time.time() - t0:.0f} s")
h.close()
# ---- neurons: random 40k cells, row-wise ------------------------------------------------------------------------------------------
h = h5py.File(REF / "neurons.h5ad", "r"); V2 = var_table(h); assert (V2.symbol.values == V.symbol.values).all(); X = h["X"]; indptr = X["indptr"][:]; sc = cats(h, "supercluster_term"); ct = cats(h, "cell_type")
INH = {"CGE interneuron", "MGE interneuron", "LAMP5-LHX6 and Chandelier", "Cerebellar inhibitory", "Midbrain-derived inhibitory", "Medium spiny neuron", "Eccentric medium spiny neuron"}
neuron_mask = ~np.isin(ct, ["T cell", "B cell", "monocyte", "natural killer cell"]); idx = np.sort(rng.choice(np.where(neuron_mask)[0], 40000, replace=False)); grpN = np.where(np.isin(sc[idx], list(INH)), "Neuron inhibitory", "Neuron excitatory")
L("neurons: sampling", len(idx), "of", int(neuron_mask.sum()), "cells; groups:", dict(zip(*np.unique(grpN, return_counts=True))))
# read in runs of consecutive sampled rows to cut the number of h5 reads
runs = np.split(idx, np.where(np.diff(idx) != 1)[0] + 1); dd, ii, pp, gg = [], [], [0], []
for k, r in enumerate(runs):
    p0, p1 = indptr[r[0]], indptr[r[-1] + 1]; dd.append(X["data"][p0:p1]); ii.append(X["indices"][p0:p1]); pp.extend((indptr[r[0]:r[-1] + 2] - p0 + pp[-1])[1:].tolist())
    if len(dd) >= 4000 or k == len(runs) - 1:
        n_cells = len(pp) - 1; add(grpN[len(gg):len(gg) + n_cells], np.concatenate(dd), np.concatenate(ii), np.array(pp), ngenes); gg.extend([0] * n_cells); dd, ii, pp = [], [], [0]; L(f"  neurons {len(gg)}/{len(idx)} cells, {time.time() - t0:.0f} s")
h.close()
# ---- means, specificity -----------------------------------------------------------------------------------------------------------
M = pd.DataFrame({g: sums[g] / counts[g] for g in sums}); M.insert(0, "symbol", V.symbol.values); M.insert(1, "biotype", V.biotype.values); M = M[M.biotype == "protein_coding"].drop(columns="biotype").groupby("symbol").mean().reset_index()
M.to_csv(OUT / "17_celltype_means.tsv", sep="\t", index=False); L("gene x group mean CP10k written:", M.shape, "cells per group:", counts)
groups = [c for c in M.columns if c != "symbol"]; E = M.set_index("symbol")[groups]; spec = E.div(E.sum(axis=1).replace(0, np.nan), axis=0)
rows = []
for g in groups:
    ok = E[g] >= 0.1; thr = spec.loc[ok, g].quantile(0.9); sel = spec.index[ok & (spec[g] >= thr)]
    for s in sel: rows.append(dict(group=g, symbol=s, specificity=float(spec.loc[s, g]), mean_cp10k=float(E.loc[s, g])))
    L(f"  {g:28s} expressed genes {int(ok.sum()):5d}  top-decile specific {len(sel):4d}  (specificity >= {thr:.3f})")
pd.DataFrame(rows).to_csv(OUT / "17_celltype_specific_sets.tsv", sep="\t", index=False); L("done", f"{time.time() - t0:.0f} s")
