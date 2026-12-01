"""Console-style summary of a 09 association CSV.
Usage: python 09b_summarise.py [csv] [out.txt]"""
import sys, pandas as pd, warnings; warnings.filterwarnings("ignore")
f = sys.argv[1] if len(sys.argv) > 1 else "outputs/immune_prs/09_associations.csv"; out = open(sys.argv[2], "w") if len(sys.argv) > 2 else sys.stdout
R = pd.read_csv(f); R = R[R.method.isin(["ldpred2_auto", "ldpred2_auto_noMHC", "prscs", "prscs_noMHC", "lassosum", "lassosum_noMHC"])]
P = lambda *a: print(*a, file=out)
P("scores per method:", R.groupby("method").trait.nunique().to_dict())
for oc in sorted(R.outcome.unique()):
    x = R[(R.outcome == oc) & (R.method == "ldpred2_auto")].sort_values("p"); P(f"\n== {oc}   n {int(x.n.iloc[0])}" + (f"  events {int(x.events.iloc[0])}" if pd.notna(x.events.iloc[0]) else ""))
    for _, r in x.iterrows(): P(f"   {r.trait:26s} {'HR' if 'Model B' in oc else 'OR'} {r.effect:.2f} ({r.lo:.2f}-{r.hi:.2f})  p {r.p:.4f}" + (f"  q {r.q_bh:.3f}" if pd.notna(r.q_bh) else "  (control)") + ("  <-- BH" if pd.notna(r.q_bh) and r.q_bh < .05 else ""))
P("\n--- nominal p < .05, any method, non-control scores")
for _, r in R[(R.p < .05) & (~R.control)].sort_values(["outcome", "trait", "method"]).iterrows(): P(f"   {r.outcome[:36]:36s} {r.trait:24s} {r.method:20s} {r.effect:.2f} ({r.lo:.2f}-{r.hi:.2f}) p {r.p:.4f} q {r.q_bh:.3f}")
P("\n--- min BH q per outcome x method (non-control)"); P(R[~R.control].groupby(["outcome", "method"]).q_bh.min().unstack().round(3).to_string())
