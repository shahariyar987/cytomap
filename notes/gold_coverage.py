import pandas as pd, sys
sys.path.insert(0, r"D:\10th\Data Mining\Projectss\code")
from cytomap.core import cyt_key
from cytomap import load_gold
import config as C

obs = pd.read_csv(r"C:\Users\SHAHARIYAR\AppData\Local\Temp\claude\s\983046163692\scratchpad\de_obs.csv", low_memory=False)
block, mimic = load_gold(C.GOLD)

# Reproduce the pipeline's QC filter: on-target significant, no excluded flags.
q = obs[obs.ontarget_significant == True]
for f in C.EXCLUDE_FLAGS:
    if f in q: q = q[q[f] != True]
print("knockdowns surviving QC per condition:")
print(q.groupby("culture_condition").target_contrast_gene_name.nunique().to_string())
usable = set(q.target_contrast_gene_name.astype(str))
print(f"\nunion of usable knockdowns across conditions: {len(usable)}\n")

rows = []
for cyt, genes in sorted(block.items()):
    g = sorted(set(genes))
    present = [x for x in g if x in usable]
    rows.append({"cytokine": cyt, "n_listed": len(g), "n_gold_in_screen": len(present),
                 "underpowered": len(present) < C.MIN_GOLD,
                 "missing": ",".join(sorted(set(g) - usable))})
t = pd.DataFrame(rows).sort_values("n_gold_in_screen", ascending=False)
print("SUPPRESSORS (direction=block), expected n_gold_in_screen")
print(t.to_string(index=False))
print(f"\npowered axes (>= {C.MIN_GOLD}): {(~t.underpowered).sum()} of {len(t)}")
print("underpowered:", t.loc[t.underpowered, 'cytokine'].tolist())

rows = []
for cyt, genes in sorted(mimic.items()):
    g = sorted(set(genes)); present = [x for x in g if x in usable]
    rows.append({"cytokine": cyt, "n_listed": len(g), "n_gold_in_screen": len(present),
                 "missing": ",".join(sorted(set(g) - usable))})
m = pd.DataFrame(rows).sort_values("n_gold_in_screen", ascending=False)
print("\nENHANCERS (direction=mimic)")
print(m.to_string(index=False))
