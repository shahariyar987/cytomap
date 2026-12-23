import sys, re, pandas as pd
SUP = r"D:\10th\Data Mining\Projectss\code\data\suppl"
SCR = r"C:\Users\SHAHARIYAR\AppData\Local\Temp\claude\s\983046163692\scratchpad"
TARGETS = ["JAK1", "JAK3", "IL2RG", "TGFBR1", "IL6R", "JAK2", "TYK2", "IL7R", "SOCS1"]

lib = pd.read_csv(SUP + r"\sgrna_library_metadata.suppl_table.csv", low_memory=False)
kd  = pd.read_csv(SUP + r"\guide_kd_efficiency.suppl_table.csv", low_memory=False)
kd  = kd.rename(columns={kd.columns[0]: "sgRNA"})
obs = pd.read_csv(SCR + r"\de_obs.csv", low_memory=False)

print("lib rows", len(lib), "| kd rows", len(kd), "| obs rows", len(obs))
kd["gene_from_sgrna"] = kd.sgRNA.str.rsplit("-", n=1).str[0]

for g in TARGETS:
    print("=" * 62)
    print(g)
    # 1. designed into the library?
    m = lib[(lib.designed_target_gene_name == g) | (lib.target_gene_name == g)
            | (lib.target_gene_name_from_sgRNA == g)]
    print(f"  library guides designed/annotated for {g}: {len(m)}")
    if len(m):
        print("   designed_target_gene_name:", sorted(m.designed_target_gene_name.dropna().unique())[:5])
        print("   target_gene_name (validated):", sorted(m.target_gene_name.dropna().astype(str).unique())[:5])
        for c in ["flag", "note", "putative_bidirectional_promoter"]:
            if c in m:
                v = m[c].dropna()
                v = v[v.astype(str).str.lower().isin(["false", "0", "0.0", "nan", ""]) == False]
                if len(v):
                    print(f"   {c}: {v.value_counts().head(3).to_dict()}")
        if "distance_to_closest_target_tss" in m:
            print("   dist to TSS:", m.distance_to_closest_target_tss.dropna().tolist()[:6])
    # 2. measured for knockdown efficiency?
    k = kd[kd.gene_from_sgrna == g]
    print(f"  kd-efficiency rows: {len(k)}")
    if len(k):
        s = k.groupby("culture_condition").agg(
            n_guides=("sgRNA", "nunique"),
            n_signif=("signif_knockdown", "sum"),
            min_t=("t_statistic", "min"),
            cells=("guide_n", "sum"),
            ntc_expr=("ntc_mean_expr", "mean"))
        print(s.to_string())
    # 3. present in the DE obs table?
    o = obs[obs.target_contrast_gene_name == g] if "target_contrast_gene_name" in obs else obs.iloc[:0]
    print(f"  DE obs rows: {len(o)}")
