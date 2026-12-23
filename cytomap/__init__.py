from .core import *  # noqa: F401,F403


def load_gold(path):
    """gold_standard.csv -> ({cytokine: [genes]} for 'block', same for 'mimic')."""
    import pandas as pd
    from .core import cyt_key
    g = pd.read_csv(path)
    g["cytokine"] = g["cytokine"].map(cyt_key)
    block = g[g.direction == "block"].groupby("cytokine")["gene"].apply(list).to_dict()
    mimic = g[g.direction == "mimic"].groupby("cytokine")["gene"].apply(list).to_dict()
    return block, mimic
