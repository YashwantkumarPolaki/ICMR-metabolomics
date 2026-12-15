"""KEGG compound mapping and over-representation analysis. KEGG REST is free for academic use.
Only public reference lists are downloaded; no study data is sent."""
import re
from pathlib import Path

import pandas as pd
import requests
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

FILES = {"compound": "list/compound", "link": "link/pathway/compound", "human": "list/pathway/hsa",
         "maps": "list/pathway"}
ALIASES = {"D-Glucose": "D-Glucose", "alpha-Aminobutyric acid": "L-2-Aminobutanoic acid",
           "Aminoadipic acid": "L-2-Aminoadipate", "Ketoleucine": "4-Methyl-2-oxopentanoate",
           "2-Hydroxybutyric acid": "2-Hydroxybutanoic acid", "N-Acetyaspartic acid": "N-Acetyl-L-aspartate",
           "CA": "Cholate", "CDCA": "Chenodeoxycholate", "DCA": "Deoxycholate", "LCA": "Lithocholate",
           "UDCA": "Ursodeoxycholate", "GCA": "Glycocholate", "TCA": "Taurocholate",
           "GCDCA": "Glycochenodeoxycholate", "TCDCA": "Taurochenodeoxycholate"}


def load_reference(cache_dir, session=requests):
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    out = {}
    for key, path in FILES.items():
        f = cache_dir / f"kegg_{key}.tsv"
        if not f.is_file():
            r = session.get(f"https://rest.kegg.jp/{path}", timeout=120)
            r.raise_for_status()
            r.encoding = "utf-8"
            f.write_text(r.text, encoding="utf-8")
        out[key] = [l.split("\t") for l in f.read_text(encoding="utf-8").splitlines() if "\t" in l]
    return out


def _norm(name):
    n = name.lower().replace("_", ",").strip()
    n = re.sub(r"ic acid$", "ate", n)
    return re.sub(r"[^a-z0-9]", "", n)


def map_features(features, ref):
    index = {}
    for cid, names in ref["compound"]:
        for syn in names.split(";"):
            index.setdefault(_norm(syn), cid)
    rows = []
    for f in features:
        hit, how = None, "unmapped"
        for candidate, label in ((ALIASES.get(f), "manual alias"), (f, "exact name"),
                                 ("L-" + f, "L- prefix"), ("D-" + f, "D- prefix")):
            if candidate and _norm(candidate) in index:
                hit, how = index[_norm(candidate)], label
                break
        rows.append({"feature": f, "kegg_id": hit, "match_type": how})
    return pd.DataFrame(rows)


def enrich(mapping, significant, ref, min_hits=3):
    """Hypergeometric ORA; background = the mapped measured compounds."""
    human = {pid.replace("hsa", "map") for pid, _ in ref["human"]}
    names = dict(ref["maps"])
    measured = mapping.dropna(subset=["kegg_id"])
    background = set(measured.kegg_id)
    sig = set(measured.loc[measured.feature.isin(significant), "kegg_id"])
    members = {}
    for cid, pid in ref["link"]:
        cid, pid = cid.removeprefix("cpd:"), pid.removeprefix("path:")
        if pid in human and pid != "map01100" and cid in background:
            members.setdefault(pid, set()).add(cid)
    rows = []
    for pid, m in members.items():
        if len(m) < min_hits:
            continue
        k = len(m & sig)
        rows.append({"pathway_id": pid, "pathway": names.get(pid, pid), "measured_in_pathway": len(m),
                     "significant_in_pathway": k, "expected": len(m) * len(sig) / len(background),
                     "p_value": hypergeom.sf(k - 1, len(background), len(sig), len(m)),
                     "hits": "; ".join(sorted(measured.loc[measured.kegg_id.isin(m & sig), "feature"]))})
    res = pd.DataFrame(rows)
    if len(res):
        res["q_bh"] = multipletests(res.p_value, method="fdr_bh")[1]
        res["background_size"], res["n_significant"] = len(background), len(sig)
        res = res.sort_values("p_value")
    return res
