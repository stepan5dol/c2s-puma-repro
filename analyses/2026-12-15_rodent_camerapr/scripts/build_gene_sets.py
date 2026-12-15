#!/usr/bin/env python3
"""Gene-set libraries of rat and mouse for rodent_camerapr.py, one json per library: {"<term>": [symbols]}.

The human analysis uses five Enrichr libraries (GO BP 2023, KEGG 2021, Reactome 2022, WikiPathways 2024, MSigDB Hallmark 2020).
Species-native counterparts built here, symbols from the species' own org.*.eg.db (no cross-species mapping):
  GO_BP         org.<Sp>.eg.db, GOALL propagated, ontology BP       -> already built (rat_go_bp.json, mouse_go_bp.json), copied
  KEGG          mouse: Enrichr KEGG_2019_Mouse; rat: KEGG REST (rno pathways, Entrez -> symbol)
  WikiPathways  mouse: Enrichr WikiPathways_2024_Mouse; rat: data.wikipathways.org Rattus_norvegicus.gmt (Entrez -> symbol)
  Reactome      NCBI2Reactome_All_Levels.txt of reactome.org, species rows, Entrez -> symbol
MSigDB Hallmark: no species-native source found (Enrichr's is human symbols) -> not included.

usage: build_gene_sets.py OUT_DIR   (needs network: maayanlab.cloud, rest.kegg.jp, data.wikipathways.org, reactome.org)
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

RV2 = Path("/Users/stepandolzhenko/Documents/AzithroGemma/retrain_v2")
HERE = Path(__file__).resolve().parents[1]
OUT = Path(sys.argv[1]).resolve()
TMP = Path(os.environ.get("TMPDIR", tempfile.gettempdir())) / "rodent_gene_sets"
TMP.mkdir(parents=True, exist_ok=True)
SPECIES = {"rat": ("org.Rn.eg.db", "Rattus norvegicus", "rno"), "mouse": ("org.Mm.eg.db", "Mus musculus", "mmu")}


def curl(url: str, dest: Path):
    if not dest.exists():
        subprocess.run(["curl", "-s", "-f", "-m", "600", "-o", str(dest), url], check=True)
    return dest


def entrez_to_symbol(sp: str) -> dict[str, str]:
    pkg = SPECIES[sp][0]
    f = TMP / f"entrez_symbol_{sp}.tsv"
    if not f.exists():
        subprocess.run(["/opt/homebrew/bin/Rscript", "-e", (
            f'.libPaths(c("{RV2}/R_lib", .libPaths())); suppressMessages(library({pkg})); library(AnnotationDbi); '
            f'm <- AnnotationDbi::select({pkg}, keys=keys({pkg}, "ENTREZID"), keytype="ENTREZID", columns="SYMBOL"); '
            f'write.table(m[!is.na(m$SYMBOL),], "{f}", sep="\\t", quote=FALSE, row.names=FALSE)')], check=True)
    d = {}
    for line in open(f).read().splitlines()[1:]:
        e, s = line.split("\t")
        d[e] = s
    return d


def save(sp: str, lib: str, sets: dict[str, list[str]]):
    sets = {t: sorted(set(g)) for t, g in sets.items() if g}
    p = OUT / sp / f"{lib}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    json.dump(sets, open(p, "w"))
    print(f"{sp:6s} {lib:13s} {len(sets):6d} terms {len({g for v in sets.values() for g in v}):6d} genes", flush=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # GO BP, built earlier by the species' org.*.eg.db
    for sp, src in (("rat", HERE / "rat_go_bp.json"), ("mouse", HERE / "mouse_go_bp.json")):
        d = json.load(open(src))
        save(sp, "GO_BP", d)

    # Enrichr mouse libraries (cache in a writable directory)
    os.environ["HOME"] = str(TMP / "home")
    import gseapy as gp
    for lib, name in (("KEGG", "KEGG_2019_Mouse"), ("WikiPathways", "WikiPathways_2024_Mouse")):
        save("mouse", lib, gp.get_library(name=name, organism="Mouse"))

    e2s = {sp: entrez_to_symbol(sp) for sp in SPECIES}

    # KEGG rat
    names = {}
    for line in open(curl("https://rest.kegg.jp/list/pathway/rno", TMP / "kegg_list_rno.txt")):
        pid, nm = line.rstrip("\n").split("\t")
        names[pid] = re.sub(r" - Rattus norvegicus \(rat\)$", "", nm)
    sets = defaultdict(list)
    for line in open(curl("https://rest.kegg.jp/link/rno/pathway", TMP / "kegg_link_rno.txt")):
        p, g = line.rstrip("\n").split("\t")
        sym = e2s["rat"].get(g.split(":")[1])
        if sym:
            sets[f"{p.split(':')[1]}|{names[p.split(':')[1]]}"].append(sym)
    save("rat", "KEGG", sets)

    # WikiPathways rat
    listing = curl("https://data.wikipathways.org/current/gmt/", TMP / "wp_listing.html").read_text()
    fname = sorted(set(re.findall(r"wikipathways-\d+-gmt-Rattus_norvegicus\.gmt", listing)))[-1]
    sets = {}
    for line in open(curl(f"https://data.wikipathways.org/current/gmt/{fname}", TMP / fname)):
        f = line.rstrip("\n").split("\t")
        nm = f[0].split("%")
        sets[f"{nm[2]}|{nm[0]}"] = [e2s["rat"][x] for x in f[2:] if x in e2s["rat"]]
    save("rat", "WikiPathways", sets)

    # Reactome, both species, all levels
    rf = curl("https://reactome.org/download/current/NCBI2Reactome_All_Levels.txt", TMP / "NCBI2Reactome_All_Levels.txt")
    by_sp = {sp: defaultdict(list) for sp in SPECIES}
    latin = {v[1]: k for k, v in SPECIES.items()}
    for line in open(rf):
        e, rid, _, nm, _, species = line.rstrip("\n").split("\t")
        sp = latin.get(species)
        if sp and e in e2s[sp]:
            by_sp[sp][f"{rid}|{nm}"].append(e2s[sp][e])
    for sp in SPECIES:
        save(sp, "Reactome", by_sp[sp])


if __name__ == "__main__":
    main()
