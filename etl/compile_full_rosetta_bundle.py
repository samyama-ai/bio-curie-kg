#!/usr/bin/env python3
"""Stage and compile the 100% Public-Domain / CC0 / CC-BY-4.0 Rosetta-Stone Concordance Bundle
and relational bridge snapshot (`rosetta-bridges.sgsnap` + `mesh_tree_2026.tsv`).

Implements Issues #325 & #326 (`FIRST-PRINCIPLES-KG-MERGE-METHODOLOGY.md` Layers 2, 3, and 5):
  1. HGNC Complete Set (CC0-1.0): human Gene equivalence (HGNC <-> Ensembl <-> NCBI Entrez <-> symbol/prev_symbol)
     + canonical (:Gene)-[:ENCODES]->(:Protein) edges.
  2. EMBL-EBI UniChem (CC0-1.0): ChEMBL <-> DrugBank <-> PubChem CID <-> ChEBI <-> FDA UNII drug equivalence.
  3. Monarch MONDO SSSOM (CC-BY-4.0): skos:exactMatch Disease equivalence (MONDO <-> DOID/EFO/MeSH/OMIM/Orphanet/ICD10/UMLS).
  4. Monarch HPO phenotype.hpoa (CC-BY-4.0): curated (:Disease)-[:HAS_PHENOTYPE]->(:Phenotype) edges.
  5. NLM Official MeSH 2026 XML (US Public Domain): DescriptorUI + DescriptorName + TreeNumber parent DAG
     -> `mesh_tree_2026.tsv` and AACT MeSHDescriptor `mesh_id` backfill.
  6. SIDER UMLS CUI Preferred Terms (from `s3://samyama-data/kg-data/sider/meddra_all_se.tsv` if available):
     repairs the `sider.sgsnap` `SideEffect.name = "PT"/"LLT"` loader defect.
  7. ISO-3166 + WHO Region / World Bank Income Group reference table for Country normalization.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import json
import os
import re
import subprocess
import time
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

URLS = {
    "hgnc_complete_set.txt": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    "src1src2.txt.gz": "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src2.txt.gz",
    "src1src22.txt.gz": "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src22.txt.gz",
    "src1src7.txt.gz": "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src7.txt.gz",
    "src1src14.txt.gz": "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src14.txt.gz",
    "mondo.sssom.tsv": "https://purl.obolibrary.org/obo/mondo/mappings/mondo.sssom.tsv",
    "phenotype.hpoa": "https://purl.obolibrary.org/obo/hp/hpoa/phenotype.hpoa",
    "desc2026.gz": "https://nlmpubs.nlm.nih.gov/projects/mesh/MESH_FILES/xmlmesh/desc2026.gz",
    "worldbank_countries.json": "https://api.worldbank.org/v2/country?format=json&per_page=350",
}


def fetch_cached(raw_dir: Path, fname: str, url: str) -> Path:
    dest = raw_dir / fname
    if dest.exists() and dest.stat().st_size > 1024:
        return dest
    print(f"[rosetta] downloading {fname} <- {url} ...")
    tmp = dest.with_suffix(dest.suffix + ".part")
    subprocess.run(
        ["curl", "-4", "-fsSL", "--retry", "4", "--retry-delay", "2", "-A", "samyama-rosetta/1.0", "-o", str(tmp), url],
        check=True,
    )
    tmp.replace(dest)
    time.sleep(0.4)
    return dest


class BipartiteGuardedUF:
    """Union-Find with primary-authority 1-to-1 cardinality guard (prevents hairball mega-clusters)."""

    def __init__(self, primary_prefix: str):
        self.parent: dict[str, str] = {}
        self.primary_of: dict[str, str] = {}
        self.primary_prefix = primary_prefix
        self.conflicts_refused = 0

    def find(self, x: str) -> str:
        if x not in self.parent:
            self.parent[x] = x
            if x.startswith(self.primary_prefix):
                self.primary_of[x] = x
            return x
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: str, b: str) -> bool:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return True
        pa, pb = self.primary_of.get(ra), self.primary_of.get(rb)
        if pa and pb and pa != pb:
            self.conflicts_refused += 1
            return False
        # Anchor on the root that carries a primary authority ID (or lexicographically smaller)
        if pb and not pa:
            ra, rb = rb, ra
            pa, pb = pb, pa
        elif not pa and not pb and rb < ra:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if pa:
            self.primary_of[ra] = pa
        return True

    def canonical_map(self, tag: str) -> dict[str, str]:
        out: dict[str, str] = {}
        for k in self.parent:
            r = self.find(k)
            anchor = self.primary_of.get(r, r)
            out[k] = f"{tag}:{anchor}"
        return out


def build_hgnc(path: Path) -> tuple[dict[str, str], list[tuple[str, str, str]]]:
    """Return (gene_curie_to_sgaf, [(gene_sgaf_id, symbol, uniprot_id), ...])."""
    uf = BipartiteGuardedUF("hgnc:")
    prev_sym_candidates: dict[str, set[str]] = defaultdict(set)
    active_symbols: set[str] = set()
    encodes_raw: list[tuple[str, str, str]] = []

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        for row in rdr:
            status = (row.get("status") or "").strip()
            if status and "Approved" not in status:
                continue
            hgnc_id = (row.get("hgnc_id") or "").strip().upper()
            if not hgnc_id.startswith("HGNC:"):
                continue
            h_key = f"hgnc:{hgnc_id}"
            uf.find(h_key)

            sym = (row.get("symbol") or "").strip().upper()
            if sym:
                active_symbols.add(sym)
                uf.union(h_key, f"symbol:{sym}")

            entrez = (row.get("entrez_id") or "").strip()
            if entrez.isdigit():
                uf.union(h_key, f"ncbigene:{entrez}")

            ensg = (row.get("ensembl_gene_id") or "").strip().upper()
            if ensg.startswith("ENSG"):
                uf.union(h_key, f"ensembl:{ensg}")

            for ps in re.split(r"[|,]", row.get("prev_symbol") or ""):
                ps_clean = ps.strip().strip('"').upper()
                if ps_clean:
                    prev_sym_candidates[ps_clean].add(h_key)

            for up in re.split(r"[|,]", row.get("uniprot_ids") or ""):
                up_clean = up.strip().strip('"').upper()
                if up_clean:
                    encodes_raw.append((h_key, sym, up_clean))

    # Only admit retired prev_symbols that do NOT collide with an active symbol and map 1-to-1!
    for ps_clean, targets in prev_sym_candidates.items():
        if ps_clean not in active_symbols and len(targets) == 1:
            uf.union(next(iter(targets)), f"symbol:{ps_clean}")

    cmap = uf.canonical_map("gene")
    encodes = [(cmap[h_key], sym, up) for (h_key, sym, up) in encodes_raw if h_key in cmap]
    print(
        f"[rosetta] HGNC: {len(cmap):,} gene keys mapped (conflicts_refused={uf.conflicts_refused}), "
        f"{len(encodes):,} (:Gene)-[:ENCODES]->(:Protein) pairs"
    )
    return cmap, encodes


def build_unichem(raw_dir: Path) -> dict[str, str]:
    """Build ChemicalEntity equivalence across ChEMBL, DrugBank, PubChem CID, ChEBI, FDA UNII."""
    uf = BipartiteGuardedUF("chembl:")
    mapping_specs = [
        ("src1src2.txt.gz", "drugbank:"),
        ("src1src22.txt.gz", "pubchem:"),
        ("src1src7.txt.gz", "chebi:CHEBI:"),
        ("src1src14.txt.gz", "unii:"),
    ]
    for fname, prefix in mapping_specs:
        fp = raw_dir / fname
        with gzip.open(fp, "rt", encoding="utf-8", errors="replace") as gz:
            for idx, line in enumerate(gz):
                if idx == 0 and "From" in line:
                    continue
                parts = line.strip().split("\t")
                if len(parts) < 2:
                    continue
                c_id = parts[0].strip().upper()
                other = parts[1].strip().upper()
                if not c_id.startswith("CHEMBL") or not other:
                    continue
                if prefix == "chebi:CHEBI:":
                    other = other.replace("CHEBI:", "")
                uf.union(f"chembl:{c_id}", f"{prefix}{other}")
    cmap = uf.canonical_map("drug")
    print(f"[rosetta] UniChem: {len(cmap):,} drug keys mapped (conflicts_refused={uf.conflicts_refused})")
    return cmap


def build_mondo_and_hpoa(mondo_path: Path, hpoa_path: Path) -> tuple[dict[str, str], list[tuple[str, str, str]]]:
    """Build Disease skos:exactMatch map + (:Disease)-[:HAS_PHENOTYPE]->(:Phenotype) bridge pairs."""
    uf = BipartiteGuardedUF("mondo:")
    with open(mondo_path, "r", encoding="utf-8", errors="replace") as fh:
        lines = (ln for ln in fh if not ln.startswith("#"))
        rdr = csv.DictReader(lines, delimiter="\t")
        for row in rdr:
            pred = (row.get("predicate_id") or "").strip()
            if "exactMatch" not in pred and "equivalent" not in pred.lower():
                continue
            subj = (row.get("subject_id") or "").strip().upper().replace("_", ":")
            obj = (row.get("object_id") or "").strip().upper().replace("_", ":")
            if not subj.startswith("MONDO:") or not obj:
                continue
            # Normalize common ontology prefixes (DOID:..., EFO:..., MESH:D..., OMIM:..., ORPHANET:..., ICD10CM:..., UMLS:C...)
            obj = obj.replace("ORPHANET:", "ORPHA:").replace("NCIT:", "NCIT:")
            uf.union(f"mondo:{subj}", f"xref:{obj}")

    cmap = uf.canonical_map("disease")

    # Parse HPOA (`database_id` -> `hpo_id`)
    pheno_edges_set: set[tuple[str, str, str]] = set()
    with open(hpoa_path, "r", encoding="utf-8", errors="replace") as fh:
        lines = (ln for ln in fh if not ln.startswith("#"))
        rdr = csv.DictReader(lines, delimiter="\t")
        for row in rdr:
            qual = (row.get("qualifier") or "").strip().upper()
            if qual == "NOT":
                continue
            db_id = (row.get("database_id") or "").strip().upper().replace("ORPHANET:", "ORPHA:")
            hpo_id = (row.get("hpo_id") or "").strip().upper()
            if not hpo_id.startswith("HP:"):
                continue
            sgaf_dis = cmap.get(f"xref:{db_id}") or cmap.get(f"mondo:{db_id}")
            if sgaf_dis:
                # Extract canonical MONDO:XXXXXXX
                mondo_code = sgaf_dis.split("mondo:", 1)[-1] if "mondo:" in sgaf_dis else db_id
                pheno_edges_set.add((sgaf_dis, mondo_code, hpo_id))

    pheno_edges = sorted(pheno_edges_set)
    print(
        f"[rosetta] MONDO+HPOA: {len(cmap):,} disease keys mapped (conflicts_refused={uf.conflicts_refused}), "
        f"{len(pheno_edges):,} curated (:Disease)-[:HAS_PHENOTYPE]->(:Phenotype) edges"
    )
    return cmap, pheno_edges


def build_mesh_2026(desc_gz: Path, out_tsv: Path) -> tuple[dict[str, str], dict[str, str]]:
    """Stream NLM desc2026.gz -> write `mesh_tree_2026.tsv` and return (lower_name->uid, drug_name->uid)."""
    uid_to_name: dict[str, str] = {}
    tree_to_uid: dict[str, str] = {}
    uid_trees: dict[str, list[str]] = {}
    name_to_uid: dict[str, str] = {}

    with gzip.open(desc_gz, "rb") as gz:
        for _event, elem in ET.iterparse(gz, events=("end",)):
            if elem.tag != "DescriptorRecord":
                continue
            uid_el = elem.find("DescriptorUI")
            name_el = elem.find("./DescriptorName/String")
            if uid_el is not None and name_el is not None and uid_el.text and name_el.text:
                uid = uid_el.text.strip()
                nm = name_el.text.strip()
                uid_to_name[uid] = nm
                name_to_uid[nm.lower()] = uid
                trees = [t.text.strip() for t in elem.findall("./TreeNumberList/TreeNumber") if t.text]
                uid_trees[uid] = trees
                for tr in trees:
                    tree_to_uid[tr] = uid
                # Also index pharmacological entry terms (1-to-1 unambiguous concept preferred names)
                for c_el in elem.findall("./ConceptList/Concept"):
                    if c_el.get("PreferredConceptYN") == "Y":
                        for t_el in c_el.findall("./TermList/Term/String"):
                            if t_el.text:
                                t_low = t_el.text.strip().lower()
                                name_to_uid.setdefault(t_low, uid)
            elem.clear()

    parent_count = 0
    with open(out_tsv, "w", encoding="utf-8") as out:
        out.write("# mesh_id\tname\tparent_mesh_ids\n")
        for uid in sorted(uid_to_name):
            parents: set[str] = set()
            for tr in uid_trees.get(uid, []):
                if "." in tr:
                    ptr = tr.rsplit(".", 1)[0]
                    puid = tree_to_uid.get(ptr)
                    if puid and puid != uid:
                        parents.add(puid)
            parent_count += len(parents)
            out.write(f"{uid}\t{uid_to_name[uid]}\t{','.join(sorted(parents))}\n")

    print(f"[rosetta] MeSH 2026: {len(uid_to_name):,} descriptors, {parent_count:,} IS_A parent links -> {out_tsv.name}")
    return name_to_uid, uid_to_name


def build_sider_cui_names(raw_dir: Path) -> dict[str, str]:
    """Fetch `s3://samyama-data/kg-data/sider/meddra_all_se.tsv` (if AWS available) to map UMLS CUI -> PT name."""
    dest = raw_dir / "meddra_all_se.tsv"
    if not dest.exists():
        subprocess.run(
            ["aws", "s3", "cp", "s3://samyama-data/kg-data/sider/meddra_all_se.tsv", str(dest), "--only-show-errors"],
            check=False,
        )
    cui_to_name: dict[str, str] = {}
    if dest.exists():
        with open(dest, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                # Format: stitch_flat, stitch_stereo, umls_cui_label, term_type (PT/LLT), umls_cui_meddra, side_effect_name
                if len(parts) >= 6:
                    ttype = parts[3].strip()
                    cui_a = parts[2].strip().upper()
                    cui_b = parts[4].strip().upper()
                    se_name = parts[5].strip()
                    if se_name:
                        if ttype == "PT" or cui_b not in cui_to_name:
                            if cui_b.startswith("C"):
                                cui_to_name[cui_b] = se_name
                            if cui_a.startswith("C"):
                                cui_to_name[cui_a] = se_name
        print(f"[rosetta] SIDER CUI->Name repair dictionary: {len(cui_to_name):,} UMLS CUIs")
    return cui_to_name


def build_worldbank_iso(wb_path: Path) -> dict[str, dict[str, str]]:
    """Build ISO-3166 alpha-2 / alpha-3 / country-name -> canonical ISO3 + income_level + region."""
    data = json.loads(wb_path.read_text(encoding="utf-8"))
    rows = data[1] if isinstance(data, list) and len(data) > 1 else []
    by_iso3: dict[str, dict[str, str]] = {}
    alias_to_iso3: dict[str, str] = {}
    for r in rows:
        iso3 = (r.get("id") or "").strip().upper()
        iso2 = (r.get("iso2Code") or "").strip().upper()
        name = (r.get("name") or "").strip()
        region = ((r.get("region") or {}).get("value") or "").strip()
        income = ((r.get("incomeLevel") or {}).get("value") or "").strip()
        if not iso3 or len(iso3) != 3 or region == "Aggregates":
            continue
        by_iso3[iso3] = {
            "iso3": iso3,
            "iso2": iso2,
            "name": name,
            "region": region,
            "income_level": income,
        }
        alias_to_iso3[iso3.lower()] = iso3
        if iso2:
            alias_to_iso3[iso2.lower()] = iso3
        if name:
            alias_to_iso3[name.lower()] = iso3
    # Common clinical-trial / WHO spelling aliases
    extra_aliases = {
        "united states": "USA",
        "united states of america": "USA",
        "uk": "GBR",
        "united kingdom": "GBR",
        "russia": "RUS",
        "russian federation": "RUS",
        "south korea": "KOR",
        "republic of korea": "KOR",
        "korea, republic of": "KOR",
        "iran": "IRN",
        "iran (islamic republic of)": "IRN",
        "vietnam": "VNM",
        "viet nam": "VNM",
        "taiwan": "TWN",
        "czechia": "CZE",
        "czech republic": "CZE",
        "turkey": "TUR",
        "turkiye": "TUR",
    }
    for k, v in extra_aliases.items():
        if v in by_iso3:
            alias_to_iso3[k] = v
    print(f"[rosetta] ISO-3166 / World Bank: {len(by_iso3)} sovereign countries, {len(alias_to_iso3)} aliases")
    return {"by_iso3": by_iso3, "alias_to_iso3": alias_to_iso3}


def write_rosetta_bridges_sgsnap(
    out_snap: Path,
    encodes: list[tuple[str, str, str]],
    pheno_edges: list[tuple[str, str, str]],
) -> dict[str, int]:
    """Emit `rosetta-bridges.sgsnap` carrying (:Gene)-[:ENCODES]->(:Protein) and (:Disease)-[:HAS_PHENOTYPE]->(:Phenotype)."""
    nodes: list[dict] = []
    edges: list[dict] = []
    nid = 0
    eid = 0

    gene_nodes: dict[str, int] = {}
    prot_nodes: dict[str, int] = {}
    dis_nodes: dict[str, int] = {}
    hpo_nodes: dict[str, int] = {}

    seen_enc: set[tuple[int, int]] = set()
    for sgaf_gene, sym, up in encodes:
        g_idx = gene_nodes.get(sgaf_gene)
        if g_idx is None:
            nid += 1
            g_idx = nid
            gene_nodes[sgaf_gene] = g_idx
            props = {"_sgaf_id": sgaf_gene, "provenance": "HGNC-CC0"}
            if sym:
                props["symbol"] = sym
            nodes.append({"t": "n", "id": g_idx, "labels": ["Gene"], "props": props})
        p_idx = prot_nodes.get(up)
        if p_idx is None:
            nid += 1
            p_idx = nid
            prot_nodes[up] = p_idx
            nodes.append(
                {
                    "t": "n",
                    "id": p_idx,
                    "labels": ["Protein"],
                    "props": {"uniprot_id": up, "_sgaf_id": f"protein:uniprot:{up.lower()}", "provenance": "HGNC-CC0"},
                }
            )
        if (g_idx, p_idx) not in seen_enc:
            seen_enc.add((g_idx, p_idx))
            eid += 1
            edges.append({"t": "e", "id": eid, "src": g_idx, "tgt": p_idx, "type": "ENCODES", "props": {}})

    seen_hp: set[tuple[int, int]] = set()
    for sgaf_dis, mondo_code, hpo_id in pheno_edges:
        d_idx = dis_nodes.get(sgaf_dis)
        if d_idx is None:
            nid += 1
            d_idx = nid
            dis_nodes[sgaf_dis] = d_idx
            props = {"_sgaf_id": sgaf_dis, "provenance": "MONDO-HPOA-CC-BY-4.0"}
            if mondo_code.startswith("MONDO:"):
                props["mondo_id"] = mondo_code
            nodes.append({"t": "n", "id": d_idx, "labels": ["Disease"], "props": props})
        h_idx = hpo_nodes.get(hpo_id)
        if h_idx is None:
            nid += 1
            h_idx = nid
            hpo_nodes[hpo_id] = h_idx
            nodes.append(
                {
                    "t": "n",
                    "id": h_idx,
                    "labels": ["Phenotype"],
                    "props": {"hpo_id": hpo_id, "_sgaf_id": f"pheno:{hpo_id.lower()}", "provenance": "HPOA-CC-BY-4.0"},
                }
            )
        if (d_idx, h_idx) not in seen_hp:
            seen_hp.add((d_idx, h_idx))
            eid += 1
            edges.append({"t": "e", "id": eid, "src": d_idx, "tgt": h_idx, "type": "HAS_PHENOTYPE", "props": {}})

    header = {
        "format": "sgsnap",
        "version": 2,
        "tenant": "rosetta-bridges",
        "node_count": len(nodes),
        "edge_count": len(edges),
        "labels": ["Disease", "Gene", "Phenotype", "Protein"],
        "edge_types": ["ENCODES", "HAS_PHENOTYPE"],
        "created_at": dt.datetime.now(dt.timezone.utc).isoformat(),
        "samyama_version": "1.18.0",
    }
    with gzip.open(out_snap, "wt", encoding="utf-8", compresslevel=3) as gz:
        gz.write(json.dumps(header, separators=(",", ":")) + "\n")
        for rec in nodes:
            gz.write(json.dumps(rec, separators=(",", ":")) + "\n")
        for rec in edges:
            gz.write(json.dumps(rec, separators=(",", ":")) + "\n")

    print(
        f"[rosetta] Wrote {out_snap.name}: {len(nodes):,} anchor nodes, {len(edges):,} bridge edges "
        f"({len(seen_enc):,} ENCODES + {len(seen_hp):,} HAS_PHENOTYPE)"
    )
    return {
        "node_count": len(nodes),
        "edge_count": len(edges),
        "encodes_edges": len(seen_enc),
        "has_phenotype_edges": len(seen_hp),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    out_dir: Path = args.out_dir
    raw_dir = out_dir / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    for fname, url in URLS.items():
        fetch_cached(raw_dir, fname, url)

    gene_map, encodes = build_hgnc(raw_dir / "hgnc_complete_set.txt")
    drug_map = build_unichem(raw_dir)
    disease_map, pheno_edges = build_mondo_and_hpoa(raw_dir / "mondo.sssom.tsv", raw_dir / "phenotype.hpoa")
    mesh_name_to_uid, mesh_uid_to_name = build_mesh_2026(raw_dir / "desc2026.gz", out_dir / "mesh_tree_2026.tsv")
    sider_cui_names = build_sider_cui_names(raw_dir)
    iso_countries = build_worldbank_iso(raw_dir / "worldbank_countries.json")

    bridge_stats = write_rosetta_bridges_sgsnap(out_dir / "rosetta-bridges.sgsnap", encodes, pheno_edges)

    bundle = {
        "version": 1,
        "generated_at": dt.datetime.now(dt.timezone.utc).isoformat(),
        "licenses": {
            "hgnc": "CC0-1.0",
            "unichem": "CC0-1.0",
            "mondo_sssom": "CC-BY-4.0",
            "hpo_phenotype_hpoa": "CC-BY-4.0",
            "nlm_mesh_2026": "US Public Domain",
            "worldbank_iso3166": "CC-BY-4.0 / ISO-3166",
        },
        "bridge_stats": bridge_stats,
        "gene_map": gene_map,
        "drug_map": drug_map,
        "disease_map": disease_map,
        "mesh_name_to_uid": mesh_name_to_uid,
        "mesh_uid_to_name": mesh_uid_to_name,
        "sider_cui_names": sider_cui_names,
        "iso_countries": iso_countries,
        "act_aliases": {
            "indian penal code": "IN:IPC",
            "indian penal code, 1860": "IN:IPC",
            "penal code, 1860": "IN:IPC",
            "bharatiya nyaya sanhita": "IN:BNS",
            "bharatiya nyaya sanhita, 2023": "IN:BNS",
            "code of criminal procedure": "IN:CRPC",
            "code of criminal procedure, 1973": "IN:CRPC",
            "criminal procedure code": "IN:CRPC",
            "bharatiya nagarik suraksha sanhita, 2023": "IN:BNSS",
            "information technology act, 2000": "IN:ITACT",
            "narcotic drugs and psychotropic substances act": "IN:NDPS",
            "narcotic drugs and psychotropic substances act, 1985": "IN:NDPS",
            "protection of children from sexual offences act, 2012": "IN:POCSO",
            "arms act": "IN:ARMS",
            "arms act, 1959": "IN:ARMS",
            "indian arms act": "IN:ARMS",
            "dowry prohibition act": "IN:DOWRY",
            "dowry prohibition act, 1961": "IN:DOWRY",
            "scheduled castes and scheduled tribes (prevention of atrocities) act": "IN:SCST",
            "scheduled castes and scheduled tribes (prevention of atrocities) act, 1989": "IN:SCST",
            "scheduled castes and the scheduled tribes (prevention of atrocities) act, 1989": "IN:SCST",
            "prevention of corruption act": "IN:PCA",
            "prevention of corruption act, 1988": "IN:PCA",
            "prevention of money-laundering act, 2002": "IN:PMLA",
            "constitution of india": "IN:CONST",
        },
    }
    bundle_path = out_dir / "rosetta_concordance_v1.json.gz"
    with gzip.open(bundle_path, "wt", encoding="utf-8", compresslevel=5) as gz:
        json.dump(bundle, gz, separators=(",", ":"))
    print(f"[rosetta] Wrote concordance bundle: {bundle_path} ({bundle_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
