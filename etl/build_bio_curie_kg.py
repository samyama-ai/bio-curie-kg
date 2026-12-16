#!/usr/bin/env python3
"""Deterministic builder for bio-curie-kg v1.0.0 (Biomedical W3C CURIE Namespace & SSSOM/HIL Concordance KG).

First repository in Samyama's `<domain>-curie-kg` W3C CURIE alignment-spine series.
Combines 100% open / public-domain / CC0-1.0 / CC-BY-4.0 primary sources (TRUST-03 compliant):
  1. Bioregistry (CC0-1.0): All ~3,017 W3C CURIE biological prefix specifications + inter-namespace DEPENDS_ON DAG.
  2. NamespaceDomain OEH (:IS_A) 3-level taxonomy grouping W3C CURIE namespaces across life-science domains.
  3. HGNC Complete Set (CC0-1.0): Canonical human :Gene <-> :Protein (:ENCODES) W3C CURIE hubs + real historical
     prev_symbol multi-gene collisions quarantined for Human-in-the-Loop (HIL) review.
  4. EMBL-EBI UniChem (CC0-1.0): 4-authority clinical :Drug W3C CURIE hubs (ChEMBL <-> DrugBank <-> ChEBI <-> FDA UNII).
  5. Monarch MONDO SSSOM (CC-BY-4.0): Multi-authority :Disease W3C CURIE hubs (>= 5 clinical nosologies).
  6. SGAF Curation Governance (:CurationRule): Explicit `sssom-automated` vs. `hil-curated` / `hil-quarantined` rules.
"""
from __future__ import annotations

import csv
import gzip
import json
import subprocess
from collections import defaultdict
from pathlib import Path
from typing import Any

from etl.sgsnap_io import sha256_file, write_sgsnap

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
SNAP_OUT = ROOT / "data" / "snapshots" / "bio-curie-kg.sgsnap"
QUERIES_FILE = ROOT / "queries" / "bio-curie-kg.sgqueries"
MANIFEST_OUT = RAW_DIR / "manifest_sha256.json"

URLS = {
    "bioregistry.json": "https://raw.githubusercontent.com/biopragmatics/bioregistry/main/src/bioregistry/data/bioregistry.json",
    "hgnc_complete_set.txt": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    "mondo.sssom.tsv": "https://purl.obolibrary.org/obo/mondo/mappings/mondo.sssom.tsv",
    "src1src2.txt.gz": "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src2.txt.gz",
    "src1src7.txt.gz": "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src7.txt.gz",
    "src1src14.txt.gz": "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src14.txt.gz",
}

FEDERATION_AUTHORITIES = {
    "mondo", "hgnc", "uniprot", "chembl", "chembl.compound", "chembl.target",
    "drugbank", "pubchem.compound", "chebi", "unii", "go", "hp", "mesh",
    "doid", "efo", "ncbigene", "ensembl", "reactome", "orphanet", "omim",
    "snomedct", "umls", "cl", "ncit", "icd10cm", "pubmed", "clinicaltrials",
}

PRIORITY_GENES = [
    "TP53", "BRCA1", "BRCA2", "EGFR", "COL1A1", "FBXO32", "CYP3A4", "CYP2D6",
    "ABCB1", "KRAS", "BRAF", "ERBB2", "PIK3CA", "PTEN", "AKT1", "MTOR",
    "VEGFA", "TNF", "IL6", "ACE2", "APOE", "CFTR", "HBB", "SNCA", "APP",
]


def ensure_raw_files() -> dict[str, str]:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    manifest: dict[str, str] = {}
    for fname, url in URLS.items():
        dest = RAW_DIR / fname
        if not dest.exists() or dest.stat().st_size < 512:
            subprocess.run(
                ["curl", "-4", "-fsSL", "--retry", "4", "-A", "samyama-bio-curie-kg/1.0", "-o", str(dest), url],
                check=True,
            )
        manifest[fname] = sha256_file(dest)
    MANIFEST_OUT.write_text(json.dumps({"sources": URLS, "sha256": manifest}, indent=2) + "\n", encoding="utf-8")
    return manifest


def classify_bioregistry_domain(prefix: str, entry: dict[str, Any]) -> str:
    text = f"{prefix} {entry.get('name') or ''} {entry.get('description') or ''}".lower()
    mappings = entry.get("mappings") or {}
    if prefix in {"hgnc", "ncbigene", "ensembl", "refseq", "dbsnp", "clinvar"} or any(
        w in text for w in ("gene", "genom", "transcript", "nucleotide", "variant", "snp", "chromosome", "dna", "rna")
    ):
        return "SUB-GENES-VARIANTS"
    if prefix in {"uniprot", "pfam", "pdb", "interpro", "ec"} or any(
        w in text for w in ("protein", "proteom", "peptide", "enzyme", "kinase", "domain", "fold")
    ):
        return "SUB-PROTEINS-STRUCTURES"
    if prefix in {"chembl", "chembl.compound", "drugbank", "pubchem.compound", "chebi", "unii", "rxnorm", "inchi", "inchikey"} or any(
        w in text for w in ("chem", "drug", "compound", "molecule", "pharmac", "metabol", "lipid", "glycan", "smiles", "tox")
    ):
        return "SUB-SMALL-MOLECULES-DRUGS"
    if prefix in {"mondo", "doid", "icd10cm", "icd10", "icd11", "snomedct", "omim", "orphanet", "ncit", "efo"} or any(
        w in text for w in ("disease", "cancer", "clinical", "syndrom", "disorder", "nosolog", "trial", "patient", "medical")
    ):
        return "SUB-DISEASE-CLINICAL"
    if prefix in {"hp", "cl", "uberon", "bto", "fma"} or any(
        w in text for w in ("phenotyp", "anatom", "cell", "tissue", "organ", "taxon", "species", "biodivers")
    ):
        return "SUB-PHENOTYPE-CELL-TAXON"
    if prefix in {"go", "reactome", "wikipathways", "kegg.pathway"} or "obofoundry" in mappings or any(
        w in text for w in ("ontolog", "pathway", "process", "function", "interaction", "network")
    ):
        return "SUB-ONTOLOGY-PATHWAYS"
    return "SUB-LITERATURE-REGISTRIES"


def build_kg() -> dict[str, Any]:
    ensure_raw_files()

    nodes: list[dict[str, Any]] = []
    edges: list[dict[str, Any]] = []
    next_nid = 1
    next_eid = 1

    def add_node(labels: list[str], props: dict[str, Any]) -> int:
        nonlocal next_nid
        nid = next_nid
        next_nid += 1
        nodes.append({"id": nid, "labels": labels, "props": props})
        return nid

    def add_edge(src: int, tgt: int, etype: str, props: dict[str, Any]) -> int:
        nonlocal next_eid
        eid = next_eid
        next_eid += 1
        edges.append({"id": eid, "src": src, "tgt": tgt, "type": etype, "props": props})
        return eid

    # 1. Layer 1A: NamespaceDomain OEH (:IS_A) 3-level hierarchy
    domain_specs = [
        ("W3C-CURIE-BIO", "Life-Science W3C CURIE Namespace Taxonomy", None, 0),
        ("DOM-GENOMICS-PROTEOMICS", "Genomics, Variants & Proteomics", "W3C-CURIE-BIO", 1),
        ("DOM-CHEMISTRY-PHARMACOLOGY", "Chemistry, Drugs & Exposome", "W3C-CURIE-BIO", 1),
        ("DOM-DISEASE-CLINICAL", "Disease Nosology & Clinical Vocabularies", "W3C-CURIE-BIO", 1),
        ("DOM-ONTOLOGY-PHENOTYPE", "Phenotypes, Cell Types, Pathways & OBO Ontologies", "W3C-CURIE-BIO", 1),
        ("DOM-LITERATURE-REGISTRIES", "Literature, Identifiers & Cross-Domain Registries", "W3C-CURIE-BIO", 1),
        ("SUB-GENES-VARIANTS", "Gene Nomenclature & Genomic Variants", "DOM-GENOMICS-PROTEOMICS", 2),
        ("SUB-PROTEINS-STRUCTURES", "Proteins, Enzymes & 3D Structures", "DOM-GENOMICS-PROTEOMICS", 2),
        ("SUB-SMALL-MOLECULES-DRUGS", "Small Molecules, Clinical Drugs & Toxicants", "DOM-CHEMISTRY-PHARMACOLOGY", 2),
        ("SUB-DISEASE-CLINICAL", "Disease Ontologies & Clinical Coding Systems", "DOM-DISEASE-CLINICAL", 2),
        ("SUB-PHENOTYPE-CELL-TAXON", "Phenotypes, Single-Cell & Taxonomic Vocabularies", "DOM-ONTOLOGY-PHENOTYPE", 2),
        ("SUB-ONTOLOGY-PATHWAYS", "Biological Pathways & Foundational OBO Ontologies", "DOM-ONTOLOGY-PHENOTYPE", 2),
        ("SUB-LITERATURE-REGISTRIES", "Bibliographic Corpora & Authority Registries", "DOM-LITERATURE-REGISTRIES", 2),
    ]
    domain_nid: dict[str, int] = {}
    for did, dname, parent_id, level in domain_specs:
        domain_nid[did] = add_node(
            ["NamespaceDomain"],
            {
                "domain_id": did,
                "name": dname,
                "hierarchy_level": level,
                "standard": "W3C-CURIE-1.0",
                "provenance": "public-primary",
                "source": "Samyama SGAF W3C CURIE Taxonomy",
                "license": "CC-BY-4.0",
            },
        )
    for did, _, parent_id, _ in domain_specs:
        if parent_id:
            add_edge(
                domain_nid[did],
                domain_nid[parent_id],
                "IS_A",
                {"provenance": "public-primary", "source": "Samyama SGAF W3C CURIE Taxonomy", "license": "CC-BY-4.0"},
            )

    # 2. Layer 1B: All Bioregistry (CC0-1.0) W3C CURIE Namespace specifications
    bioreg: dict[str, dict[str, Any]] = json.loads((RAW_DIR / "bioregistry.json").read_text(encoding="utf-8"))
    ns_nid: dict[str, int] = {}
    for prefix in sorted(bioreg.keys()):
        entry = bioreg[prefix]
        mappings = entry.get("mappings") or {}
        sub_dom = classify_bioregistry_domain(prefix, entry)
        props: dict[str, Any] = {
            "prefix": prefix,
            "name": entry.get("name") or prefix,
            "deprecated": bool(entry.get("deprecated", False)),
            "is_federation_authority": prefix in FEDERATION_AUTHORITIES,
            "provenance": "public-primary",
            "source": "Bioregistry (bioregistry.io)",
            "license": "CC0-1.0",
        }
        if entry.get("pattern"):
            props["pattern"] = str(entry["pattern"])
        if entry.get("uri_format"):
            props["uri_format"] = str(entry["uri_format"])
        if entry.get("example"):
            props["example_id"] = str(entry["example"])
        if mappings.get("miriam"):
            props["miriam_prefix"] = str(mappings["miriam"])
        if mappings.get("obofoundry"):
            props["obofoundry_prefix"] = str(mappings["obofoundry"])
        if mappings.get("wikidata.property"):
            props["wikidata_property"] = str(mappings["wikidata.property"])

        nid = add_node(["CurieNamespace"], props)
        ns_nid[prefix] = nid
        add_edge(
            nid,
            domain_nid[sub_dom],
            "IN_DOMAIN",
            {"provenance": "public-primary", "source": "Bioregistry (bioregistry.io)", "license": "CC0-1.0"},
        )

    for prefix in sorted(bioreg.keys()):
        deps = bioreg[prefix].get("depends_on") or []
        for dep in deps:
            if dep in ns_nid and dep != prefix:
                add_edge(
                    ns_nid[prefix],
                    ns_nid[dep],
                    "DEPENDS_ON",
                    {"provenance": "public-primary", "source": "Bioregistry (bioregistry.io)", "license": "CC0-1.0"},
                )

    # 3. Layer 2A: HGNC Complete Set (CC0-1.0) -> Human :Gene -> :Protein (:ENCODES) + real HIL symbol-collision audit
    prev_sym_to_hgncs: dict[str, list[dict[str, str]]] = defaultdict(list)
    active_symbols: set[str] = set()
    approved_rows: list[dict[str, str]] = []

    with open(RAW_DIR / "hgnc_complete_set.txt", "r", encoding="utf-8", errors="replace") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        for row in rdr:
            status = (row.get("status") or "").strip()
            if status and "Approved" not in status:
                continue
            hgnc_id = (row.get("hgnc_id") or "").strip()
            sym = (row.get("symbol") or "").strip()
            if not hgnc_id.startswith("HGNC:") or not sym:
                continue
            active_symbols.add(sym.upper())
            approved_rows.append(row)
            prev = (row.get("prev_symbol") or "").strip().strip('"')
            if prev:
                for ps in prev.split("|"):
                    ps_clean = ps.strip().upper()
                    if ps_clean:
                        prev_sym_to_hgncs[ps_clean].append(row)

    # Real historical symbols that map to >=2 distinct approved HGNC genes (ambiguous without HIL / primary ID!)
    collision_hgnc_ids: dict[str, str] = {}
    collision_examples: list[str] = []
    for ps_sym in sorted(prev_sym_to_hgncs.keys()):
        if ps_sym in active_symbols:
            continue
        distinct_rows = {r["hgnc_id"]: r for r in prev_sym_to_hgncs[ps_sym]}
        if len(distinct_rows) >= 2 and len(collision_examples) < 12:
            collision_examples.append(f"{ps_sym}->({','.join(sorted(distinct_rows.keys()))})")
            for hid in sorted(distinct_rows.keys()):
                collision_hgnc_ids[hid] = ps_sym

    # Select priority translational targets + collision audit genes + top multi-CURIE human genes (220 total)
    selected_gene_rows: list[dict[str, str]] = []
    seen_hgnc: set[str] = set()
    by_sym = {r["symbol"].strip(): r for r in approved_rows}
    by_hid = {r["hgnc_id"].strip(): r for r in approved_rows}

    for sym in PRIORITY_GENES:
        r = by_sym.get(sym)
        if r and r["hgnc_id"] not in seen_hgnc:
            selected_gene_rows.append(r)
            seen_hgnc.add(r["hgnc_id"])

    for hid in sorted(collision_hgnc_ids.keys()):
        r = by_hid.get(hid)
        if r and hid not in seen_hgnc:
            selected_gene_rows.append(r)
            seen_hgnc.add(hid)

    for r in approved_rows:
        if len(selected_gene_rows) >= 220:
            break
        hid = r["hgnc_id"].strip()
        if hid in seen_hgnc:
            continue
        if (r.get("ensembl_gene_id") or "").strip() and (r.get("entrez_id") or "").strip() and (r.get("uniprot_ids") or "").strip():
            selected_gene_rows.append(r)
            seen_hgnc.add(hid)

    protein_nid_by_up: dict[str, int] = {}
    quarantined_gene_nids: list[int] = []

    for r in selected_gene_rows:
        hid = r["hgnc_id"].strip()
        sym = r["symbol"].strip()
        ens = (r.get("ensembl_gene_id") or "").strip()
        entrez = (r.get("entrez_id") or "").strip()
        ups = [u.strip() for u in (r.get("uniprot_ids") or "").strip().strip('"').split("|") if u.strip()]
        gprops: dict[str, Any] = {
            "hgnc_id": hid,
            "symbol": sym,
            "name": (r.get("name") or sym).strip(),
            "_sgaf_id": f"gene:hgnc:{hid}",
            "taxon": "NCBITaxon:9606",
            "provenance": "public-primary",
            "source": "HGNC Complete Set (genenames.org)",
            "license": "CC0-1.0",
        }
        curie_ns_targets = ["hgnc"]
        if ens:
            gprops["ensembl_id"] = f"ensembl:{ens}"
            curie_ns_targets.append("ensembl")
        if entrez:
            gprops["ncbi_gene_id"] = f"ncbigene:{entrez}"
            curie_ns_targets.append("ncbigene")
        if hid in collision_hgnc_ids:
            gprops["ambiguous_prev_symbol"] = collision_hgnc_ids[hid]
            gprops["hil_status"] = "quarantined_prev_symbol_collision"
        gprops["curie_count"] = len(curie_ns_targets)

        gnid = add_node(["Gene"], gprops)
        if hid in collision_hgnc_ids:
            quarantined_gene_nids.append(gnid)

        for pfx in curie_ns_targets:
            if pfx in ns_nid:
                add_edge(gnid, ns_nid[pfx], "HAS_CURIE_IN", {"provenance": "public-primary", "source": "HGNC Complete Set", "license": "CC0-1.0"})

        for up in ups[:2]:
            pnid = protein_nid_by_up.get(up)
            if pnid is None:
                pnid = add_node(
                    ["Protein"],
                    {
                        "uniprot_id": up,
                        "curie": f"uniprot:{up}",
                        "_sgaf_id": f"protein:uniprot:{up.lower()}",
                        "provenance": "public-primary",
                        "source": "HGNC / UniProt Cross-Reference",
                        "license": "CC0-1.0",
                    },
                )
                protein_nid_by_up[up] = pnid
                if "uniprot" in ns_nid:
                    add_edge(pnid, ns_nid["uniprot"], "HAS_CURIE_IN", {"provenance": "public-primary", "source": "HGNC / UniProt Cross-Reference", "license": "CC0-1.0"})
            add_edge(gnid, pnid, "ENCODES", {"provenance": "public-primary", "source": "HGNC Complete Set", "license": "CC0-1.0"})

    # 4. Layer 2B: EMBL-EBI UniChem (CC0-1.0) -> 4-authority clinical :Drug W3C CURIE hubs
    def read_unichem_pairs(fname: str) -> dict[str, str]:
        out: dict[str, str] = {}
        with gzip.open(RAW_DIR / fname, "rt", encoding="utf-8", errors="replace") as fh:
            for idx, ln in enumerate(fh):
                if idx == 0 and "From" in ln:
                    continue
                parts = ln.strip().split("\t")
                if len(parts) >= 2 and parts[0] not in out:
                    out[parts[0]] = parts[1]
        return out

    c2db = read_unichem_pairs("src1src2.txt.gz")
    c2chebi = read_unichem_pairs("src1src7.txt.gz")
    c2unii = read_unichem_pairs("src1src14.txt.gz")

    four_way_chembls = sorted(
        [cid for cid in c2db if cid in c2chebi and cid in c2unii],
        key=lambda c: c2db[c],
    )
    # Guarantee Metformin (CHEMBL1431 / DB00331) and key clinical drugs are included first
    must_have_chembl = ["CHEMBL1431", "CHEMBL941", "CHEMBL2103830", "CHEMBL3301610", "CHEMBL148", "CHEMBL8"]
    ordered_drugs: list[str] = []
    for mc in must_have_chembl:
        if mc in c2db and mc not in ordered_drugs:
            ordered_drugs.append(mc)
    for c in four_way_chembls:
        if len(ordered_drugs) >= 200:
            break
        if c not in ordered_drugs:
            ordered_drugs.append(c)

    for cid in ordered_drugs:
        db_id = c2db[cid]
        chebi_id = c2chebi.get(cid)
        unii_id = c2unii.get(cid)
        dprops: dict[str, Any] = {
            "chembl_id": f"chembl.compound:{cid}",
            "drugbank_id": f"drugbank:{db_id}",
            "_sgaf_id": f"drug:chembl:{cid}",
            "provenance": "public-primary",
            "source": "EMBL-EBI UniChem Whole-Source Mapping",
            "license": "CC0-1.0",
        }
        ns_list = ["chembl.compound", "drugbank"]
        if chebi_id:
            dprops["chebi_id"] = f"chebi:CHEBI:{chebi_id}"
            ns_list.append("chebi")
        if unii_id:
            dprops["unii"] = f"unii:{unii_id}"
            ns_list.append("unii")
        dprops["curie_count"] = len(ns_list)
        dnid = add_node(["Drug"], dprops)
        for pfx in ns_list:
            if pfx in ns_nid:
                add_edge(dnid, ns_nid[pfx], "HAS_CURIE_IN", {"provenance": "public-primary", "source": "EMBL-EBI UniChem", "license": "CC0-1.0"})

    # 5. Layer 2C: Monarch MONDO SSSOM (CC-BY-4.0) -> Multi-authority clinical :Disease W3C CURIE hubs
    mondo_names: dict[str, str] = {}
    mondo_xrefs: dict[str, dict[str, str]] = defaultdict(dict)
    prefix_normalize = {
        "DOID": ("doid", "doid"),
        "MESH": ("mesh", "mesh_id"),
        "NCIT": ("ncit", "ncit_id"),
        "ORPHANET": ("orphanet", "orpha_id"),
        "ORPHA": ("orphanet", "orpha_id"),
        "OMIM": ("omim", "omim_id"),
        "ICD10CM": ("icd10cm", "icd10cm"),
        "SCTID": ("snomedct", "sctid"),
    }
    with open(RAW_DIR / "mondo.sssom.tsv", "r", encoding="utf-8", errors="replace") as fh:
        data_lines = (ln for ln in fh if not ln.startswith("#"))
        rdr = csv.DictReader(data_lines, delimiter="\t")
        for row in rdr:
            if "exactMatch" not in (row.get("predicate_id") or ""):
                continue
            subj = (row.get("subject_id") or "").strip()
            obj = (row.get("object_id") or "").strip()
            lbl = (row.get("subject_label") or "").strip()
            if not subj.startswith("MONDO:") or ":" not in obj:
                continue
            if lbl and subj not in mondo_names:
                mondo_names[subj] = lbl
            opfx, oloc = obj.split(":", 1)
            mapped = prefix_normalize.get(opfx.upper())
            if mapped and mapped[0] not in mondo_xrefs[subj]:
                mondo_xrefs[subj][mapped[0]] = f"{mapped[0]}:{oloc}"

    ranked_mondos = sorted(
        mondo_xrefs.keys(),
        key=lambda m: (-len(mondo_xrefs[m]), m),
    )[:160]

    for mid in ranked_mondos:
        xref_map = mondo_xrefs[mid]
        dis_props: dict[str, Any] = {
            "mondo_id": mid,
            "name": mondo_names.get(mid, mid),
            "_sgaf_id": f"disease:mondo:{mid}",
            "curie_count": 1 + len(xref_map),
            "provenance": "public-primary",
            "source": "Monarch MONDO SSSOM (mondo.sssom.tsv)",
            "license": "CC-BY-4.0",
        }
        for bpfx, (_, prop_key) in prefix_normalize.items():
            ns_key = prefix_normalize[bpfx][0]
            if ns_key in xref_map:
                dis_props[prop_key] = xref_map[ns_key]
        dis_nid = add_node(["Disease"], dis_props)
        if "mondo" in ns_nid:
            add_edge(dis_nid, ns_nid["mondo"], "HAS_CURIE_IN", {"provenance": "public-primary", "source": "Monarch MONDO SSSOM", "license": "CC-BY-4.0"})
        for ns_key in sorted(xref_map.keys()):
            if ns_key in ns_nid:
                add_edge(dis_nid, ns_nid[ns_key], "HAS_CURIE_IN", {"provenance": "public-primary", "source": "Monarch MONDO SSSOM", "license": "CC-BY-4.0"})

    # 6. Layer 3: SGAF Curation Governance (:CurationRule) — Automated SSSOM + Human-in-the-Loop (HIL) Blueprint
    curation_rules = [
        (
            "RULE-SSSOM-01",
            "sssom-automated",
            "Bipartite-Guarded 1-to-1 Equivalence",
            "UniChem CC0 small-molecule exact equivalence (ChEMBL <-> DrugBank <-> PubChem <-> ChEBI <-> FDA UNII) with 0 primary-authority conflicts.",
            ["chembl.compound", "drugbank", "pubchem.compound", "chebi", "unii"],
            False,
        ),
        (
            "RULE-SSSOM-02",
            "sssom-automated",
            "Bipartite-Guarded 1-to-1 Equivalence",
            "Monarch MONDO SSSOM skos:exactMatch closure across MONDO, DOID, MeSH, NCIt, Orphanet, OMIM, ICD10CM, and SNOMED-CT refusing 1-to-many broadMatch collapses.",
            ["mondo", "doid", "mesh", "ncit", "orphanet", "omim", "icd10cm", "snomedct"],
            False,
        ),
        (
            "RULE-SSSOM-03",
            "sssom-automated",
            "Taxon-Scoped Gene Equivalence",
            "HGNC CC0 human Gene closure (hgnc <-> ensembl <-> ncbigene <-> active symbol) strictly gated to Homo sapiens (NCBITaxon:9606).",
            ["hgnc", "ensembl", "ncbigene"],
            False,
        ),
        (
            "RULE-HIL-01",
            "hil-quarantined",
            "Historical Multi-Gene Symbol Collision Guard",
            f"Quarantines ambiguous retired HGNC prev_symbol aliases shared by >=2 distinct approved human genes (e.g. {', '.join(collision_examples[:4])}) for Human-in-the-Loop disambiguation rather than transitive mega-cluster collapse.",
            ["hgnc"],
            True,
        ),
        (
            "RULE-HIL-02",
            "hil-curated",
            "Ontological Sort-Gating (#1808 Orthologue Guard)",
            "Forbids unscoped Gene.symbol / gene_name deduplication on multi-species UniProt :Protein (preserving 569,099 distinct proteins and preventing 76.9% orthologue/isoform destruction).",
            ["uniprot", "hgnc"],
            False,
        ),
        (
            "RULE-HIL-03",
            "hil-curated",
            "Cross-Granularity Relation Algebra (Central Dogma)",
            "Forbids node-collapsing :Gene into :Protein even when 1-to-1 cross-referenced; emits typed (:Gene)-[:ENCODES]->(:Protein) bridge edges.",
            ["hgnc", "uniprot", "ensembl"],
            False,
        ),
        (
            "RULE-HIL-04",
            "hil-curated",
            "Column-Misnaming W3C CURIE Value Dispatch",
            "Dispatches ^C\\d{7}$ values stored in DrugInteractions.meddra_id as UMLS CUIs (umls:C...), recovering 5,610 exact adverse-event merges with SIDER.umls_cui and 2,813 FAERS MedDRA PT bridges.",
            ["umls"],
            False,
        ),
        (
            "RULE-HIL-05",
            "hil-curated",
            "Clinical Occurrent Non-Collapse Invariant",
            "BFO Occurrents (Synthea OMOP visits/exposures, FAERS case reports, ChEMBL assay activities) are excluded from owl:sameAs node collapse (0 false patient merges across 192.6M clinical nodes) and linked via :CODED_AS.",
            ["clinicaltrials", "pubmed", "mesh"],
            False,
        ),
    ]

    for rid, mode, rtype, summary, prefixes, link_quarantined in curation_rules:
        rnid = add_node(
            ["CurationRule"],
            {
                "rule_id": rid,
                "curation_mode": mode,
                "rule_type": rtype,
                "summary": summary,
                "domain_spine": "bio-curie-kg",
                "provenance": "public-primary",
                "source": "Samyama SGAF SSSOM+HIL Curation Ledger",
                "license": "CC-BY-4.0",
            },
        )
        for pfx in prefixes:
            if pfx in ns_nid:
                add_edge(
                    rnid,
                    ns_nid[pfx],
                    "GOVERNS_NAMESPACE",
                    {"provenance": "public-primary", "source": "Samyama SGAF SSSOM+HIL Curation Ledger", "license": "CC-BY-4.0"},
                )
        if link_quarantined:
            for qnid in quarantined_gene_nids:
                add_edge(
                    rnid,
                    qnid,
                    "QUARANTINES_CONFLICT_ON",
                    {"provenance": "public-primary", "source": "HGNC Complete Set + Samyama HIL Audit", "license": "CC0-1.0"},
                )

    hierarchies = [
        {"name": "w3c_curie_namespace_taxonomy", "edge_types": ["IS_A"], "reverse": False},
    ]
    return write_sgsnap(
        out_path=SNAP_OUT,
        tenant="bio-curie-kg",
        nodes=nodes,
        edges=edges,
        hierarchies=hierarchies,
        queries_file=QUERIES_FILE,
        samyama_version="1.19.0",
    )


if __name__ == "__main__":
    info = build_kg()
    print(json.dumps(info, indent=2))
