# Biomedical W3C CURIE Namespace & SSSOM/HIL Concordance Knowledge Graph (`bio-curie-kg`)

Inaugural repository in Samyama's **`<domain>-curie-kg` W3C CURIE alignment-spine series** (`bio-curie-kg`, with companion `fin-curie-kg`, `cyber-curie-kg`, `legal-curie-kg`, and `ind-curie-kg` spines for finance, cybersecurity, statutory law, and industrial engineering), built on [Samyama Graph](https://github.com/samyama-ai/samyama-graph) from **100% redistributable `CC0-1.0`, `CC-BY-4.0`, and `US Federal Public Domain` sources**.

> **What `CURIE` Means Here (`W3C CURIE Syntax 1.0`):**
> `CURIE` refers strictly to the open **[W3C Compact URI Expression](https://www.w3.org/TR/curie/) standard** (`prefix:local_id`, such as `MONDO:0005015`, `CHEMBL:1431`, `HGNC:11998`, `GO:0005515`, or `HP:0001250`). `bio-curie-kg` contains **zero** bytes from any proprietary commercial biomedical KG vendor or non-commercial (`CC BY-NC`) source (`TRUST-03` verified in [`DATA-LICENSES.md`](DATA-LICENSES.md)).

---

## Why a Dedicated `<domain>-curie-kg` Spine? (`SSSOM` + Human-in-the-Loop `HIL`)

When federating dozens of real-world property graphs (`328.14M` nodes / `1.442B` edges in Samyama's 26-KG biomedical, One-Health, exposome & civic federation), flat `(label, key, value)` string matching fails in two opposite ways:
1. **Severe Under-Merging (`55.8%` recall):** Disjoint primary identifier authorities (`DrugBank` vs `ChEMBL` vs `PubChem` vs `ChEBI` vs `FDA UNII`), label mismatches (`:Compound` vs `:Drug`), and prefix drift (`DOID_10113` vs `DOID:10113`) leave nearly half of co-referent entities disconnected.
2. **Catastrophic Over-Merging (`76.9%` proteome loss, `#1808`):** Unscoped keys (`Gene.symbol`) or transitive historical aliases collapse `475,090` of `618,093` distinct multi-species `UniProt` proteins or fuse distinct human genes sharing a retired `prev_symbol`.

`bio-curie-kg` solves both by modeling **W3C CURIE namespace metadata, bipartite-guarded `OBO SSSOM` equivalences, and Human-in-the-Loop (`HIL`) sort-gating & conflict-quarantine rules** as a first-class, inspectable knowledge graph consumed by Samyama's **Sort-Gated Alignment Framework (`SGAF`)**:

```mermaid
flowchart LR
    Dom["(:NamespaceDomain)<br/>OEH IS_A Taxonomy"] <-- "IS_A / IN_DOMAIN" --- NS["(:CurieNamespace)<br/>3,017 Bioregistry CC0<br/>W3C CURIE Prefixes"]
    NS -- "DEPENDS_ON" --> NS
    Rule["(:CurationRule)<br/>sssom-automated &<br/>hil-curated / hil-quarantined"] -- "GOVERNS_NAMESPACE" --> NS
    Rule -- "QUARANTINES_CONFLICT_ON" --> Gene["(:Gene)<br/>HGNC · Ensembl · NCBIGene"]
    Gene -- "ENCODES" --> Prot["(:Protein)<br/>UniProtKB"]
    Gene -- "HAS_CURIE_IN" --> NS
    Prot -- "HAS_CURIE_IN" --> NS
    Drug["(:Drug)<br/>4-Way UniChem CC0<br/>ChEMBL · DrugBank · ChEBI · UNII"] -- "HAS_CURIE_IN" --> NS
    Dis["(:Disease)<br/>6..9-Way MONDO SSSOM<br/>MONDO · DOID · MeSH · ICD10 · SCTID"] -- "HAS_CURIE_IN" --> NS
```

---

## Two Scales in One Repository (`v1.0.0`)

1. **Interactive Namespace Registry & `SSSOM`+`HIL` Governance Graph (`data/snapshots/bio-curie-kg.sgsnap`):**
   - **`3,837` nodes · `6,062` edges** (`172.4 KB` `.sgsnap v2`, loads & validates in `< 2 s`) across 7 labels (`CurieNamespace`, `NamespaceDomain`, `CurationRule`, `Gene`, `Protein`, `Drug`, `Disease`) and 7 edge types (`IS_A`, `IN_DOMAIN`, `DEPENDS_ON`, `GOVERNS_NAMESPACE`, `QUARANTINES_CONFLICT_ON`, `ENCODES`, `HAS_CURIE_IN`).
   - Includes all **`3,017` Bioregistry `CC0-1.0` W3C CURIE prefix definitions** (regex patterns, W3C URI templates, MIRIAM/OBO Foundry/Wikidata mappings, and inter-namespace dependency DAG), multi-authority clinical `Drug`/`Disease`/`Gene→Protein` crosswalk hubs, and `8` `SSSOM` + `HIL` `:CurationRule` governance records (including real retired HGNC multi-gene symbol collisions quarantined for HIL disambiguation).
2. **Full-Scale Federation Concordance Compiler (`etl/compile_full_rosetta_bundle.py`):**
   - Compiles the **6,065,093-CURIE `SGAF` lookup bundle** (`194,209` human Gene W3C CURIEs + `5,736,577` UniChem Drug W3C CURIEs + `134,307` MONDO Disease W3C CURIEs) plus the **`62,828`-node / `285,269`-edge `rosetta-bridges.sgsnap`** (`20,379` `ENCODES` + `264,890` `HAS_PHENOTYPE` edges) and `42,519` NLM MeSH 2026 `:IS_A` hierarchy edges powering Samyama's `328.14M`-node / `1.442B`-edge Federation Run 11 (`95.4%` co-reference recall, `0` conflicts, `239/240` oracle pass).

---

## Quick Start

```bash
# Build data/snapshots/bio-curie-kg.sgsnap, verify TRUST-03 & KG-04 provenance,
# load into SamyamaClient.embedded(), and execute all 8 showcase OpenCypher queries:
python3 scripts/validate_kg.py

# Optional: compile the full 6.06M-CURIE federation concordance bundle & 285k-edge bridge snapshot:
python3 etl/compile_full_rosetta_bundle.py --out-dir data/full_bundle
```
