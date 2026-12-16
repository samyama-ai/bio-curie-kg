---
license: cc-by-4.0
pretty_name: Biomedical W3C CURIE Namespace & SSSOM/HIL Concordance Knowledge Graph (bio-curie-kg)
tags:
  - knowledge-graph
  - samyama
  - property-graph
  - w3c-curie
  - sssom
  - bioregistry
  - entity-resolution
  - human-in-the-loop
language:
  - en
---

# Dataset Card for `bio-curie-kg` (`v1.0.0`)

Inaugural repository in Samyama's `<domain>-curie-kg` W3C CURIE alignment-spine family (`3,837` nodes and `6,062` edges in the standalone registry/governance snapshot `data/snapshots/bio-curie-kg.sgsnap`, paired with the `6,065,093`-CURIE / `285,269`-edge full-scale federation concordance compiler in `etl/compile_full_rosetta_bundle.py`).

## Schema & Structure (`data/snapshots/bio-curie-kg.sgsnap`)
- **Node Labels (`7`):**
  - `NamespaceDomain` (`13` nodes, 3-level `OEH` `:IS_A` taxonomy over life-science W3C CURIE namespaces)
  - `CurieNamespace` (`3,017` live Bioregistry `CC0-1.0` W3C CURIE prefix definitions with `pattern`, `uri_format`, `miriam_prefix`, `obofoundry_prefix`, `wikidata_property`, `is_federation_authority`)
  - `CurationRule` (`8` `SGAF` governance rules contrasting `curation_mode = "sssom-automated"` bipartite-guarded closure against `hil-curated` and `hil-quarantined` Human-in-the-Loop rules)
  - `Gene` (`220` human `HGNC` `CC0-1.0` hubs including translational targets & quarantined `prev_symbol` collision pairs)
  - `Protein` (`227` `UniProt` hubs kept distinct from `:Gene` via `(:Gene)-[:ENCODES]->(:Protein)`)
  - `Drug` (`200` 4-authority `UniChem` `CC0-1.0` clinical drug hubs resolved across `ChEMBL`, `DrugBank`, `ChEBI`, and `FDA UNII`)
  - `Disease` (`160` multi-authority `Monarch MONDO SSSOM` `CC-BY-4.0` disease hubs resolved across `6–9` clinical nosologies)
- **Edge Types (`7`):** `IS_A`, `IN_DOMAIN`, `DEPENDS_ON`, `GOVERNS_NAMESPACE`, `QUARANTINES_CONFLICT_ON`, `ENCODES`, `HAS_CURIE_IN`.
- **Provenance & Licensing (`TRUST-03` & `KG-04`):** `100%` of nodes and edges carry `provenance = "public-primary"`, `source`, and `license` (`CC0-1.0`, `CC-BY-4.0`, `US-Public-Domain`). SHA-256 input checksums are committed in `data/raw/manifest_sha256.json`.
