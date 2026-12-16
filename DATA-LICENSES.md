# Data Licenses & Provenance Audit (`bio-curie-kg`)

Every W3C CURIE namespace definition, ontology equivalence, gene-to-protein bridge, chemical identifier crosswalk, and curation rule included in `bio-curie-kg` (`data/snapshots/bio-curie-kg.sgsnap`) is **100% freely redistributable** for both academic and commercial use (`CC0-1.0`, `CC-BY-4.0`, and `US Federal Public Domain`).

> **Standards & Naming Provenance (`TRUST-03`):**
> 1. **`W3C CURIE` refers strictly to the open [W3C CURIE Syntax 1.0](https://www.w3.org/TR/curie/) (*Compact URI Expression*) technical specification** (`prefix:local_id`). `bio-curie-kg` contains **zero** bytes from any closed commercial biomedical KG vendor or non-commercial (`CC BY-NC` / academic-only) database.
> 2. **Standalone DrugBank XML & ChEMBL `CC-BY-SA-3.0` Tables Excluded:** `DrugBank` full text/XML (restricted license) and share-alike `ChEMBL` tables are **100% excluded**; bare `drugbank:DB...`, `chembl:CHEMBL...`, `pubchem.compound:...`, `chebi:CHEBI:...`, and `unii:...` W3C CURIE identifier pairs are sourced strictly from **EMBL-EBI `UniChem` (`CC0-1.0`)** and **NCBI `PubChem` (`US Federal Public Domain`)**.
> 3. **UMLS Restricted Vocabularies (`SNOMED-CT` full hierarchy, `MedDRA` commercial tables) Excluded:** Only permissive cross-reference strings published inside **Monarch `MONDO SSSOM` (`CC-BY-4.0`)** are included.

---

## Upstream Primary Sources & Verified Permissive Licenses

| # | Resource | Publisher | URL | License | What `bio-curie-kg` Uses |
|---|---|---|---|---|---|
| 1 | **Bioregistry (`2026` live registry)** | Biopragmatics / Harvard INDRA Lab (C. T. Hoyt *et al.*) | https://bioregistry.io/ | **`CC0-1.0`** (Public Domain Dedication) | `3,017` `:CurieNamespace` W3C CURIE prefix specifications (`prefix`, `name`, `pattern` regex, `uri_format` IRI expansion template, MIRIAM/OBO Foundry/Wikidata mappings, and inter-namespace `DEPENDS_ON` edges) |
| 2 | **HGNC Complete Set** | HUGO Gene Nomenclature Committee (EMBL-EBI) | https://www.genenames.org/download/archive/ | **`CC0-1.0`** | Human `:Gene` W3C CURIE equivalences (`hgnc` ↔ `ensembl` ↔ `ncbigene` ↔ scoped human `symbol`), canonical `(:Gene)-[:ENCODES]->(:Protein)` edges, and ambiguous historical-symbol conflict records for Human-in-the-Loop (`HIL`) audit |
| 3 | **EMBL-EBI UniChem Whole-Source Mappings** | EMBL-EBI | https://www.ebi.ac.uk/unichem/ | **`CC0-1.0`** | Cross-authority clinical `:Drug` W3C CURIE equivalences (`chembl.compound` ↔ `drugbank` ↔ `pubchem.compound` ↔ `chebi` ↔ `unii`) |
| 4 | **Monarch Disease Ontology (`MONDO`) `SSSOM` Mappings** | Monarch Initiative | https://purl.obolibrary.org/obo/mondo/mappings/mondo.sssom.tsv | **`CC-BY-4.0`** | `skos:exactMatch` `:Disease` W3C CURIE equivalences (`mondo` ↔ `doid` ↔ `mesh` ↔ `omim` ↔ `orphanet` ↔ `ncit` ↔ `icd10cm` ↔ `sctid`) |
| 5 | **Human Phenotype Ontology Annotations (`phenotype.hpoa`)** | Monarch Initiative / Jackson Laboratory | https://hpo.jax.org/ | **`CC-BY-4.0`** | Curated `(:Disease)-[:HAS_PHENOTYPE]->(:Phenotype)` clinical phenotype bridges (`hp:HP:...`) |
| 6 | **US NLM Medical Subject Headings (`MeSH 2026`)** | US National Library of Medicine (NIH) | https://nlmpubs.nlm.nih.gov/projects/mesh/MESH_FILES/xmlmesh/ | **US Federal Public Domain** (`17 U.S.C. § 105`) | MeSH Descriptor UIs (`mesh:D...`), preferred names, and tree-number parent DAG |
| 7 | **Samyama HIL & Sort-Gated Alignment Governance (`SGAF`)** | Samyama.ai | https://github.com/samyama-ai/bio-curie-kg | **`CC-BY-4.0`** (data) / **`Apache-2.0`** (code) | `:NamespaceDomain` `OEH` taxonomy, `:CurationRule` (`sssom-automated` vs. `hil-curated` / `hil-quarantined`) sort-gating rules, and multi-gene historical symbol disambiguation audits |
