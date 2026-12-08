# Pharmaceutical Library — Application Intent

> **This document describes the application as it actually exists today.**
> Every route, dependency, file and number below was verified against the
> running code (2026-10). Claims that are not implemented are marked
> *not implemented* instead of being listed as features.

## 1. Core Purpose

The application is a **web-based molecule intelligence tool** for medicinal
chemistry research and education. It bridges cheminformatics, similarity and
substructure search, physicochemical property calculation and heuristic ADMET
screening in a single interactive interface.

A user should be able to **draw or input a molecule**, then immediately:

- Identify its structure and core physicochemical properties
- Find structurally similar compounds in a 5773-structure research library
- Find library compounds that *contain* a drawn fragment
- Screen the structure with rule-based ADMET / liability heuristics
- Trace every result back to its literature source (journal, DOI, lab code)

---

## 2. Target Users

- Pharmacy and medicinal chemistry students
- Pharmaceutical researchers screening for analogs
- Developers exploring cheminformatics tooling
- Educators demonstrating molecular similarity and drug-likeness concepts

---

## 3. Intended User Workflow

```
User opens application
        │
        ▼
  Landing page: Ketcher editor (left) + search-type picker (right)
        │
        ▼
  User draws a molecule OR types SMILES / a library name
        │
        ▼
  Backend parses the structure with RDKit
        │
        ├───────────────────────────────┐
        ▼                               ▼
  ① Compound search               ② Substructure search
   - 12 RDKit descriptors            - exact fragment containment
   - Lipinski Rule of Five            - matched atoms highlighted
   - ADMET / liability heuristics     - up to 15 distinct structures
   - Tanimoto analogs (≥ 0.4)
        │
        ▼
  Result cards: structure image · name · similarity · MW · solubility ·
  journal · year · URDL ID · DOI  →  "Details ↗" opens the full property table
```

The two searches are **independent**: they share the editor but never mix
results on the page.

---

## 4. Module Breakdown

### Module 1 — Molecule Input ✅ implemented

- Self-hosted **Ketcher 3.18** editor (`ketcher-app/`, Vite + React) embedded
  in a same-origin iframe, built into `static/ketcher/`.
- SMILES text field that also accepts a **name** (lab code such as `URDL 16e`,
  PubChem common/IUPAC name, chemical class, journal name).
- Drawing → SMILES conversion via `window.ketcher.getSmiles()`; a fresh
  drawing always overrides stale text, while a SMILES typed into the box wins
  over a query that the results page restored onto the canvas.
- Invalid SMILES are rejected with a clear on-page error, not a 500.
- Example buttons fill both the canvas and the text box (5 compound examples
  and 5 fragment examples, all of them real library members).

### Module 2 — Molecular Properties ✅ implemented

All computed live with RDKit in `get_properties()` (`app.py`):

| Property | Source |
|----------|--------|
| Molecular formula | `rdMolDescriptors.CalcMolFormula` |
| Molecular weight / monoisotopic mass | `Descriptors.MolWt` / `CalcExactMolWt` |
| LogP | `Descriptors.MolLogP` |
| TPSA | `MolSurf.TPSA` |
| HBD / HBA / rotatable bonds | `Lipinski.NumH*` / `NumRotatableBonds` |
| Ring count, heavy atoms, Fraction Csp³, formal charge | RDKit |
| Lipinski Rule of Five | pass/fail + violation count |
| Solubility estimate | ESOL-style heuristic (High / Moderate / Low) |

### Module 3 — Similarity Search ✅ implemented

1. Morgan fingerprint (radius 2, 2048 bit) for the query and for every
   library compound (cached in memory at startup).
2. Tanimoto similarity against the whole library.
3. Filter at **Tanimoto ≥ 0.4** (`SINGLE_PAGE_THRESHOLD`), return the top
   **15** (`SINGLE_PAGE_LIMIT`).
4. **Duplicate structures are collapsed to one card** — the URDL corpus
   contains the same molecule reported by several papers, which are distinct
   literature records in the database but must not be listed twice on a page.

Displayed per card: similarity badge + bar, 2D structure image, name, chemotype
class, MW, solubility estimate, journal, year, URDL ID, DOI, and a link to the
full property table. CSV export of the visible rows.

### Module 4 — Substructure Search ✅ implemented

1. RDKit `HasSubstructMatch` against every library compound.
2. Matches ranked by the number of matched atoms, then by name.
3. At most 15 distinct structures, each drawn with the matched atoms and
   bonds highlighted in blue.
4. Compound mode also falls back to this list when the query looks like a
   fragment (≤ 8 heavy atoms) instead of showing an empty result.

### Module 5 — Prediction (rule-based only)

**Important constraint:** these are **heuristic screens, not validated models.**
The UI states this explicitly ("Treat *Low* as 'no alert found', not 'proven
safe'. Educational use only.").

| Category | Implementation |
|----------|----------------|
| Drug-likeness | Lipinski Rule of Five (deterministic) |
| BBB permeability | TPSA + LogP + MW + charge heuristic, with a stated reason |
| CYP inhibition risk | Lipinski/LogP/aromaticity heuristic, with a stated reason |

**Out of scope by design:** hERG liability and general toxicity are **not**
estimated. The previous SMILES-only heuristics for those endpoints were
removed because they implied a level of safety assurance the data cannot
support, and no assay data (hERG patch-clamp, Ames, hepatotoxicity) exists in
the source library.

**Not implemented:** QSAR/ML models (no training set, no model registry in use,
no confidence intervals). The `predictions` and `models` tables exist in the
schema but are empty — they are the intended home for a future QSAR pipeline.

### Module 6 — Chemical Space Visualization ❌ not implemented

There is **no** UMAP/t-SNE projection, **no** K-Means clustering, **no**
Plotly chemical-space map and **no** `/clusters` route in this application.
The chemistry-space context that does exist is *structural*: similarity
ranking, substructure containment and the chemotype class label computed by
`chemotype.py`.

---

## 5. Technical Architecture

```
                      ┌──────────────────────────────────────┐
                      │      Flask app (app.py, 1.3k lines)   │
                      └───────────────────┬──────────────────┘
                                          │
        ┌─────────────────┬───────────────┼────────────────┐
        ▼                 ▼               ▼                ▼
  ┌───────────┐   ┌──────────────┐  ┌─────────────┐  ┌──────────────┐
  │  Ketcher   │   │  RDKit       │  │  SQLite     │  │  PubChem     │
  │  (iframe,  │   │  - descriptors│  │  library.db │  │  PUG-REST    │
  │   same-    │   │  - Morgan FP  │  │  5773 rows  │  │  (name/synonym│
  │   origin)  │   │  - 2D images  │  │  + chemotype│  │   enrichment)│
  └───────────┘   │  - substruct  │  │  + provenance│ └──────────────┘
                  └──────────────┘  └─────────────┘
```

- Everything is **server-side rendered**; there are no `/api/*` JSON endpoints.
- Structure images are rendered server-side with RDKit and inlined as base64 PNG.
- PubChem lookups (common name, IUPAC name, synonyms) happen on demand and are
  cached in the database columns `common_name`, `iupac_name`, `synonyms`.
- The library is parsed and fingerprinted **once at server start**
  (`run_server.py` warms the cache before accepting connections) — the first
  user request is therefore fast instead of paying a ~6 s cold start.

---

## 6. Frontend

| Component | Technology | Purpose |
|-----------|-----------|---------|
| Molecule editor | Ketcher 3.18 (React + Vite build) | Draw / edit structures |
| Structure rendering | RDKit (server-side) → base64 PNG | Result and detail images |
| Results | Jinja2 templates | Cards, property tables, detail pages |
| Charts | none | — (no Plotly/D3 in this app) |
| Styling | Custom CSS with variables (`static/css/style.css`) | Theme |

Frontend source lives in `static/js/main.js` (Ketcher bridge, example buttons,
CSV export) and `static/ketcher/` (built editor bundle).

---

## 7. Database Schema

```sql
CREATE TABLE compounds (
    id INTEGER PRIMARY KEY,
    name TEXT,                    -- "URDL 16e #5510" (unique display name)
    smiles TEXT,                  -- NOT unique: the same structure can be
                                  -- reported by several papers
    molecular_formula TEXT,
    molecular_weight REAL,
    melting_point REAL,           -- NULL for URDL rows (not in the source)
    boiling_point REAL,           -- NULL for URDL rows
    solubility TEXT,              -- NULL for URDL rows
    mechanism TEXT,               -- NULL for URDL rows (never invented)
    side_effects TEXT,            -- NULL for URDL rows (never invented)
    logp REAL, tpsa REAL, hbd INTEGER, hba INTEGER,
    rotatable_bonds INTEGER, lipinski_pass BOOLEAN,
    original_id TEXT,             -- source lab code, e.g. "16e"
    journal TEXT, doi TEXT, pots TEXT, year TEXT, volume TEXT,
    page_no TEXT, dataset_name TEXT,
    common_name TEXT, iupac_name TEXT,   -- PubChem, cached on demand
    chemotype TEXT, chemotype_terms TEXT,-- computed from structure
    synonyms TEXT                        -- PubChem, cached on demand
);
CREATE TABLE predictions (...);   -- reserved for a future QSAR pipeline
CREATE TABLE models (...);        -- reserved for a future model registry
```

**Data honesty rules enforced in this app**

- `mechanism` and `side_effects` are NULL for the URDL corpus. The source data
  contains no pharmacological information, so the app states "not available"
  rather than showing a journal name as if it were a mechanism.
- The literature citation lives in `journal` / `doi` and is always displayed
  as such. DOIs are normalised (`doi.org/10.1021/...` → `https://doi.org/10.1021/...`).
- Melting point / boiling point are shown as "—" with the source
  "Not provided in URDL source data" instead of a fabricated value.

---

## 8. Dependencies (actual)

`requirements.txt`:

```
Flask>=2.3.0
rdkit>=2024.3.1
numpy>=1.26
Pillow>=10.0
waitress>=2.1
```

JavaScript: `ketcher-app/` uses `ketcher-react`, `ketcher-standalone`,
`react`, `react-dom`, `vite`, `@vitejs/plugin-react`, `events`.

**Not used** (and not required): scikit-learn, umap-learn, pandas,
Flask-CORS, Plotly.

---

## 9. File Structure

```
pharma_library/
├── app.py                  # Flask application (routes, RDKit, search)
├── chemotype.py            # SMARTS-based chemical-class labelling
├── init_db.py              # Rebuilds library.db from the URDL CSV
├── run_server.py           # Waitress launcher (warms the library cache)
├── start_server.ps1        # Kills stale servers, starts run_server.py
├── requirements.txt
├── APP_INTENT.md           # This document
├── library.db              # SQLite database (5773 compounds)
├── library.db.bak15        # Historical 15-drug demo database
├── ketcher-app/            # Ketcher source (Vite + React)
│   ├── package.json
│   ├── vite.config.mjs     # build → ../static/ketcher
│   └── src/main.jsx
├── static/
│   ├── css/style.css
│   ├── js/main.js          # Ketcher bridge, examples, CSV export
│   └── ketcher/            # Built Ketcher editor (served by Flask)
└── templates/
    ├── base.html
    ├── search.html         # Single page: input + both search modes
    └── compound_detail.html
```

---

## 10. Routes (single page — no data APIs)

| Route | Method | Purpose |
|-------|--------|---------|
| `/` | GET | Editor + search-type picker + empty states |
| `/` | POST | Full page: properties + ADMET + analogs **or** fragment matches |
| `/compound/<id>` | GET | Full property table, provenance, sources (new tab) |
| `/compound/<id>/molfile` | GET | MDL molfile download (`chemical/x-mdl-molfile`) |
| `/search`, `/properties`, `/predict` | POST | Legacy aliases → the same single page |
| `/substructure` | POST | Legacy alias → same page, fragment mode |
| `/compound` | GET | Legacy alias → `/?search_type=compound#input` |
| `/health` | GET | Liveness probe |
| `/static/<path>` | GET | Static assets incl. the Ketcher bundle |

Similarity, properties and fragment matching are computed server-side inside
`/` and embedded in the HTML.

---

## 11. Implementation Roadmap

### Phase 1 — Foundation ✅
- [x] Flask app + SQLite schema
- [x] Library import from `URDL final.csv` (5773 structures, all RDKit-valid)
- [x] Morgan fingerprint + Tanimoto similarity search
- [x] RDKit descriptor pipeline (cached in the DB at import time)

### Phase 2 — Core features ✅
- [x] Ketcher 3.18 editor, self-hosted, same-origin iframe
- [x] Full descriptor panel + Lipinski on the same page
- [x] Server-rendered 2D structure images in every result card
- [x] Substructure search with highlighted atoms/bonds
- [x] Name search (lab code, PubChem name, IUPAC, class, journal)
- [x] Chemotype class labels for all 5773 compounds
- [x] PubChem name/synonym enrichment (cached)

### Phase 3 — Prediction ⚠️ rule-based only
- [x] Lipinski, BBB, and CYP heuristics with stated reasons (hERG/toxicity removed)
- [ ] Curate a training set and train QSAR models
- [ ] Add confidence metrics and model provenance to the `predictions` table

### Phase 4 — Visualization ❌ not implemented
- [ ] Optional: chemical-space map (UMAP/t-SNE + Plotly) as a secondary view

### Phase 5 — Polish ✅
- [x] 5773-compound library with literature provenance
- [x] CSV export of visible results
- [x] Single-page app with in-page anchors
- [x] Responsive design with CSS variables
- [x] Library cache warm-up at server start (no slow first request)
- [ ] Authentication / user sessions
- [ ] Batch processing
- [ ] PDF report export

---

## 12. Key Design Decisions

1. **Morgan fingerprints over other fingerprints** — captures atomic
   environments up to a set radius; well suited to Tanimoto on small molecules.
2. **Tanimoto coefficient** — the standard comparison for binary fingerprint
   vectors in cheminformatics.
3. **RDKit as the backbone** — open-source, complete descriptor/fingerprint
   support, renders its own 2D images.
4. **SQLite for portability** — zero-configuration file storage; can move to
   PostgreSQL later.
5. **Flask + waitress** — minimal overhead, and waitress keeps a stable
   multi-threaded server on Windows (`run_server.py`).
6. **Rule-based prediction kept separate from similarity** — similarity is
   deterministic; the heuristic screens are explicitly labelled as estimates.
7. **Duplicates collapsed at render time, never in the database** — deleting
   rows would destroy the literature provenance that makes the URDL corpus
   valuable.
8. **Never invent data** — no mechanism, no side effects, no melting point
   that the source does not provide.

---

## 13. Current State

| Feature | Status |
|---------|--------|
| SMILES / name input | ✅ single page, `/` GET+POST |
| Molecule drawing | ✅ Ketcher 3.18, same-origin iframe, drawing beats text |
| Properties calculation | ✅ 14 RDKit descriptors + Lipinski |
| Similarity search | ✅ Tanimoto ≥ 0.4, top 15, duplicate structures collapsed |
| Substructure search | ✅ containment match with highlighted atoms/bonds |
| Name search | ✅ lab codes, PubChem names, chemical classes, journals |
| Rule-based ADMET | ✅ BBB / CYP, with reasons and caveats |
| ML (QSAR) predictions | ❌ needs training data + models |
| Chemical space visualization | ❌ not implemented |
| Database | ✅ 5773 URDL structures + descriptors + chemotype + provenance |
| Data honesty | ✅ no invented mechanism / side effects / melting points |
| Dependency footprint | ✅ Flask, RDKit, numpy, Pillow, waitress |

---

## 14. Summary

The application is a **single-page molecule intelligence tool** built on
Flask + RDKit + SQLite. The core loop — draw a structure → read its
physicochemical profile → screen it with honest heuristics → find its close
analogs or the library molecules that contain it → trace each hit back to the
paper it came from — is complete and verified end to end, including the
Ketcher editor.

The remaining gap is genuinely quantitative: a trained QSAR pipeline with
model provenance, and (optionally) a chemical-space map. Both are explicitly
out of scope for the current build rather than silently broken.
