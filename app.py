from flask import Flask, render_template, request, jsonify, redirect, Response
from rdkit import Chem
from rdkit.Chem import Descriptors, MolSurf, Draw, rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem import FilterCatalog
from rdkit import DataStructs
from rdkit.Chem import Lipinski
import sqlite3
import os
import io
import base64
import json
import threading

app = Flask(__name__)
app.config['JSON_SORT_KEYS'] = False
# Pick up template edits without a restart (the editor is the heart of this
# app - a stale template is very easy to misread as a broken feature).
app.config['TEMPLATES_AUTO_RELOAD'] = True

_LIB_LOADED = False  # sentinel: True once _load_library has been called (even if result is [])

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DB_PATH = os.path.join(BASE_DIR, 'library.db')


def get_db():
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    return conn

FINGERPRINT_RADIUS = 2
FINGERPRINT_BITS = 2048
_fp_generator = rdFingerprintGenerator.GetMorganGenerator(radius=FINGERPRINT_RADIUS, fpSize=FINGERPRINT_BITS)

def get_morgan_fingerprint(mol):
    return _fp_generator.GetFingerprint(mol)

# -----------------------
# PAINS filter catalogue
# -----------------------
# Built ONCE at import time - compiling the PAINS SMARTS patterns is far too
# slow to redo on every request. The catalogue is then shared by all worker
# threads; matching only reads it, and the lock keeps that explicitly safe
# when several requests hit the app at the same time.
_PAINS_PARAMS = FilterCatalog.FilterCatalogParams()
_PAINS_PARAMS.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
_PAINS_CATALOG = FilterCatalog.FilterCatalog(_PAINS_PARAMS)
_PAINS_LOCK = threading.Lock()

# -----------------------
# Molecule Utilities
# -----------------------
def validate_smiles(smiles, quiet=False):
    if quiet:
        # Suppress RDKit's stderr spam when we *expect* a failure
        # (e.g. trying SMILES parse on a plain name like "benzene").
        from rdkit import RDLogger
        RDLogger.DisableLog('rdApp.*')
        try:
            return Chem.MolFromSmiles(smiles)
        finally:
            RDLogger.EnableLog('rdApp.*')
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return mol

def _esol_label(logp, mw):
    """ESOL-style solubility class from stored descriptors (no RDKit needed)."""
    try:
        esol_approx = -0.16 * float(logp) - 0.01 * float(mw) + 0.15
    except (TypeError, ValueError):
        return None
    if esol_approx > -1:
        return 'High'
    if esol_approx > -3:
        return 'Moderate'
    return 'Low'


def pains_alert(mol):
    """Name of the first PAINS pattern that matches `mol`, else None.

    Uses RDKit's built-in PAINS catalogue (FilterCatalog). The returned name
    is the catalogue description, e.g. 'catechol_A(92)'. A molecule that
    cannot be parsed, or a catalogue failure, yields None so a missing alert
    can never break a page.
    """
    if mol is None:
        return None
    try:
        with _PAINS_LOCK:
            entry = _PAINS_CATALOG.GetFirstMatch(mol)
        if entry is None:
            return None
        return entry.GetDescription() or None
    except Exception:
        return None


def get_properties(mol):
    props = {}
    props['molecular_formula'] = rdMolDescriptors.CalcMolFormula(mol)
    props['molecular_weight'] = round(Descriptors.MolWt(mol), 2)
    props['logp'] = round(Descriptors.MolLogP(mol), 2)
    props['tpsa'] = round(MolSurf.TPSA(mol), 2)
    props['hbd'] = Lipinski.NumHDonors(mol)
    props['hba'] = Lipinski.NumHAcceptors(mol)
    props['rotatable_bonds'] = Lipinski.NumRotatableBonds(mol)
    props['ring_count'] = rdMolDescriptors.CalcNumRings(mol)
    props['heavy_atom_count'] = mol.GetNumHeavyAtoms()
    props['fraction_csp3'] = round(rdMolDescriptors.CalcFractionCSP3(mol), 3)
    props['formal_charge'] = Chem.GetFormalCharge(mol)
    try:
        props['monoisotopic_mass'] = round(rdMolDescriptors.CalcExactMolWt(mol), 4)
    except Exception:
        props['monoisotopic_mass'] = None

    # Lipinski Rule of Five
    lipinski_violations = 0
    if props['molecular_weight'] > 500:
        lipinski_violations += 1
    if props['logp'] > 5:
        lipinski_violations += 1
    if props['hbd'] > 5:
        lipinski_violations += 1
    if props['hba'] > 10:
        lipinski_violations += 1
    props['lipinski_violations'] = lipinski_violations
    props['lipinski_pass'] = lipinski_violations == 0

    # Solubility estimate (ESOL approximation)
    props['solubility_estimate'] = _esol_label(props['logp'], props['molecular_weight'])

    # PAINS structural alert (computed on demand, not stored in the database)
    props['pains_alert'] = pains_alert(mol)

    return props

def predict_admet(mol, props):
    predictions = {}

    # BBB Permeability (rule-based)
    # High TPSA (>90) usually means poor BBB penetration
    if props['tpsa'] > 90:
        predictions['bbb_permeability'] = 'Low'
        predictions['bbb_reason'] = 'High TPSA (>90 Å²)'
    elif props['molecular_weight'] > 450:
        predictions['bbb_permeability'] = 'Low'
        predictions['bbb_reason'] = 'High MW (>450 g/mol)'
    elif props['logp'] > 5:
        predictions['bbb_permeability'] = 'Low'
        predictions['bbb_reason'] = 'High LogP (>5)'
    else:
        predictions['bbb_permeability'] = 'Moderate'
        predictions['bbb_reason'] = 'Within common BBB parameters'

    # CYP Inhibition risk (rule-based heuristic)
    # Aromatic rings + heteroatoms often associated with CYP inhibition
    aromatic_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
    if aromatic_rings >= 2 and props['logp'] > 3:
        predictions['cyp_inhibition_risk'] = 'Possible'
        predictions['cyp_reason'] = 'Multiple aromatic rings + lipophilic'
    else:
        predictions['cyp_inhibition_risk'] = 'Low'
        predictions['cyp_reason'] = 'Simple structure'

    return predictions

def mol_to_base64_png(mol, size=(300, 300), highlight_atoms=None, highlight_bonds=None):
    try:
        img = Draw.MolToImage(mol, size=size,
                              highlightAtoms=highlight_atoms or [],
                              highlightBonds=highlight_bonds or [])
        buf = io.BytesIO()
        img.save(buf, format='PNG')
        buf.seek(0)
        return base64.b64encode(buf.read()).decode('utf-8')
    except Exception:
        return None

# -----------------------
# Library cache: parse + fingerprint once at startup; images render lazily.
# (URDL library is ~5773 compounds — pre-rendering all PNGs would make
# startup take minutes and use ~100MB. Images render on first use instead.)
# -----------------------
_LIB_CACHE = []
_LIB_IMAGE_SIZE = (260, 260)


def _doi_url(doi):
    """Turn any stored DOI form into a clickable https://doi.org/ URL.

    The URDL source stores DOIs in several shapes: bare ('10.1021/acs.orglett.7b03977'),
    prefixed ('doi.org/10.1021/...') and full ('https://doi.org/10.1021/...').
    Naively prefixing the middle form produced dead links like
    'https://doi.org/doi.org/10.1021/...'.
    """
    if not doi:
        return None
    d = str(doi).strip()
    if not d:
        return None
    for prefix in ('https://doi.org/', 'http://doi.org/', 'https://dx.doi.org/',
                   'http://dx.doi.org/', 'doi.org/', 'dx.doi.org/', 'doi:'):
        if d.lower().startswith(prefix):
            d = d[len(prefix):]
            break
    d = d.lstrip('/')
    if not d:
        return None
    return 'https://doi.org/' + d


@app.template_filter('clean_doi')
def _clean_doi(value):
    """Bare DOI for display: 'doi.org/10.1021/x' -> '10.1021/x'."""
    if not value:
        return ''
    d = str(value).strip()
    for prefix in ('https://doi.org/', 'http://doi.org/', 'https://dx.doi.org/',
                   'http://dx.doi.org/', 'doi.org/', 'dx.doi.org/', 'doi:'):
        if d.lower().startswith(prefix):
            d = d[len(prefix):]
            break
    return d.lstrip('/')


def _row_get(row, key, default=None):
    try:
        if key in row.keys():
            v = row[key]
            return v if v is not None else default
        return default
    except Exception:
        return default


def _lib_image(entry):
    """Render (once) and cache the 2D structure image for a library entry."""
    if entry.get('structure_image'):
        return entry['structure_image']
    try:
        entry['structure_image'] = mol_to_base64_png(entry['mol'], size=_LIB_IMAGE_SIZE)
    except Exception:
        entry['structure_image'] = None
    return entry['structure_image']


def designation_of(d):
    """Source-paper designation, e.g. 'Compound 18'.

    For novel paper compounds this IS the citable proper name (the same
    convention DrugBank/literature use for experimental compounds)."""
    try:
        oid = (d.get('original_id') or '').strip()
        if oid:
            return 'Compound ' + oid
    except Exception:
        pass
    try:
        return d.get('name') or ''
    except Exception:
        return ''


def display_title(d):
    """Proper compound name for headings (DrugBank-style).

    Prefers the PubChem common (trivial) name, else the universal
    chemotype descriptor computed from the structure, else the
    source-paper designation ('Compound 18'), else the accession name."""
    try:
        common = (d.get('common_name') or '').strip()
        if common:
            return common
    except Exception:
        pass
    try:
        chemo = (d.get('chemotype') or '').strip()
        if chemo:
            return chemo[0].upper() + chemo[1:]
    except Exception:
        pass
    desig = designation_of(d)
    if desig:
        return desig
    try:
        return d.get('name') or 'Unknown compound'
    except Exception:
        return 'Unknown compound'


def build_definition(compound):
    """One-sentence ChEBI-style definition built only from sourced facts:
    the computed chemical class, the source-paper designation and the
    journal citation. Never invents pharmacology for novel compounds."""
    try:
        chemo = (compound.get('chemotype') or '').strip()
        desig = designation_of(compound) or ''
        journal = (compound.get('journal') or '').strip()
        year = str(compound.get('year') or '').strip()
        if not chemo and not desig:
            return None
        parts = []
        if chemo:
            # "quinoline · tetrazole · ... derivative" -> "quinoline–tetrazole–… derivative"
            parts.append('A ' + chemo)
        else:
            parts.append('A library compound')
        if desig and desig != compound.get('name'):
            parts.append('first reported as %s' % desig)
        elif desig:
            parts.append('reported as %s' % desig)
        cite = ' '.join(p for p in (journal, ('(%s)' % year if year else '')) if p).strip()
        if cite:
            parts.append('in %s' % cite)
        text = ' '.join(parts).strip() + '.'
        return text[0].upper() + text[1:] if len(text) > 1 else text
    except Exception:
        return None


def _load_library():
    entries = []
    conn = None
    try:
        conn = get_db()
        rows = conn.execute('SELECT * FROM compounds').fetchall()
    except Exception:
        return entries
    finally:
        if conn is not None:
            conn.close()
    # Bulk parse: silence RDKit stereo warnings (URDL has many /C(...)=C/... cases)
    from rdkit import RDLogger
    RDLogger.DisableLog('rdApp.*')
    try:
        for compound in rows:
            mol = validate_smiles(compound['smiles'])
            if mol is None:
                continue
            try:
                fp = get_morgan_fingerprint(mol)
            except Exception:
                continue
            # Single source of truth: MW + formula are ALWAYS recomputed
            # live from the stored SMILES, never trusted from the DB row.
            # (Guards against stale / hand-edited database values.)
            try:
                live_mw = round(Descriptors.MolWt(mol), 2)
            except Exception:
                live_mw = compound['molecular_weight']
            try:
                live_formula = rdMolDescriptors.CalcMolFormula(mol)
            except Exception:
                live_formula = compound['molecular_formula'] if 'molecular_formula' in compound.keys() else None
            try:
                live_logp = round(Descriptors.MolLogP(mol), 2)
            except Exception:
                live_logp = _row_get(compound, 'logp')
            entries.append({
                'id': compound['id'],
                'name': compound['name'],
                'smiles': compound['smiles'],
                'molecular_weight': live_mw,
                'molecular_formula': live_formula,
                'logp': live_logp,
                'melting_point': _row_get(compound, 'melting_point'),
                'boiling_point': _row_get(compound, 'boiling_point'),
                'solubility': _row_get(compound, 'solubility'),
                'solubility_estimate': _esol_label(live_logp, live_mw),
                'mechanism': _row_get(compound, 'mechanism'),
                'side_effects': _row_get(compound, 'side_effects'),
                # URDL provenance (None for the legacy 15-drug demo DB)
                'original_id': _row_get(compound, 'original_id'),
                'journal': _row_get(compound, 'journal'),
                'doi': _row_get(compound, 'doi'),
                'pots': _row_get(compound, 'pots'),
                'year': _row_get(compound, 'year'),
                'volume': _row_get(compound, 'volume'),
                'page_no': _row_get(compound, 'page_no'),
            'dataset_name': _row_get(compound, 'dataset_name'),
            # Common nomenclature (PubChem Title / IUPAC), cached in DB.
            # NULL = not yet looked up (novel URDL compounds usually have none).
            'common_name': _row_get(compound, 'common_name'),
            'iupac_name': _row_get(compound, 'iupac_name'),
            'chemotype': _row_get(compound, 'chemotype'),
            'chemotype_terms': _row_get(compound, 'chemotype_terms'),
            'synonyms': _parse_synonyms(_row_get(compound, 'synonyms', default=None)),
            'mol': mol,
                'fp': fp,
                'structure_image': None,  # lazy via _lib_image()
            })
    finally:
        RDLogger.EnableLog('rdApp.*')
    try:
        import chemotype as _cm
    except Exception:
        _cm = None
    for entry in entries:
        if not entry.get('chemotype') and _cm is not None:
            # Legacy DB without the column filled: compute lazily once.
            try:
                entry['chemotype'] = _cm.describe(entry['mol'])
                _t = _cm.all_terms(entry['mol'])
                entry['chemotype_terms'] = ' '.join(_t) if _t else None
            except Exception:
                pass
        entry['designation'] = designation_of(entry)
        entry['title'] = display_title(entry)
    return entries


def _library():
    global _LIB_CACHE, _LIB_LOADED
    if not _LIB_LOADED:
        _LIB_CACHE = _load_library()
        _LIB_LOADED = True
    return _LIB_CACHE


# -----------------------
# Similarity Search
# -----------------------
def find_similar_compounds(query_smiles, threshold=0.65, limit=10):
    mol = validate_smiles(query_smiles)
    if mol is None:
        return None

    query_fp = get_morgan_fingerprint(mol)

    results = []
    for compound in _library():
        similarity = DataStructs.TanimotoSimilarity(query_fp, compound['fp'])

        if similarity >= threshold:
            results.append({
                'id': compound['id'],
                'name': compound['name'],
                'smiles': compound['smiles'],
                'similarity': round(similarity, 3),
                'molecular_weight': compound['molecular_weight'],
                'melting_point': compound['melting_point'],
                'boiling_point': compound['boiling_point'],
                'solubility': compound['solubility'],
                'solubility_estimate': _esol_label(compound.get('logp'),
                                                    compound.get('molecular_weight')),
                'mechanism': compound['mechanism'],
                'side_effects': compound['side_effects'],
                'original_id': compound.get('original_id'),
                'journal': compound.get('journal'),
                'doi': compound.get('doi'),
                'pots': compound.get('pots'),
                'year': compound.get('year'),
                'volume': compound.get('volume'),
                'page_no': compound.get('page_no'),
                'dataset_name': compound.get('dataset_name'),
                'common_name': compound.get('common_name'),
                'iupac_name': compound.get('iupac_name'),
                'designation': compound.get('designation') or designation_of(compound),
                'title': compound.get('title') or display_title(compound),
                'chemotype': compound.get('chemotype'),
                'chemotype_terms': compound.get('chemotype_terms'),
                'structure_image': _lib_image(compound)
            })

    results.sort(key=lambda x: x['similarity'], reverse=True)
    # The URDL corpus contains the same structure reported by different papers
    # (e.g. lab codes 8l / 8n of one med-chem series).  Those are distinct
    # literature records, but on a result page the identical structure must
    # appear only once - otherwise the same molecule is listed twice.
    seen, unique = set(), []
    for r in results:
        key = (r['smiles'] or '').strip()
        if key in seen:
            continue
        seen.add(key)
        unique.append(r)
    return unique[:limit]


# -----------------------
# Substructure Search (with match highlighting)
# -----------------------
def find_substructure_matches(query_smiles, limit=15):
    """Find library compounds that CONTAIN the query fragment.

    Returns matches with the query fragment highlighted in the image,
    e.g. searching benzene finds every benzene-containing drug.
    """
    qmol = validate_smiles(query_smiles)
    if qmol is None:
        # last chance: maybe the user typed a name like "benzene"
        resolved = _resolve_name_to_smiles(query_smiles)
        if resolved:
            qmol = validate_smiles(resolved)
        if qmol is None:
            return None

    # Phase 1: match only (no image rendering — rendering 1000s of PNGs
    # would take minutes; we render just the top `limit` below).
    hits = []
    for compound in _library():
        try:
            # HasSubstructMatch is more tolerant (aromaticity/kekule
            # differences) than relying on GetSubstructMatch alone.
            if not compound['mol'].HasSubstructMatch(qmol):
                continue
            match = compound['mol'].GetSubstructMatch(qmol)
        except Exception:
            continue
        hits.append((compound, tuple(match) if match else ()))
    # Stable order: bigger fragment overlap first, then name
    hits.sort(key=lambda h: (-len(h[1]), h[0]['name']))
    # One card per distinct structure: the same molecule can be present under
    # two literature records (e.g. two lab codes of one series).  Both records
    # stay in the database, but a result page must not repeat the structure.
    seen, uniq = set(), []
    for _compound, _match in hits:
        _key = (_compound['smiles'] or '').strip()
        if _key in seen:
            continue
        seen.add(_key)
        uniq.append((_compound, _match))
    hits = uniq[:limit]

    # Phase 2: render images only for the page we actually return.
    matches = []
    for compound, match in hits:
        if not match:
            # HasSubstructMatch said yes but no atom map returned
            # (e.g. query with no atoms) — still count it as a match.
            highlighted = _lib_image(compound)
            matches.append({
                'id': compound['id'],
                'name': compound['name'],
                'smiles': compound['smiles'],
                'match_atoms': 0,
                'molecular_weight': compound['molecular_weight'],
                'melting_point': compound['melting_point'],
                'boiling_point': compound['boiling_point'],
                'solubility': compound['solubility'],
                'solubility_estimate': _esol_label(compound.get('logp'),
                                                    compound.get('molecular_weight')),
                'mechanism': compound['mechanism'],
                'side_effects': compound['side_effects'],
                'original_id': compound.get('original_id'),
                'journal': compound.get('journal'),
                'doi': compound.get('doi'),
                'pots': compound.get('pots'),
                'year': compound.get('year'),
                'volume': compound.get('volume'),
                'page_no': compound.get('page_no'),
                'dataset_name': compound.get('dataset_name'),
                'common_name': compound.get('common_name'),
                'iupac_name': compound.get('iupac_name'),
                'designation': compound.get('designation') or designation_of(compound),
                'title': compound.get('title') or display_title(compound),
                'chemotype': compound.get('chemotype'),
                'chemotype_terms': compound.get('chemotype_terms'),
                'structure_image': highlighted or compound.get('structure_image')
            })
            continue

        atoms = list(match)
        atom_set = set(atoms)
        bonds = [b.GetIdx() for b in compound['mol'].GetBonds()
                 if b.GetBeginAtomIdx() in atom_set and b.GetEndAtomIdx() in atom_set]
        highlighted = mol_to_base64_png(compound['mol'], size=_LIB_IMAGE_SIZE,
                                        highlight_atoms=atoms, highlight_bonds=bonds)
        matches.append({
            'id': compound['id'],
            'name': compound['name'],
            'smiles': compound['smiles'],
            'match_atoms': len(atoms),
            'molecular_weight': compound['molecular_weight'],
            'melting_point': compound['melting_point'],
            'boiling_point': compound['boiling_point'],
            'solubility': compound['solubility'],
            'solubility_estimate': _esol_label(compound.get('logp'),
                                                compound.get('molecular_weight')),
            'mechanism': compound['mechanism'],
            'side_effects': compound['side_effects'],
            'original_id': compound.get('original_id'),
            'journal': compound.get('journal'),
            'doi': compound.get('doi'),
            'pots': compound.get('pots'),
            'year': compound.get('year'),
            'volume': compound.get('volume'),
            'page_no': compound.get('page_no'),
            'dataset_name': compound.get('dataset_name'),
            'structure_image': highlighted or _lib_image(compound)
        })

    return matches

# -----------------------
# Single-page routes: two SEPARATE search types sharing one page
#   - "compound": full pharmaceutical-compound lookup (properties + Lipinski
#                 + ADMET + Tanimoto similarity + map overlay)
#   - "substructure": fragment search (which library molecules CONTAIN the
#                 drawn fragment, with the fragment highlighted)
# They use the same editor/SMILES box but never run together anymore.
# -----------------------
SINGLE_PAGE_THRESHOLD = 0.4
SINGLE_PAGE_LIMIT = 15
SEARCH_TYPES = ('compound', 'substructure')

# Common fragment / molecule names -> SMILES. Lets users type "benzene"
# (or the common misspelling "bengene") instead of "c1ccccc1".
COMMON_FRAGMENTS = {
    'benzene': 'c1ccccc1',
    'bengene': 'c1ccccc1',
    'toluene': 'Cc1ccccc1',
    'phenol': 'Oc1ccccc1',
    'aniline': 'Nc1ccccc1',
    'anilin': 'Nc1ccccc1',
    'pyridine': 'c1ccncc1',
    'pyrimidine': 'c1cnccn1',
    'carboxylic acid': 'CC(=O)O',
    'carboxyl': 'CC(=O)O',
    'amide': 'CC(=O)N',
    'acetamide': 'CC(=O)N',
    'aspirin': 'CC(=O)Oc1ccccc1C(=O)O',
    'ibuprofen': 'CC(C)Cc1ccc(cc1)C(C)C(=O)O',
    'acetaminophen': 'CC(=O)Nc1ccc(O)cc1',
    'paracetamol': 'CC(=O)Nc1ccc(O)cc1',
    'caffeine': 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C',
    'metformin': 'CN(C)C(=N)NC(=N)N',
    # Common solvents / reagents (trivial names -> SMILES)
    'ethanol': 'CCO',
    'methanol': 'CO',
    'acetone': 'CC(C)=O',
    'dmso': 'CS(C)=O',
    'chloroform': 'ClC(Cl)Cl',
    'dcm': 'ClCCl',
    'dichloromethane': 'ClCCl',
    'thf': 'C1CCOC1',
    'diethyl ether': 'CCOCC',
    'ether': 'CCOCC',
    'acetonitrile': 'CC#N',
    'hexane': 'CCCCCC',
    'ethyl acetate': 'CCOC(C)=O',
    'formaldehyde': 'C=O',
    'acetic acid': 'CC(O)=O',
    'glycerol': 'OCC(O)CO',
    'urea': 'NC(N)=O',
}


def _resolve_name_to_smiles(text):
    """Resolve a plain name ('benzene') to SMILES. Returns SMILES or None."""
    if not text:
        return None
    key = text.strip().lower()
    if key in COMMON_FRAGMENTS:
        return COMMON_FRAGMENTS[key]
    # fuzzy match for typos like "bengene" -> "benzene"
    import difflib
    close = difflib.get_close_matches(key, COMMON_FRAGMENTS.keys(), n=1, cutoff=0.8)
    if close:
        return COMMON_FRAGMENTS[close[0]]
    return None


# -----------------------
# Common nomenclature (PubChem Title / IUPAC) + library name search
# -----------------------
# Novel URDL compounds have no trivial name — for those the lab code
# (e.g. "URDL 6s #1") plus journal reference IS the citable nomenclature.
# Where PubChem knows the structure we fetch Title + IUPACName once and
# cache it in library.db (common_name / iupac_name columns).
_PUBCHEM_NEG = set()  # ids with no PubChem record (skip repeat lookups)


def _ensure_extra_columns():
    """Create cached-enrichment columns if the DB predates them
    (common_name / iupac_name / synonyms)."""
    try:
        conn = get_db()
        try:
            cols = [r[1] for r in conn.execute('PRAGMA table_info(compounds)')]
            for col in ('common_name', 'iupac_name', 'synonyms',
                        'chemotype', 'chemotype_terms'):
                if col not in cols:
                    conn.execute('ALTER TABLE compounds ADD COLUMN %s TEXT' % col)
            conn.commit()
        finally:
            conn.close()
    except Exception:
        pass


# Backwards-compatible alias (older code path name).
def _ensure_name_columns():
    _ensure_extra_columns()


def fetch_pubchem_names(smiles, timeout=8):
    """Best-effort (Title, IUPACName) lookup via PubChem PUG-REST.

    The SMILES is first canonicalized with RDKit so PubChem always
    receives the same isomer-explicit form (stereo `/\\` and `@`
    preserved) regardless of how the structure was drawn/typed.
    Returns (title_or_None, iupac_or_None). Never raises — offline or
    novel structures simply yield (None, None)."""
    try:
        import urllib.parse
        import urllib.request
        import json
        query = (smiles or '').strip()
        if not query:
            return (None, None)
        # Canonicalize: PubChem identity search is exact, so a
        # non-canonical SMILES can miss an existing record.
        try:
            _m = validate_smiles(query, quiet=True)
            if _m is not None:
                query = Chem.MolToSmiles(_m, isomericSmiles=True)
        except Exception:
            pass
        enc = urllib.parse.quote(query, safe='')
        if not enc:
            return (None, None)
        url = ('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/'
               + enc + '/property/Title,IUPACName/JSON')
        req = urllib.request.Request(url, headers={'Accept': 'application/json'})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode('utf-8'))
        props = (data.get('PropertyTable', {}).get('Properties', []) or [])
        if not props:
            return (None, None)
        return (props[0].get('Title'), props[0].get('IUPACName'))
    except Exception:
        return (None, None)


def enrich_names(compound_id, smiles):
    """Fetch + cache PubChem names for one library compound.

    Returns (common_name, iupac_name) — either or both may be None
    (novel/offline). Safe to call repeatedly: negative results are
    remembered in-process so we never slow down a page twice."""
    if compound_id in _PUBCHEM_NEG:
        return (None, None)
    _ensure_name_columns()
    title, iupac = fetch_pubchem_names(smiles)
    if not title and not iupac:
        _PUBCHEM_NEG.add(compound_id)
        return (None, None)
    try:
        conn = get_db()
        try:
            conn.execute('UPDATE compounds SET common_name = ?, iupac_name = ? WHERE id = ?',
                         (title, iupac, compound_id))
            conn.commit()
        finally:
            conn.close()
    except Exception:
        pass
    # Refresh the in-memory cache entry so search sees it immediately
    try:
        for entry in _LIB_CACHE:
            if entry.get('id') == compound_id:
                entry['common_name'] = title
                entry['iupac_name'] = iupac
                entry['title'] = display_title(entry)
                break
    except Exception:
        pass
    return (title, iupac)


def _parse_synonyms(raw):
    """Parse the cached synonyms JSON column -> clean display list."""
    try:
        vals = json.loads(raw) if isinstance(raw, str) else (raw or [])
    except Exception:
        return []
    out, seen = [], set()
    for v in vals:
        s = str(v or '').strip()
        if not s or len(s) > 90:
            continue
        if s.isdigit():
            continue  # PubChem CID numbers, not names
        key = s.lower()
        if key in seen:
            continue
        seen.add(key)
        out.append(s)
        if len(out) >= 15:
            break
    return out


def fetch_pubchem_synonyms(smiles, timeout=8):
    """Best-effort synonym list via PubChem PUG-REST (brand names, INNs,
    CAS numbers, spelling variants — the ChEBI/DrugBank 'Synonyms' data).

    Returns a cleaned list (possibly empty). Never raises."""
    try:
        import urllib.parse
        import urllib.request
        query = (smiles or '').strip()
        if not query:
            return []
        try:
            _m = validate_smiles(query, quiet=True)
            if _m is not None:
                query = Chem.MolToSmiles(_m, isomericSmiles=True)
        except Exception:
            pass
        enc = urllib.parse.quote(query, safe='')
        if not enc:
            return []
        url = ('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/'
               + enc + '/synonyms/JSON')
        req = urllib.request.Request(url, headers={'Accept': 'application/json'})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode('utf-8'))
        infos = (data.get('InformationList', {}).get('Information', []) or [])
        if not infos:
            return []
        return _parse_synonyms(infos[0].get('Synonym', []))
    except Exception:
        return []


def enrich_synonyms(compound_id, smiles):
    """Fetch + cache PubChem synonyms for one library compound.

    Returns the synonym list (possibly empty). Only non-empty results are
    cached: an empty result with a known PubChem record means a transient
    blip (records always carry synonyms), while novel compounds are
    already suppressed via _PUBCHEM_NEG by the names path, which runs
    first — so no failed fetch is ever repeated needlessly."""
    if compound_id in _PUBCHEM_NEG:
        return []
    _ensure_extra_columns()
    syns = fetch_pubchem_synonyms(smiles)
    if not syns:
        return []
    try:
        conn = get_db()
        try:
            conn.execute('UPDATE compounds SET synonyms = ? WHERE id = ?',
                         (json.dumps(syns), compound_id))
            conn.commit()
        finally:
            conn.close()
    except Exception:
        pass
    try:
        for entry in _LIB_CACHE:
            if entry.get('id') == compound_id:
                entry['synonyms'] = list(syns)
                break
    except Exception:
        pass
    return syns


def find_name_matches(text, limit=15):
    """DrugBank-style library search by NAME.

    Matches, case-insensitively, against the source-paper designation
    ('Compound 18'), lab code, accession name, common (trivial) name,
    IUPAC name, computed chemical class ('quinoline', 'tetrazole', …)
    and journal. Exact hits rank first, then field-priority substring hits; multi-word queries that match no single field fall
    back to token-AND across all fields (e.g. '18 2013', 'compound 6s').

    Returns (hits, total) — hits carry the same card fields as similarity
    results plus 'match_kind', 'designation' and 'title'."""
    q = (text or '').strip().lower()
    if len(q) < 2:
        return ([], 0)
    scored = []
    seen = set()
    for compound in _library():
        fields = [
            ('lab-code', compound.get('original_id') or ''),
            ('compound-name', compound.get('designation') or ''),
            ('accession', compound.get('name') or ''),
            ('common-name', compound.get('common_name') or ''),
            ('iupac-name', compound.get('iupac_name') or ''),
            ('synonym', ' | '.join(compound.get('synonyms') or [])),
            ('chemotype', compound.get('chemotype') or ''),
            ('chemotype-terms', compound.get('chemotype_terms') or ''),
            ('journal', compound.get('journal') or ''),
        ]
        best = None
        for idx, (label, val) in enumerate(fields):
            vl = val.lower()
            if not vl:
                continue
            if q == vl:
                best = (0, 'exact ' + label + ' match')
                break
            if q in vl and best is None:
                best = (idx + 1, label + ' match')
        if best is None:
            continue
        score, kind = best
        scored.append((score, kind, compound))
        seen.add(compound.get('id'))
    # Token-AND fallback: every query word (2+ chars) must appear as a whole
    # word somewhere in the combined naming haystack. Catches 'compound 18',
    # '6s 2018', etc. Word boundaries keep '18' from matching year '2018'.
    toks = [t for t in q.split() if len(t) >= 2]
    if len(toks) >= 2:
        import re
        for compound in _library():
            if compound.get('id') in seen:
                continue
            hay = ' '.join([
                compound.get('designation') or '',
                compound.get('original_id') or '',
                compound.get('name') or '',
                compound.get('common_name') or '',
                compound.get('iupac_name') or '',
                ' '.join(compound.get('synonyms') or []),
                compound.get('chemotype') or '',
                compound.get('chemotype_terms') or '',
                compound.get('journal') or '',
                str(compound.get('year') or ''),
            ]).lower()
            if all(re.search(r'\b' + re.escape(t) + r'\b', hay) for t in toks):
                scored.append((10, 'multi-word match', compound))
                seen.add(compound.get('id'))
    scored.sort(key=lambda t: (t[0], t[2].get('name') or ''))
    total = len(scored)
    hits = []
    for _, kind, compound in scored[:limit]:
        hits.append({
            'id': compound['id'],
            'name': compound['name'],
            'smiles': compound['smiles'],
            'match_kind': kind,
            'molecular_weight': compound['molecular_weight'],
            'melting_point': compound['melting_point'],
            'boiling_point': compound['boiling_point'],
            'solubility': compound['solubility'],
            'solubility_estimate': _esol_label(compound.get('logp'),
                                                compound.get('molecular_weight')),
            'mechanism': compound['mechanism'],
            'side_effects': compound['side_effects'],
            'original_id': compound.get('original_id'),
            'journal': compound.get('journal'),
            'doi': compound.get('doi'),
            'pots': compound.get('pots'),
            'year': compound.get('year'),
            'volume': compound.get('volume'),
            'page_no': compound.get('page_no'),
            'dataset_name': compound.get('dataset_name'),
            'common_name': compound.get('common_name'),
            'iupac_name': compound.get('iupac_name'),
            'designation': compound.get('designation') or designation_of(compound),
            'title': compound.get('title') or display_title(compound),
            'structure_image': _lib_image(compound),
        })
    return (hits, total)


def _is_fragment_like(mol, smiles_text=''):
    """Heuristic: is this query a small fragment rather than a full drug?"""
    try:
        heavy = mol.GetNumHeavyAtoms()
        if heavy <= 8:
            return True
        mw = Descriptors.MolWt(mol)
        if heavy <= 10 and mw < 150:
            return True
    except Exception:
        pass
    s = (smiles_text or '').strip()
    if s.lower() in COMMON_FRAGMENTS:
        return True
    return False


def _normalize_search_type(value):
    v = (value or 'compound').strip().lower()
    if v in ('compound', 'similarity', 'drug', 'pharma'):
        return 'compound'
    if v in ('substructure', 'substruct', 'fragment', 'sub'):
        return 'substructure'
    return 'compound'

def _resolve_query(raw):
    """Resolve raw user input to (smiles, resolved_name, mol).

    Accepts SMILES directly, or a common name like 'benzene'/'bengene'.
    Returns (smiles_or_original, resolved_name_or_None, mol_or_None).
    """
    text = (raw or '').strip()
    if not text:
        return '', None, None
    # Try name lookup first for plain words (avoids RDKit error spam for
    # inputs like "benzene" that are clearly not SMILES).
    if ' ' not in text and not any(ch in text for ch in '()[]=#@\\/'):
        resolved_first = _resolve_name_to_smiles(text)
        if resolved_first:
            mol_named = validate_smiles(resolved_first)
            if mol_named is not None:
                return resolved_first, text, mol_named
    mol = validate_smiles(text, quiet=True)
    if mol is not None:
        return text, None, mol
    resolved = _resolve_name_to_smiles(text)
    if resolved:
        mol2 = validate_smiles(resolved)
        if mol2 is not None:
            return resolved, text, mol2
    return text, None, None


def _render_single_page(smiles_input='', search_type='compound', error=None):
    """Render the single page for exactly ONE search type.

    Properties, ADMET and analogs are computed here and embedded
    in the page — no separate data APIs.
    """
    search_type = _normalize_search_type(search_type)
    raw_input = (smiles_input or '').strip()
    if not raw_input:
        return render_template('search.html', smiles='', has_query=False,
                               search_type=search_type,
                               error=error)

    smiles_input, resolved_name, mol = _resolve_query(raw_input)
    if mol is None:
        # Not a structure? Treat it as a NAME query against the library
        # (lab codes like "6s", common names, IUPAC fragments, journals).
        name_hits, name_total = find_name_matches(raw_input, limit=SINGLE_PAGE_LIMIT)
        if name_hits:
            return render_template('search.html', smiles=raw_input, has_query=True,
                                   search_type=search_type,
                                   name_results=name_hits,
                                   name_total=name_total,
                                   name_query=raw_input,
                                   error=error)
        hint = ('Invalid SMILES string. Tip: type a molecule name (e.g. "aspirin"), '
                'a paper compound name (e.g. "Compound 18" or "6s"), '
                'a fragment name like "benzene", '
                'or a SMILES like "c1ccccc1".')
        return render_template('search.html', smiles=raw_input, has_query=False,
                               search_type=search_type,
                               error=error or hint)

    structure = mol_to_base64_png(mol)
    # If the user typed a name, show the resolved SMILES in the box so the
    # editor and the box stay in sync — but keep a note of what they typed.
    display_smiles = smiles_input
    name_note = (f'“{resolved_name}” resolved to {smiles_input}'
                 if resolved_name else None)

    if search_type == 'substructure':
        # Fragment path: which library compounds contain this fragment?
        # The fragment's own descriptors/Lipinski/ADMET are still computed and
        # shown — the fragment query needs the same property panels as the
        # compound query, otherwise this page renders "matches only".
        props = get_properties(mol)
        predictions = predict_admet(mol, props)
        substructure_matches = find_substructure_matches(smiles_input, limit=SINGLE_PAGE_LIMIT) or []
        return render_template('search.html',
                               smiles=display_smiles,
                               has_query=True,
                               search_type='substructure',
                               query_smiles=display_smiles,
                               resolved_name=resolved_name,
                               name_note=name_note,
                               query_properties=props,
                               query_structure=structure,
                               query_predictions=predictions,
                               results=[],
                               substructure_matches=substructure_matches,
                               fragment_fallback=False,
                               threshold=SINGLE_PAGE_THRESHOLD,
                               error=error)

    # Default: compound path — properties + ADMET + Tanimoto analogs.
    props = get_properties(mol)
    predictions = predict_admet(mol, props)
    results = find_similar_compounds(smiles_input, threshold=SINGLE_PAGE_THRESHOLD, limit=SINGLE_PAGE_LIMIT) or []

    # Fallback that restores the old behaviour: a small fragment like benzene
    # has ~0 Tanimoto similarity to every full drug, so compound search shows
    # "nothing". If the query looks fragment-like and has no analogs, also
    # show the molecules that CONTAIN it instead of an empty page.
    fragment_fallback = []
    is_frag = _is_fragment_like(mol, display_smiles)
    if not results and is_frag:
        fragment_fallback = find_substructure_matches(smiles_input, limit=SINGLE_PAGE_LIMIT) or []

    return render_template('search.html',
                           smiles=display_smiles,
                           has_query=True,
                           search_type='compound',
                           query_smiles=display_smiles,
                           resolved_name=resolved_name,
                           name_note=name_note,
                           query_properties=props,
                           query_predictions=predictions,
                           query_structure=structure,
                           results=results,
                           substructure_matches=[],
                           fragment_fallback=fragment_fallback,
                           is_fragment_like=is_frag,
                           threshold=SINGLE_PAGE_THRESHOLD,
                           error=error)

@app.route('/', methods=['GET', 'POST'])
def home():
    if request.method == 'POST':
        smiles_input = request.form.get('smiles', '').strip()
        search_type = _normalize_search_type(request.form.get('search_type', 'compound'))
        if not smiles_input:
            hint = ('Please draw a fragment or enter a SMILES string'
                    if search_type == 'substructure'
                    else 'Please draw a molecule or enter a SMILES string')
            return _render_single_page('', search_type=search_type, error=hint)
        _, _, mol = _resolve_query(smiles_input)
        if mol is None:
            return _render_single_page(smiles_input, search_type=search_type,
                                       error=None)
        return _render_single_page(smiles_input, search_type=search_type)
    # GET: support shareable links like /?smiles=CCO&search_type=substructure
    smiles_q = request.args.get('smiles', '').strip()
    search_type_q = _normalize_search_type(request.args.get('search_type', 'compound'))
    if smiles_q:
        return _render_single_page(smiles_q, search_type=search_type_q)
    return _render_single_page('', search_type=search_type_q)

@app.route('/compound', methods=['GET', 'POST'])
def compound():
    # Dedicated compound-search URL — same single page, locked to compound mode
    if request.method == 'POST':
        return _render_single_page(request.form.get('smiles', '').strip(), search_type='compound')
    smiles_q = request.args.get('smiles', '').strip()
    if smiles_q:
        return _render_single_page(smiles_q, search_type='compound')
    return redirect('/?search_type=compound#input')

@app.route('/substructure', methods=['GET', 'POST'])
def substructure():
    # Dedicated substructure-search URL — same single page, locked to fragment mode
    if request.method == 'POST':
        return _render_single_page(request.form.get('smiles', '').strip(), search_type='substructure')
    smiles_q = request.args.get('smiles', '').strip()
    if smiles_q:
        return _render_single_page(smiles_q, search_type='substructure')
    return redirect('/?search_type=substructure#input')

@app.route('/search', methods=['GET', 'POST'])
def search():
    # Legacy alias: compound mode on the single page
    if request.method == 'POST':
        return _render_single_page(request.form.get('smiles', '').strip(), search_type='compound')
    return redirect('/')

@app.route('/properties', methods=['GET', 'POST'])
def properties():
    # Legacy alias: same single page (properties section is inline)
    if request.method == 'POST':
        return _render_single_page(request.form.get('smiles', '').strip(), search_type='compound')
    return redirect('/#properties')

@app.route('/predict', methods=['POST', 'GET'])
def predict():
    # Legacy alias: same single page (ADMET section is inline)
    if request.method == 'POST':
        return _render_single_page(request.form.get('smiles', '').strip(), search_type='compound')
    return redirect('/#admet')

@app.route('/compound/<int:compound_id>')
def compound_detail(compound_id):
    """Detail page for ONE library compound — meant to be opened in a new
    browser tab from a result card (target=_blank).

    Shows every property in tabular form + data provenance / sources.
    """
    import urllib.parse
    conn = get_db()
    try:
        row = conn.execute(
            'SELECT * FROM compounds WHERE id = ?', (compound_id,)
        ).fetchone()
    finally:
        conn.close()
    if row is None:
        return render_template('search.html', smiles='', has_query=False,
                               search_type='compound',
                               error=f'Compound #{compound_id} not found.'), 404
    compound = dict(row)
    mol = validate_smiles(compound['smiles'])
    # Best-effort common/IUPAC name enrichment (PubChem, cached in DB).
    # Novel URDL structures simply keep their lab-code nomenclature.
    try:
        if not compound.get('common_name') and compound.get('id') not in _PUBCHEM_NEG:
            _cn, _ip = enrich_names(compound.get('id'), compound.get('smiles'))
            if _cn:
                compound['common_name'] = _cn
            if _ip:
                compound['iupac_name'] = _ip
    except Exception:
        pass
    # Best-effort synonym enrichment (PubChem synonyms: brand names, INNs,
    # CAS numbers, spelling variants — the ChEBI/DrugBank 'Synonyms' data).
    try:
        _syns = _parse_synonyms(compound.get('synonyms'))
        if not _syns and compound.get('id') not in _PUBCHEM_NEG:
            _syns = enrich_synonyms(compound.get('id'), compound.get('smiles')) or []
        compound['synonyms'] = _syns
    except Exception:
        try:
            compound['synonyms'] = _parse_synonyms(compound.get('synonyms'))
        except Exception:
            compound['synonyms'] = []
    # Live chemical-class term list for clickable ontology-style chips.
    try:
        import chemotype as _cm
        _chemo_terms = _cm.all_terms(mol) if mol is not None else []
    except Exception:
        _chemo_terms = []
    definition = build_definition(compound)
    props = get_properties(mol) if mol is not None else None
    predictions = predict_admet(mol, props) if mol is not None else None
    structure = mol_to_base64_png(mol, size=(420, 420)) if mol is not None else None
    # Universal structure identifiers — the cross-database keys that make
    # PubChem / ChEBI / DrugBank links actually resolve (internal accession
    # codes like "URDL 02-Apr #2532" match nothing outside this library).
    inchi, inchikey = None, None
    if mol is not None:
        try:
            inchi = Chem.MolToInchi(mol) or None
        except Exception:
            inchi = None
        try:
            inchikey = Chem.MolToInchiKey(mol) or None
        except Exception:
            inchikey = None
    doi = compound.get('doi') if isinstance(compound, dict) else None
    # normalize DOI to a clickable URL
    doi_url = _doi_url(doi)
    journal = compound.get('journal') if isinstance(compound, dict) else None
    dataset = compound.get('dataset_name') if isinstance(compound, dict) else None
    desig = designation_of(compound)
    provenance = None
    if journal or dataset or doi:
        bits = []
        if dataset:
            bits.append(str(dataset))
        if desig and desig != compound.get('name'):
            bits.append(desig)
        elif compound.get('original_id'):
            bits.append(f"ID {compound.get('original_id')}")
        if journal:
            bits.append(str(journal))
        if compound.get('year'):
            bits.append(str(compound.get('year')))
        if compound.get('volume'):
            bits.append(f"vol. {compound.get('volume')}")
        if compound.get('page_no'):
            bits.append(f"pp. {compound.get('page_no')}")
        provenance = ' · '.join(bits)
    # Authority links query by STRUCTURE, not by our internal accession code:
    # PubChem interprets a SMILES query as an exact identity search;
    # ChEBI / DrugBank get the InChIKey (exact cross-db ID), else the
    # PubChem common/IUPAC name, else the accession (legacy behaviour).
    qs = urllib.parse.quote(compound.get('smiles') or '', safe='')
    name_q = compound.get('common_name') or compound.get('iupac_name')
    xdb_q = inchikey or name_q
    xdb_kind = 'InChIKey' if (inchikey and xdb_q == inchikey) else 'name'
    sources = [
        {'label': (f'URDL source record — {provenance}' if provenance
                   else 'Local library (SQLite library.db, curated SMILES + literature m.p./b.p.)'),
         'url': None},
        {'label': 'RDKit computed descriptors (MW, LogP, TPSA, HBD/HBA, Lipinski)',
         'url': 'https://www.rdkit.org/docs/index.html'},
    ]
    if doi_url:
        sources.append({'label': f'Publisher record (DOI) — {doi}', 'url': doi_url})
    sources.append({
        'label': 'PubChem — exact-structure search (SMILES identity)',
        'url': f'https://pubchem.ncbi.nlm.nih.gov/#query={qs}'})
    if xdb_q:
        qx = urllib.parse.quote(xdb_q, safe='')
        sources.append({
            'label': f'ChEBI search — {xdb_kind} {xdb_q}',
            'url': f'https://www.ebi.ac.uk/chebi/advancedSearchFT.do?searchString={qx}'})
        sources.append({
            'label': f'DrugBank search — {xdb_kind} {xdb_q}',
            'url': f'https://go.drugbank.com/unearth/q?query={qx}&searcher=bio_entities'})
    else:
        qa = urllib.parse.quote(compound['name'])
        sources += [
            {'label': f"PubChem — {compound['name']}",
             'url': f'https://pubchem.ncbi.nlm.nih.gov/#query={qa}'},
            {'label': f"ChEBI search — {compound['name']}",
             'url': f"https://www.ebi.ac.uk/chebi/advancedSearchFT.do?searchString={qa}"},
            {'label': f"DrugBank search — {compound['name']}",
             'url': f'https://go.drugbank.com/unearth/q?query={qa}&searcher=bio_entities'},
        ]
    return render_template('compound_detail.html',
                           compound=compound,
                           title=display_title(compound),
                           designation=designation_of(compound),
                           props=props,
                           predictions=predictions,
                           structure=structure,
                           inchi=inchi,
                           inchikey=inchikey,
                           doi_url=doi_url,
                           synonyms=compound.get('synonyms') or [],
                           definition=definition,
                           chemo_terms=_chemo_terms,
                           sources=sources)


@app.route('/compound/<int:compound_id>/molfile')
def compound_molfile(compound_id):
    """ChEBI-style structure download: MDL Molfile for one compound."""
    conn = get_db()
    try:
        row = conn.execute(
            'SELECT id, name, smiles FROM compounds WHERE id = ?', (compound_id,)
        ).fetchone()
    finally:
        conn.close()
    if row is None:
        return jsonify({'error': f'Compound #{compound_id} not found.'}), 404
    mol = validate_smiles(dict(row)['smiles'])
    if mol is None:
        return jsonify({'error': 'Structure could not be parsed.'}), 422
    try:
        block = Chem.MolToMolBlock(mol)
    except Exception:
        return jsonify({'error': 'Molfile generation failed.'}), 500
    return Response(
        block,
        mimetype='chemical/x-mdl-molfile',
        headers={'Content-Disposition':
                 f'attachment; filename=compound_{compound_id}.mol'})


@app.route('/health')
def health():
    return jsonify({'status': 'ok', 'compounds': len(_library())})

@app.errorhandler(404)
def not_found(e):
    return render_template('search.html', smiles='', has_query=False,
                           search_type='compound',
                           error='Page not found.'), 404


@app.errorhandler(500)
def server_error(e):
    return render_template('search.html', smiles='', has_query=False,
                           search_type='compound',
                           error='Internal server error. Please try again.'), 500

# Warm the library cache at import time.
# `gunicorn app:app` imports this module in the worker before it serves, so the
# SQLite read + RDKit parse (~5-10 s for 5773 compounds) happens at boot instead
# of on the first visitor's request. Same warm-up run_server.py performs.
try:
    _warmed_count = len(_library())
    print(f'[startup] library warmed: {_warmed_count} compounds', flush=True)
except Exception as _warm_exc:  # never block boot on a warm-up error
    print(f'[startup] library warm-up failed: {_warm_exc}', flush=True)

if __name__ == '__main__':
    # No reloader: it restarts on every file save (long RDKit boot each time),
    # which looks like the server hanging. Restart manually after edits.
    app.run(debug=False, use_reloader=False, threaded=True)
