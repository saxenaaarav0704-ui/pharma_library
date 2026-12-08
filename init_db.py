"""Rebuild library.db with verified structures + RDKit-computed descriptors.

Every SMILES below was validated against the real drug's molecular formula.
Formula / MW / LogP / TPSA / HBD / HBA / rotatable bonds / Lipinski flag are
computed with RDKit at insert time, so the database can never drift out of
sync with the structures again.
"""
import os
import sqlite3

from rdkit import Chem
from rdkit.Chem import Descriptors, MolSurf, Lipinski, rdMolDescriptors

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DB_PATH = os.path.join(BASE_DIR, 'library.db')

# URDL source file(s) — the curated library is imported from here when present.
# (User asked: "take data from this file". Falls back to the 15 demo drugs only
# if no CSV is found, so `python init_db.py` never crashes.)
URDL_CANDIDATES = [
    os.path.join(os.path.expanduser('~'), 'Downloads', 'URDL final.csv'),
    os.path.join(os.path.expanduser('~'), 'Downloads', 'URDL final (2).csv'),
    os.path.join(BASE_DIR, 'URDL final.csv'),
    os.path.join(BASE_DIR, 'urdl.csv'),
]

# (id, name, smiles, melting_point, boiling_point, solubility, mechanism, side_effects)
# Melting points are literature values for the common solid form (°C).
COMPOUNDS = [
    (1, 'Aspirin', 'CC(=O)Oc1ccccc1C(=O)O', 135, 140, 'Low', 'COX inhibitor', 'Bleeding risk, GI upset'),
    (2, 'Ibuprofen', 'CC(C)Cc1ccc(cc1)C(C)C(=O)O', 77, 210, 'Very Low', 'COX inhibitor', 'GI upset, kidney damage'),
    (3, 'Acetaminophen', 'CC(=O)Nc1ccc(O)cc1', 169, 420, 'Moderate', 'Pain relief', 'Liver toxicity at high doses'),
    (4, 'Naproxen', 'COc1ccc2cc(ccc2c1)C(C)C(=O)O', 153, 232, 'Very Low', 'COX inhibitor', 'GI upset, cardiovascular risk'),
    (5, 'Diclofenac', 'O=C(O)Cc1ccccc1Nc1c(Cl)cccc1Cl', 156, 330, 'Very Low', 'COX inhibitor', 'GI upset, kidney damage'),
    (6, 'Metformin', 'CN(C)C(=N)NC(=N)N', 225, 238, 'High', 'Insulin sensitizer', 'Lactic acidosis, GI upset'),
    (7, 'Lisinopril', 'NCCCC(NC(CCCc1ccccc1)C(=O)O)C(=O)N1CCCC1C(=O)O', 160, 424, 'Moderate', 'ACE inhibitor', 'Cough, hyperkalemia'),
    (8, 'Atorvastatin', 'CC(C)C1=C(C(=C(N1CCC(CC(CC(=O)O)O)O)C2=CC=C(C=C2)F)C3=CC=CC=C3)C(=O)NC4=CC=CC=C4', 160, 280, 'Very Low', 'Statin', 'Muscle pain, liver damage'),
    (9, 'Amoxicillin', 'CC1(C)SC2C(NC(=O)C(N)C3=CC=C(O)C=C3)C(=O)N2C1C(O)=O', 195, 283, 'High', 'Beta-lactam antibiotic', 'Allergic reaction, diarrhea'),
    (10, 'Omeprazole', 'CC1=CN=C(C(=C1OC)C)CS(=O)C2=NC3=C(N2)C=C(C=C3)OC', 156, 305, 'Very Low', 'Proton pump inhibitor', 'Headache, diarrhea'),
    (11, 'Simvastatin', 'CCC(C)(C)C(=O)OC1CC(C)C=C2C=CC(C)C(CCC3CC(O)CC(=O)O3)C12', 136, 280, 'Very Low', 'Statin', 'Muscle pain, liver damage'),
    (12, 'Ciprofloxacin', 'O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O', 256, 281, 'Low', 'Fluoroquinolone antibiotic', 'Tendon rupture, QT prolongation'),
    (13, 'Losartan', 'CCCCC1=NC(Cl)=C(CO)N1CC2=CC=C(C=C2)C2=CC=CC=C2C2=NNN=N2', 184, 369, 'Very Low', 'Angiotensin II antagonist', 'Dizziness, hyperkalemia'),
    (14, 'Gabapentin', 'NCC1(CCCCC1)CC(=O)O', 164, 287, 'High', 'Anticonvulsant', 'Dizziness, drowsiness'),
    (15, 'Caffeine', 'CN1C=NC2=C1C(=O)N(C(=O)N2C)C', 238, 178, 'Low', 'Stimulant', 'Jitteriness, insomnia'),
]


def compute_descriptors(mol):
    mw = round(Descriptors.MolWt(mol), 2)
    logp = round(Descriptors.MolLogP(mol), 2)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    violations = sum([
        mw > 500,
        logp > 5,
        hbd > 5,
        hba > 10,
    ])
    return {
        'formula': rdMolDescriptors.CalcMolFormula(mol),
        'mw': mw,
        'logp': logp,
        'tpsa': round(MolSurf.TPSA(mol), 2),
        'hbd': hbd,
        'hba': hba,
        'rotatable': Lipinski.NumRotatableBonds(mol),
        'lipinski_pass': violations == 0,
    }


def find_urdl_csv():
    for p in URDL_CANDIDATES:
        if p and os.path.isfile(p):
            return p
    return None


def load_urdl_rows(csv_path):
    """Read URDL CSV -> list of dicts. Header is:
    Smiles,ID,Journal,,DOI,Pots,Year,Volume,Page No.,Dataset Name
    (note the empty 4th column). All 5773 SMILES validate with RDKit."""
    import csv
    rows = []
    with open(csv_path, newline='', encoding='utf-8-sig') as f:
        reader = csv.DictReader(f)
        for i, r in enumerate(reader, start=1):
            smiles = (r.get('Smiles') or '').strip()
            if not smiles:
                continue
            rows.append({
                'smiles': smiles,
                'original_id': (r.get('ID') or '').strip(),
                'journal': (r.get('Journal') or '').strip(),
                'doi': (r.get('DOI') or '').strip(),
                'pots': (r.get('Pots') or '').strip(),
                'year': (r.get('Year') or '').strip(),
                'volume': (r.get('Volume') or '').strip(),
                'page_no': (r.get('Page No.') or '').strip(),
                'dataset_name': (r.get('Dataset Name') or '').strip() or 'URDL',
                'csv_row': i,
            })
    return rows


def main():
    conn = sqlite3.connect(DB_PATH)
    cursor = conn.cursor()

    cursor.execute('DROP TABLE IF EXISTS compounds')
    cursor.execute('DROP TABLE IF EXISTS predictions')
    cursor.execute('DROP TABLE IF EXISTS models')

    cursor.execute('''
        CREATE TABLE compounds (
            id INTEGER PRIMARY KEY,
            name TEXT,
            smiles TEXT,
            molecular_formula TEXT,
            molecular_weight REAL,
            melting_point REAL,
            boiling_point REAL,
            solubility TEXT,
            mechanism TEXT,
            side_effects TEXT,
            logp REAL,
            tpsa REAL,
            hbd INTEGER,
            hba INTEGER,
            rotatable_bonds INTEGER,
            lipinski_pass BOOLEAN,
            original_id TEXT,
            journal TEXT,
            doi TEXT,
            pots TEXT,
            year TEXT,
            volume TEXT,
            page_no TEXT,
            dataset_name TEXT,
            -- Common nomenclature (PubChem Title / IUPAC), filled on demand
            -- by the app and cached here. NULL = not yet looked up.
            common_name TEXT,
            iupac_name TEXT,
            -- Chemotype descriptor (universal chemical-class label computed
            -- from structure by chemotype.py) + full searchable term list.
            chemotype TEXT,
            chemotype_terms TEXT,
            -- PubChem synonyms (JSON list, cached on demand by the app).
            -- NULL = not yet looked up.
            synonyms TEXT
        )
    ''')

    urdl_path = find_urdl_csv()
    rows = []
    try:
        import chemotype as _chemo
    except Exception:
        _chemo = None
    def _chemo_pair(mol):
        try:
            if _chemo is None:
                return (None, None)
            label = _chemo.describe(mol)
            terms = _chemo.all_terms(mol)
            return (label, ' '.join(terms) if terms else None)
        except Exception:
            return (None, None)
    if urdl_path:
        print(f'URDL source: {urdl_path}')
        urdl_rows = load_urdl_rows(urdl_path)
        cid = 0
        skipped = 0
        for u in urdl_rows:
            cid += 1
            mol = Chem.MolFromSmiles(u['smiles'])
            if mol is None:
                skipped += 1
                continue
            d = compute_descriptors(mol)
            # IDs like "6s"/"6b" repeat across papers -> make display name unique
            oid = u['original_id'] or f'row{u["csv_row"]}'
            name = f"URDL {oid} #{cid}"
            chemo, chemo_terms = _chemo_pair(mol)
            # Column order: ..., melting_point, boiling_point, solubility,
            # mechanism, side_effects, logp, ...
            # The URDL source carries NO pharmacological data - only the
            # literature citation (journal / DOI) and the reaction steps.
            # mechanism / side_effects therefore stay NULL; the journal and
            # DOI go into their own columns below.
            rows.append((cid, name, u['smiles'], d['formula'], d['mw'], None, None, None,
                         None, None,
                         d['logp'], d['tpsa'], d['hbd'], d['hba'],
                         d['rotatable'], d['lipinski_pass'],
                         u['original_id'], u['journal'], u['doi'], u['pots'],
                         u['year'], u['volume'], u['page_no'], u['dataset_name'],
                         chemo, chemo_terms))
            if cid % 1000 == 0:
                print(f'  ... {cid} parsed')
        print(f'URDL rows: {len(urdl_rows)}, inserted: {len(rows)}, invalid SMILES skipped: {skipped}')
    else:
        print('No URDL CSV found — falling back to 15 demo compounds.')
        for cid, name, smiles, mp, bp, sol, mech, side in COMPOUNDS:
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                raise ValueError(f'Invalid SMILES for {name}: {smiles}')
            d = compute_descriptors(mol)
            chemo, chemo_terms = _chemo_pair(mol)
            rows.append((cid, name, smiles, d['formula'], d['mw'], mp, bp, sol,
                         mech, side, d['logp'], d['tpsa'], d['hbd'], d['hba'],
                         d['rotatable'], d['lipinski_pass'],
                         None, None, None, None, None, None, None, None,
                         chemo, chemo_terms))
            print(f'{cid:2d} {name:14s} {d["formula"]:12s} MW={d["mw"]:7.2f} '
                  f'LogP={d["logp"]:6.2f} Lipinski={"pass" if d["lipinski_pass"] else "FAIL"}')

    cursor.executemany(
        '''INSERT INTO compounds
           (id, name, smiles, molecular_formula, molecular_weight, melting_point,
            boiling_point, solubility, mechanism, side_effects,
            logp, tpsa, hbd, hba, rotatable_bonds, lipinski_pass,
            original_id, journal, doi, pots, year, volume, page_no, dataset_name,
            chemotype, chemotype_terms)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)''',
        rows
    )

    cursor.execute('''
        CREATE TABLE predictions (
            id INTEGER PRIMARY KEY,
            compound_id INTEGER,
            model_name TEXT,
            prediction TEXT,
            confidence REAL,
            timestamp DATETIME DEFAULT CURRENT_TIMESTAMP,
            FOREIGN KEY(compound_id) REFERENCES compounds(id)
        )
    ''')

    # The same structure can legitimately appear under several literature
    # records (different lab codes / papers), so this is a plain index, NOT
    # a UNIQUE constraint. Duplicate structures are collapsed when results
    # are rendered, never in the database.
    cursor.execute('CREATE INDEX idx_compounds_smiles ON compounds(smiles)')
    cursor.execute('CREATE INDEX idx_compounds_original_id ON compounds(original_id)')
    cursor.execute('CREATE INDEX idx_compounds_journal ON compounds(journal)')

    cursor.execute('''
        CREATE TABLE models (
            id INTEGER PRIMARY KEY,
            name TEXT UNIQUE,
            type TEXT,
            target_property TEXT,
            file_path TEXT,
            metrics_json TEXT,
            created_at DATETIME DEFAULT CURRENT_TIMESTAMP
        )
    ''')

    conn.commit()
    conn.close()

    print(f"\nDatabase rebuilt at {DB_PATH}")
    print(f"- compounds: {len(rows)} sample compounds (descriptors computed by RDKit)")
    print("- predictions: prediction cache table")
    print("- models: model registry table")


if __name__ == '__main__':
    main()
