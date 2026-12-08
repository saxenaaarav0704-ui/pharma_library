"""Scan every compound in library.db for PAINS alerts and print a summary.

Nothing is written to the database - the alert is computed on the fly with
RDKit's PAINS FilterCatalog.

Run:  python scan_pains.py
"""
import os
import sqlite3
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from rdkit import Chem
from rdkit import RDLogger

from app import pains_alert

# The library contains SMILES with conflicting stereo annotations; RDKit
# complains about each of them. Silence that so the summary is readable.
RDLogger.DisableLog('rdApp.*')

DB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'library.db')


def main():
    conn = sqlite3.connect(DB_PATH)
    try:
        rows = conn.execute('SELECT id, smiles FROM compounds ORDER BY id').fetchall()
    finally:
        conn.close()

    flagged = []
    unparsed = 0
    counts = Counter()
    for compound_id, smiles in rows:
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        if mol is None:
            unparsed += 1
            continue
        alert = pains_alert(mol)
        if alert:
            flagged.append((compound_id, alert))
            counts[alert] += 1

    total = len(rows)
    pct = (len(flagged) / total * 100) if total else 0.0
    print(f'compounds scanned : {total}')
    print(f'unparseable       : {unparsed}')
    print(f'PAINS flagged     : {len(flagged)} ({pct:.1f}%)')
    print(f'clean             : {total - len(flagged) - unparsed}')
    if counts:
        print('\ntop alerts:')
        for alert, n in counts.most_common(15):
            print(f'  {n:5d}  {alert}')


if __name__ == '__main__':
    main()
