"""Chemotype descriptors: universal, searchable chemical-class labels.

Novel library compounds have no trivial name in any database (PubChem and
the NCI resolver both return "not found" for them), and no offline tool
generates true IUPAC names. This module computes the next-best universal
identity deterministically from the structure: the ring scaffolds +
characteristic substituent groups it contains, using a curated SMARTS
vocabulary (e.g. 'quinoline · tetrazole · dimethoxyphenyl · tert-butyl ·
diarylamine derivative').

The label is honest (descriptive, never claimed as IUPAC), stable, and
— most importantly — searchable with ordinary chemical vocabulary.
"""

from rdkit import Chem

# (term, kind, SMARTS) — kind is 'ring' (scaffold) or 'group' (substituent).
VOCAB = [
    # --- fused / bicyclic scaffolds ---
    ('quinoline', 'ring', 'c1ccc2ncccc2c1'),
    ('isoquinoline', 'ring', 'c1ccc2cnccc2c1'),
    ('quinazoline', 'ring', 'c1ccc2ncncc2c1'),
    ('quinoxaline', 'ring', 'c1ccc2nccnc2c1'),
    ('indole', 'ring', 'c1ccc2nccc2c1'),
    ('benzimidazole', 'ring', 'c1ccc2ncnc2c1'),
    ('benzotriazole', 'ring', 'c1ccc2nnnc2c1'),
    ('indazole', 'ring', 'c1ccc2nncc2c1'),
    ('benzothiazole', 'ring', 'c1ccc2scnc2c1'),
    ('benzoxazole', 'ring', 'c1ccc2ocnc2c1'),
    ('benzofuran', 'ring', 'c1ccc2occc2c1'),
    ('benzothiophene', 'ring', 'c1ccc2sccc2c1'),
    ('benzodioxole', 'ring', 'c1cc2OCOc2cc1'),
    ('naphthalene', 'ring', 'c1ccc2ccccc2c1'),
    ('purine', 'ring', 'c1ncc2ncnc2n1'),
    ('coumarin', 'ring', 'O=c1ccc2ccccc2o1'),
    # --- monocyclic heteroarenes ---
    ('pyridine', 'ring', 'c1ccncc1'),
    ('pyrimidine', 'ring', 'c1cnccn1'),
    ('pyrazine', 'ring', 'c1nccnc1'),
    ('triazine', 'ring', 'c1ncncn1'),
    ('imidazole', 'ring', 'c1cncn1'),
    ('pyrazole', 'ring', 'c1cnnc1'),
    ('triazole', 'ring', 'c1cnnn1'),
    ('tetrazole', 'ring', 'c1nnnn1'),
    ('oxazole', 'ring', 'c1cocn1'),
    ('thiazole', 'ring', 'c1cscn1'),
    ('oxadiazole', 'ring', 'c1nocn1'),
    ('thiadiazole', 'ring', 'c1nscn1'),
    ('furan', 'ring', 'c1ccoc1'),
    ('thiophene', 'ring', 'c1ccsc1'),
    ('pyrrole', 'ring', 'c1ccnc1'),
    # --- saturated rings ---
    ('piperidine', 'ring', 'C1CCNCC1'),
    ('piperazine', 'ring', 'C1CNCCN1'),
    ('morpholine', 'ring', 'C1COCCN1'),
    ('pyrrolidine', 'ring', 'C1CCNC1'),
    ('tetrahydropyran', 'ring', 'C1CCOCC1'),
    ('tetrahydrofuran', 'ring', 'C1CCOC1'),
    ('cyclohexane', 'ring', 'C1CCCCC1'),
    ('cyclopentane', 'ring', 'C1CCCC1'),
    ('cyclopropane', 'ring', 'C1CC1'),
    ('succinimide', 'ring', 'O=C1CCC(=O)N1'),
    ('maleimide', 'ring', 'O=C1C=CC(=O)N1'),
    ('phthalimide', 'ring', 'O=C1c2ccccc2C(=O)N1'),
    # --- carbocyclic arene / hydrocarbon scaffolds ---
    ('benzene', 'ring', 'c1ccccc1'),
    ('biphenyl', 'ring', 'c1ccccc1-c1ccccc1'),
    # --- substituted phenyl groups (ipso carbon must sit in a REAL,
    #     isolated phenyl ring — see PHENYL_IPSO below) ---
    ('dimethoxyphenyl', 'group', '[CH3]Oc1ccccc1O[CH3]'),
    ('trimethoxyphenyl', 'group', '[CH3]Oc1cc(O[CH3])c(O[CH3])cc1'),
    ('methoxyphenyl', 'group', '[CH3]Oc1ccccc1'),
    ('chlorophenyl', 'group', 'Clc1ccccc1'),
    ('fluorophenyl', 'group', 'Fc1ccccc1'),
    ('bromophenyl', 'group', 'Brc1ccccc1'),
    ('iodophenyl', 'group', 'Ic1ccccc1'),
    ('methylphenyl', 'group', '[CH3]c1ccccc1'),
    ('trifluoromethylphenyl', 'group', 'FC(F)(F)c1ccccc1'),
    ('nitrophenyl', 'group', '[N+](=O)[O-]c1ccccc1'),
    ('cyanophenyl', 'group', 'N#Cc1ccccc1'),
    ('hydroxyphenyl', 'group', '[OH]c1ccccc1'),
    ('aminophenyl', 'group', 'Nc1ccccc1'),
    ('carboxyphenyl', 'group', 'O=C([OH])c1ccccc1'),
    ('acetylphenyl', 'group', 'CC(=O)c1ccccc1'),
    # --- generic aryl substituents (great for search) ---
    ('aryl chloride', 'group', 'Clc'),
    ('aryl fluoride', 'group', 'Fc'),
    ('aryl bromide', 'group', 'Brc'),
    ('aryl iodide', 'group', 'Ic'),
    ('aryl methyl ether', 'group', '[CH3]Oc'),
    # --- alkyl / amino / carbonyl groups ---
    ('tert-butyl', 'group', 'C([CH3])([CH3])[CH3]'),
    ('isopropyl', 'group', '[CH]([CH3])[CH3]'),
    ('trifluoromethyl', 'group', 'FC(F)(F)'),
    ('dimethylamino', 'group', '[N;X3;!$(NC=O)](C)C'),
    ('carboxylic acid', 'group', 'C(=O)[OH]'),
    ('amide', 'group', 'C(=O)N'),
    ('ester', 'group', 'C(=O)OC'),
    ('aryl ester', 'group', 'C(=O)Oc'),
    ('sulfonamide', 'group', 'S(=O)(=O)N'),
    ('urea', 'group', 'NC(=O)N'),
    ('diaryl ether', 'group', 'c1ccccc1Oc1ccccc1'),
    ('diarylamine', 'group', 'c1ccccc1Nc1ccccc1'),
]

_PATTERNS = None


def _patterns():
    """Compiled SMARTS, built once. Invalid patterns are dropped."""
    global _PATTERNS
    if _PATTERNS is None:
        _PATTERNS = []
        for term, kind, smarts in VOCAB:
            try:
                patt = Chem.MolFromSmarts(smarts)
            except Exception:
                patt = None
            if patt is not None:
                _PATTERNS.append((term, kind, patt))
    return _PATTERNS


# Display-only suppression: drop a generic term when a more specific one
# already says it (keeps labels short; the full term list is untouched).
SUPPRESS = {
    'benzene': {'naphthalene', 'quinoline', 'isoquinoline', 'quinazoline',
                'quinoxaline', 'indole', 'benzimidazole', 'benzotriazole',
                'indazole', 'benzothiazole', 'benzoxazole', 'benzofuran',
                'benzothiophene', 'biphenyl', 'purine', 'coumarin'},
    'pyridine': {'quinoline', 'isoquinoline'},
    'pyrimidine': {'quinazoline'},
    'pyrazine': {'quinoxaline'},
    'imidazole': {'purine', 'benzimidazole'},
    'pyrazole': {'indazole'},
    'triazole': {'benzotriazole'},
    'furan': {'benzofuran'},
    'thiophene': {'benzothiophene'},
    'pyrrole': {'indole', 'indazole'},
    'aryl methyl ether': {'methoxyphenyl', 'dimethoxyphenyl',
                          'trimethoxyphenyl', 'aryl ester'},
    'aryl chloride': {'chlorophenyl'},
    'aryl fluoride': {'fluorophenyl'},
    'aryl bromide': {'bromophenyl'},
    'aryl iodide': {'iodophenyl'},
    'carboxylic acid': {'ester', 'aryl ester', 'carboxyphenyl'},
    'amide': {'urea', 'succinimide', 'maleimide', 'phthalimide'},
    'pyrrolidine': {'succinimide', 'maleimide', 'phthalimide'},
    'methoxyphenyl': {'dimethoxyphenyl', 'trimethoxyphenyl'},
    'aminophenyl': {'diarylamine'},
    'isopropyl': {'tert-butyl'},
}


# Query-atom index of the ipso aryl carbon for substituted-phenyl terms.
# A term is kept only if some match puts this carbon in a REAL isolated
# phenyl ring — this rejects e.g. 'chlorophenyl' firing on the benzo part
# of a chloroquinoline (no plain chlorophenyl present).
PHENYL_IPSO = {
    'dimethoxyphenyl': 2,
    'trimethoxyphenyl': 2,
    'methoxyphenyl': 2,
    'chlorophenyl': 1,
    'fluorophenyl': 1,
    'bromophenyl': 1,
    'iodophenyl': 1,
    'methylphenyl': 1,
    'trifluoromethylphenyl': 4,
    'nitrophenyl': 3,
    'cyanophenyl': 2,
    'hydroxyphenyl': 1,
    'aminophenyl': 1,
    'carboxyphenyl': 3,
    'acetylphenyl': 3,
}


def _isolated_phenyl_atoms(mol):
    """Atom idxs in all-carbon aromatic 6-rings whose atoms each belong
    to exactly one SSSR ring (i.e. genuine phenyls, not fused benzo parts
    of naphthalene/quinoline/indole systems)."""
    try:
        ri = mol.GetRingInfo()
        rings = ri.AtomRings()
        membership = {}
        for ring in rings:
            for a in ring:
                membership[a] = membership.get(a, 0) + 1
        out = set()
        for ring in rings:
            if len(ring) != 6:
                continue
            if any(mol.GetAtomWithIdx(a).GetAtomicNum() != 6
                   or not mol.GetAtomWithIdx(a).GetIsAromatic()
                   for a in ring):
                continue
            if any(membership.get(a, 0) != 1 for a in ring):
                continue
            out.update(ring)
        return out
    except Exception:
        return set()


def terms(mol, max_rings=2, max_groups=3):
    """Matched vocabulary terms for a mol: (rings, groups) name lists.

    Suppression (generic term dropped when a more specific one matched)
    is evaluated against the FULL match set, then the survivors are
    capped — so e.g. 'aryl ester' is never cut before it can suppress
    'aryl methyl ether'."""
    rings, groups = [], []
    if mol is None:
        return rings, groups
    try:
        patterns = _patterns()
        isolated = None  # computed lazily, only if a phenyl term matched
        for term, kind, patt in patterns:
            try:
                hit = mol.HasSubstructMatch(patt)
            except Exception:
                hit = False
            if not hit:
                continue
            if term == 'benzene':
                if isolated is None:
                    isolated = _isolated_phenyl_atoms(mol)
                if not isolated:
                    continue  # only fused benzo parts present
            elif term == 'biphenyl':
                if isolated is None:
                    isolated = _isolated_phenyl_atoms(mol)
                if len(isolated) < 6:
                    continue
            elif term in PHENYL_IPSO:
                if isolated is None:
                    isolated = _isolated_phenyl_atoms(mol)
                if not isolated:
                    continue
                try:
                    matches = mol.GetSubstructMatches(patt)
                except Exception:
                    matches = ()
                ipso_q = PHENYL_IPSO[term]
                if not any(len(m) > ipso_q and m[ipso_q] in isolated
                           for m in matches):
                    continue  # substituent sits on a fused system, not phenyl
            if kind == 'ring':
                rings.append(term)
            else:
                groups.append(term)
    except Exception:
        pass
    full = set(rings + groups)
    key = lambda t: (-len(t), t)  # most specific first, then alphabetical
    rings = [t for t in sorted(set(rings), key=key)
             if not (SUPPRESS.get(t, set()) & full)][:max_rings]
    groups = [t for t in sorted(set(groups), key=key)
              if not (SUPPRESS.get(t, set()) & full)][:max_groups]
    return rings, groups


def all_terms(mol):
    """Every matched term, unsuppressed and uncapped (for search)."""
    rings, groups = terms(mol, max_rings=99, max_groups=99)
    return sorted(set(rings + groups))


def describe(mol):
    """One-line chemotype label, or None if nothing matched."""
    rings, groups = terms(mol)
    parts = rings + groups
    if not parts:
        return None
    return ' · '.join(parts) + ' derivative'
