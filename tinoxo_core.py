# R기·L기 SMILES로 단량체·Sn3·Sn6·Sn12 complex/cluster 7종을 만드는 구조 생성 엔진
"""Structure engine for tinoxomaker (no GUI dependency).

Atom indices given by the user always refer to the RDKit graph of the input SMILES
(heavy atoms, before AddHs), which is also what the GUI depicts.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors

from tinoxo_cores import CORES

RDLogger.DisableLog('rdApp.warning')

# Cordero 2008 covalent radii (C: sp3) and Bondi van der Waals radii, Angstrom.
COVALENT = {'H': .31, 'B': .84, 'C': .76, 'N': .71, 'O': .66, 'F': .57, 'Si': 1.11, 'P': 1.07, 'S': 1.05,
            'Cl': 1.02, 'Ge': 1.20, 'As': 1.19, 'Se': 1.20, 'Br': 1.20, 'Sn': 1.39, 'Sb': 1.39, 'Te': 1.38, 'I': 1.39}
VDW = {'H': 1.20, 'B': 1.92, 'C': 1.70, 'N': 1.55, 'O': 1.52, 'F': 1.47, 'Si': 2.10, 'P': 1.80, 'S': 1.80,
       'Cl': 1.75, 'Ge': 2.11, 'As': 1.85, 'Se': 1.90, 'Br': 1.85, 'Sn': 2.17, 'Sb': 2.06, 'Te': 2.06, 'I': 1.98}
OVERLAP_SCALE = 0.75          # contact when d < 0.75 * (r_vdw,i + r_vdw,j)
CONE_DEG = 30.                # allowed tilt of a ligand away from the template direction
BOND_TOL = 0.25               # max change of a ligand bond length (A) accepted after UFF
GOOD_ENOUGH = 0.02             # placement score (sum of squared overlaps, A^2) treated as clash-free
MIN_CONTACT = 1.6             # nonbonded (beyond 1-3) distance (A) below which a structure is flagged
STRUCTURES = [('monomer', 'complex'), ('Sn3', 'complex'), ('Sn3', 'cluster'), ('Sn6', 'complex'),
              ('Sn6', 'cluster'), ('Sn12', 'complex'), ('Sn12', 'cluster')]
OH_SMILES, OH_INDEX = 'O', 0   # cluster: L replaced by OH (water with one H removed)


def unit(v):
    v = np.asarray(v, dtype=float)
    n = np.linalg.norm(v)
    if n < 1e-12:
        raise ValueError('영벡터는 방향으로 쓸 수 없습니다.')
    return v / n


def rotation_between(a, b):
    """Rotation matrix taking unit vector a onto unit vector b."""
    a, b = unit(a), unit(b)
    v = np.cross(a, b)
    c = float(np.dot(a, b))
    if c < -1 + 1e-10:
        p = np.cross(a, [1., 0., 0.]) if abs(a[0]) < .9 else np.cross(a, [0., 1., 0.])
        return axis_rotation(p, math.pi)
    k = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + k + k @ k / (1 + c)


def axis_rotation(axis, angle):
    x, y, z = unit(axis)
    c, s = math.cos(angle), math.sin(angle)
    C = 1 - c
    return np.array([[c + x * x * C, x * y * C - z * s, x * z * C + y * s],
                     [y * x * C + z * s, c + y * y * C, y * z * C - x * s],
                     [z * x * C - y * s, z * y * C + x * s, c + z * z * C]])


# ----------------------------------------------------------------- SMILES input
def parse_smiles(smiles):
    mol = Chem.MolFromSmiles(smiles.strip()) if smiles and smiles.strip() else None
    if mol is None:
        raise ValueError('SMILES를 해석하지 못했습니다. 괄호·전하·결합차수를 확인하세요.')
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError('연결된 조각 한 개만 입력하세요 (점 "." 사용 불가).')
    if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        raise ValueError('* 더미 원자 없이 입력하세요. 결합 원자는 GUI에서 고릅니다.')
    if any(a.GetSymbol() == 'Sn' for a in mol.GetAtoms()):
        raise ValueError('Sn을 제외한 R기·L기만 입력하세요.')
    return mol


def attachable_atoms(mol, kind):
    """Heavy atoms that can bond covalently to Sn: one H to remove, or a negative formal charge."""
    out = []
    for a in mol.GetAtoms():
        if kind == 'R' and a.GetSymbol() != 'C':
            continue
        if a.GetTotalNumHs() > 0 or a.GetFormalCharge() < 0:
            out.append(a.GetIdx())
    return out


def _activated(mol, anchor):
    """Copy with the anchor turned into a site carrying one cap H (to be replaced by Sn)."""
    rw = Chem.RWMol(mol)
    a = rw.GetAtomWithIdx(anchor)
    if a.GetFormalCharge() < 0:
        a.SetFormalCharge(a.GetFormalCharge() + 1)
        a.SetNumExplicitHs(a.GetNumExplicitHs() + 1)
        a.SetNoImplicit(True)
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return m


def check_anchor(mol, anchor, kind):
    if anchor not in attachable_atoms(mol, kind):
        need = '탄소이면서 H가 있거나 음전하인' if kind == 'R' else 'H가 있거나 음전하인'
        raise ValueError(f'{kind}기 {anchor}번 원자는 Sn에 붙일 수 없습니다. {need} 원자를 고르세요.')


# -------------------------------------------------------------- 3D fragments
@dataclass
class Fragment:
    smiles: str
    index: int                 # anchor index in the input SMILES graph
    elements: list
    conformers: np.ndarray     # (n_conf, n_atoms, 3), cap H removed, anchor at origin
    directions: np.ndarray     # (n_conf, 3) unit vector anchor -> Sn
    bonds: list                # (i, j, order) within the fragment, Kekulé orders
    charges: list              # formal charges after activation
    anchor: int                # anchor position in elements
    rest_charge: int           # sum of remaining formal charges (anion charge = rest_charge - 1)

    @property
    def natoms(self):
        return len(self.elements)


def build_fragment(smiles, anchor, kind, n_conf=None, seed=20261208):
    mol = parse_smiles(smiles)
    check_anchor(mol, anchor, kind)
    act = Chem.AddHs(_activated(mol, anchor))
    cap = next(n.GetIdx() for n in act.GetAtomWithIdx(anchor).GetNeighbors() if n.GetAtomicNum() == 1)
    if n_conf is None:  # more rotatable bonds -> more conformers for the crowded cluster sites
        n_conf = min(30, 6 + 6 * rdMolDescriptors.CalcNumRotatableBonds(act))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.pruneRmsThresh = .3
    ids = list(AllChem.EmbedMultipleConfs(act, numConfs=max(n_conf * 3, 4), params=params))
    if not ids:
        params.useRandomCoords = True
        ids = list(AllChem.EmbedMultipleConfs(act, numConfs=n_conf, params=params))
    if not ids:
        raise ValueError(f'{smiles}: 3D 좌표 생성(ETKDG)에 실패했습니다.')
    if act.GetNumAtoms() > 2:
        if AllChem.MMFFHasAllMoleculeParams(act):
            res = AllChem.MMFFOptimizeMoleculeConfs(act, maxIters=1000)
        else:
            res = AllChem.UFFOptimizeMoleculeConfs(act, maxIters=1000)
        order = sorted(range(len(ids)), key=lambda k: res[k][1])
    else:
        order = list(range(len(ids)))
    ids = [ids[k] for k in order][:n_conf]
    keep = [i for i in range(act.GetNumAtoms()) if i != cap]
    pos = {i: k for k, i in enumerate(keep)}
    confs, dirs = [], []
    for ci in ids:
        xyz = act.GetConformer(ci).GetPositions()
        dirs.append(unit(xyz[anchor] - xyz[cap]))
        confs.append(xyz[keep] - xyz[anchor])
    kek = Chem.Mol(act)
    Chem.Kekulize(kek, clearAromaticFlags=True)
    bonds = [(pos[b.GetBeginAtomIdx()], pos[b.GetEndAtomIdx()], b.GetBondTypeAsDouble())
             for b in kek.GetBonds() if cap not in (b.GetBeginAtomIdx(), b.GetEndAtomIdx())]
    charges = [kek.GetAtomWithIdx(i).GetFormalCharge() for i in keep]
    return Fragment(smiles, anchor, [act.GetAtomWithIdx(i).GetSymbol() for i in keep], np.array(confs),
                    np.array(dirs), bonds, charges, pos[anchor], int(sum(charges)))


# --------------------------------------------------------------- structure model
@dataclass
class Site:
    kind: str           # 'R' or 'L'
    hosts: list         # Sn indices in the structure
    origin: np.ndarray  # terminal: host Sn position; bridge: fixed anchor position
    direction: np.ndarray
    bridge: bool

    def anchor_position(self, d, element):
        if self.bridge:
            return self.origin + (COVALENT.get(element, 1.) - COVALENT['O']) * self.direction
        return self.origin + (COVALENT['Sn'] + COVALENT.get(element, 1.)) * d


class Structure:
    def __init__(self, title):
        self.title = title
        self.elements, self.xyz, self.bonds, self.charges = [], np.zeros((0, 3)), [], []
        self.core = set()
        self.fixed = set()
        self.ref_len = {}   # ligand bond -> length in the rigid fragment (reference for the integrity check)

    def add_atoms(self, elements, xyz, charges=None, core=False):
        start = len(self.elements)
        self.elements += list(elements)
        self.charges += list(charges if charges is not None else [0] * len(elements))
        self.xyz = np.vstack([self.xyz, np.asarray(xyz, float).reshape(-1, 3)])
        if core:
            self.core |= set(range(start, len(self.elements)))
        return start

    def neighbors(self):
        g = [set() for _ in self.elements]
        for i, j, _ in self.bonds:
            g[i].add(j)
            g[j].add(i)
        return g

    def formula(self):
        from collections import Counter
        c = Counter(self.elements)
        keys = (['C', 'H'] if 'C' in c else []) + sorted(k for k in c if k not in ('C', 'H') or 'C' not in c)
        return ''.join(f'{k}{c[k] if c[k] > 1 else ""}' for k in keys)


def _monomer_core():
    s = Structure('monomer')
    s.add_atoms(['Sn'], [[0., 0., 0.]], core=True)
    rsites = [Site('R', [0], np.zeros(3), np.array([0., 0., 1.]), False)]
    lsites = []
    for k in range(3):
        phi = 2 * math.pi * k / 3
        d = np.array([math.sqrt(8 / 9) * math.cos(phi), math.sqrt(8 / 9) * math.sin(phi), -1 / 3])
        lsites.append(Site('L', [0], np.zeros(3), d, False))
    return s, rsites, lsites, 0


def _cluster_core(key):
    data = CORES[key]
    s = Structure(key)
    s.add_atoms([a[0] for a in data['atoms']], [a[1:] for a in data['atoms']], core=True)
    s.bonds = [(i, j, 1.) for i, j in data['bonds']]
    rsites = [Site('R', [h], s.xyz[h].copy(), np.array(d), False) for h, d in data['R']]
    lsites = []
    for L in data['L']:
        bridge = L['mode'] == 'bridge'
        origin = np.array(L['ref']) if bridge else s.xyz[L['hosts'][0]].copy()
        lsites.append(Site('L', list(L['hosts']), origin, np.array(L['dir']), bridge))
    return s, rsites, lsites, data['charge']


def _cone(d, deg=CONE_DEG, rings=(1, 2, 3), per_ring=8):
    out = [unit(d)]
    r = rotation_between([0, 0, 1], d)
    for k in rings:
        t = math.radians(deg * k / len(rings))
        for m in range(per_ring):
            p = 2 * math.pi * (m + .5 * (k % 2)) / per_ring
            out.append(r @ np.array([math.sin(t) * math.cos(p), math.sin(t) * math.sin(p), math.cos(t)]))
    return out


class Placer:
    """Rigid-pose search of fragments onto sites, minimising vdW overlap."""

    def __init__(self, s):
        self.s = s

    def place_score(self, frag, site, ids):
        """Overlap score of an already placed fragment against everything else."""
        s = self.s
        others = np.setdiff1d(np.arange(len(s.elements)), ids)
        g = s.neighbors()
        excluded = {(a, b) for a in ids for b in g[a]}
        excluded |= {(a, c) for a in ids for b in g[a] for c in g[b]}
        xyz = s.xyz[ids]
        d = np.linalg.norm(xyz[:, None] - s.xyz[others][None], axis=-1)
        r = np.array([VDW.get(s.elements[i], 2.) for i in ids])[:, None] + \
            np.array([VDW.get(s.elements[i], 2.) for i in others])[None]
        ov = np.maximum(0., OVERLAP_SCALE * r - d)
        for a, b in excluded:
            if b in others:
                ov[ids.index(a), int(np.searchsorted(others, b))] = 0.
        return float((ov ** 2).sum()), None

    def place(self, frag, site, skip=frozenset(), thetas=24):
        s = self.s
        anchor_el = frag.elements[frag.anchor]
        # Only atoms that the fragment can reach matter; this keeps the pose search fast.
        reach = float(np.linalg.norm(frag.conformers, axis=-1).max()) + COVALENT['Sn'] + 2.5 + 2 * max(VDW.values())
        centre = site.anchor_position(site.direction, anchor_el)
        near = np.linalg.norm(s.xyz - centre, axis=1) < reach
        env_idx = [i for i in np.flatnonzero(near) if i not in skip]
        env_xyz = s.xyz[env_idx]
        env_r = np.array([VDW.get(s.elements[i], 2.) for i in env_idx])
        frag_r = np.array([VDW.get(e, 2.) for e in frag.elements])
        cut = OVERLAP_SCALE * (frag_r[:, None] + env_r[None, :])
        # Bonded (anchor-host) and 1-3 pairs (anchor-host neighbours, anchor neighbours-host) are not contacts.
        g = s.neighbors()
        host_nb = set(site.hosts) | {n for h in site.hosts for n in g[h]}
        frag_nb = {j for i, j, _ in frag.bonds if i == frag.anchor} | {i for i, j, _ in frag.bonds if j == frag.anchor}
        mask = np.ones_like(cut, dtype=bool)
        col = {e: k for k, e in enumerate(env_idx)}
        for e in host_nb:
            if e in col:
                mask[frag.anchor, col[e]] = False
        for f in frag_nb:
            for h in site.hosts:
                if h in col:
                    mask[f, col[h]] = False
        dirs = _cone(site.direction)
        angles = np.linspace(0, 2 * math.pi, thetas, endpoint=False)
        anchor_pos = np.array([site.anchor_position(d, anchor_el) for d in dirs])        # (D, 3)
        spin = np.stack([np.stack([axis_rotation(d, t) for t in angles]) for d in dirs])  # (D, T, 3, 3)
        tilt = np.array([1 - float(np.dot(d, site.direction)) for d in dirs])
        env2 = (env_xyz ** 2).sum(1)
        mask_f = mask.astype(float)
        best = None
        for c in range(len(frag.conformers)):
            aligned = np.stack([frag.conformers[c] @ rotation_between(frag.directions[c], d).T for d in dirs])  # (D, N, 3)
            poses = np.einsum('dtij,dnj->dtni', spin, aligned) + anchor_pos[:, None, None, :]           # (D, T, N, 3)
            if len(env_idx):
                flat = poses.reshape(-1, 3)
                d2 = (flat ** 2).sum(1)[:, None] + env2[None, :] - 2 * flat @ env_xyz.T
                dist = np.sqrt(np.maximum(d2, 0.)).reshape(len(dirs), thetas, frag.natoms, -1)
                ov = np.maximum(0., cut - dist) * mask_f
                score = (ov ** 2).sum(axis=(2, 3))
            else:
                score = np.zeros((len(dirs), thetas))
            score = score + .05 * tilt[:, None]
            k = np.unravel_index(int(np.argmin(score)), score.shape)
            if best is None or score[k] < best[0]:
                best = (float(score[k]), poses[k].copy())
            if best[0] < GOOD_ENOUGH:  # practically clash-free: keep this (low-energy) conformer
                break
        return best


def _attach(s, frag, site, coords):
    start = s.add_atoms(frag.elements, coords, frag.charges)
    s.bonds += [(start + i, start + j, o) for i, j, o in frag.bonds]
    for i, j, _ in frag.bonds:
        s.ref_len[(start + i, start + j)] = float(np.linalg.norm(coords[i] - coords[j]))
    for h in site.hosts:
        s.bonds.append((h, start + frag.anchor, 1.))
    return list(range(start, start + frag.natoms)), start + frag.anchor


def assemble(key, rfrag, lfrag, refine=4):
    """Build one structure: key in monomer/Sn3/Sn6/Sn12, lfrag may be the OH fragment."""
    s, rsites, lsites, base_charge = _monomer_core() if key == 'monomer' else _cluster_core(key)
    jobs = [(rfrag, st) for st in rsites] + [(lfrag, st) for st in lsites]
    placed = []
    pl = Placer(s)
    for frag, site in jobs:
        score, coords = pl.place(frag, site)
        ids, anchor = _attach(s, frag, site, coords)
        placed.append((frag, site, ids, anchor))
    for _ in range(refine):  # re-place fragments that still clash, now seeing all the others
        changed = False
        for frag, site, ids, anchor in placed:
            current, _ = pl.place_score(frag, site, ids)
            if current < GOOD_ENOUGH:
                continue
            score, coords = pl.place(frag, site, skip=frozenset(ids))
            if score < current - 1e-6:
                s.xyz[ids] = coords
                changed = True
        if not changed:
            break
    s.anchors = {a for *_, a in placed}
    # Sn(IV), core O as O2-/OH-, every R and L an X-type anion (charge rest - 1).
    core_el = [s.elements[i] for i in s.core]
    s.charge = (4 * core_el.count('Sn') - 2 * core_el.count('O') + core_el.count('H')
                + len(rsites) * (rfrag.rest_charge - 1) + len(lsites) * (lfrag.rest_charge - 1))
    if lfrag.rest_charge == 0 and rfrag.rest_charge == 0 and s.charge != base_charge:
        raise RuntimeError(f'{key}: 계산 전하 {s.charge}가 코어 정의 {base_charge}와 다릅니다.')
    return s


# ------------------------------------------------------------------- UFF clean-up
def _rdkit_model(s):
    rw = Chem.RWMol()
    for el, q in zip(s.elements, s.charges):
        a = Chem.Atom(el)
        a.SetFormalCharge(int(q))
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    types = {1.: Chem.BondType.SINGLE, 2.: Chem.BondType.DOUBLE, 3.: Chem.BondType.TRIPLE}
    for i, j, o in s.bonds:
        rw.AddBond(int(i), int(j), types[float(o)])
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    flags = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
    Chem.SanitizeMol(mol, sanitizeOps=flags)
    # RDKit UFF has only the tetrahedral Sn3 type; 5/6-coordinate Sn is fixed in clusters anyway.
    for a in mol.GetAtoms():
        if a.GetSymbol() == 'Sn':
            a.SetHybridization(Chem.HybridizationType.SP3)
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, p in enumerate(s.xyz):
        conf.SetAtomPosition(i, p.tolist())
    mol.AddConformer(conf, assignId=True)
    return mol


def bond_deviation(s, ref_xyz):
    """Largest change of a bond length between ref_xyz and s.xyz, ignoring bonds to Sn."""
    worst, pair = 0., None
    for i, j, _ in s.bonds:
        if 'Sn' in (s.elements[i], s.elements[j]):
            continue
        d0 = np.linalg.norm(ref_xyz[i] - ref_xyz[j])
        d1 = np.linalg.norm(s.xyz[i] - s.xyz[j])
        if abs(d1 - d0) > worst:
            worst, pair = abs(d1 - d0), (i, j)
    return worst, pair


def uff_optimize(s, free_all=False, max_iters=2000):
    """Return a short status string. Clusters: core atoms and Sn-bonded atoms stay fixed.

    Every bond that does not involve Sn is held near its placed length with a flat-bottom
    restraint, so strong repulsion from a remaining contact cannot pull a ligand apart.
    If a bond still changes by more than BOND_TOL, the UFF result is discarded.
    """
    mol = _rdkit_model(s)
    if not AllChem.UFFHasAllMoleculeParams(mol):
        return 'UFF 생략(파라미터 없는 원자형)'
    ff = AllChem.UFFGetMoleculeForceField(mol, ignoreInterfragInteractions=False)
    fixed = set() if free_all else (s.core | s.anchors)
    for i in sorted(fixed):
        ff.AddFixedPoint(i)
    start = s.xyz.copy()
    for i, j, _ in s.bonds:
        if 'Sn' in (s.elements[i], s.elements[j]):
            continue
        d0 = float(np.linalg.norm(start[i] - start[j]))
        ff.UFFAddDistanceConstraint(int(i), int(j), False, d0 - .05, d0 + .05, 2000.)
    ff.Initialize()
    e0 = ff.CalcEnergy()
    status = ff.Minimize(maxIts=max_iters)
    e1 = ff.CalcEnergy()
    s.xyz = np.array(ff.Positions()).reshape(-1, 3)
    scope = '전체 원자' if free_all else '코어·Sn 결합 원자 고정'
    worst, pair = bond_deviation(s, start)
    if worst > BOND_TOL:
        s.xyz = start
        return f'UFF 결과 폐기(결합 길이 {worst:.2f} Å 변형), 배치 좌표 유지'
    return f'UFF {scope}, {e0:.1f} -> {e1:.1f} kcal/mol, {"수렴" if status == 0 else "미수렴"}'


# ---------------------------------------------------------------- checks / output
def multiplicity(s):
    z = sum(Chem.GetPeriodicTable().GetAtomicNumber(e) for e in s.elements)
    return 1 if (z - s.charge) % 2 == 0 else 2


def min_nonbonded(s):
    """Smallest distance between atoms that are neither bonded nor 1-3."""
    g = s.neighbors()
    d = np.linalg.norm(s.xyz[:, None] - s.xyz[None], axis=-1)
    n = len(s.elements)
    excl = np.eye(n, dtype=bool)
    for i in range(n):
        for j in g[i]:
            excl[i, j] = True
            for k in g[j]:
                excl[i, k] = True
    d[excl] = np.inf
    k = int(np.argmin(d))
    i, j = divmod(k, n)
    return float(d[i, j]), (i, j)


def check_structure(s):
    """(ok, text): ligand bonds unchanged within BOND_TOL and no contact below MIN_CONTACT."""
    worst = max((abs(float(np.linalg.norm(s.xyz[i] - s.xyz[j])) - d0) for (i, j), d0 in s.ref_len.items()),
                default=0.)
    dmin, (i, j) = min_nonbonded(s)
    problems = []
    if worst > BOND_TOL:
        problems.append(f'리간드 결합 길이 {worst:.2f} Å 변형')
    if dmin < MIN_CONTACT:
        problems.append(f'{s.elements[i]}{i + 1}–{s.elements[j]}{j + 1} 거리 {dmin:.2f} Å')
    return (not problems), ('구조 검사 통과' if not problems else '구조 검사 경고: ' + ', '.join(problems))


def write_xyz(s, path, comment):
    lines = [str(len(s.elements)), comment]
    lines += [f'{e:<2s} {x:14.6f} {y:14.6f} {z:14.6f}' for e, (x, y, z) in zip(s.elements, s.xyz)]
    Path(path).write_text('\n'.join(lines) + '\n', encoding='utf-8')


def generate_all(r_smiles, r_index, l_smiles, l_index, outdir, progress=None, uff=True):
    """Build the 7 structures and write xyz files. Returns a list of result dicts."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    say = progress or (lambda msg: None)
    say('R기·L기 3D 조각 생성')
    rfrag = build_fragment(r_smiles, r_index, 'R')
    lfrag = build_fragment(l_smiles, l_index, 'L')
    ohfrag = build_fragment(OH_SMILES, OH_INDEX, 'L')
    results = []
    for n, (key, form) in enumerate(STRUCTURES, 1):
        name = f'{n}_{key}_{form}'
        say(f'[{n}/7] {name} 배치')
        s = assemble(key, rfrag, lfrag if form == 'complex' else ohfrag)
        status = uff_optimize(s, free_all=(key == 'monomer')) if uff else 'UFF 생략'
        mult = multiplicity(s)
        dmin, pair = min_nonbonded(s)
        ok, check = check_structure(s)
        comment = (f'{name} charge={s.charge} mult={mult} formula={s.formula()} '
                   f'R={r_smiles}@{r_index} L={l_smiles if form == "complex" else "OH"}@{l_index if form == "complex" else 0} '
                   f'| {status} | {check}')
        path = out / f'{name}.xyz'
        write_xyz(s, path, comment)
        results.append(dict(name=name, path=str(path), charge=s.charge, mult=mult, natoms=len(s.elements),
                            formula=s.formula(), status=status, min_nonbonded=dmin, ok=ok, check=check, structure=s))
        say(f'[{n}/7] {name}: {len(s.elements)} 원자, charge {s.charge}, mult {mult}, 최소 비결합 거리 {dmin:.2f} Å, {check}')
    return results


# ------------------------------------------------------------ 2D monomer preview
def monomer_preview(r_smiles, r_index, l_smiles, l_index):
    """RSnL3 as a 2D-depictable RDKit Mol plus the atom indices to highlight (Sn and anchors)."""
    rmol, lmol = parse_smiles(r_smiles), parse_smiles(l_smiles)
    check_anchor(rmol, r_index, 'R')
    check_anchor(lmol, l_index, 'L')
    rw = Chem.RWMol()
    sn = Chem.Atom('Sn')
    sn.SetNoImplicit(True)
    sn_idx = rw.AddAtom(sn)
    anchors = []
    for mol, idx in [(rmol, r_index)] + [(lmol, l_index)] * 3:
        part = _activated(mol, idx)
        part = Chem.RWMol(part)
        a = part.GetAtomWithIdx(idx)
        nh = a.GetTotalNumHs()
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(nh - 1)
        offset = rw.GetNumAtoms()
        for atom in part.GetAtoms():
            new = Chem.Atom(atom)
            if atom.GetIdx() != idx:
                new.SetNoImplicit(True)
                new.SetNumExplicitHs(atom.GetTotalNumHs())
            rw.AddAtom(new)
        for b in part.GetBonds():
            rw.AddBond(offset + b.GetBeginAtomIdx(), offset + b.GetEndAtomIdx(), b.GetBondType())
        rw.AddBond(sn_idx, offset + idx, Chem.BondType.SINGLE)
        anchors.append(offset + idx)
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    Chem.SanitizeMol(mol, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    return mol, [sn_idx] + anchors
