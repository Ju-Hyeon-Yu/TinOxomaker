# tinoxo_core 구조 생성 결과(원자 수·전하·다중도·배위·겹침)를 검사하는 테스트
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tinoxo_core import (COVALENT, STRUCTURES, assemble, build_fragment, generate_all,  # noqa: E402
                         monomer_preview, parse_smiles, uff_optimize)
from tinoxo_cores import CORES  # noqa: E402

CASES = [('CCCC', 0, 'CC(=O)O', 3),        # n-butyl, acetate through the OH oxygen
         ('C', 0, 'CO', 1),                # methyl, methoxide
         ('c1ccccc1', 0, 'CC(=O)[O-]', 3)]  # phenyl, acetate given as anion
EXPECTED_CHARGE = {'monomer': 0, 'Sn3': 0, 'Sn6': 0, 'Sn12': 2}
N_SITES = {'monomer': (1, 3), 'Sn3': (3, 3), 'Sn6': (6, 6), 'Sn12': (12, 6)}


@pytest.fixture(scope='module', params=CASES, ids=lambda c: f'{c[0]}+{c[2]}')
def results(request, tmp_path_factory):
    r, ri, l, li = request.param
    out = tmp_path_factory.mktemp('out')
    return request.param, generate_all(r, ri, l, li, out)


def heavy_count(smiles):
    return parse_smiles(smiles).GetNumAtoms()


def test_seven_files_written(results):
    _, res = results
    assert [x['name'] for x in res] == [f'{n}_{k}_{f}' for n, (k, f) in enumerate(STRUCTURES, 1)]
    for x in res:
        lines = Path(x['path']).read_text().splitlines()
        assert int(lines[0]) == x['natoms'] == len(lines) - 2
        assert f"charge={x['charge']} mult={x['mult']}" in lines[1]


def test_charge_multiplicity(results):
    _, res = results
    for x, (key, _) in zip(res, STRUCTURES):
        assert x['charge'] == EXPECTED_CHARGE[key], x['name']
        assert x['mult'] == 1, x['name']


def test_heavy_atom_composition(results):
    (r, _, l, _), res = results
    rh, lh = heavy_count(r), heavy_count(l)
    for x, (key, form) in zip(res, STRUCTURES):
        s = x['structure']
        core = Counter(a[0] for a in CORES[key]['atoms']) if key != 'monomer' else Counter(Sn=1)
        nr, nl = N_SITES[key]
        heavy = sum(1 for e in s.elements if e != 'H')
        expected = sum(v for k, v in core.items() if k != 'H') + nr * rh + nl * (lh if form == 'complex' else 1)
        assert heavy == expected, x['name']


def test_sn_coordination_and_bond_lengths(results):
    _, res = results
    want = {'monomer': [4], 'Sn3': [4] * 3, 'Sn6': [5] * 6, 'Sn12': [5] * 6 + [6] * 6}
    for x, (key, _) in zip(res, STRUCTURES):
        s = x['structure']
        g = s.neighbors()
        sn = [i for i, e in enumerate(s.elements) if e == 'Sn']
        assert sorted(len(g[i]) for i in sn) == sorted(want[key]), x['name']
        for a in s.anchors:
            for h in g[a]:
                if s.elements[h] != 'Sn':
                    continue
                d = np.linalg.norm(s.xyz[a] - s.xyz[h])
                ideal = COVALENT['Sn'] + COVALENT[s.elements[a]]
                assert abs(d - ideal) < 0.25, (x['name'], s.elements[a], d)


def test_no_overlaps(results):
    _, res = results
    for x in res:
        assert x['min_nonbonded'] > 1.7, (x['name'], x['min_nonbonded'])


def test_uff_keeps_core_fixed():
    rf, lf = build_fragment('CCCC', 0, 'R'), build_fragment('CC(=O)O', 3, 'L')
    s = assemble('Sn12', rf, lf)
    before = s.xyz[sorted(s.core | s.anchors)].copy()
    uff_optimize(s)
    assert np.allclose(before, s.xyz[sorted(s.core | s.anchors)], atol=1e-6)


@pytest.mark.parametrize('smiles,index,kind', [('CCO', 2, 'R'),        # R must bond through carbon
                                                ('CC(=O)O', 2, 'L'),    # carbonyl O has no H
                                                ('CC(C)(C)C', 1, 'R')])  # quaternary C has no H
def test_invalid_anchor_rejected(smiles, index, kind):
    with pytest.raises(ValueError):
        build_fragment(smiles, index, kind)


def test_monomer_preview():
    mol, hl = monomer_preview('CCCC', 0, 'CC(=O)O', 3)
    sn = mol.GetAtomWithIdx(hl[0])
    assert sn.GetSymbol() == 'Sn' and sn.GetDegree() == 4
    assert [mol.GetAtomWithIdx(i).GetSymbol() for i in hl[1:]] == ['C', 'O', 'O', 'O']


def test_structure_check_passes(results):
    _, res = results
    for x in res:
        assert x['ok'], (x['name'], x['check'])


@pytest.mark.parametrize('r,ri,l,li,key', [
    ('CCCCC', 1, 'CCC(O)=O', 3, 'Sn12'),     # reported: ligand bonds torn apart by UFF after a 0.62 A H-H clash
    ('CCC(C)C', 4, 'CCC(C)(O)C', 4, 'Sn6'),  # reported for checking
])
def test_reported_combinations_stay_intact(r, ri, l, li, key):
    from tinoxo_core import check_structure
    rf, lf = build_fragment(r, ri, 'R'), build_fragment(l, li, 'L')
    oh = build_fragment('O', 0, 'L')
    for frag in (lf, oh):
        s = assemble(key, rf, frag)
        status = uff_optimize(s)
        ok, text = check_structure(s)
        assert ok and '폐기' not in status, (key, text, status)
