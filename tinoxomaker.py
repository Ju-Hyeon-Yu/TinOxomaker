#!/usr/bin/env python3
# R기·L기 SMILES를 입력받아 GUI에서 결합 원자를 고르고 Sn 옥소 구조 7종을 생성하는 실행 스크립트
"""TinOxo Maker

Run:  python tinoxomaker.py
1. Enter the R and L SMILES at the prompts (L starts from the atom bonded to Sn; no O is added).
2. Click the atom that bonds to Sn in each 2D picture; the RSnL3 preview updates on the right.
3. Press 'Generate' to write monomer, Sn3, Sn6 and Sn12 complex/cluster xyz files (7 in total).
Dependencies: Python >= 3.10 with Tk, numpy, rdkit, Pillow.
"""
from __future__ import annotations

import io
import queue
import re
import sys
import threading
import traceback
from pathlib import Path

from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from tinoxo_core import attachable_atoms, generate_all, monomer_preview, parse_smiles  # noqa: E402

PICK_RADIUS = 22          # px, click tolerance around an atom
SELECTED = (0.95, 0.25, 0.25)
CANDIDATE = (0.70, 0.92, 0.70)
SN_COLOR = (0.55, 0.75, 1.00)


# ------------------------------------------------------------------- console input
def ask_smiles(prompt, kind):
    while True:
        try:
            text = input(prompt).strip()
        except EOFError:
            raise SystemExit('입력이 없어 종료합니다.')
        try:
            mol = parse_smiles(text)
            if not attachable_atoms(mol, kind):
                need = 'H가 있거나 음전하인 탄소' if kind == 'R' else 'H가 있거나 음전하인 원자'
                raise ValueError(f'Sn에 붙일 수 있는 원자({need})가 없습니다.')
            return text
        except ValueError as exc:
            print(f'  오류: {exc} 다시 입력하세요.')


# --------------------------------------------------------------------- 2D drawing
def render(mol, size, highlight, indices=True):
    """PNG bytes of a 2D depiction plus pixel coordinates of every atom."""
    mol = type(mol)(mol)
    rdDepictor.Compute2DCoords(mol)
    w, h = size
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = d.drawOptions()
    opts.addAtomIndices = indices
    opts.annotationFontScale = 0.8
    opts.padding = 0.12
    d.DrawMolecule(mol, highlightAtoms=list(highlight), highlightAtomColors=dict(highlight),
                   highlightBonds=[])
    d.FinishDrawing()
    coords = [(p.x, p.y) for p in (d.GetDrawCoords(i) for i in range(mol.GetNumAtoms()))]
    return d.GetDrawingText(), coords


def safe_name(text):
    return re.sub(r'[^A-Za-z0-9]+', '_', text).strip('_')[:24] or 'x'


# ---------------------------------------------------------------------------- GUI
class App:
    def __init__(self, root, r_smiles, l_smiles, outdir=None):
        import tkinter as tk
        from tkinter import ttk
        self.tk, self.ttk, self.root = tk, ttk, root
        self.smiles = {'R': r_smiles, 'L': l_smiles}
        self.mols = {k: parse_smiles(v) for k, v in self.smiles.items()}
        self.cands = {k: attachable_atoms(m, k) for k, m in self.mols.items()}
        # Default: the first atom of the SMILES if it can bond to Sn (L is written from the Sn-bonded atom).
        self.sel = {k: (0 if 0 in c else c[0]) for k, c in self.cands.items()}
        self.coords, self.images = {}, {}
        self.events = queue.Queue()
        self.worker = None
        root.title('TinOxo Maker — Sn oxo complex/cluster')
        default = outdir or f'tinoxo_out_{safe_name(r_smiles)}_{safe_name(l_smiles)}'
        self.outdir = tk.StringVar(value=str(Path.cwd() / default))
        self.build()
        for k in ('R', 'L'):
            self.draw_pick(k)
        self.draw_preview()

    # ---- layout
    def build(self):
        tk, ttk = self.tk, self.ttk
        main = ttk.Frame(self.root, padding=8)
        main.pack(fill='both', expand=True)
        left = ttk.Frame(main)
        left.grid(row=0, column=0, sticky='nsew')
        right = ttk.Frame(main)
        right.grid(row=0, column=1, sticky='nsew', padx=(10, 0))
        main.columnconfigure(1, weight=1)
        main.rowconfigure(0, weight=1)
        self.canvas, self.info = {}, {}
        titles = {'R': 'R기 — Sn에 붙을 탄소를 클릭', 'L': 'L기 — Sn에 붙을 원자를 클릭'}
        for row, k in enumerate(('R', 'L')):
            box = ttk.LabelFrame(left, text=f'{titles[k]}   {self.smiles[k]}', padding=4)
            box.grid(row=row, column=0, sticky='nsew', pady=(0, 6))
            c = tk.Canvas(box, width=380, height=270, background='white', highlightthickness=0, cursor='hand2')
            c.pack()
            c.bind('<Button-1>', lambda e, k=k: self.click(k, e))
            self.canvas[k] = c
            self.info[k] = ttk.Label(box, text='')
            self.info[k].pack(anchor='w')
        box = ttk.LabelFrame(right, text='단량체 미리보기 RSnL₃ (파란색 Sn, 빨간색 결합 원자)', padding=4)
        box.pack(fill='both', expand=True)
        self.preview = tk.Canvas(box, width=520, height=470, background='white', highlightthickness=0)
        self.preview.pack()
        self.preview_info = ttk.Label(box, text='', justify='left')
        self.preview_info.pack(anchor='w')
        bottom = ttk.Frame(main)
        bottom.grid(row=1, column=0, columnspan=2, sticky='nsew', pady=(8, 0))
        bottom.columnconfigure(1, weight=1)
        ttk.Label(bottom, text='출력 폴더').grid(row=0, column=0, sticky='w')
        ttk.Entry(bottom, textvariable=self.outdir).grid(row=0, column=1, sticky='ew', padx=6)
        self.button = ttk.Button(bottom, text='구조 생성 (7개)', command=self.generate)
        self.button.grid(row=0, column=2)
        self.log = tk.Text(bottom, height=11, width=100, wrap='none')
        self.log.grid(row=1, column=0, columnspan=3, sticky='nsew', pady=(6, 0))
        main.rowconfigure(1, weight=0)
        self.write('범례: 초록색 = 선택 가능한 원자, 빨간색 = 현재 선택. 숫자는 SMILES 원자 번호입니다.')

    # ---- drawing
    def _show(self, canvas, png, key):
        from PIL import Image, ImageTk
        img = ImageTk.PhotoImage(Image.open(io.BytesIO(png)))
        self.images[key] = img          # keep a reference, or Tk drops the image
        canvas.delete('all')
        canvas.create_image(0, 0, anchor='nw', image=img)

    def draw_pick(self, k):
        c = self.canvas[k]
        hl = {i: CANDIDATE for i in self.cands[k]}
        hl[self.sel[k]] = SELECTED
        png, self.coords[k] = render(self.mols[k], (int(c['width']), int(c['height'])), hl)
        self._show(c, png, k)
        a = self.mols[k].GetAtomWithIdx(self.sel[k])
        how = '음전하 중화' if a.GetFormalCharge() < 0 else 'H 1개 제거'
        self.info[k].config(text=f'선택: {self.sel[k]}번 {a.GetSymbol()} ({how} 후 Sn과 결합)')

    def draw_preview(self):
        try:
            mol, hl = monomer_preview(self.smiles['R'], self.sel['R'], self.smiles['L'], self.sel['L'])
        except ValueError as exc:
            self.preview.delete('all')
            self.preview.create_text(260, 230, text=str(exc), width=480)
            return
        colors = {hl[0]: SN_COLOR, **{i: SELECTED for i in hl[1:]}}
        png, _ = render(mol, (int(self.preview['width']), int(self.preview['height'])), colors, indices=False)
        self._show(self.preview, png, 'preview')
        ra = self.mols['R'].GetAtomWithIdx(self.sel['R']).GetSymbol()
        la = self.mols['L'].GetAtomWithIdx(self.sel['L']).GetSymbol()
        self.preview_info.config(text=f'Sn–{ra} (R, 1개) + Sn–{la} (L, 3개)\n'
                                      f'cluster 구조는 L 자리를 OH로 바꿔 만듭니다.')

    def click(self, k, event):
        if self.worker and self.worker.is_alive():
            return
        hits = [(abs(complex(x - event.x, y - event.y)), i) for i, (x, y) in enumerate(self.coords[k])]
        dist, idx = min(hits)
        if dist > PICK_RADIUS:
            return
        if idx not in self.cands[k]:
            a = self.mols[k].GetAtomWithIdx(idx)
            why = 'R기는 탄소만 Sn에 붙습니다.' if k == 'R' and a.GetSymbol() != 'C' else 'H나 음전하가 없어 Sn과 공유결합할 수 없습니다.'
            self.write(f'{k}기 {idx}번 {a.GetSymbol()}: {why}')
            return
        self.select(k, idx)

    def select(self, k, idx):
        self.sel[k] = idx
        self.draw_pick(k)
        self.draw_preview()

    # ---- generation
    def write(self, text):
        self.log.insert('end', text + '\n')
        self.log.see('end')

    def generate(self):
        if self.worker and self.worker.is_alive():
            return
        out = self.outdir.get().strip()
        if not out:
            self.write('출력 폴더를 입력하세요.')
            return
        self.button.state(['disabled'])
        self.write(f'생성 시작: R={self.smiles["R"]} ({self.sel["R"]}번), L={self.smiles["L"]} ({self.sel["L"]}번)')
        args = (self.smiles['R'], self.sel['R'], self.smiles['L'], self.sel['L'], out)
        self.worker = threading.Thread(target=self._run, args=args, daemon=True)
        self.worker.start()
        self.root.after(100, self.poll)

    def _run(self, *args):
        try:
            res = generate_all(*args, progress=lambda m: self.events.put(('log', m)))
            self.events.put(('done', res))
        except Exception as exc:  # report every failure in the log, keep the GUI alive
            self.events.put(('error', f'{exc}\n{traceback.format_exc(limit=3)}'))

    def poll(self):
        while True:
            try:
                kind, value = self.events.get_nowait()
            except queue.Empty:
                break
            if kind == 'log':
                self.write(value)
            elif kind == 'done':
                self.write(f'완료: {Path(value[0]["path"]).parent} 에 xyz 7개를 저장했습니다.')
                bad = [x['name'] for x in value if not x['ok']]
                if bad:
                    self.write(f'주의: {", ".join(bad)} 구조는 검사에서 경고가 나왔습니다. 위 로그의 내용을 확인하세요.')
                self.button.state(['!disabled'])
            else:
                self.write('오류: ' + value)
                self.button.state(['!disabled'])
        if self.worker and self.worker.is_alive():
            self.root.after(100, self.poll)


def main():
    print('TinOxo Maker — R기·L기 SMILES를 입력하세요.')
    r = ask_smiles('R기 SMILES (예: CCCC): ', 'R')
    l = ask_smiles('L기 SMILES, Sn에 붙는 원자부터 (예: OC(C)=O): ', 'L')
    try:
        import tkinter as tk
        root = tk.Tk()
    except Exception as exc:
        raise SystemExit(f'Tk 창을 열 수 없습니다 ({exc}). X11 forwarding과 DISPLAY 설정을 확인하세요.')
    App(root, r, l)
    root.mainloop()


if __name__ == '__main__':
    main()
