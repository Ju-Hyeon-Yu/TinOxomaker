# 콘솔 SMILES 입력 검증과 Tk GUI 클릭 선택·생성 흐름을 검사하는 테스트 (GUI는 DISPLAY 필요)
import builtins
import os
import sys
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tinoxomaker  # noqa: E402


def test_ask_smiles_retries_until_valid(monkeypatch, capsys):
    answers = iter(['C(', 'CCO.C', 'O', 'CCCC'])   # bad syntax, two fragments, R without carbon, valid
    monkeypatch.setattr(builtins, 'input', lambda prompt='': next(answers))
    assert tinoxomaker.ask_smiles('R: ', 'R') == 'CCCC'
    assert capsys.readouterr().out.count('오류') == 3


@pytest.mark.skipif(not os.environ.get('DISPLAY'), reason='needs an X display (run under xvfb-run)')
def test_gui_click_and_generate(tmp_path):
    import tkinter as tk
    root = tk.Tk()
    try:
        app = tinoxomaker.App(root, 'CCCC', 'OC(C)=O', outdir=str(tmp_path))
        root.update()
        assert app.sel == {'R': 0, 'L': 0}
        x, y = app.coords['R'][1]
        app.canvas['R'].event_generate('<Button-1>', x=int(x), y=int(y))
        x, y = app.coords['L'][3]                       # carbonyl O: not allowed, selection stays
        app.canvas['L'].event_generate('<Button-1>', x=int(x), y=int(y))
        root.update()
        assert app.sel == {'R': 1, 'L': 0}
        app.generate()
        t0 = time.time()
        while app.worker.is_alive() and time.time() - t0 < 180:
            root.update()
            time.sleep(.05)
        root.update()
        app.poll()
        assert len(list(tmp_path.glob('*.xyz'))) == 7
        assert '완료' in app.log.get('1.0', 'end')
    finally:
        root.destroy()
