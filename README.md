# TinOxo Maker

R기·L기 SMILES를 입력하면 Sn 옥소 complex/cluster 초기 구조 7개를 xyz로 만드는 도구입니다.
단량체 complex 1개와 Sn3·Sn6·Sn12의 complex·cluster 각 1개씩을 만듭니다.
자세한 구조 정의와 생성 방식은 [README_KO.md](README_KO.md)에 있습니다.

## 다운로드

git으로 이 브랜치만 받습니다.

```bash
git clone -b tinoxomaker --single-branch https://github.com/Ju-Hyeon-Yu/TinOxomaker.git
cd TinOxomaker
```

git 없이 ZIP으로 받을 수도 있습니다.

```bash
wget https://github.com/Ju-Hyeon-Yu/TinOxomaker/archive/refs/heads/tinoxomaker.zip
unzip tinoxomaker.zip && cd TinOxomaker-tinoxomaker
```

브라우저에서는 저장소 페이지에서 브랜치를 `tinoxomaker`로 바꾼 뒤 **Code → Download ZIP**을 누릅니다.

## 설치

Tk가 들어 있는 Python 3.10 이상이 필요합니다.

```bash
conda create -n tinoxo -c conda-forge python=3.12 'tk>=8.6' rdkit numpy pillow
conda activate tinoxo
```

## 실행

```bash
python tinoxomaker.py
```

1. 터미널에 R기 SMILES와 L기 SMILES를 입력합니다. L은 Sn에 붙는 원자부터 입력합니다(예: 아세테이트 `OC(C)=O`).
2. GUI에서 Sn에 붙을 원자를 클릭합니다. 오른쪽에 단량체 RSnL₃ 그림이 나타납니다.
3. **구조 생성 (7개)**를 누르면 출력 폴더에 xyz 7개가 저장됩니다.

서버에서 실행할 때는 MobaXterm 등으로 X11 forwarding을 켜야 GUI 창이 뜹니다.

## 출력

| 파일 | 조성 | 전하 |
|---|---|---|
| `1_monomer_complex.xyz` | RSnL₃ | 0 |
| `2_Sn3_complex.xyz` / `3_Sn3_cluster.xyz` | (RSn)₃O₃L₃ / L→OH | 0 |
| `4_Sn6_complex.xyz` / `5_Sn6_cluster.xyz` | (RSn)₆O₆L₆ / L→OH | 0 |
| `6_Sn12_complex.xyz` / `7_Sn12_cluster.xyz` | [(RSn)₁₂O₁₄L₆]²⁺ / L→OH | +2 |

xyz 둘째 줄에 전하·다중도·조성·입력 SMILES와 구조 검사 결과(리간드 결합 변형, 원자 겹침)를 적습니다. UFF로 간단히 정리한 초기 구조이므로 MLIP/DFT로 다시 최적화해서 쓰세요.

## 참고

코어 좌표와 결합 자리 정의는 [Tin Oxo Studio](https://github.com/jinstone2001-stack/Ligand-)의 템플릿을 제작자 허락을 받아 사용했습니다.
