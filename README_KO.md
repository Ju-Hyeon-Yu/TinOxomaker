# TinOxo Maker

R기·L기 SMILES를 입력하면 Sn 옥소 구조 7개를 xyz로 만듭니다.

| 번호 | 구조 | 조성 | 전하 |
|---|---|---|---|
| 1 | 단량체 complex | RSnL₃ | 0 |
| 2, 3 | Sn3 complex / cluster | (RSn)₃O₃L₃ / (RSn)₃O₃(OH)₃ | 0 |
| 4, 5 | Sn6 complex / cluster | (RSn)₆O₆L₆ / (RSn)₆O₆(OH)₆ | 0 |
| 6, 7 | Sn12 complex / cluster | [(RSn)₁₂O₁₄L₆]²⁺ / [(RSn)₁₂O₁₄(OH)₆]²⁺ | +2 |

cluster는 complex의 L 자리를 OH로 바꾼 구조입니다. 전하는 Sn(IV)이고 R·L이 모두 음이온(X형)이라는 가정으로 계산합니다.
L 안에 다른 형식전하(예: 암모늄)가 있으면 그만큼 더합니다.

## 설치

Tk가 들어 있는 Python이 필요합니다.

```bash
conda create -n tinoxo -c conda-forge python=3.12 'tk>=8.6' rdkit numpy pillow
conda activate tinoxo
```

## 사용법

```bash
python tinoxomaker.py
```

1. 터미널에서 R기 SMILES와 L기 SMILES를 차례로 입력합니다. L에는 O를 자동으로 붙이지 않습니다. Sn에 붙는 원자부터 직접 입력하세요(예: 아세테이트는 `OC(C)=O`, 메톡사이드는 `OC`).
2. GUI 왼쪽 그림에서 Sn에 붙을 원자를 클릭합니다. 초록색은 선택 가능한 원자, 빨간색은 현재 선택입니다. 기본 선택은 SMILES의 첫 원자입니다.
3. 오른쪽에 선택한 대로 만든 단량체 RSnL₃의 2D 그림이 바로 갱신됩니다.
4. 출력 폴더를 확인하고 **구조 생성 (7개)**를 누르면 xyz 7개를 저장합니다.

선택 가능한 원자 조건은 다음과 같습니다.
- R기는 탄소만 고를 수 있습니다(Sn–C).
- H가 있는 원자는 H 1개를 떼고 Sn과 결합합니다.
- 음전하 원자(예: `[O-]`)는 전하를 중화하고 Sn과 결합합니다.
- H도 음전하도 없는 원자(카보닐 O 등)는 고를 수 없습니다. 배위(dative) 결합은 아직 지원하지 않습니다.

## 출력

`1_monomer_complex.xyz` … `7_Sn12_cluster.xyz`. 둘째 줄에 `charge`, `mult`, 조성, 입력 SMILES와 결합 원자 번호, UFF 결과를 적습니다.

## 구조를 만드는 방식

- 코어 좌표와 자리 정의는 Tin Oxo Studio 5.2 템플릿(제작자 허락)에서 가져왔습니다.
  - Sn3은 Sn₃O(OH)₃ 결정구조 유래 좌표에서 μ3-O와 OH의 H를 뺀 Sn₃O₃ 고리입니다(참고 코드 `template(3)`과 같음). Sn마다 L 1개를 붙여 4배위로 만들고, L은 나머지 세 결합(고리 O 2개, R)의 사면체 반대 방향에 둡니다.
  - Sn6은 drum형 Sn₆O₆ 결정구조입니다. 원래 카복실레이트 가교 자리에서 Sn마다 donor 자리 하나씩을 단좌 L 자리로 씁니다.
  - Sn12는 [(BuSn)₁₂O₁₄(OH)₆]²⁺ DFT 좌표(CC BY 4.0)입니다. μ2-OH 6개를 지우고 L의 결합 원자를 그 O 자리에 두어 Sn 두 개를 가교시킵니다.
- 리간드는 RDKit ETKDGv3로 배좌를 만들고 MMFF94(안 되면 UFF)로 정리합니다. 그다음 배좌·방향·회전을 바꿔 가며 겹침이 가장 적은 배치를 고릅니다. 템플릿 방향에서 20°까지 기울일 수 있습니다.
- 마지막으로 전체 구조에 UFF를 적용합니다. RDKit UFF의 Sn은 4배위 Sn3 원자형뿐이어서, 클러스터에서는 코어 원자와 Sn에 붙은 원자를 고정하고 나머지 리간드 원자만 움직입니다. 단량체는 전체 원자를 최적화합니다.
- Sn–X 결합 길이는 공유반경 합입니다(Sn–C 2.15 Å, Sn–O 2.05 Å). 초기 구조용이므로 MLIP/DFT 최적화를 거쳐 쓰세요.

## 테스트

```bash
python -m pytest -q tests            # GUI 테스트는 DISPLAY가 있을 때만 실행
xvfb-run -a python -m pytest -q tests
```
