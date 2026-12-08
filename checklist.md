# tinoxomaker checklist

## Plan
R기·L기 SMILES를 입력받아 단량체 complex, Sn3·Sn6·Sn12의 complex·cluster 총 7개 구조를 만든다.
L은 Sn에 직접 붙는 원자부터 입력하며(O 자동 추가 없음), R·L 모두 GUI에서 결합 원자를 클릭해 고른다.
코어 좌표와 자리 정의는 Tin Oxo Studio 5.2 템플릿(제작자 허락)을 사용한다.
UFF로 기본 정리를 한 뒤 xyz(주석에 전하·다중도)로 저장한다.

## Tasks
- [x] 참고 코드 구조 확인 (Sn3·Sn6·Sn12 템플릿, 자리 정의, 부착·UFF 코드)
- [x] 코어 데이터 모듈 `tinoxo_cores.py`
- [x] 조각 생성 (결합 원자 선택, H 제거/음전하 중화, ETKDG + MMFF/UFF 배좌)
- [x] 자리 배치 (방향 정렬 + 회전 탐색 + 겹침 점수, 1회 재배치)
- [x] 전체 구조 UFF 최적화 (코어·Sn 결합 원자 고정, 단량체는 전체)
- [x] xyz 출력 (전하·다중도·조성)
- [x] Sn3을 [(RSn)3O3L3] / [(RSn)3O3(OH)3]로 정정 (L 3개, Sn 4배위)
- [x] GUI: input()으로 SMILES 입력, 2D 그림 클릭 선택, 단량체 미리보기, 생성 버튼
- [x] pytest: 7개 구조의 원자 수·전하·다중도·배위수·결합 길이·최소 비결합 거리 (22 passed)
- [x] xvfb에서 GUI 실행·스크린샷 확인

## 다음 후보 (요청 시)
- [ ] 배위(dative) L, 이좌 L(킬레이트·가교) 지원
- [ ] 여러 R/L 조합 CSV 일괄 처리, gjf·extxyz 출력
