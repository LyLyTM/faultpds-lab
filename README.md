# faultpds-lab

Mô hình exact quy mô nhỏ (thư viện chuẩn thuần, bitmask và `Fraction`)
của **tập thống trị lũy thừa chịu lỗi (fault-tolerant power dominating
set)**: đặt PMU (phasor measurement unit) trên các đỉnh của đồ thị
lưới điện; đỉnh trong lân cận đóng của tập PMU được giám sát ngay, và
một đỉnh đã giám sát có đúng một đỉnh kề chưa giám sát sẽ ép đỉnh kề
đó thành được giám sát. Một tập là **k-FPDS** nếu sau khi bất kỳ ≤ k
PMU của nó hỏng, phần còn lại vẫn giám sát được toàn đồ thị.

Cảm hứng từ abstract arXiv:2612.39908 — *Structural characterizations
and algorithmic results for the fault-tolerant power dominating set
problem* (José Digrazia, Mauro Lucci, Paola Tolomei, nộp 23/12/2026):
k-FPDS là đúng các tập chứa ít nhất k+1 đỉnh trong lân cận của mọi
zero-forcing fort; khả thi được đặc trưng cho k ≤ 3; bài toán W[2]-hard
theo kích thước nghiệm, NP-complete ngay trên split graph, đa thức
trên clique-width bị chặn; giá trị tối ưu của phép join được xác định
cho k ∈ {0,1}; và có thuật toán tuyến tính cho k ∈ {0,1} trên đồ thị
P4-sparse. Lab này **chỉ đọc abstract**, không tái lập chứng minh hay
thuật toán gốc. Cơ chế được hình thức hoá exact ở quy mô nhỏ và kiểm
chứng trên census exhaustive, các họ đồ thị, split graph, join và đồ
thị ngẫu nhiên có seed.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test, ~21 giây
python3 benchmarks/benchmark.py         # 10 bảng exact, ~93 giây
```

## Phát hiện chính (mô hình tự đặt, exact)

- **Đặc trưng fort khớp tuyệt đối với định nghĩa hỏng PMU**: điều kiện
  "mọi lân cận fort N[F] chứa ≥ k+1 đỉnh của S" tương đương "S vẫn là
  PDS sau mọi lần hỏng ≤ k PMU" trên toàn bộ census đồ thị có nhãn
  n ≤ 6, mọi tập S, k = 0, 1, 2 — 6.393.054 kiểm tra, 0 lệch. Một lá
  đơn lẻ của sao **không** phải fort (tâm có đúng một kề trong nó);
  fort tối thiểu của sao là hai lá, N[F] = {tâm, lá₁, lá₂}.
- **Khả thi bị chặn bởi fort nhỏ nhất**: k-FPDS tồn tại khi và chỉ khi
  mọi |N[F]| ≥ k+1 (tập toàn đỉnh là ứng viên bền nhất). Census n=6:
  k=1 khả thi 27.449/32.768 đồ thị (83,8%), k=2: 26.864, k=3: 23.068.
  Đỉnh cô lập giết mọi k ≥ 1; sao K1,7 chỉ chịu được k ≤ 2.
- **Giá của một lỗi không bị chặn**: γ¹ − γ⁰ ≥ 1 luôn (bỏ một PMU khỏi
  nghiệm tối ưu k-FPDS được (k−1)-FPDS), nhưng sao K1,n−1 có γ⁰ = 1,
  γ¹ = n−1, γ² = n — tỉ lệ γ¹/γ⁰ = n−1 lớn tuỳ ý. Census n=6: chênh
  lệch 1/2/3/4 lần lượt ở 23.068/4.120/255/6 đồ thị, 6 đồ thị cực trị
  đúng là 6 sao có nhãn. Bước nhảy γ²−γ¹ tối đa 3 (30 đồ thị),
  γ³−γ² tối đa 2.
- **Nhiều họ "mọi tập k+1 đỉnh đều được"**: đường, chu trình, đồ thị
  đầy đủ và bánh xe có đúng một lân cận fort phân biệt (toàn bộ V) nên
  γᵏ = k+1 và số nghiệm tối ưu là C(n, k+1). Lưới 3×3 cũng γᵏ = k+1
  nhưng chỉ 4/6/4/1 nghiệm tối ưu. Ngược lại K3,5 có γ = (2,3,4,7),
  K4,4 có (2,4,5,6), Petersen (2,3,4,6) với 210 nghiệm tối ưu ở k=3,
  khối Q4 (2,4,6,7).
- **Join gần như luôn rẻ**: census cặp toán hạng 3+3 và 3+4, γ⁰(join)
  = 1 trừ 1/64 và 10/512 trường hợp; điều kiện chính xác là tồn tại
  đỉnh có ≤ 1 đỉnh không kề trong toán hạng của chính nó (khớp
  576/576). γ¹(join) = 2 ở 561/576 cặp, còn lại bằng 3 — kể cả khi
  từng toán hạng riêng lẻ không khả thi với k=1.
- **Greedy tối ưu ở census nhỏ, gãy khi lớn hơn**: greedy theo độ phủ
  closure (k=0) và greedy multicover trên ràng buộc fort (k=1) đều
  tối ưu trên mọi đồ thị n=6 khả thi — kể cả khi tie-breaking bất lợi
  nhất có thể. Nhưng trên đồ thị ngẫu nhiên có seed, greedy k=1 thua
  tối ưu ở 1/138 (n=10), 5/104 (n=14), 6/62 (n=16) trường hợp khả thi,
  tỉ lệ xấu nhất 4/3.
- **Thêm một PMU thường là đủ, nhưng chọn sai chỗ thì không**: trong
  27.449 đồ thị n=6 khả thi k=1, có 23.068 đồ thị mà một tập cỡ γ⁰+1
  nào đó là 1-FPDS; 4.381 đồ thị không tập cỡ γ⁰+1 nào chịu được một
  lỗi; và chỉ 3.878 đồ thị mà **mọi** tập cỡ γ⁰+1 đều chịu được.
- **Split graph**: 9.280 đồ thị split n=7, bộ γ phổ biến nhất
  (1,2,3,4) ở 3.668 đồ thị, tiếp theo (2,−,−,−) ở 2.200 đồ thị (đỉnh
  độc lập cô lập giết khả thi); greedy k=1 vẫn tối ưu 6.363/6.363
  trường hợp khả thi ở quy mô này, dù bài toán NP-complete trên lớp
  này theo abstract.
- **So với domination và zero forcing** (census n=6): số domination
  trừ γ⁰ bằng 0/1/2 ở 8.471/23.817/480 đồ thị; số zero-forcing trừ γ⁰
  lên tới 4. Đồ thị P4-free (5.504 đồ thị) có bộ γ phổ biến nhất
  (1,2,3,4) nhưng cũng 1.416 đồ thị (2,−,−,−).
- **Solver exact và cây**: branch-and-bound rẽ nhánh trên ràng buộc
  fort bị vi phạm khớp brute-force trên đồ thị ngẫu nhiên n ≤ 10;
  số node trung bình tăng 171,75 (n=12) → 283,4 (n=14) → 398,9
  (n=16), cực đại 22.858 node. Cây ngẫu nhiên n=16 điển hình có
  (γ⁰,γ¹,γ²) = (3,7,10) hoặc (3,6,9): mỗi mức chịu lỗi tốn thêm
  khoảng γ⁰ PMU nữa.

## Cấu trúc

- `faultpds/model.py` — đồ thị bitmask, closure giám sát, fort và
  lân cận fort, điều kiện fort, γᵏ brute-force và branch-and-bound,
  greedy closure/multicover/worst-tie, census, split graph, join,
  cây/đồ thị ngẫu nhiên có seed.
- `tests/test_model.py` — 21 test: lan truyền, tương đương fort n ≤ 5,
  γ các họ, sao, join, greedy, census, split graph.
- `benchmarks/benchmark.py` — 10 bảng exact in ra mọi số liệu trên.

## English summary

Exact small-scale lab (pure standard library, bitmasks and `Fraction`)
for fault-tolerant power domination, inspired by the abstract of
arXiv:2612.39908. The fort-neighbourhood characterisation (at least
k+1 vertices of every fort neighbourhood) matches brute-force PMU
failure removal on all 6,393,054 (graph, set, k) checks for n ≤ 6.
Feasibility is governed by the smallest fort neighbourhood; the price
of one fault is unbounded (a star needs 1 PMU, but n−1 to survive one
failure); paths, cycles, complete graphs and wheels admit any k+1
vertices; joins are almost always cheap (γ¹ = 2 in 561/576 census
pairs); greedy is optimal on the whole n=6 census even under worst
tie-breaking, yet fails on larger seeded random graphs (worst ratio
4/3); and split graphs, near-optimal robustness, domination /
zero-forcing gaps, solver effort and random trees are tabulated
exactly.

## License

MIT
