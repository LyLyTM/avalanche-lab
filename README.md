# avalanche-lab

Census chính xác (exact rational arithmetic) về **chỉ số quan trọng động lực
học của nút trong avalanche mạng** (cascade kích thích) và quan hệ của nó với
các **centrality tĩnh**, trên **toàn bộ 1024 đồ thị vô hướng 5 nút**.

Lấy cảm hứng từ arXiv:2612.39356 — *Dynamical Indicators of Node Importance
for Network Avalanches and Their Relation to Centrality Measures* (Mantica,
Sana, Alberti Archetti, nộp 23/12/2026). Chỉ abstract được đọc: tác giả dùng
chỉ số động lực học cho avalanche, tương quan với centrality tĩnh tính trước
được, và thấy "phong cảnh tương quan" biến thiên mạnh theo lớp mạng và chế độ
động lực học. Mô hình cascade, mạng và mọi con số dưới đây là hình thức hoá
riêng của lab này, **không** tái lập mô hình/số đo của bài báo.

## Mô hình

- Đồ thị: mọi đồ thị vô hướng n=5 (2^10 = 1024), hạt giống từng nút.
- Cascade đồng bộ theo ngưỡng: tuyệt đối `abs T` (≥ T hàng xóm đang cháy)
  và phân số `frac f` (tỉ lệ hàng xóm đang cháy ≥ f), f ∈ {1/3, 1/2, 2/3}.
- Chỉ số động lực học: kích thước avalanche từ nút, thời lượng, tham gia
  (participation), và — cho ngưỡng tuyệt đối — tầm quan trọng theo cặp hạt
  giống.
- Centrality tĩnh exact: degree, closeness (Wasserman–Faust), betweenness
  (Brandes), walk/Katz cắt ngắn, PageRank (giải tuyến tính hữu tỉ, damping
  17/20), core number.
- Spearman báo cáo dạng (dấu, ρ²) exact vì ρ thường vô tỉ.

## Phát hiện chính

- **Ngưỡng tuyệt đối ≥ 2 làm chỉ số một-hạt-giống suy biến hoàn toàn**: một
  hạt giống cho mỗi hàng xóm tối đa 1 hàng xóm đang cháy nên avalanche luôn
  kích thước 1 (5120/5120). Cặp hạt giống mới mở khoá: phân phối kích thước
  cặp {2: 4320, 3: 1920, 4: 1800, 5: 2200}/10240, siêu cộng (superadditive)
  5920/10240 ≈ 57,8% — trong khi abs1 siêu cộng đúng 0.
- **Kích thước trung bình theo chế độ**: abs1 565/128 ≈ 4,41 (cháy trọn
  3640/5120 ≈ 71,1%), frac1/3 1081/256 ≈ 4,22, frac1/2 751/256 ≈ 2,93,
  frac2/3 5/4. Ở frac2/3 chỉ đúng 5/5120 avalanche cháy trọn — tâm của 5 sao
  K1,4 có nhãn.
- **Proxy centrality tốt nhất đổi theo chế độ**: core number thắng ở ngưỡng
  thấp (ρ² trung bình 97/106 ở abs1, 17/18 ở frac1/3, hoàn hảo 345/1024 đồ
  thị) nhưng sụp ở frac2/3 (ρ² ≈ 0,229, âm ở 70 đồ thị); betweenness tệ nhất
  ở abs1 (ρ² = 9/49) lại tốt nhất ở frac2/3 (hoàn hảo 345, ρ² ≈ 0,710).
  Degree gần như không bao giờ âm (chỉ 10 đồ thị ở frac2/3); PageRank âm ở
  đúng 30 đồ thị ngay cả ở abs1/frac1/3/frac1/2.
- **Tương quan thường không xác định**: ở abs1, degree–avalanche không xác
  định ở 729/1024 đồ thị (kích thước hằng theo nút); frac1/2 là chế độ
  "đọc được" nhất, chỉ 119/1024 không xác định.
- **Top-1**: nút degree cao nhất luôn nằm trong tập khởi phát tốt nhất ở
  abs1/frac1/3/frac1/2 (1024/1024 giao nhau) nhưng tập top bằng nhau chỉ
  79/1024 ở abs1; core number bằng nhau 669/1024 ở frac1/3; ở frac2/3
  PageRank bằng nhau nhiều nhất (654) còn walks giao nhau chỉ 834/1024.
- **Tầm quan trọng theo cặp đảo dấu**: ở abs2, betweenness tương quan **âm**
  với tầm quan trọng cặp ở 550 đồ thị so với dương 285; degree âm 290/720 đồ
  thị xác định. Nút "trung tâm" theo đường ngắn nhất thường là nút khởi phát
  cặp tệ.
- **Nghịch lý tiêm chủng (immunisation)**: gỡ nút khởi phát tốt nhất để lại
  avalanche lớn nhất trung bình 4411/1024 ≈ 4,31 ở abs1 — tệ hơn gỡ hub
  degree (1913/512 ≈ 3,74, tối ưu ở 944/1024 đồ thị; oracle 1873/512) và
  gần như gỡ ngẫu nhiên (2215/512 ≈ 4,33). Ở frac2/3 thứ tự đảo ngược: gỡ
  nút động lực học 1165/512 ≈ 2,28 thắng degree 337/128 ≈ 2,63 (oracle
  783/512 ≈ 1,53). "Nút quan trọng để khởi phát" ≠ "nút quan trọng để chặn".
- **Mạng nguyên mẫu**: sao K1,4 ở mọi frac: tâm cháy 5, lá cháy 1; đồ thị đầy
  đủ K5 ở frac1/3 cháy đúng 1 từ mọi nút (1/4 < 1/3 — mật độ giết cascade
  phân số) trong khi path/cycle cháy trọn; fork ở frac1/2: hub 5, lá 1.
- **Tham gia không đơn điệu theo degree**: frac1/2 nút degree 2 được tuyển
  43/64 ≈ 0,672 nhưng degree 3 chỉ 35/128 ≈ 0,273, degree 4 là 19/64; ở
  frac2/3 chỉ lá (degree 1) từng được tuyển (1/4), degree ≥ 2 đúng 0.
- **Cường độ liên kết**: cycle5 trọng số {1,2,3} (243 gán): strength tương
  quan âm với avalanche ở 5 gán khi ngưỡng T=2, không bao giờ âm ở T=3;
  T=4 chết hẳn (trọng số cạnh tối đa 3). Dấu tương quan degree lật giữa
  frac1/2 và frac2/3 ở 70/650 đồ thị cùng xác định.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 15 test
python3 benchmarks/run_benchmarks.py       # 11 bảng census, ~8 giây
```

Thư viện chuẩn thuần Python, không phụ thuộc ngoài.

## English summary

Exact census of dynamical node-importance indicators for network avalanches
versus static centralities over all 1024 undirected graphs on 5 nodes,
motivated by arXiv:2612.39356 (abstract only; model and numbers are our own).
Absolute thresholds ≥ 2 make single-seed avalanches degenerate (always size
1); seed pairs unlock them and flip the correlation landscape — betweenness
is negatively correlated with pair importance on 550 graphs vs 285 positive.
The best static proxy rotates by regime (core number at low thresholds,
betweenness at frac2/3), PageRank is negative on 30 graphs even at threshold
1, and removing the best initiator is worse than removing the degree hub at
low thresholds but better at frac2/3: importance for starting an avalanche
is not importance for stopping one.

## Giấy phép

MIT — xem `LICENSE`.
