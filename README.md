# multbasis-lab — Cơ sở nhân tính của đại số 2 chiều trên trường hữu hạn

Lab census exact (thư viện chuẩn Python, không phụ thuộc ngoài) cho câu hỏi:
một đại số 2 chiều trên trường hữu hạn `F_q` có bao nhiêu **cơ sở nhân
tính** (cơ sở mà tích hai vectơ cơ sở bất kỳ là bội vô hướng của một vectơ
cơ sở), đếm modulo rescale/thứ tự — và con số đó liên hệ thế nào với tính
kết hợp, degeneration và khả năng nhúng vào đại số có cơ sở nhân tính?

Cảm hứng từ abstract arXiv:2612.38449 (Ivan Kaygorodov, Abror
Khudoyberdiyev, Ramziddin Yusupov, nộp 23/12/2026), phân loại đại số phức
2 chiều kèm cơ sở nhân tính thành 25 dòng bảng nhân (6 đại số đơn lẻ, 8 họ
một tham số, 11 họ hai tham số), khẳng định số cơ sở nhân tính modulo
rescale/thứ tự chỉ có thể là `0, 1, 2, 3, 4` hoặc vô hạn, cơ sở như vậy có
thể biến mất dưới degeneration, và mọi đại số đều nhúng được vào một đại số
có cơ sở nhân tính. Lab này **chỉ đọc abstract**: không tái lập phân loại
hay chứng minh của tác giả, và chuyển câu hỏi sang trường hữu hạn, nơi mọi
thứ đếm được bằng vét cạn exact. Mọi con số dưới đây do lab tự tính và tự
kiểm chứng (census quỹ đạo dưới `GL_2(F_q)`, backtracking cho embedding).

## Mô hình của lab

- Đại số = 8 hằng số cấu trúc trên `F_q` (trường nguyên tố và
  `GF(4), GF(8), GF(9), GF(25)` qua đa thức bất khả quy, bảng phép toán
  tiền tính). Cơ sở nhân tính modulo rescale/thứ tự = cặp hai đường thẳng
  (không gian con 1 chiều) phân biệt sao cho tích hai đại diện bất kỳ nằm
  trong một trong hai đường; tổng số cặp đường là `q(q+1)/2`.
- Lớp đẳng cấu bằng liệt kê quỹ đạo dưới `GL_2(F_q)` (census đầy đủ
  `q = 2, 3, 4, 5`, tức tới `5^8 = 390.625` bảng); cặp (đại số, cơ sở nhân
  tính) bằng quỹ đạo dưới nhóm monomial (rescale + hoán đổi), đúng nhóm
  đẳng cấu giữ nguyên cặp đường phân biệt, cho `q` tới 13.
- Degeneration: giới hạn nhóm con một tham số trọng số `(0, 1)` dọc mọi
  cặp đường có thứ tự. Embedding: backtracking tìm đại số môi trường
  3 chiều có cơ sở nhân tính chứa đại số cho trước (ảnh lấy modulo đối
  xứng monomial của cơ sở môi trường; không tìm thấy = chứng minh không
  tồn tại ở chiều 3).

## Phát hiện chính (benchmark 10 bảng, ~28 giây)

- **Census lớp đẳng cấu: 52, 162, 402, 877 lớp tại `q = 2, 3, 4, 5`**, phân
  bố số cơ sở nhân tính theo lớp lần lượt `{0:19, 1:17, 2:12, 3:4}`,
  `{0:88, 1:42, 2:15, 3:13, 4:1, 6:3}`, `{0:284, 1:81, 2:16, 3:2, 4:16,
  10:3}`, `{0:678, 1:139, 2:30, 3:7, 4:1, 5:19, 15:3}`. Tỉ lệ bảng có nhãn
  sở hữu ít nhất một cơ sở nhân tính sụp nhanh theo `q`: `0,6250 → 0,3708
  → 0,2516 → 0,1726` — trên trường hữu hạn, cơ sở nhân tính là ngoại lệ
  chứ không phải mặc định, và càng hiếm khi trường lớn.
- **Giá trị khả thi có khe lớn phía trên:** `q = 3` không có giá trị 5,
  `q = 4` không có 5–9, `q = 5` không có 6–14. Cực đại `q(q+1)/2` (mọi cơ
  sở đều nhân tính) tại `q >= 3` đạt bởi đúng **3 lớp**: đại số 0 và hai
  đại số chiếu `x*y = phi(x) y` cùng chuyển vị của nó; riêng `q = 2` có
  thêm lớp thứ tư `F_2 x F_2` vì chỉ có 3 cặp đường. Giá trị lớn thứ hai
  là 4 (`q = 3`, một lớp duy nhất `F_3 x F_3`; `q = 4`, 16 lớp) và 5
  (`q = 5`, 19 lớp) — đối chiếu phía phức, nơi abstract nói số cơ sở chỉ
  là `0..4` hoặc vô hạn: phía hữu hạn khe nằm giữa một cụm giá trị nhỏ và
  cực đại toàn phần.
- **Kết hợp bị khóa cứng: đúng 8 lớp kết hợp và đúng 3 lớp có đơn vị tại
  mọi `q = 2..5`**, và mọi đại số có đơn vị trong census đều kết hợp và
  giao hoán (đúng như lập luận cơ sở `{1, x}` gợi ý). Nhưng số cơ sở nhân
  tính của lớp kết hợp phụ thuộc chẵn lẻ của `q`: `q` chẵn cho
  `{0, 2, 3}`/`{0, 3, 4, 10}`, `q` lẻ cho `{1, 3, 4, 6}`/`{1, 4, 5, 15}`.
  Nguyên nhân là trường bậc hai: **`GF(q^2)` xét như đại số trên `F_q` có
  đúng 1 cơ sở nhân tính khi `q` lẻ và 0 khi `q` chẵn** (kiểm chứng
  `q = 2..13`; `q` lẻ dùng cơ sở `{1, w}`, `w^2` là phần tử không chính
  phương). Đây là điểm khác biệt thật so với phía phức, nơi không có mở
  rộng trường bậc hai.
- **Cặp (đại số, cơ sở nhân tính): 45, 105, 158, 271, 518, 597, 843, 1249,
  1736 loại đẳng cấu tại `q = 2, 3, 4, 5, 7, 8, 9, 11, 13`**, nhưng số
  *pattern* đường đích của 4 tích (0 / bội của `e_0` / bội của `e_1`,
  modulo hoán đổi) luôn đúng **45** — toàn bộ tăng trưởng nằm ở hệ số.
  Số loại không phải đa thức bậc hai theo `q`: fit bậc hai qua `q = 3, 5, 7`
  (hệ số `81/8, 2, 63/8`) dự đoán thừa 6 tại `q = 11` và thừa 9 tại
  `q = 13`, dấu hiệu hiệu ứng tựa đa thức theo `gcd(q-1, k)` từ tác động
  rescale lên hệ số. Pattern đông nhất tại `q = 13` là `(1,2,2,1)` với
  `288 = 2(q-1)^2` loại; loại theo số tích khác 0 là `1, 4, 51, 360, 1320`
  (hai mốc đầu không đổi theo `q`).
- **Degeneration một tham số không bao giờ giết sạch cơ sở nhân tính:**
  trên mọi lớp và mọi cặp đường có thứ tự tại `q = 2, 3, 5`, số cơ sở sau
  giới hạn không bao giờ về 0 (giới hạn luôn có cặp đường trọng số là cơ
  sở nhân tính, dạng đặc biệt `f0^2 = a f0, f0 f1 = b f1, f1 f0 = g f1,
  f1^2 = 0`), nhưng **có thể tụt** — 6/164, 21/702, 220/5585 chuyển đổi
  tụt (vd `4 -> 1`), trong khi đa số tăng vọt (112, 507, 4400). Họ giới hạn
  `(a, b, g)` tự nó có phân bố số cơ sở rất thưa: `q = 11` chỉ nhận
  `{1: 1070, 6: 20, 11: 220, 66: 21}` trên 1331 bộ; số bộ đạt cực đại luôn
  `2q - 1`, số bộ đạt đúng `q` cơ sở là `2q(q-1)` khi `q` lẻ (nhưng 27
  thay vì 24 tại `q = 4`).
- **Nhúng tối thiểu: chiều môi trường nhỏ nhất là 2 nếu đã có cơ sở nhân
  tính, và đúng 3 nếu không** — tại `q = 2` cả 19/19 lớp không cơ sở và
  tại `q = 3` cả 88/88 lớp như vậy đều nhúng được vào đại số 3 chiều có
  cơ sở nhân tính (backtracking exact kèm chứng nhân), nên không lớp nào
  trong census cần chiều 4.
- **Tinh chỉnh tự định nghĩa của lab** (abstract nhắc cơ sở strictly/almost
  strictly nhưng không định nghĩa, lab không nhận hai khái niệm sau là của
  tác giả): cơ sở mà cả 4 tích khác 0 hiếm hơn nhiều (lớp có ít nhất một
  cơ sở như vậy: 10/52, 37/162, 122/877 tại `q = 2, 3, 5`); cơ sở chuẩn hoá
  được mọi hệ số khác 0 thành 1 bằng rescale còn hiếm hơn và gần như không
  tăng theo `q` (33/162 lớp tại `q = 3`, 32/877 tại `q = 5`; tại `q = 2`
  nó trùng khái niệm gốc).

## Chạy

```bash
python3 -m unittest discover -s tests   # 20 test
python3 -m benchmarks.bench             # 10 bảng, ~28 giây
```

## Giới hạn và hướng tiếp

- Census lớp đẳng cấu dừng ở `q = 5` (`q = 7` có `7^8` bảng, cần canonical
  augmentation thay vì quỹ đạo); cặp (đại số, cơ sở) tới `q = 13`, chưa
  suy ra công thức tựa đa thức đầy đủ theo `q mod` các số nhỏ.
- Degeneration chỉ xét nhóm con một tham số trọng số `(0, 1)` trên trường
  hữu hạn; chưa đối chiếu định nghĩa degeneration và strictly/almost
  strictly multiplicative basis trong toàn văn.
- Embedding chứng minh ở chiều 3 cho `q = 2, 3`; `q = 4, 5` (284 và 678 lớp
  không cơ sở) cần backtracking nhanh hơn hoặc construction tường minh.
- Chưa xét đại số chiều 3 trên `F_2` (census `2^27` bảng quá lớn cho quỹ
  đạo trực tiếp) và arity khác 2 mà abstract nhắc tới.

## English summary

Exact finite-field analogue of multiplicative bases for 2-dimensional
algebras: isomorphism-class census over `F_q` for `q = 2..5` (52, 162, 402,
877 classes), distribution of multiplicative-basis counts (feasible values
have a large gap below the maximum `q(q+1)/2`, attained by exactly three
classes for `q >= 3`), exactly 8 associative and 3 unital classes at every
`q` tested, `GF(q^2)` over `F_q` having 1 multiplicative basis for odd `q`
and 0 for even `q`, (algebra, basis) pair types for `q` up to 13 (always 45
target-line patterns; type count is not quadratic in `q`), one-parameter
degeneration limits that never drop the count to 0 but can drop it, and a
proof by exact backtracking that every basis-less class over `F_2` and
`F_3` embeds into a 3-dimensional algebra with a multiplicative basis.
Standard library only; 20 tests, 10 benchmark tables (~28 s).
