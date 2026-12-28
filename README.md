# siblingising-lab

Ising **mọi cặp anh em** trên cây Cayley có gốc, exact: anh em phản
sắt từ đẩy ngưỡng trật tự đi bao xa, và vì sao hệ số tiệm cận phụ
thuộc chẵn-lẻ của bậc rẽ nhánh `k`?

## Nguồn cảm hứng và giới hạn

Paper: Farrukh Mukhamedov, Chin Hee Pah, *Boundary Laws and Phase
Transitions for an All-Sibling-Pair Ising Model on Rooted Cayley
Trees: Exact Low-Order Coexistence, Periodic States, and Field Folds*
(arXiv:2612.38826, nộp 23/12/2026, https://arxiv.org/abs/2612.38826).
Chỉ đọc abstract. Theo abstract: spin nhị phân trên cây Cayley rẽ
nhánh `k >= 2`, tương tác cha-con, mọi cặp anh em, và ternary
cha-anh-anh; luật biên nhị thức đóng; đo Gibbs hằng và chu kỳ 2 thế
hệ; đường tới hạn địa phương duy nhất `a_c(b) > 1` với dải ổn định
đồng nhất đầy đủ, luật scaling frustation mạnh phụ thuộc chẵn-lẻ
`a_c(b) ~ gamma_k/b` khi `b -> 0`; ít nhất 3 điểm cố định hằng khi
`a > a_c(b)`, ít nhất một quỹ đạo chu kỳ 2 nguyên thủy khi
`a < a_c(b)^{-1}`; phân loại toàn cục exact cho `k=2,3`; số mũ tới
hạn `1/2, 1, 3`; phương trình fold trường khác 0 exact.

Lab này **không tái lập** chứng minh của paper. Nó tự hình thức hoá
một phiên bản exact độc lập:

- Trọng số Boltzmann theo thừa số hữu tỉ dương:
  `w = a^{sum cha-con} b^{sum cặp anh em} c^{sum cha-anh-anh}
  t^{sum spin}` với `a=e^{J1}, b=e^{J}, c=e^{J3}, t=e^{h}`.
- Luật biên một bước dạng nhị thức: `u = Z_+(cây con)/Z_-(cây con)`,
  `f(u) = Z_+(u)/Z_-(u)` với tổng theo số con `+` là `m`, số mũ cặp
  anh em `e(m) = C(m,2)+C(k-m,2)-m(k-m)`.
- DP exact từ lá lên (Fraction) đối chiếu census brute-force mọi cấu
  hình; trạng thái nền census với coupling nguyên; quét nghiệm float
  chỉ cho `a_c(b)`, điểm cố định và fold (ghi rõ là float).

## Phát hiện chính (benchmark 10 bảng, ~39 giây; 21 test)

- **DP khớp census tuyệt đối, và tương quan anh em đổi dấu ngược
  coupling.** Bốn ca `k=2,3` DP = brute-force exact cả `Z` lẫn từ
  hoá. Ca `a=2, b=1/2` (anh em phản sắt từ yếu): tương quan cha-con
  `+0,3061`, anh em `-0,3061` — bằng nhau tuyệt đối, ngược dấu. Ca
  ternary `k=3, c=2`: từ hoá gốc `-0,7591` dù không trường ngoài —
  ternary tự phá đối xứng lật spin khi `k` lẻ.
- **Dải ổn định là hệ quả của một đẳng thức exact.** `f'(1)` tại
  `1/a` bằng đúng `-f'(1)` tại `a` (kiểm chứng `a=2,3,5`, `b=1/2`:
  `30/49, 80/77, 624/413` và số đối), nên `u=1` ổn định đúng trên
  dải `(1/a_c, a_c)`, mất ổn định đồng nhất phía trên, mất ổn định
  chu kỳ-2 phía dưới — khớp cấu trúc abstract. Cổ điển `b=1`:
  `f'(1) = k(a^2-1)/(a^2+1)`, `a_c = sqrt((k+1)/(k-1))`.
- **Anh em một mình không bao giờ trật tự đồng nhất:** `a=1` cho
  `f'(1)=0` exact mọi `b, k` — không coupling cha-con thì các thế hệ
  tách nhau, luật biên không truyền tín hiệu. Ngược lại anh em sắt
  từ hạ `a_c` nhưng bão hoà: `k=2`, `b=1->4` chỉ đưa `a_c`
  `1,732->1,340` (giới hạn `b->infty` khoảng `1,32`), trong khi anh
  em phản sắt từ đẩy `a_c` ra vô hạn như `gamma_k/b`.
- **Hệ số frustation mạnh `gamma_k` có công thức chẵn-lẻ đóng** (đo
  tại `b=0,001`, khớp 6 chữ số cho `k=2..9`):
  `gamma_k^4 = ((k+2)/k)^2` khi `k` chẵn, `= (k+3)/(k-1)` khi `k`
  lẻ. Tức `gamma_2 = sqrt(2)`, `gamma_3 = 3^{1/4}`,
  `gamma_4 = (3/2)^{1/2}`, `gamma_5 = 2^{1/4}`. Cơ chế: khi
  `b -> 0` chỉ các cấu hình anh em gần cân bằng nhất sống sót, và
  "gần cân bằng" khác nhau giữa `k` chẵn (chia đều tuyệt đối được)
  với `k` lẻ (lệch một spin) — đó là nguồn gốc chẵn-lẻ trong
  abstract, nhìn thấy trực tiếp ở số mũ `e(m)`.
- **Ba điểm cố định / một điểm cố định, và chu kỳ 2 thật.**
  `k=2, a=4, b=1`: `u = 0,0045*, 1, 222,996*` (hai ổn định nghịch
  đảo nhau). Thêm `b=0,2` giết cả hai: chỉ còn `u=1*` dù `a=4` gấp
  hơn hai lần `a_c` cổ điển. Phía `a < 1/a_c`: lặp exact từ `u=2`
  hội tụ chu kỳ 2 `574 <-> 0,001743` (`k=2, a=1/5`, tích hai điểm
  `=1`), `4048 <-> 0,000247` (`k=3, a=1/4`) — hai đo Gibbs chu kỳ 2
  lệch pha nhau như abstract.
- **Biên lá bị "rửa trôi" khi frustation:** ghim mọi lá `+`, từ hoá
  gốc ở độ sâu 10 còn `0,748` (`k=2, a=2, b=1`) và `0,9911`
  (`a=4`), nhưng với `b=1/5, a=4` tụt `0,9686 -> 0,0161` từ sâu 2
  tới 10 — cùng `a` mà trật tự biên không xuyên được vào trong.
- **Suy biến trạng thái nền nổ khi anh em phản sắt từ:** `k=2` sâu 3,
  `J1=1, J=-1`: 4.374 trạng thái nền (so 2 của sắt từ), từ hoá trải
  16 giá trị — mỗi cặp anh em muốn ngược nhau, cha-con muốn giống
  nhau, không cấu hình nào thỏa hết. Tam giác anh em `k=3, J=-1`:
  162 nền, từ hoá chỉ `+-3`. Ternary `J3=+-1` một mình phá suy biến
  lật spin: đúng 1 trạng thái nền, từ hoá `+-15` theo dấu `J3`.
- **Tương quan anh em dương dù coupling âm, nhờ cha làm trung
  gian:** `k=2, a=2, t=3/2`: `b=1/8` cho tương quan anh em `-0,8913`
  và cha-con sụp còn `0,0505` (anh em thắng cha); `b=1/2` tương
  quan anh em đã `+0,3034` dù `b<1`; `b=8` anh em `0,9993` khoá
  cứng. Ternary `c=4` (`t=1`): từ hoá `+0,7514`, `c=1/4` cho
  `-0,7514` — đối xứng `c <-> 1/c` kèm lật spin.
- **Fold trường ngoài nằm giữa `t=2` và `t=2,1`** (`k=2, a=4, b=1`):
  ba điểm cố định tồn tại tới `t=2` (điểm không ổn định `0,076` đã
  áp sát điểm ổn định dưới `0,053`), tại `t=2,1` chỉ còn một —
  nhánh dưới biến mất qua fold, đúng hiện tượng abstract mô tả.
- **Ternary vô hình ở `k=2`, là trường hiệu dụng ở `k>=3`:**
  `f(1)=1` exact mọi `c` khi `k=2` (số mũ cặp `e(m)` đối xứng), nhưng
  `k=3, c=2`: `f(1)=76/49`, `k=4, c=2`: `176/41` — ternary đẩy luật
  biên khỏi 1 ngay cả khi `a=b=1`, tức tự nó là một trường ngoài
  phụ thuộc bậc rẽ nhánh.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 21 test
python3 benchmarks/bench.py                # 10 bảng, ~39 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## English summary

Exact laboratory for the all-sibling-pair Ising model on rooted
Cayley trees (inspired by the abstract of arXiv:2612.38826; no
reproduction of its proofs). Rational Boltzmann factors
`a, b, c, t`, binomial boundary-law recurrence, exact Fraction DP
checked against full configuration census, ground-state census, and
float root scans for the critical curve. Findings: `f'(1)` is exactly
antisymmetric under `a <-> 1/a`, giving the stability strip
`(1/a_c, a_c)`; sibling coupling alone never orders (`a=1` gives
`f'(1)=0`); antiferromagnetic siblings push `a_c ~ gamma_k/b` with
the parity-dependent closed form `gamma_k^4 = ((k+2)/k)^2` (even
`k`) or `(k+3)/(k-1)` (odd `k`), verified for `k=2..9`; period-two
boundary cycles with reciprocal points; antiferromagnetic sibling
ground-state degeneracy explodes (4,374 vs 2); the ternary term is
invisible at `k=2` but acts as a branching-dependent effective field
for `k>=3`; the external-field fold sits between `t=2` and `t=2.1`
for `k=2, a=4, b=1`.

## Giấy phép

MIT.
