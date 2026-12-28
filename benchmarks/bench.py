"""Benchmark 10 bảng cho siblingising-lab. Chạy: python3 benchmarks/bench.py"""
import sys
import time
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from siblingising.core import (boundary_deriv_at_1, boundary_fixed_points,
                               boundary_step, brute_partition, critical_a,
                               dp_partition, ground_states,
                               iterate_boundary)

t0 = time.time()


def table(n, title):
    print(f"\n== Bảng {n}: {title} ==")


table(1, "DP exact = census brute-force (Z và từ hoá gốc)")
for k, d, a, b, c, t in [(2, 3, 2, F(1, 2), 1, 1),
                         (2, 3, F(3, 2), 2, F(3, 2), F(5, 4)),
                         (3, 2, 2, F(1, 3), 2, 1),
                         (3, 2, F(1, 2), 3, 1, 2)]:
    z, m, pc, sib = brute_partition(k, d, a, b, c, t)
    z2, m2 = dp_partition(k, d, a, b, c, t)
    print(f"k={k} d={d} a={a} b={b} c={c} t={t}: khớp={z == z2 and m == m2} "
          f"m={float(m):.4f} pc={float(pc):.4f} sib={float(sib):.4f}")

table(2, "f'(1) exact: cổ điển b=1, phản đối xứng a<->1/a, a=1")
for k in (2, 3, 4):
    print(f"k={k} a=2 b=1: f'(1)={boundary_deriv_at_1(k, 2, 1, 1)} "
          f"(k(a^2-1)/(a^2+1)={F(k) * 3 / 5})")
for a in (F(2), F(3), F(5)):
    print(f"k=2 b=1/2 a={a}: f'(1)={boundary_deriv_at_1(2, a, F(1, 2), 1)} "
          f"a->1/a: {boundary_deriv_at_1(2, 1 / a, F(1, 2), 1)}")
print("a=1 mọi b:", [str(boundary_deriv_at_1(3, 1, b, 1))
                     for b in (F(1, 4), F(2), F(16))])

table(3, "Đường tới hạn a_c(b): anh em phản sắt từ (b<1) đẩy a_c lên")
for k in (2, 3, 4, 5):
    row = " ".join(f"b={b}:{critical_a(k, b):.3f}"
                   for b in (4, 2, 1, 0.5, 0.2, 0.1, 0.01))
    print(f"k={k} {row}")

table(4, "Tiệm cận b->0: a_c ~ gamma_k/b, gamma^4 phụ thuộc chẵn-lẻ k")
for k in range(2, 10):
    gamma = critical_a(k, 0.001) * 0.001
    pred = ((k + 2) / k) ** 2 if k % 2 == 0 else (k + 3) / (k - 1)
    print(f"k={k}: gamma={gamma:.6f} gamma^4={gamma ** 4:.6f} "
          f"dự đoán={'((k+2)/k)^2' if k % 2 == 0 else '(k+3)/(k-1)'}={pred:.6f}")

table(5, "Điểm cố định luật biên: 3 điểm (trật tự) / 1 điểm (hỗn loạn)")
for k, a, b in [(2, 2, 1), (2, 4, 1), (2, 4, 0.2), (3, 2, 1), (3, 3, 0.1),
                (2, 0.2, 1)]:
    fps = boundary_fixed_points(k, a, b)
    print(f"k={k} a={a} b={b}: " +
          ", ".join(f"u={u:.4f}{'*' if s else ''}" for u, s in fps) +
          "  (* = ổn định)")

table(6, "Chu kỳ 2 thế hệ khi a < 1/a_c (lặp exact Fraction)")
for k, a, b in [(2, F(1, 5), 1), (2, F(1, 5), F(1, 2)), (3, F(1, 4), 1)]:
    seq = iterate_boundary(k, a, b, 1, F(2), 8)
    print(f"k={k} a={a} b={b}: " +
          " ".join(f"{float(u):.4g}" for u in seq))

table(7, "Từ hoá gốc theo độ sâu, biên lá ghim + (DP exact)")
for k, a, b in [(2, 2, 1), (2, 4, 1), (2, 4, F(1, 5)), (3, 2, 1)]:
    row = " ".join(
        f"d={d}:{float(dp_partition(k, d, a, b, 1, 1, boundary=1)[1]):.4f}"
        for d in (2, 4, 6, 8, 10))
    print(f"k={k} a={a} b={b}: {row}")

table(8, "Trạng thái nền census (coupling nguyên)")
for k, d, j1, j, j3 in [(2, 3, 1, 0, 0), (2, 3, 1, 1, 0), (2, 3, 1, -1, 0),
                        (3, 2, 1, -1, 0), (3, 2, 0, -1, 0), (2, 3, 1, 0, 1),
                        (2, 3, 1, 0, -1), (2, 3, -1, 0, 0)]:
    e, n, mags = ground_states(k, d, j1, j, j3)
    print(f"k={k} d={d} J1={j1} J={j} J3={j3}: E={e} số nền={n} "
          f"từ hoá={sorted(mags) if len(mags) <= 4 else f'{len(mags)} giá trị'}")

table(9, "Tương quan cha-con / anh em theo b và c (k=2 d=3 census)")
for b in (F(1, 8), F(1, 2), F(1), F(2), F(8)):
    _, m, pc, sib = brute_partition(2, 3, 2, b, 1, F(3, 2))
    print(f"b={b} t=3/2: m={float(m):.4f} pc={float(pc):.4f} "
          f"sib={float(sib):.4f}")
for c in (F(1, 4), F(1), F(4)):
    _, m, pc, sib = brute_partition(2, 3, 2, 1, c, 1)
    print(f"c={c} t=1: m={float(m):.4f} pc={float(pc):.4f} "
          f"sib={float(sib):.4f}")

table(10, "Fold trường ngoài + ternary c như trường hiệu dụng")
for t in (1, 1.2, 1.5, 2, 2.1, 3):
    fps = boundary_fixed_points(2, 4, 1, 1, t)
    print(f"k=2 a=4 b=1 t={t}: {len(fps)} điểm cố định " +
          ", ".join(f"u={u:.3f}{'*' if s else ''}" for u, s in fps))
for k in (2, 3, 4):
    print(f"f(1) a=b=1 k={k}: " + " ".join(
        f"c={c}:{boundary_step(k, 1, 1, c, 1)}" for c in (F(1, 2), F(2))))

print(f"\nTổng thời gian: {time.time() - t0:.1f} giây")
