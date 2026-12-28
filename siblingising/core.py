"""Ising anh em (all-sibling-pair) trên cây Cayley có gốc, exact Fraction.

Mô hình tự hình thức hoá (chỉ lấy cảm hứng từ abstract arXiv:2612.38826):
cây có gốc, mỗi nút có k con. Spin sigma = +-1. Trọng số Boltzmann viết
theo thừa số hữu tỉ dương:
  w(sigma) = a^{sum_{cha-con} sigma_u sigma_v}
           * b^{sum_{cặp anh em} sigma_u sigma_v}
           * c^{sum_{cha, cặp anh em} sigma_cha sigma_u sigma_v}
           * t^{sum_v sigma_v}
với a = e^{J1}, b = e^{J}, c = e^{J3}, t = e^{h}. Mọi tính toán exact
bằng Fraction; float chỉ dùng khi quét nghiệm/điểm cố định (ghi rõ).
"""
from fractions import Fraction
from math import comb, log


def pair_exponent(k, m):
    """sum_{cặp anh em} sigma_u sigma_v khi có m spin + trong k anh em."""
    same = comb(m, 2) + comb(k - m, 2)
    diff = m * (k - m)
    return same - diff


def boundary_step(k, a, b, c, u):
    """Một bước luật biên: u = Z_+(cây con)/Z_-(cây con) của một nút con,
    trả về tỉ số tương ứng của nút cha (không trường, t=1).

    Z_+(u) ~ sum_m C(k,m) (a u)^m (1/a)^{k-m} (b c)^{e(m)}
    Z_-(u) ~ sum_m C(k,m) (u/a)^m a^{k-m} (b/c)^{e(m)}
    với e(m) = pair_exponent(k, m).
    """
    a, b, c, u = Fraction(a), Fraction(b), Fraction(c), Fraction(u)
    zp = sum(Fraction(comb(k, m)) * (a * u) ** m * (1 / a) ** (k - m)
             * (b * c) ** pair_exponent(k, m) for m in range(k + 1))
    zm = sum(Fraction(comb(k, m)) * (u / a) ** m * a ** (k - m)
             * (b / c) ** pair_exponent(k, m) for m in range(k + 1))
    return zp / zm


def boundary_deriv_at_1(k, a, b, c):
    """f'(1) exact, f = boundary_step. Đạo hàm giải tích của tỉ số."""
    a, b, c = Fraction(a), Fraction(b), Fraction(c)
    # Z_+(1), Z_+'(1), Z_-(1), Z_-'(1)
    zp = sum(Fraction(comb(k, m)) * a ** (2 * m - k)
             * (b * c) ** pair_exponent(k, m) for m in range(k + 1))
    dzp = sum(Fraction(comb(k, m)) * m * a ** (2 * m - k)
              * (b * c) ** pair_exponent(k, m) for m in range(k + 1))
    zm = sum(Fraction(comb(k, m)) * a ** (k - 2 * m)
             * (b / c) ** pair_exponent(k, m) for m in range(k + 1))
    dzm = sum(Fraction(comb(k, m)) * m * a ** (k - 2 * m)
              * (b / c) ** pair_exponent(k, m) for m in range(k + 1))
    # f(1) có thể != 1 khi c != 1; f' = (dzp*zm - zp*dzm)/zm^2
    return (dzp * zm - zp * dzm) / zm ** 2


def tree_nodes(k, depth):
    """Danh sách nút (đường đi tuple) của cây sâu depth (gốc sâu 0)."""
    nodes = [()]
    frontier = [()]
    for _ in range(depth):
        frontier = [p + (i,) for p in frontier for i in range(k)]
        nodes += frontier
    return nodes


def config_weight(k, depth, a, b, c, t, spins):
    """Trọng số exact của một cấu hình; spins: dict nút -> +-1."""
    a, b, c, t = Fraction(a), Fraction(b), Fraction(c), Fraction(t)
    w = Fraction(1)
    for node, s in spins.items():
        w *= t ** s
        if node:
            w *= a ** (s * spins[node[:-1]])
    parents = [n for n in spins if len(n) < depth]
    for p in parents:
        kids = [p + (i,) for i in range(k)]
        for i in range(k):
            for j in range(i + 1, k):
                w *= b ** (spins[kids[i]] * spins[kids[j]])
                w *= c ** (spins[p] * spins[kids[i]] * spins[kids[j]])
    return w


def brute_partition(k, depth, a, b, c, t=1):
    """Census mọi cấu hình: trả (Z, E[sigma_gốc], E[sigma_gốc*sigma_con],
    E[sigma_con1*sigma_con2]) exact. Chỉ cho cây nhỏ."""
    nodes = tree_nodes(k, depth)
    n = len(nodes)
    Z = Fraction(0)
    root = Fraction(0)
    pc = Fraction(0)
    sib = Fraction(0)
    for mask in range(1 << n):
        spins = {node: (1 if (mask >> i) & 1 else -1)
                 for i, node in enumerate(nodes)}
        w = config_weight(k, depth, a, b, c, t, spins)
        Z += w
        root += w * spins[()]
        if depth >= 1:
            pc += w * spins[()] * spins[(0,)]
            sib += w * spins[(0,)] * spins[(1,)]
    return Z, root / Z, pc / Z, sib / Z


def dp_partition(k, depth, a, b, c, t=1, boundary=None):
    """DP exact từ lá lên: trả (Z, E[sigma_gốc]).

    boundary: None (tự do), +1/-1 (ghim mọi lá ở độ sâu depth).
    DP nút: g_s = t^s * sum_m C(k,m) prod... dùng tổng theo số con +,
    vì cặp anh em chỉ phụ thuộc m qua pair_exponent.
    """
    a, b, c, t = Fraction(a), Fraction(b), Fraction(c), Fraction(t)

    def solve(d):
        # trả (g_+, g_-) của cây con cao d (d=0 là lá)
        if d == 0:
            if boundary == 1:
                return t, Fraction(0)
            if boundary == -1:
                return Fraction(0), 1 / t
            return t, 1 / t
        gp, gm = solve(d - 1)
        out = {}
        for s in (1, -1):
            total = Fraction(0)
            for m in range(k + 1):
                # m con +, k-m con -; thừa số cha-con a^{s*sigma_con}
                term = Fraction(comb(k, m))
                term *= (gp * a ** s) ** m
                term *= (gm * a ** (-s)) ** (k - m)
                e = pair_exponent(k, m)
                term *= b ** e * c ** (s * e)
                total += term
            out[s] = t ** s * total
        return out[1], out[-1]

    gp, gm = solve(depth)
    Z = gp + gm
    return Z, (gp - gm) / Z


def ground_states(k, depth, j1, j, j3, h=0):
    """Census trạng thái nền với coupling nguyên: năng lượng
    E = -j1*sum_pc - j*sum_sib - j3*sum_tern - h*sum_sigma.
    Trả (E_min, số cấu hình đạt, tập từ hoá của chúng)."""
    nodes = tree_nodes(k, depth)
    n = len(nodes)
    best = None
    count = 0
    mags = set()
    for mask in range(1 << n):
        spins = {node: (1 if (mask >> i) & 1 else -1)
                 for i, node in enumerate(nodes)}
        e = -h * sum(spins.values())
        for node, s in spins.items():
            if node:
                e -= j1 * s * spins[node[:-1]]
        for p in [x for x in spins if len(x) < depth]:
            kids = [p + (i,) for i in range(k)]
            for i in range(k):
                for jx in range(i + 1, k):
                    e -= j * spins[kids[i]] * spins[kids[jx]]
                    e -= j3 * spins[p] * spins[kids[i]] * spins[kids[jx]]
        if best is None or e < best:
            best, count, mags = e, 1, {sum(spins.values())}
        elif e == best:
            count += 1
            mags.add(sum(spins.values()))
    return best, count, mags


def boundary_deriv_float(k, a, b, c=1.0):
    """f'(1) bản float (cùng công thức exact, dùng để quét nghiệm)."""
    zp = sum(comb(k, m) * a ** (2 * m - k) * (b * c) ** pair_exponent(k, m)
             for m in range(k + 1))
    dzp = sum(comb(k, m) * m * a ** (2 * m - k)
              * (b * c) ** pair_exponent(k, m) for m in range(k + 1))
    zm = sum(comb(k, m) * a ** (k - 2 * m) * (b / c) ** pair_exponent(k, m)
             for m in range(k + 1))
    dzm = sum(comb(k, m) * m * a ** (k - 2 * m)
              * (b / c) ** pair_exponent(k, m) for m in range(k + 1))
    return (dzp * zm - zp * dzm) / zm ** 2


def critical_a(k, b, c=1, lo=1.0, hi=1e6):
    """a_c(b) float: nghiệm f'(1) = 1 (bisection trên log a).
    Trả None nếu f'(1) < 1 ngay cả ở hi (không có chuyển pha đồng nhất)."""
    def deriv(a_float):
        return boundary_deriv_float(k, a_float, float(b), float(c))
    if deriv(hi) < 1:
        return None
    if deriv(lo) >= 1:
        return lo
    for _ in range(200):
        mid = (lo * hi) ** 0.5
        if deriv(mid) < 1:
            lo = mid
        else:
            hi = mid
    return (lo * hi) ** 0.5


def boundary_fixed_points(k, a, b, c=1, t=1.0, grid=4000):
    """Quét float tìm điểm cố định u>0 của luật biên có trường t:
    f_t(u) = t^2 * f(u) (trường nhân tỉ số mỗi thế hệ t^2... xem README).
    Trả danh sách (u, ổn định?) xấp xỉ."""
    af, bf, cf = float(a), float(b), float(c)

    def f(u):
        zp = sum(comb(k, m) * (af * u) ** m * (1 / af) ** (k - m)
                 * (bf * cf) ** pair_exponent(k, m) for m in range(k + 1))
        zm = sum(comb(k, m) * (u / af) ** m * af ** (k - m)
                 * (bf / cf) ** pair_exponent(k, m) for m in range(k + 1))
        return t * t * zp / zm

    roots = []
    prev_u, prev_g = None, None
    for i in range(grid + 1):
        u = 10 ** (-6 + 12 * i / grid)
        g = log(f(u)) - log(u)
        if prev_g is not None and (g == 0 or g * prev_g < 0):
            lo, hi = prev_u, u
            for _ in range(100):
                mid = (lo * hi) ** 0.5
                if (log(f(mid)) - log(mid)) * prev_g < 0:
                    hi = mid
                else:
                    lo = mid
            root = (lo * hi) ** 0.5
            eps = root * 1e-6
            deriv = (f(root + eps) - f(root - eps)) / (2 * eps)
            roots.append((root, abs(deriv) < 1))
        prev_u, prev_g = u, g
    return roots


def iterate_boundary(k, a, b, c, u0, steps):
    """Lặp luật biên exact Fraction từ u0, trả danh sách u."""
    u = Fraction(u0)
    out = [u]
    for _ in range(steps):
        u = boundary_step(k, a, b, c, u)
        out.append(u)
    return out
