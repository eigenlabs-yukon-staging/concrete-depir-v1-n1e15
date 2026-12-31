"""Cost script: Quadratic-Phase Walsh-Hadamard Cone-Delta Two-Server PIR (`qp-wht-even-1c-4KiB`)
over the odd-modulus one's-complement ring Z_{2^B - 1} (rules.md revision 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact closed-form expressions
of the cost theorem in proof.md (§0, §4, §6) and verifies all gate-level circuits, closed-form
gate counts, end-to-end correctness on real Preprocess outputs, and exact full-wire ODC = 0
non-removability in small_case_test().

Parameters:
  (m, r) in {(11, 2), (15, 3), (31, 7), (35, 8)} with m = 4r + 3 (r >= 2, 8*V(m, r) < 2^{m-1}),
  and power-of-two word width B = 2^k >= B_min(m, r) (headline B = w = 32768, w_eff = B - 1 = 32767).
  n0 = (B - 1) * 2^{m - 1}
  Per server (both servers have identical exact costs):
    S_j  = B * 2^{m - 1}
    R_j  = B_j = V(m, r) = sum_{d=0}^r C(m, d)
    U_j  = B * V(m, r)
    G_A  = m - 1
    G_P  = 2^{m - 2} * ((13 * m - 15) * B - (8 * m + 2))
    C_q  = m - 1
    C_a  = B * V(m, r)
  Client (100% closed-form; zero procedure-defined unranking gates):
    G_Q  = 3 * m - 5
    G_R  = (sum_{d=2}^r C(m, d) - (m + 2 * r - 4)) + (2 * m - 3) + (8 * r + 4) + 1
           + 2 * (V(m, r) - 1) * B + 2 * N_add(m, r) * (7 * B - 4)
           + 2 * B + (7 * B - 7) + 3 * (B - 2)
  Errors: perfect correctness (kc = "perfect"), perfect one-server privacy (kp = "perfect").
"""
from fractions import Fraction
from itertools import combinations
from math import comb, factorial
import json
import random
import sys

W = 32768

# Explicit Krawtchouk cone-delta coefficient tables f = [f_0, ..., f_r] for m = 4r + 3,
# satisfying sum_{s=0}^r f_s * K_s(t; m) = (2^r / r!) * prod_{j=1}^r (4j - t) for all t in [0..m],
# together with minimum power-of-two word width B_min ensuring all NAF shift exponents are < B.
FAMILY_SPECS = {
    (11, 2): {"f": [-2, 1, 1],                                   "B_min": 4},
    (15, 3): {"f": [-3, -3, 1, 1],                               "B_min": 4},
    (31, 7): {"f": [-91, -91, 29, 29, -7, -7, 1, 1],             "B_min": 8},
    (35, 8): {"f": [367, -128, -128, 37, 37, -8, -8, 1, 1],      "B_min": 16},
}

# Headline native point(s) emitted at size k = 15 (2 * qp_m35r8 gives S = 1.1259n <= 2.0n, W = 2.115T).
HEADLINE_PARAMS = [(35, 8), (31, 7)]


def V(m, r):
    return sum(comb(m, d) for d in range(r + 1))


def krawtchouk(m, s, t):
    return sum(
        ((-1) ** j) * comb(t, j) * comb(m - t, s - j)
        for j in range(max(0, s - (m - t)), min(s, t) + 1)
    )


def cone_poly(r, t):
    """Exact rational value of P_r(t) = (2^r / r!) * prod_{j=1}^r (4j - t)."""
    prod = 1
    for j in range(1, r + 1):
        prod *= (4 * j - t)
    return Fraction(prod * (1 << r), factorial(r))


def naf_terms(val):
    """Canonical Non-Adjacent Form (NAF) signed-digit expansion: list of (sign, shift) with
    sign in {+1, -1}, shift >= 0 strictly increasing, and sum(sign * 2^shift) == val."""
    assert val != 0
    terms = []
    v = abs(val)
    neg = (val < 0)
    sh = 0
    while v > 0:
        if v & 1:
            if v & 2:
                d = -1
                v += 1
            else:
                d = 1
                v -= 1
            terms.append((-d if neg else d, sh))
        v >>= 1
        sh += 1
    assert sum(s * (1 << e) for s, e in terms) == val
    return terms


def coeff_groups(fs):
    """Group weight layers d in {r, r-1, ..., 0} by identical coefficient f_d (preserving descending weight order
    so the base group with f_d = +1 comes first)."""
    groups = []
    idx_map = {}
    for d in range(len(fs) - 1, -1, -1):
        fg = fs[d]
        assert fg != 0
        if fg not in idx_map:
            idx_map[fg] = len(groups)
            groups.append((fg, []))
        groups[idx_map[fg]][1].append(d)
    assert groups[0][0] == 1
    return groups


def n_add_per_server(m, r):
    """Exact number of one's-complement adders add_1c per server in Reconstruct."""
    fs = FAMILY_SPECS[(m, r)]["f"]
    groups = coeff_groups(fs)
    v_cnt = V(m, r)
    k_grp = len(groups)
    total_naf = sum(len(naf_terms(fg)) for fg, _ in groups)
    return (v_cnt - k_grp) + (total_naf - 1)


# ----------------------------------------------------------------------------- exact closed-form cost theorem
def closed_form_GP(m, B):
    """Exact preprocessing gates per server (identical for Server 1 and Server 2)."""
    return (1 << (m - 2)) * ((13 * m - 15) * B - (8 * m + 2))


def closed_form_GQ(m):
    """Exact client query gates (pure wiring index split + parity + normalized mask)."""
    return 3 * m - 5


def closed_form_GR(m, r, B):
    """Exact client reconstruction gates (100% closed-form; reuses m + 2r - 4 Query client-state wires)."""
    v_cnt = V(m, r)
    g_sigma = sum(comb(m, d) for d in range(2, r + 1)) - (m + 2 * r - 4)
    g_zeta = 2 * m - 3
    g_tau = 8 * r + 4
    g_zt = 1
    g_sign = 2 * (v_cnt - 1) * B
    g_trees = 2 * n_add_per_server(m, r) * (7 * B - 4)
    g_root_sign = 2 * B
    g_final = 7 * B - 7
    g_mux = 3 * (B - 2)
    return g_sigma + g_zeta + g_tau + g_zt + g_sign + g_trees + g_root_sign + g_final + g_mux


def point(m, r, B=W):
    if (m, r) not in FAMILY_SPECS:
        raise ValueError(f"unsupported (m, r) = ({m}, {r})")
    spec = FAMILY_SPECS[(m, r)]
    if B < spec["B_min"] or (B & (B - 1)) != 0:
        raise ValueError(f"B={B} must be power of two >= {spec['B_min']} for ({m}, {r})")
    assert m == 4 * r + 3
    v_cnt = V(m, r)
    n0 = (B - 1) * (1 << (m - 1))
    S = B * (1 << (m - 1))
    R = v_cnt
    B_dist = v_cnt
    U = B * v_cnt
    GA = m - 1
    GP = closed_form_GP(m, B)
    Cq = m - 1
    Ca = B * v_cnt
    GQ = closed_form_GQ(m)
    GR = closed_form_GR(m, r, B)
    srv = dict(S=S, R=R, B=B_dist, U=U, GA=GA, GP=GP, Cq=Cq, Ca=Ca)
    return dict(
        id=f"qp_m{m}r{r}",
        family="quadratic-phase-wht",
        variant="qp-wht-even-1c-4KiB",
        params=dict(m=m, r=r, B=B),
        n0=n0,
        servers=[dict(srv), dict(srv)],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, B=W):
    return [point(m, r, B) for m, r in HEADLINE_PARAMS]


# ----------------------------------------------------------------------------- gate-level circuit builder
ZERO, ONE = -1, -2


class Circuit:
    def __init__(self):
        self.nodes = []
        self.memo = {}
        self.inputs = []

    def input(self):
        self.nodes.append(("in",))
        idx = len(self.nodes) - 1
        self.inputs.append(idx)
        return idx

    def NOT(self, a):
        if a == ZERO:
            return ONE
        if a == ONE:
            return ZERO
        node = self.nodes[a]
        if node[0] == "not":
            return node[1]
        key = ("not", a)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def gate(self, table, a, b):
        f = lambda x, y: (table >> (2 * x + y)) & 1
        consts = {ZERO: 0, ONE: 1}
        if a in consts and b in consts:
            return ONE if f(consts[a], consts[b]) else ZERO
        if a in consts or b in consts:
            if a in consts:
                x = consts[a]; g0, g1 = f(x, 0), f(x, 1); w = b
            else:
                y = consts[b]; g0, g1 = f(0, y), f(1, y); w = a
            if g0 == g1:
                return ONE if g0 else ZERO
            return w if (g0, g1) == (0, 1) else self.NOT(w)
        if a == b:
            g0, g1 = f(0, 0), f(1, 1)
            if g0 == g1:
                return ONE if g0 else ZERO
            return a if (g0, g1) == (0, 1) else self.NOT(a)
        na, nb = self.nodes[a], self.nodes[b]
        if (na[0] == "not" and na[1] == b) or (nb[0] == "not" and nb[1] == a):
            if na[0] == "not" and na[1] == b:
                w, g0, g1 = b, f(1, 0), f(0, 1)
            else:
                w, g0, g1 = a, f(0, 1), f(1, 0)
            if g0 == g1:
                return ONE if g0 else ZERO
            return w if (g0, g1) == (0, 1) else self.NOT(w)
        if a > b:
            a, b = b, a
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table in (0b1100, 0b0011, 0b1010, 0b0101):
            if table == 0b1100: return a
            if table == 0b0011: return self.NOT(a)
            if table == 0b1010: return b
            return self.NOT(b)
        if table == 0:
            return ZERO
        if table == 0b1111:
            return ONE
        key = ("g", table, a, b)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def size(self, outputs):
        seen, stack = set(), [o for o in outputs if o >= 0]
        while stack:
            v = stack.pop()
            if v in seen:
                continue
            seen.add(v)
            nd = self.nodes[v]
            if nd[0] == "g":
                if nd[2] >= 0: stack.append(nd[2])
                if nd[3] >= 0: stack.append(nd[3])
            elif nd[0] == "not":
                if nd[1] >= 0: stack.append(nd[1])
        return sum(1 for v in seen if self.nodes[v][0] != "in")

    def evaluate(self, values, outputs):
        val = {ZERO: 0, ONE: 1}
        for idx, v in zip(self.inputs, values):
            val[idx] = v
        for i, nd in enumerate(self.nodes):
            if nd[0] == "g":
                val[i] = (nd[1] >> (2 * val[nd[2]] + val[nd[3]])) & 1
            elif nd[0] == "not":
                val[i] = 1 - val[nd[1]]
        return [val[o] for o in outputs]


def bits_of(value, width):
    return [(value >> p) & 1 for p in range(width)]


def from_bits(bits):
    return sum(b << p for p, b in enumerate(bits))


def lgate(c, table, a, b, allow_neg_out=True):
    wa, na = a
    wb, nb = b
    if na:
        table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    if nb:
        table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    if wa == ZERO and wb == ZERO:
        return (ZERO, 1) if (table & 1) else (ZERO, 0)
    if wa == ZERO:
        g0, g1 = table & 1, (table >> 1) & 1
        return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wb, 0) if (g0, g1) == (0, 1) else (wb, 1))
    if wb == ZERO:
        g0, g1 = table & 1, (table >> 2) & 1
        return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
    if wa == wb:
        g0, g1 = table & 1, (table >> 3) & 1
        return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
    if wa > wb:
        wa, wb = wb, wa
        table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    if table == 0: return (ZERO, 0)
    if table == 15: return (ZERO, 1)
    if table == 0b1100: return (wa, 0)
    if table == 0b0011: return (wa, 1)
    if table == 0b1010: return (wb, 0)
    if table == 0b0101: return (wb, 1)
    if allow_neg_out and (table & 1):
        return (c.gate(table ^ 15, wa, wb), 1)
    return (c.gate(table, wa, wb), 0)


def lnot(a):
    return (a[0], 1 - a[1])


def land(c, a, b, allow_neg_out=True):
    return lgate(c, 0b1000, a, b, allow_neg_out)


def lor(c, a, b, allow_neg_out=True):
    return lgate(c, 0b1110, a, b, allow_neg_out)


def lxor(c, a, b, allow_neg_out=True):
    return lgate(c, 0b0110, a, b, allow_neg_out)


def rotL(word, k):
    B = len(word)
    k = k % B
    return word[B - k:] + word[:B - k]


def rotR(word, k):
    B = len(word)
    k = k % B
    return word[k:] + word[:k]


# ----------------------------------------------------------------------------- one's-complement primitives
def add_1c(c, u, v, final_pos=False):
    """Exact 7B - 4 gate one's-complement adder (u + v) mod (2^B - 1)."""
    B = len(u)
    p = [lxor(c, u[j], v[j]) for j in range(B)]
    g = [land(c, u[j], v[j]) for j in range(B)]
    car = g[0]
    s0 = [p[0]]
    for j in range(1, B):
        s0.append(lxor(c, p[j], car))
        car = lor(c, g[j], land(c, p[j], car))
    k = car
    out = []
    for j in range(B):
        out.append(lxor(c, s0[j], k, allow_neg_out=not final_pos))
        if j < B - 1:
            k = land(c, s0[j], k)
    return out


def butterfly_11(c, u, v, su=0, sv=0):
    """Exact 11B - 18 gate shared-parity butterfly on two unsigned (B-1)-bit inputs with constant signs su, sv."""
    B = len(u) + 1
    p = [lxor(c, u[j], v[j]) for j in range(B - 1)]
    g = [land(c, u[j], v[j]) for j in range(B - 1)]
    car = g[0]
    sm = [p[0]]
    for j in range(1, B - 1):
        sm.append(lxor(c, p[j], car))
        car = lor(c, g[j], land(c, p[j], car))
    sm.append(car)
    gd = [land(c, u[j], lnot(v[j])) for j in range(B - 1)]
    d = gd[0]
    s0 = [lnot(p[0])]
    for j in range(1, B - 1):
        s0.append(lxor(c, lnot(p[j]), d))
        d = lor(c, gd[j], land(c, lnot(p[j]), d))
    k = d
    df = []
    for j in range(B - 1):
        df.append(lxor(c, s0[j], k))
        if j < B - 2:
            k = land(c, s0[j], k)
    df.append(lnot(d))
    if su == 0 and sv == 0:
        return sm, df
    if su == 0 and sv == 1:
        return df, sm
    if su == 1 and sv == 0:
        return [lnot(x) for x in df], [lnot(x) for x in sm]
    return [lnot(x) for x in sm], [lnot(x) for x in df]


def butterfly_22(c, u, v, final_pos=False):
    """Exact 13B - 8 gate shared-parity butterfly on two B-bit one's-complement words."""
    B = len(u)
    p = [lxor(c, u[j], v[j]) for j in range(B)]
    gs = [land(c, u[j], v[j]) for j in range(B)]
    cs = gs[0]
    s0 = [p[0]]
    for j in range(1, B):
        s0.append(lxor(c, p[j], cs))
        cs = lor(c, gs[j], land(c, p[j], cs))
    ks = cs
    sm = []
    for j in range(B):
        sm.append(lxor(c, s0[j], ks, allow_neg_out=not final_pos))
        if j < B - 1:
            ks = land(c, s0[j], ks)
    gd = [land(c, u[j], lnot(v[j])) for j in range(B)]
    cd = gd[0]
    d0 = [lnot(p[0])]
    for j in range(1, B):
        d0.append(lxor(c, lnot(p[j]), cd))
        cd = lor(c, gd[j], land(c, lnot(p[j]), cd))
    kd = cd
    df = []
    for j in range(B):
        df.append(lxor(c, d0[j], kd, allow_neg_out=not final_pos))
        if j < B - 1:
            kd = land(c, d0[j], kd)
    return sm, df


def final_add_2x(c, u, v):
    """Exact 7B - 7 gate final decoder: given U' + W' == 2x (mod 2^B - 1) with x in [0, 2^{B-1}-1],
    outputs the canonical unsigned (B-1)-bit representation of x."""
    B = len(u)
    t0 = lxor(c, u[0], v[0])
    car = land(c, u[0], v[0])
    s0 = [None] * B
    for j in range(1, B):
        pj = lxor(c, u[j], v[j])
        gj = land(c, u[j], v[j])
        s0[j] = lxor(c, pj, car)
        if j < B - 1:
            car = lor(c, gj, land(c, pj, car))
        else:
            g_last = gj
    d = lor(c, t0, g_last)
    out = []
    for j in range(1, B):
        out.append(lxor(c, s0[j], d, allow_neg_out=False))
        if j < B - 1:
            d = land(c, s0[j], d)
    return out


# ----------------------------------------------------------------------------- protocol circuits
def quad_sign_of_s(s):
    """q(s) = C(|b(s)|, 2) mod 2 where b(s) = (parity(s), s_0, ..., s_{m-2}) has even Hamming weight."""
    wt = s.bit_count()
    wb = wt + (wt & 1)
    return ((wb * (wb - 1)) // 2) & 1


def build_preprocess(m, B, server_id):
    """Preprocess_j circuit (j in {1, 2}): exact closed-form size 2^{m-2}*((13m-15)*B - (8m+2))."""
    c = Circuit()
    N = 1 << (m - 1)
    xs = [[(c.input(), 0) for _ in range(B - 1)] for _ in range(N)]
    cur = [None] * N
    for k in range(N // 2):
        s0, s1 = 2 * k, 2 * k + 1
        su = 0 if server_id == 1 else quad_sign_of_s(s0)
        sv = 0 if server_id == 1 else quad_sign_of_s(s1)
        cur[s0], cur[s1] = butterfly_11(c, xs[s0], xs[s1], su, sv)
    for st in range(1, m - 1):
        step = 1 << st
        is_last = (st == m - 2)
        nxt = [None] * N
        for base in range(0, N, 2 * step):
            for off in range(step):
                a, b = butterfly_22(c, cur[base + off], cur[base + step + off], final_pos=is_last)
                nxt[base + off] = a
                nxt[base + step + off] = b
        cur = nxt
    outs = [w for word in cur for w, ng in word]
    assert all(ng == 0 for word in cur for _, ng in word)
    return c, outs


def build_query(m):
    """Query circuit: inputs s (m-1 wires) and z (m-1 wires); outputs q2 (m-1 wires) and a0 (1 wire).
    Exact closed-form size: 3m - 5 gates."""
    c = Circuit()
    s = [(c.input(), 0) for _ in range(m - 1)]
    z = [(c.input(), 0) for _ in range(m - 1)]
    p = s[0]
    for j in range(1, m - 2):
        p = lxor(c, p, s[j])
    p_prev = p
    a0 = lxor(c, p_prev, s[m - 2], allow_neg_out=False)
    q2 = []
    for j in range(m - 1):
        wj = p_prev if j == m - 2 else lxor(c, s[j], a0)
        q2.append(lxor(c, z[j], wj, allow_neg_out=False))
    outs = [w for w, ng in q2 + [a0]]
    assert all(ng == 0 for _, ng in q2 + [a0])
    return c, [w for w, _ in s], [w for w, _ in z], outs


def build_answer_addrs(m, r):
    """Answer_j address-negation circuit (m - 1 standalone NOTs feeding V(m, r) distinct read addresses)."""
    c = Circuit()
    q = [c.input() for _ in range(m - 1)]
    nq = [c.NOT(w) for w in q]
    subsets = [()]
    for d in range(1, r + 1):
        subsets.extend(combinations(range(m), d))
    norm_offs = []
    seen = set()
    for E in subsets:
        u = sum(1 << p for p in E)
        nu = (u >> 1) ^ (((1 << (m - 1)) - 1) if (u & 1) else 0)
        assert nu not in seen
        seen.add(nu)
        norm_offs.append(nu)
    return c, q, nq, subsets, norm_offs


def build_reconstruct(m, r, B):
    """Joint Query + Reconstruct circuit for (m, r) in FAMILY_SPECS and power-of-two B >= B_min.
    Reuses exact m + 2r - 4 Query-computed linear wires directly in sigma (same-query client state).
    Exact closed-form joint size: closed_form_GQ(m) + closed_form_GR(m, r, B)."""
    fs = FAMILY_SPECS[(m, r)]["f"]
    groups = coeff_groups(fs)
    c = Circuit()
    s = [(c.input(), 0) for _ in range(m - 1)]
    z = [(c.input(), 0) for _ in range(m - 1)]
    c_w = (B - 2).bit_length()
    cb = [(c.input(), 0) for _ in range(c_w)]
    subsets = [()]
    for d in range(1, r + 1):
        subsets.extend(combinations(range(m), d))
    v_cnt = len(subsets)
    A1 = [[(c.input(), 0) for _ in range(B)] for _ in range(v_cnt)]
    A2 = [[(c.input(), 0) for _ in range(B)] for _ in range(v_cnt)]
    # 0. Query prefix/shift/mask wires (exact 3m - 5 gates)
    p_chain = [s[0]]
    for j in range(1, m - 2):
        p_chain.append(lxor(c, p_chain[-1], s[j]))
    a0 = lxor(c, p_chain[-1], s[m - 2], allow_neg_out=False)
    p_chain.append(a0)
    w_shifts = [lxor(c, s[j], a0) for j in range(m - 2)] + [p_chain[m - 3]]
    q2_out = [lxor(c, z[j], w_shifts[j], allow_neg_out=False) for j in range(m - 1)]
    assert c.size([x[0] for x in q2_out + [a0]]) == closed_form_GQ(m)
    a = [a0] + s

    # 1. Per-offset sign bits sigma_E = <E, a> mod 2, reusing exact m + 2r - 4 Query client-state wires
    sigma = {(): None}
    for p in range(m):
        sigma[(p,)] = a[p]
    for j in range(1, r):
        sigma[tuple(range(1, j + 2))] = p_chain[j]
    for j in range(m - 1 - r, m - 2):
        sigma[(0,) + tuple(range(j + 2, m))] = p_chain[j]
    for j in range(m - 2):
        sigma[(0, j + 1)] = w_shifts[j]
    for d in range(2, r + 1):
        for E in combinations(range(m), d):
            if E not in sigma:
                sigma[E] = lxor(c, sigma[E[:-1]], a[E[-1]])

    # 2. Global sign zeta = <z, s> mod 2 (2m - 3 gates)
    zeta = land(c, z[0], s[0])
    for j in range(1, m - 1):
        zeta = lxor(c, zeta, land(c, z[j], s[j]))

    # 3. Quadratic sign tau = C(|a|, 2) mod 2 via 4-block partition reusing sigma[B_b[:k]] (8r + 4 gates)
    Ps = [sigma[tuple(range(b * r, (b + 1) * r))] for b in range(4)]
    top_bits = [Ps[2], Ps[3], a[4 * r], a[4 * r + 1], a[4 * r + 2]]
    p = lxor(c, top_bits[0], top_bits[1])
    q = land(c, top_bits[0], top_bits[1])
    for j in range(2, 4):
        q = lxor(c, q, land(c, p, top_bits[j]))
        p = lxor(c, p, top_bits[j])
    q = lxor(c, q, land(c, p, top_bits[4]))
    tau = lxor(c, q, lor(c, Ps[0], Ps[1]))
    if r >= 2:
        for b in range(4):
            base = b * r
            for k in range(1, r):
                pref = sigma[tuple(range(base, base + k))]
                tau = lxor(c, tau, land(c, pref, a[base + k]))
    zeta_tau = lxor(c, zeta, tau)

    # 4. Per-server balanced-tree group sums + NAF folding into base (+1) accumulator
    def sum_tree(words):
        cur = list(words)
        while len(cur) > 1:
            nxt = []
            for i in range(0, len(cur) - 1, 2):
                nxt.append(add_1c(c, cur[i], cur[i + 1]))
            if len(cur) % 2:
                nxt.append(cur[-1])
            cur = nxt
        return cur[0]

    by_wt = {d: [] for d in range(r + 1)}
    for idx, E in enumerate(subsets):
        by_wt[len(E)].append((idx, E))

    def build_server_sum(A_arr):
        grp_sums = []
        for fg, ds in groups:
            words = []
            for d in ds:
                for idx, E in by_wt[d]:
                    if d == 0:
                        words.append(A_arr[idx])
                    else:
                        sig = sigma[E]
                        words.append([lxor(c, b, sig) for b in A_arr[idx]])
            grp_sums.append((fg, sum_tree(words)))
        acc = grp_sums[0][1]
        for fg, Y in grp_sums[1:]:
            for sgn, sh in naf_terms(fg):
                w = rotL(Y, sh)
                if sgn < 0:
                    w = [lnot(x) for x in w]
                acc = add_1c(c, acc, w)
        return acc

    S1 = build_server_sum(A1)
    S2 = build_server_sum(A2)

    # 5. Root sign flips, cyclic right shift by 3r, final_add_2x, and (B-1)-to-1 MUX tree
    U = rotR([lxor(c, b, zeta) for b in S1], 3 * r)
    W_word = rotR([lxor(c, b, zeta_tau) for b in S2], 3 * r)
    x_rec = final_add_2x(c, U, W_word)
    items = list(x_rec)
    lvl = 0
    while len(items) > 1:
        nxt = []
        for i in range(0, len(items) - 1, 2):
            diff = lxor(c, items[i], items[i + 1])
            nxt.append(lxor(c, items[i], land(c, cb[lvl], diff), allow_neg_out=(len(items) > 2)))
        if len(items) % 2:
            nxt.append(items[-1])
        items = nxt
        lvl += 1
    out_lit = items[0]
    assert out_lit[1] == 0
    return c, [x[0] for x in q2_out + [a0]] + [out_lit[0]], subsets


# ----------------------------------------------------------------------------- embedded full-wire ODC scanner
def _eval_g(t, a, b_, mask):
    out = 0
    if t & 1: out |= (~a) & (~b_)
    if t & 2: out |= (~a) & b_
    if t & 4: out |= a & (~b_)
    if t & 8: out |= a & b_
    return out & mask


def _full_odc_check(circ, outputs, input_cols, n_vecs, full=True):
    """Exact bit-sliced single-gate ODC check over {0, 1, w, ~w} (plus absorbable NOTs) on all reachable gates."""
    nodes = circ.nodes
    out_list = list(outputs)
    out_set = set(out_list)
    reach = set()
    st = [u for u in out_list if u >= 0]
    while st:
        u = st.pop()
        if u < 0 or u in reach:
            continue
        reach.add(u)
        nd = nodes[u]
        if nd[0] == "g":
            if nd[2] >= 0: st.append(nd[2])
            if nd[3] >= 0: st.append(nd[3])
        elif nd[0] == "not":
            if nd[1] >= 0: st.append(nd[1])
    reach_sorted = sorted(reach)
    consumers = {u: [] for u in reach}
    for u in reach_sorted:
        nd = nodes[u]
        if nd[0] == "g":
            if nd[2] >= 0: consumers[nd[2]].append(u)
            if nd[3] >= 0: consumers[nd[3]].append(u)
        elif nd[0] == "not":
            if nd[1] >= 0: consumers[nd[1]].append(u)

    desc_cache, reach_outs = {}, {}
    for u in reach_sorted:
        if nodes[u][0] not in ("g", "not"):
            continue
        q = list(consumers[u])
        seen = set(q)
        while q:
            x = q.pop()
            for y in consumers[x]:
                if y not in seen:
                    seen.add(y)
                    q.append(y)
        desc_cache[u] = sorted(seen)
        reach_outs[u] = [w for w in out_list if w == u or w in seen]

    mask = (1 << n_vecs) - 1
    val = {ZERO: 0, ONE: mask}
    for w, col in zip(circ.inputs, input_cols):
        val[w] = col & mask
    for u in reach_sorted:
        if u in val:
            continue
        nd = nodes[u]
        if nd[0] == "g":
            val[u] = _eval_g(nd[1], val[nd[2]], val[nd[3]], mask)
        elif nd[0] == "not":
            val[u] = (~val[nd[1]]) & mask
    orig_out = {w: val[w] for w in out_list if w >= 0}

    def diff_mask(g, new_bits):
        if new_bits == val[g]:
            return 0
        mv = {g: new_bits}
        for u in desc_cache[g]:
            nd = nodes[u]
            if nd[0] == "g":
                nv = _eval_g(nd[1], mv.get(nd[2], val[nd[2]]), mv.get(nd[3], val[nd[3]]), mask)
            elif nd[0] == "not":
                nv = (~mv.get(nd[1], val[nd[1]])) & mask
            else:
                continue
            if nv != val[u]:
                mv[u] = nv
        d = 0
        for w in reach_outs[g]:
            if w >= 0:
                v2 = mv.get(w, val[w])
                if v2 != orig_out[w]:
                    d |= (v2 ^ orig_out[w])
        return d

    MASK64 = (1 << 64) - 1
    avail = [u for u in reach_sorted if nodes[u][0] != "c"]
    val64 = {u: val[u] & MASK64 for u in avail}
    nval = {u: (~val[u]) & mask for u in avail}
    nval64 = {u: nval[u] & MASK64 for u in avail}

    removable = 0
    for g in reach_sorted:
        nd = nodes[g]
        if nd[0] not in ("g", "not"):
            continue
        obs = diff_mask(g, (~val[g]) & mask)
        vg = val[g]
        is_po = g in out_set
        if (vg & obs) == 0 or (((~vg) & mask) & obs) == 0:
            removable += 1
            continue
        if nd[0] == "not":
            a = nd[1]
            if ((vg ^ val[a]) & obs) == 0:
                removable += 1
                continue
            if (not is_po) and consumers[g] and all(nodes[x][0] == "g" for x in consumers[g]):
                removable += 1
            continue
        a, b_ = nd[2], nd[3]
        allow_neg = (not is_po) and all(nodes[x][0] == "g" for x in consumers[g])
        cands = [val[a], val[b_]] + ([nval[a], nval[b_]] if allow_neg else [])
        if any(((vg ^ bits) & obs) == 0 for bits in cands):
            removable += 1
            continue
        if full:
            dset = set(desc_cache[g]) | {g, a, b_}
            obs64 = obs & MASK64
            vg64 = vg & MASK64
            for w in avail:
                if w in dset:
                    continue
                if ((vg64 ^ val64[w]) & obs64) == 0 and ((vg ^ val[w]) & obs) == 0:
                    removable += 1
                    break
                if allow_neg and ((vg64 ^ nval64[w]) & obs64) == 0 and ((vg ^ nval[w]) & obs) == 0:
                    removable += 1
                    break
    return removable


# ----------------------------------------------------------------------------- exact bit-level simulator
def _b11_sim(u, v, su, sv, B):
    mask = (1 << B) - 1
    sm = u + v
    v_inv = ((1 << (B - 1)) - 1) ^ v
    d_raw = u + v_inv
    d_car = d_raw >> (B - 1)
    df = ((d_raw & ((1 << (B - 1)) - 1)) + 1) if d_car else ((1 << (B - 1)) | (d_raw & ((1 << (B - 1)) - 1)))
    if su == 0 and sv == 0: return sm, df
    if su == 0 and sv == 1: return df, sm
    if su == 1 and sv == 0: return df ^ mask, sm ^ mask
    return sm ^ mask, df ^ mask


def _add1c_sim(u, v, B):
    s = u + v
    return ((s & ((1 << B) - 1)) + (s >> B)) & ((1 << B) - 1)


def _b22_sim(u, v, B):
    mask = (1 << B) - 1
    return _add1c_sim(u, v, B), _add1c_sim(u, v ^ mask, B)


def _preprocess_sim(x_arr, m, B, sid):
    N = 1 << (m - 1)
    cur = [0] * N
    for k in range(N // 2):
        s0, s1 = 2 * k, 2 * k + 1
        su = 0 if sid == 1 else quad_sign_of_s(s0)
        sv = 0 if sid == 1 else quad_sign_of_s(s1)
        cur[s0], cur[s1] = _b11_sim(x_arr[s0], x_arr[s1], su, sv, B)
    for st in range(1, m - 1):
        step = 1 << st
        nxt = [0] * N
        for base in range(0, N, 2 * step):
            for off in range(step):
                nxt[base + off], nxt[base + step + off] = _b22_sim(cur[base + off], cur[base + step + off], B)
        cur = nxt
    return cur


# ----------------------------------------------------------------------------- small_case_test (rules §8.5)
def small_case_test():
    checked = 0

    # 1. Exact Krawtchouk cone-delta identity on EVERY (m, r) in FAMILY_SPECS and EVERY t in [0..m]
    for (m, r), spec in FAMILY_SPECS.items():
        fs = spec["f"]
        assert len(fs) == r + 1 and fs[-1] == 1 and all(x != 0 for x in fs)
        max_sh = max(sh for fg in set(fs) for _, sh in naf_terms(fg))
        assert max_sh < spec["B_min"], ((m, r), max_sh, spec["B_min"])
        for t in range(m + 1):
            lhs = sum(fs[s] * krawtchouk(m, s, t) for s in range(r + 1))
            rhs = cone_poly(r, t)
            assert Fraction(lhs) == rhs, ((m, r), t, lhs, rhs)
            if t % 2 == 0:
                q_sgn = 1 if (((t * (t - 1)) // 2) & 1) == 0 else -1
                val = (1 + q_sgn) * lhs
                want = (1 << (3 * r + 1)) if t == 0 else 0
                assert val == want, ((m, r), t, val, want)
            checked += 1

    # 2. Exhaustive primitive verification: butterfly_11 (all 4 signs), butterfly_22, add_1c, final_add_2x
    for B in (4, 6):
        M = (1 << B) - 1
        c = Circuit()
        uw = [(c.input(), 0) for _ in range(B)]
        vw = [(c.input(), 0) for _ in range(B)]
        ow = final_add_2x(c, uw, vw)
        outs = [w for w, ng in ow]
        assert all(ng == 0 for _, ng in ow) and c.size(outs) == 7 * B - 7
        if B == 4:
            for u in range(1 << B):
                for v in range(1 << B):
                    s_mod = (u + v) % M
                    if s_mod % 2 == 0:
                        got = from_bits(c.evaluate(bits_of(u, B) + bits_of(v, B), outs))
                        assert got == s_mod // 2
                        checked += 1
        for su in (0, 1):
            for sv in (0, 1):
                cb = Circuit()
                u1 = [(cb.input(), 0) for _ in range(B - 1)]
                v1 = [(cb.input(), 0) for _ in range(B - 1)]
                a, b = butterfly_11(cb, u1, v1, su, sv)
                outs_b = [w for w, _ in a + b]
                assert cb.size(outs_b) == 11 * B - 18
                if B == 4:
                    for u in range(1 << (B - 1)):
                        for v in range(1 << (B - 1)):
                            ev = cb.evaluate(bits_of(u, B - 1) + bits_of(v, B - 1), outs_b)
                            ga = from_bits([ev[j] ^ a[j][1] for j in range(B)])
                            gb = from_bits([ev[B + j] ^ b[j][1] for j in range(B)])
                            sa, sb = _b11_sim(u, v, su, sv, B)
                            assert ga == sa and gb == sb
                            ua = -u if su else u
                            vb = -v if sv else v
                            assert ga % M == (ua + vb) % M and gb % M == (ua - vb) % M
                            checked += 1

    # 3. Exhaustive Preprocess_1 and Preprocess_2 verification + FULL ODC == 0 at (m=3, B=4) (all 4096 DBs)
    for sid in (1, 2):
        cp, outs_p = build_preprocess(3, 4, sid)
        assert cp.size(outs_p) == closed_form_GP(3, 4)
        n_in = len(cp.inputs)  # 4 * 3 = 12 bits -> 4096 exhaustive DBs
        n_tot = 1 << n_in
        cols = []
        for bi in range(n_in):
            step = 1 << bi
            pat, plen = ((1 << step) - 1) << step, step << 1
            while plen < n_tot:
                pat |= pat << plen
                plen <<= 1
            cols.append(pat & ((1 << n_tot) - 1))
        assert _full_odc_check(cp, outs_p, cols, n_tot, full=True) == 0
        # Exhaustive functional check of Preprocess_sid at (m=3, B=4) across ALL 4096 databases
        mask_p = (1 << n_tot) - 1
        val_p = {ZERO: 0, ONE: mask_p}
        for w_in, col in zip(cp.inputs, cols):
            val_p[w_in] = col
        for idx_n, nd in enumerate(cp.nodes):
            if nd[0] == "g":
                val_p[idx_n] = _eval_g(nd[1], val_p[nd[2]], val_p[nd[3]], mask_p)
            elif nd[0] == "not":
                val_p[idx_n] = (~val_p[nd[1]]) & mask_p
        for db_int in range(n_tot):
            db = [(db_int >> (3 * k)) & 7 for k in range(4)]
            want = _preprocess_sim(db, 3, 4, sid)
            for y in range(4):
                got_y = sum((((val_p[outs_p[4 * y + bit]] >> db_int) & 1) << bit) for bit in range(4))
                assert got_y == want[y], (sid, db_int, y, got_y, want[y])
            checked += 4
        # Verify exact closed-form GP at (m=4, B=4) and (m=5, B=4)
        for mm in (4, 5):
            cp2, outs2 = build_preprocess(mm, 4, sid)
            assert cp2.size(outs2) == closed_form_GP(mm, 4)
            checked += 1

    # 4. Exhaustive Query verification + FULL ODC == 0 at m = 5, 7 (ALL 2^{2(m-1)} valid (s, z)!), exact size for all FAMILY_SPECS
    for m in (5, 7):
        cq, sw, zw, outs_q = build_query(m)
        assert cq.size(outs_q) == closed_form_GQ(m)
        n_in = len(cq.inputs)  # 2*(m-1): 8 bits (256) for m=5, 12 bits (4096) for m=7
        n_tot = 1 << n_in
        cols = []
        for bi in range(n_in):
            step = 1 << bi
            pat, plen = ((1 << step) - 1) << step, step << 1
            while plen < n_tot:
                pat |= pat << plen
                plen <<= 1
            cols.append(pat & ((1 << n_tot) - 1))
        assert _full_odc_check(cq, outs_q, cols, n_tot, full=True) == 0
        # Exhaustive bit-sliced functional check across ALL 2^{2(m-1)} (s, z) pairs!
        mask_q = (1 << n_tot) - 1
        val_q = {ZERO: 0, ONE: mask_q}
        for w_in, col in zip(cq.inputs, cols):
            val_q[w_in] = col
        for idx_n, nd in enumerate(cq.nodes):
            if nd[0] == "g":
                val_q[idx_n] = _eval_g(nd[1], val_q[nd[2]], val_q[nd[3]], mask_q)
            elif nd[0] == "not":
                val_q[idx_n] = (~val_q[nd[1]]) & mask_q
        n_s = 1 << (m - 1)
        for v_all in range(n_tot):
            sv = v_all & (n_s - 1)
            zv = v_all >> (m - 1)
            a0v = sv.bit_count() & 1
            want_q2 = zv ^ (sv ^ ((n_s - 1) if a0v else 0))
            got_q2 = sum((((val_q[outs_q[j]] >> v_all) & 1) << j) for j in range(m - 1))
            got_a0 = (val_q[outs_q[m - 1]] >> v_all) & 1
            assert got_q2 == want_q2 and got_a0 == a0v, (m, sv, zv, got_q2, want_q2, got_a0, a0v)
            checked += m
    for (m, r) in FAMILY_SPECS:
        cq, _, _, outs_q = build_query(m)
        assert cq.size(outs_q) == closed_form_GQ(m)
        checked += 1

    # 5. Answer address distinctness & NOT count for small (m, r) = (11, 2), (15, 3)
    for m, r in ((11, 2), (15, 3)):
        ca, q, nq, subsets, norm_offs = build_answer_addrs(m, r)
        assert ca.size(nq) == m - 1 and len(norm_offs) == V(m, r)
        checked += len(norm_offs)

    # 6. Exhaustive FULL ODC == 0 on NAF folding R + c*Y for ALL distinct headline coefficients (B=6 exhaustive + B=10 unwrapped)
    for val in (-3, -7, 29, 37, -91, 367):
        terms = naf_terms(val)
        # B = 6 exhaustive over all 4096 (R, Y) pairs
        B = 6
        M = (1 << B) - 1
        cf = Circuit()
        Rw = [(cf.input(), 0) for _ in range(B)]
        Yw = [(cf.input(), 0) for _ in range(B)]
        acc = Rw
        for sgn, sh in terms:
            w = rotL(Yw, sh)
            if sgn < 0: w = [lnot(x) for x in w]
            acc = add_1c(cf, acc, w)
        outs_f = [x[0] for x in acc]
        assert cf.size(outs_f) == len(terms) * (7 * B - 4)
        n_tot = 1 << (2 * B)
        cols = []
        for bi in range(2 * B):
            step = 1 << bi
            pat, plen = ((1 << step) - 1) << step, step << 1
            while plen < n_tot:
                pat |= pat << plen
                plen <<= 1
            cols.append(pat & ((1 << n_tot) - 1))
        assert _full_odc_check(cf, outs_f, cols, n_tot, full=True) == 0
        # B = 10 unwrapped (all shifts < B) on 4096 random + targeted full-carry-chain (R, Y) pairs
        B10 = 10
        M10 = (1 << B10) - 1
        cf10 = Circuit()
        Rw10 = [(cf10.input(), 0) for _ in range(B10)]
        Yw10 = [(cf10.input(), 0) for _ in range(B10)]
        acc10 = Rw10
        for sgn, sh in terms:
            w = rotL(Yw10, sh)
            if sgn < 0: w = [lnot(x) for x in w]
            acc10 = add_1c(cf10, acc10, w)
        outs10 = [x[0] for x in acc10]
        assert cf10.size(outs10) == len(terms) * (7 * B10 - 4)
        rng_f = random.Random(500 + val)
        pairs = [(rng_f.randrange(0, 1 << B10), rng_f.randrange(0, 1 << B10)) for _ in range(4096)]
        pref = 0
        for sgn, sh in terms:
            for yv in (1, 2, 3, 5, 7, 15, M10 - 1, M10):
                term_v = ((yv << sh) | (yv >> (B10 - sh))) & M10 if sh % B10 else yv
                if sgn < 0:
                    term_v ^= M10
                for s0_want in (M10 - 1, (1 << (B10 - 1)) - 1, (1 << (B10 - 2)) - 1, M10):
                    cur_acc = (1 << B10) + s0_want - term_v
                    if 0 <= cur_acc <= M10:
                        rv = (cur_acc - pref * yv) % M10
                        pairs.append((rv, yv))
                        if rv == 0:
                            pairs.append((M10, yv))
            pref += sgn * (1 << sh)
        n_v = len(pairs)
        cols10 = [0] * (2 * B10)
        for idx, (rv, yv) in enumerate(pairs):
            if idx < 64:
                ev = cf10.evaluate(bits_of(rv, B10) + bits_of(yv, B10), outs10)
                got = from_bits([ev[j] ^ acc10[j][1] for j in range(B10)]) % M10
                assert got == (rv + val * yv) % M10
            for j in range(B10):
                if (rv >> j) & 1: cols10[j] |= 1 << idx
                if (yv >> j) & 1: cols10[B10 + j] |= 1 << idx
        assert _full_odc_check(cf10, outs10, cols10, n_v, full=True) == 0
        checked += n_tot + n_v

    # 7. Joint Query + Reconstruct exact gate count + real-Preprocess retrieval + FULL ODC == 0 (zero Query/Reconstruct overlap!)
    for m, r, B, n_vecs, run_odc in [(11, 2, 4, 2048, True), (15, 3, 4, 64, False)]:
        c_rec, outs_rec, subsets = build_reconstruct(m, r, B)
        assert c_rec.size(outs_rec) == closed_form_GQ(m) + closed_form_GR(m, r, B)
        norm_offs = [
            (sum(1 << p for p in E) >> 1) ^ (((1 << (m - 1)) - 1) if (0 in E) else 0)
            for E in subsets
        ]
        rng = random.Random(900 + m)
        N = 1 << (m - 1)
        c_w = (B - 2).bit_length()
        n_dbs = 32 if m <= 11 else 4
        dbs = [[0] * N, [(1 << (B - 1)) - 1] * N] + [
            [rng.randrange(0, 1 << (B - 1)) for _ in range(N)] for _ in range(n_dbs - 2)
        ]
        pre = [(_preprocess_sim(db, m, B, 1), _preprocess_sim(db, m, B, 2)) for db in dbs]
        cols = [0] * len(c_rec.inputs)
        for idx in range(n_vecs):
            db_i = idx % len(dbs)
            db = dbs[db_i]
            T1, T2 = pre[db_i]
            sv = rng.randrange(0, N)
            a0v = sv.bit_count() & 1
            zv = rng.randrange(0, N)
            cv = rng.randrange(0, B - 1)
            q2v = zv ^ (sv ^ ((N - 1) if a0v else 0))
            A1v = [T1[zv ^ nu] for nu in norm_offs]
            A2v = [T2[q2v ^ nu] for nu in norm_offs]
            bits = bits_of(sv, m - 1) + bits_of(zv, m - 1) + bits_of(cv, c_w)
            for word in A1v: bits += bits_of(word, B)
            for word in A2v: bits += bits_of(word, B)
            if idx < 64:
                ev = c_rec.evaluate(bits, outs_rec)
                assert from_bits(ev[:m - 1]) == q2v and ev[m - 1] == a0v and ev[m] == ((db[sv] >> cv) & 1)
                checked += 1
            if run_odc:
                for k_i, bit in enumerate(bits):
                    if bit:
                        cols[k_i] |= 1 << idx
        if run_odc:
            assert _full_odc_check(c_rec, outs_rec, cols, n_vecs, full=True) == 0
            checked += n_vecs

    # Verify exact m + 2r - 4 Query -> Reconstruct linear wire reuse & 0 tau collisions across all FAMILY_SPECS
    for (m_q, r_q) in FAMILY_SPECS:
        n_q = m_q - 1; a0_q = (1 << n_q) - 1
        qm = {(1 << (jj + 1)) - 1 for jj in range(1, n_q)} | {a0_q ^ (1 << jj) for jj in range(n_q - 1)}
        assert len(qm) == 2 * m_q - 4
        reused_q = [v for v in qm if v != a0_q and (v.bit_count() <= r_q or (a0_q ^ v).bit_count() <= r_q - 1)]
        assert len(reused_q) == m_q + 2 * r_q - 4
        # Check remaining 2r+2 Query prefix wires have weight in [r+1..3r+2] and start at bit 0 (disjoint from tau_block!)
        rem_q = [v for v in qm if v != a0_q and v not in reused_q]
        assert len(rem_q) == 2 * r_q + 2 and all((v & 1) == 1 and r_q + 1 <= v.bit_count() <= 3 * r_q + 2 for v in rem_q)
        checked += 1

    # 8. Machine-check Lemma 4 (16-coset & 8-coset bounded surjectivity) and Lemma 5 closed-form tables
    def _eval_fault(circ, vals, outs_lit, fn, fm):
        val = {ZERO: 0, ONE: 1}
        for idx_i, xv in zip(circ.inputs, vals):
            val[idx_i] = xv
        for idx_n, nd in enumerate(circ.nodes):
            if idx_n == fn:
                va, vb = val[nd[2]], val[nd[3]]
                val[idx_n] = {"0": 0, "1": 1, "a": va, "~a": 1 - va, "b": vb, "~b": 1 - vb}[fm]
            elif nd[0] == "g":
                val[idx_n] = (nd[1] >> (2 * val[nd[2]] + val[nd[3]])) & 1
            elif nd[0] == "not":
                val[idx_n] = 1 - val[nd[1]]
        return [val[w] ^ ng for w, ng in outs_lit]

    # 8a. Verify 8*V(m, r) < 2^{m-1} across the entire theorem range
    for (m, r) in FAMILY_SPECS:
        assert 8 * V(m, r) < (1 << (m - 1))
        checked += 1

    # 8b. Verify Lemma 4 explicit 16-coset & 8-coset bounded surjectivity at (m=11, r=2, B=4)
    m4, r4, B4 = 11, 2, 4
    M4, N4 = (1 << B4) - 1, 1 << (m4 - 1)
    _, _, _, _, noffs4 = build_answer_addrs(m4, r4)
    Y4 = set(noffs4)
    inv2_4 = (M4 + 1) // 2

    def _decomp3(target, fixed_v, lo, hi):
        need = (target - fixed_v) % M4
        s = 3 * lo + ((need - 3 * lo) % M4)
        assert s <= 3 * hi
        rem, span = s - 3 * lo, hi - lo
        c1 = lo + min(rem, span); rem -= (c1 - lo)
        c2 = lo + min(rem, span); rem -= (c2 - lo)
        c3 = lo + rem
        return c1, c2, c3

    def _find_y34(span_base):
        f3 = {y ^ u for y in Y4 for u in span_base}
        y3 = next(v for v in range(N4) if v not in f3)
        s3 = span_base | {u ^ y3 for u in span_base}
        f4 = {y ^ u for y in Y4 for u in s3}
        y4 = next(v for v in range(N4) if v not in f4)
        return y3, y4

    yL4, yR4 = noffs4[1], noffs4[12]
    y3_4, y4_4 = _find_y34({0, yL4, yR4, yL4 ^ yR4})
    scale4 = pow(inv2_4, m4 - 3, M4)
    q_signs4 = [(-1 if quad_sign_of_s(s) else 1) for s in range(N4)]
    Q_hat4 = [w % M4 for w in _preprocess_sim([1] * N4, m4, B4, 2)]
    for x0 in (0, (1 << (B4 - 1)) - 1):
        for tL, tR in ((1, 13), (11, 5)):
            # Server 1 (16-coset)
            c_tbl = {}
            for ii in (0, 1):
                for jj in (0, 1):
                    Si = ((tL if ii == 0 else -tL) + (tR if jj == 0 else -tR)) * scale4 % M4
                    c0 = x0 if (ii, jj) == (0, 0) else 0
                    c1, c2, c3 = _decomp3(Si, c0, 0, (1 << (B4 - 1)) - 1)
                    c_tbl[(ii, jj, 0, 0)], c_tbl[(ii, jj, 0, 1)] = c0, c1
                    c_tbl[(ii, jj, 1, 0)], c_tbl[(ii, jj, 1, 1)] = c2, c3
            db1 = [c_tbl[((s & yL4).bit_count() & 1, (s & yR4).bit_count() & 1,
                          (s & y3_4).bit_count() & 1, (s & y4_4).bit_count() & 1)] for s in range(N4)]
            assert db1[0] == x0 and all(0 <= v < (1 << (B4 - 1)) for v in db1)
            T1 = [w % M4 for w in _preprocess_sim(db1, m4, B4, 1)]
            assert T1[yL4] == tL and T1[yR4] == tR and all(T1[y] == 0 for y in Y4 - {yL4, yR4})
            # Server 2 (16-coset with symmetric centered offset)
            c0_2 = (1 << (B4 - 2)) - 1 if x0 == 0 else (1 << (B4 - 2))
            lo2, hi2 = -((1 << (B4 - 2)) - 1), (1 << (B4 - 2)) - 1
            eL = (tL - c0_2 * Q_hat4[yL4]) % M4
            eR = (tR - c0_2 * Q_hat4[yR4]) % M4
            e_tbl = {}
            for ii in (0, 1):
                for jj in (0, 1):
                    Si = ((eL if ii == 0 else -eL) + (eR if jj == 0 else -eR)) * scale4 % M4
                    e0 = (x0 - c0_2) if (ii, jj) == (0, 0) else 0
                    e1, e2, e3 = _decomp3(Si, e0, lo2, hi2)
                    e_tbl[(ii, jj, 0, 0)], e_tbl[(ii, jj, 0, 1)] = e0, e1
                    e_tbl[(ii, jj, 1, 0)], e_tbl[(ii, jj, 1, 1)] = e2, e3
            db2 = [c0_2 + q_signs4[s] * e_tbl[((s & yL4).bit_count() & 1, (s & yR4).bit_count() & 1,
                   (s & y3_4).bit_count() & 1, (s & y4_4).bit_count() & 1)] for s in range(N4)]
            assert db2[0] == x0 and all(0 <= v < (1 << (B4 - 1)) for v in db2)
            T2 = [w % M4 for w in _preprocess_sim(db2, m4, B4, 2)]
            assert T2[yL4] == tL and T2[yR4] == tR and all(T2[y] == (c0_2 * Q_hat4[y]) % M4 for y in Y4 - {yL4, yR4})
            checked += 2

    # 8c. Verify Lemma 5 closed-form +-2^t mod-M witnesses for add_1c & final_add_2x at B = 4, 8
    for Bw in (4, 8):
        Mw = (1 << Bw) - 1
        # add_1c exact closed-form table: every gate & replacement induces delta = +-2^t (mod M)!
        ca1 = Circuit()
        ua = [(ca1.input(), 0) for _ in range(Bw)]
        va = [(ca1.input(), 0) for _ in range(Bw)]
        oa = add_1c(ca1, ua, va, final_pos=True)
        pairs_a = set()
        for j in range(Bw):
            q = (j + 2) % Bw
            cands = [(1 << q, 1 << q), (1 << ((j + 1) % Bw), 1 << ((j + 3) % Bw)),
                     (1 << j, 1 << q), (1 << q, 1 << j), (1 << j, 1 << j)]
            if j >= 1:
                cands += [(1 << (j - 1), 1 << (j - 1)), ((1 << j) | (1 << (j - 1)), 1 << (j - 1))]
            if j == 0:
                cands += [(1 << (Bw - 1), 1 << (Bw - 1)), ((1 << (Bw - 1)) | 1, 1 << (Bw - 1))]
            elif j <= Bw - 2:
                cands += [((1 << (Bw - 1)) | ((1 << j) - 1), 1 << (Bw - 1)),
                          ((1 << (Bw - 1)) | 1, (1 << (Bw - 1)) | ((1 << (j + 1)) - 2))]
            else:
                cands += [((1 << (Bw - 1)) | 1, Mw - 1)]
            for uu, vv in cands:
                if 1 <= uu <= Mw - 1 and 1 <= vv <= Mw - 1 and (uu + vv) % Mw != 0:
                    pairs_a.add((uu, vv))
        for g in [i for i, nd in enumerate(ca1.nodes) if nd[0] == "g"]:
            for fm in ("0", "1", "a", "~a", "b", "~b"):
                ok_p2 = False
                for uu, vv in pairs_a:
                    ob = from_bits(_eval_fault(ca1, bits_of(uu, Bw) + bits_of(vv, Bw), oa, g, fm)) % Mw
                    d = (ob - (uu + vv)) % Mw
                    if d != 0 and ((d & (d - 1)) == 0 or ((Mw - d) & ((Mw - d) - 1)) == 0):
                        ok_p2 = True
                        break
                assert ok_p2, (Bw, g, fm)
                checked += 1
        # final_add_2x exact closed-form table on valid pairs (u + v) % M even + (M, M)!
        cf2 = Circuit()
        uf = [(cf2.input(), 0) for _ in range(Bw)]
        vf = [(cf2.input(), 0) for _ in range(Bw)]
        of = final_add_2x(cf2, uf, vf)
        pairs_f = {(Mw, Mw)}
        def _add_vf(uu, vv):
            if 1 <= uu <= Mw - 1 and 1 <= vv <= Mw - 1 and ((uu + vv) % Mw) % 2 == 0:
                pairs_f.add((uu, vv))
        for uu, vv in ((2, 2), (1, 1), (1, Mw - 1), (Mw - 1, 1),
                       (1 << (Bw - 1), (1 << (Bw - 1)) | 1), ((1 << (Bw - 1)) | 1, 1 << (Bw - 1))):
            _add_vf(uu, vv)
        for j in range(1, Bw):
            if j < Bw - 1:
                for uu, vv in ((1 << j, 1 << j), (1 << j, 1 << (Bw - 1)), (1 << (Bw - 1), 1 << j),
                               (1 << (j - 1), 1 << (j - 1)), ((1 << j) | (1 << (j - 1)), 1 << (j - 1)),
                               (1 << (j - 1), (1 << j) | (1 << (j - 1))),
                               (2 if j != 1 else 4, 2 if j != 1 else 4),
                               ((1 << (Bw - 1)) | ((1 << j) - 1), 1 << (Bw - 1)),
                               (1 << (Bw - 1), (1 << (Bw - 1)) | ((1 << j) - 1))):
                    _add_vf(uu, vv)
                if j <= Bw - 2:
                    _add_vf((1 << (Bw - 1)) | 1, (1 << (Bw - 1)) | ((1 << (j + 1)) - 2))
            else:
                for uu, vv in ((1 << (Bw - 1), 2), (2, 1 << (Bw - 1)), ((1 << (Bw - 1)) | 1, 1 << (Bw - 1)),
                               (1 << (Bw - 2), 1 << (Bw - 2)), ((1 << (Bw - 1)) | (1 << (Bw - 2)) | 1, 1 << (Bw - 2)),
                               (1 << (Bw - 2), (1 << (Bw - 1)) | (1 << (Bw - 2)) | 1),
                               ((1 << (Bw - 1)) | (1 << (Bw - 2)), (1 << (Bw - 1)) | (1 << (Bw - 2)) | 1),
                               ((1 << (Bw - 1)) | 1, Mw - 1)):
                    _add_vf(uu, vv)
        for g in [i for i, nd in enumerate(cf2.nodes) if nd[0] == "g"]:
            for fm in ("0", "1", "a", "~a", "b", "~b"):
                ok_f = False
                for uu, vv in pairs_f:
                    ob = from_bits(_eval_fault(cf2, bits_of(uu, Bw) + bits_of(vv, Bw), of, g, fm))
                    if ob != (((uu + vv) % Mw) >> 1):
                        ok_f = True
                        break
                assert ok_f, (Bw, g, fm)
                checked += 1

    # 8d. Verify tau_block top-level 12 gates on all 64 even-parity 7-bit tuples
    ct = Circuit()
    ut = [(ct.input(), 0) for _ in range(7)]
    pt = lxor(ct, ut[2], ut[3])
    qt = land(ct, ut[2], ut[3])
    for j in (4, 5):
        qt = lxor(ct, qt, land(ct, pt, ut[j]))
        pt = lxor(ct, pt, ut[j])
    qt = lxor(ct, qt, land(ct, pt, ut[6]))
    tau_top = lxor(ct, qt, lor(ct, ut[0], ut[1]), allow_neg_out=False)
    even7 = [bits_of(xv, 7) for xv in range(128) if xv.bit_count() % 2 == 0]
    for g in [i for i, nd in enumerate(ct.nodes) if nd[0] == "g"]:
        for fm in ("0", "1", "a", "~a", "b", "~b"):
            assert any(_eval_fault(ct, v7, [tau_top], g, fm)[0] != ct.evaluate(v7, [tau_top[0]])[0] for v7 in even7)
            checked += 1

    # 8e. Verify Section 5E wire-separation lemmas:
    #   (i) Exact bent identity Q(y) = (-1)^{r+1+C(|y|+1,2)} * 2^{2r+1} and disjoint-pair decoupling at (11, 2, 4)
    for y in range(N4):
        wt = y.bit_count()
        want_q = ((-1 if ((r4 + 1 + (wt * (wt + 1)) // 2) & 1) else 1) * (1 << (2 * r4 + 1))) % M4
        assert Q_hat4[y] == want_q
    uL4 = yL4 if yL4.bit_count() <= r4 else (yL4 ^ (N4 - 1))
    uR4 = yR4 if yR4.bit_count() <= r4 else (yR4 ^ (N4 - 1))
    F4 = [j for j in range(m4 - 1) if ((uL4 | uR4) >> j) & 1]
    for j in range(m4 - 1):
        if len(F4) == 2 * r4: break
        if j not in F4: F4.append(j)
    rem4 = [j for j in range(m4 - 1) if j not in F4]
    pairs4 = [(rem4[2 * i], rem4[2 * i + 1]) for i in range(r4 + 1)]
    base_db4 = [1 << (B4 - 2)] * N4
    T2_const4 = _preprocess_sim(base_db4, m4, B4, 2)
    assert all(1 <= T2_const4[y] <= M4 - 1 for y in Y4)
    rng4 = random.Random(2026)
    f4 = [rng4.randint(-((1 << (B4 - 2)) - 1), (1 << (B4 - 2)) - 1) for _ in range(1 << (2 * r4))]
    db_dec4 = list(base_db4)
    for s in range(N4):
        if all(((s >> a) & 1) == ((s >> b) & 1) for a, b in pairs4):
            sF = sum((((s >> F4[k]) & 1) << k) for k in range(2 * r4))
            db_dec4[s] += f4[sF]
    T2_dec4 = _preprocess_sim(db_dec4, m4, B4, 2)
    assert all(T2_dec4[y] == T2_const4[y] for y in Y4)
    checked += len(Y4)

    #   (ii) REAL Walsh-transform verification of §5E(4) Disjoint-Pair Decoupling (exact c_L, c_R 2^{4r} absorption!)
    #        at (11, 2, 64) (group-tree + NAF-fold) AND (15, 3, 64) (2nd NAF fold of G_{-3} with c_L=1, c_R=1, alpha'=5),
    #        plus exact 11-pair closed-form check at B = 64 across all FAMILY_SPECS configs
    B64, M64 = 64, (1 << 64) - 1
    ca64 = Circuit()
    ua64 = [(ca64.input(), 0) for _ in range(B64)]
    va64 = [(ca64.input(), 0) for _ in range(B64)]
    add_1c(ca64, ua64, va64, final_pos=True)
    gates64 = [i for i, nd in enumerate(ca64.nodes) if nd[0] == "g"]
    def _eval_add1c_circ64(uu, vv, seen_g):
        val = {ZERO: 0, ONE: 1}
        for idx_i, xv in zip(ca64.inputs, bits_of(uu, B64) + bits_of(vv, B64)): val[idx_i] = xv
        for idx_n, nd in enumerate(ca64.nodes):
            if nd[0] == "g":
                gv = (nd[1] >> (2 * val[nd[2]] + val[nd[3]])) & 1
                val[idx_n] = gv; seen_g[idx_n] |= 1 << gv
            elif nd[0] == "not":
                val[idx_n] = 1 - val[nd[1]]

    def _fwht64(arr_in):
        aa = list(arr_in)
        stp = 1
        while stp < len(aa):
            for bs in range(0, len(aa), 2 * stp):
                for of in range(stp):
                    xx, yy = aa[bs + of], aa[bs + stp + of]
                    aa[bs + of], aa[bs + stp + of] = xx + yy, xx - yy
            stp <<= 1
        return [vv % M64 for vv in aa]

    # Real FWHT check at (11, 2, 64) [group-tree + NAF-fold] and (15, 3, 64) [2nd NAF fold of G_{-3}: c_L=1, c_R=1, alpha'=5]
    for (md, rd, mode_d) in ((11, 2, "gt"), (11, 2, "naf1"), (15, 3, "naf2")):
        Nd = 1 << (md - 1)
        by_wd = {dd: [] for dd in range(rd + 1)}
        for dd in range(rd + 1):
            for E in combinations(range(md), dd):
                by_wd[dd].append((sum(1 << p for p in E) >> 1) ^ ((Nd - 1) if (0 in E) else 0))
        Y_d = [y for dd in range(rd + 1) for y in by_wd[dd]]
        pairs_d = [(1 << (2 * rd + 2 * ii)) | (1 << (2 * rd + 2 * ii + 1)) for ii in range(rd + 1)]
        H_d = [sv for sv in range(Nd) if all(((sv & dp).bit_count() & 1) == 0 for dp in pairs_d)]
        qs_d = [-1 if quad_sign_of_s(sv) else 1 for sv in range(Nd)]
        if mode_d == "gt":
            yLd, yRd = 0b0011, 0b1100
            s2_d, e_d, cL_d, cR_d, al_d = 1, 0, 0, 0, 0
        elif mode_d == "naf1":
            yLd, yRd = 0b0011, 0
            s2_d, e_d, cL_d, cR_d, al_d = -1, 1, 0, 1, 3  # C(3,1) = 3 weight-2 aliases in G_0
        else:
            yLd, yRd = 0b000111, 0
            s2_d, e_d, cL_d, cR_d, al_d = -1, 2, 1, 1, 5  # C(4,1)=4 aliases + alpha_prev=1
        ks_d = [
            (2, s2_d * 4), (8, s2_d * 16), (-2, -s2_d * 4), (-8, -s2_d * 16),
            (2, -s2_d * 4), (1 << (e_d + 4), -s2_d * (1 << (e_d + 5))),
            ((1 << (B64 - 1 - 3 * rd)) + (1 << (e_d + 1)), -s2_d * 2),
            (1 << (B64 - 3 * rd), -s2_d * 2), (1 << (B64 - 3 * rd), -s2_d * 4),
            (-2, s2_d * 4), (-2, s2_d * 2),
        ]
        seen_d = {g: 0 for g in gates64}
        prev_t2d = None
        for Kt, St in ks_d:
            Sv = St - cR_d * (1 << rd)
            Dv = Kt - al_d * Sv - cL_d * (1 << rd)
            assert (Sv + Dv) % 2 == 0
            av, bv = (Sv + Dv) // 2, (Sv - Dv) // 2
            assert abs(av) <= (1 << (B64 - 2)) - 1 and abs(bv) <= (1 << (B64 - 2)) - 1
            dbd = [1 << (B64 - 2)] * Nd
            for sv in H_d:
                bL = (yLd & sv).bit_count() & 1
                if mode_d == "gt":
                    bR = (yRd & sv).bit_count() & 1
                    dbd[sv] += av if (bL, bR) == (0, 0) else bv if (bL, bR) == (1, 0) else (-bv) if (bL, bR) == (0, 1) else (-av)
                else:
                    dbd[sv] += av if bL == 0 else bv
            T1d = _fwht64(dbd)
            T2d = _fwht64([qs_d[sv] * dbd[sv] for sv in range(Nd)])
            t2_snap = tuple(T2d[y] for y in Y_d)
            assert all(1 <= lv < M64 for lv in t2_snap)
            if prev_t2d is None: prev_t2d = t2_snap
            else: assert t2_snap == prev_t2d
            if mode_d == "gt":
                L1r, R1r = T1d[yLd], T1d[yRd]
            elif mode_d == "naf1":
                L1r = sum(T1d[y] for y in by_wd[1] + by_wd[2]) % M64
                R1r = (-2 * T1d[0]) % M64
            else:
                YG0 = sum(T1d[y] for y in by_wd[2] + by_wd[3]) % M64
                YG1 = sum(T1d[y] for y in by_wd[0] + by_wd[1]) % M64
                L1r = (YG0 + YG1) % M64
                R1r = (-4 * YG1) % M64
            assert L1r == ((1 << (3 * rd)) * Kt) % M64 and R1r == (s2_d * (1 << (3 * rd + e_d)) * St) % M64
            _eval_add1c_circ64(L1r, R1r, seen_d)
        assert all(seen_d[g] == 3 for g in gates64)
        checked += 1

    def _check_11pairs(r_v, alpha_v, sgn_v, e_v, cL_v=0, cR_v=0):
        rad = (1 << (B64 - 2)) - 1
        sp = sgn_v
        ks_list = [
            (2, sp * 4), (8, sp * 16), (-2, -sp * 4), (-8, -sp * 16),
            (2, -sp * 4), (1 << (e_v + 4), -sp * (1 << (e_v + 5))),
            ((1 << (B64 - 1 - 3 * r_v)) + (1 << (e_v + 1)), -sp * 2),
            (1 << (B64 - 3 * r_v), -sp * 2), (1 << (B64 - 3 * r_v), -sp * 4),
            (-2, sp * 4), (-2, sp * 2),
        ]
        seen_g = {g: 0 for g in gates64}
        for K, S_t in ks_list:
            S = S_t - cR_v * (1 << r_v)
            D = K - alpha_v * S - cL_v * (1 << r_v)
            assert (D - S) % 2 == 0
            a, b = (S + D) // 2, (S - D) // 2
            assert abs(a) <= rad and abs(b) <= rad
            u = ((1 << (3 * r_v)) * K) % M64
            v = (sgn_v * (1 << (3 * r_v + e_v)) * S_t) % M64
            assert 1 <= u <= M64 - 1 and 1 <= v <= M64 - 1
            _eval_add1c_circ64(u, v, seen_g)
        assert all(seen_g[g] == 3 for g in gates64)
    for (m_s, r_s), sp_s in FAMILY_SPECS.items():
        _check_11pairs(r_s, 0, 1, 0, 0, 0)
        _check_11pairs(r_s, 0, 1, 0, 0, 1)
        checked += 2
        grps_s = coeff_groups(sp_s["f"])
        for g_idx, (fg, _) in enumerate(grps_s[1:], 1):
            is_last_g = (g_idx == len(grps_s) - 1)
            al_prev = 0
            for sgn_v, e_v in naf_terms(fg):
                _check_11pairs(r_s, al_prev, sgn_v, e_v, al_prev if is_last_g else 0, 1 if is_last_g else 0)
                al_prev += sgn_v * (1 << e_v)
                checked += 1

    #   (iii) Preprocess stage t=1 same-base off=0 vs off=1 separation at B = 6
    B6, M6, H6 = 6, (1 << 6) - 1, (1 << 5) - 1
    cb6 = Circuit()
    ub6 = [(cb6.input(), 0) for _ in range(B6)]
    vb6 = [(cb6.input(), 0) for _ in range(B6)]
    butterfly_22(cb6, ub6, vb6, final_pos=True)
    gb6 = [i for i, nd in enumerate(cb6.nodes) if nd[0] == "g"]
    def _varied_b6(us, vs):
        seen_b = {g: 0 for g in gb6}
        for uu in us:
            for vv in vs:
                val = {ZERO: 0, ONE: 1}
                for idx_i, xv in zip(cb6.inputs, bits_of(uu, B6) + bits_of(vv, B6)): val[idx_i] = xv
                for idx_n, nd in enumerate(cb6.nodes):
                    if nd[0] == "g":
                        gv = (nd[1] >> (2 * val[nd[2]] + val[nd[3]])) & 1
                        val[idx_n] = gv; seen_b[idx_n] |= 1 << gv
                    elif nd[0] == "not": val[idx_n] = 1 - val[nd[1]]
        return {g for g in gb6 if seen_b[g] == 3}
    od6, ev6 = list(range(1, M6 - 1, 2)), list(range(2, M6, 2))
    assert len([g for g in gb6 if g not in (_varied_b6(od6, od6) | _varied_b6(od6, ev6))]) == 3
    ev_x6, od_x6 = list(range(0, H6 + 1, 2)), list(range(1, H6 + 1, 2))
    u00_6 = sorted(set((a - b) % M6 for a in ev_x6 for b in ev_x6 if a != b))
    u10_6 = sorted(set((a - b) % M6 for a in od_x6 for b in ev_x6))
    assert len([g for g in gb6 if g not in (_varied_b6(u00_6, u00_6) | _varied_b6(u10_6, u00_6))]) == 0
    checked += len(gb6)

    #   (iv) Preprocess stage t=1 Server-2 mixed sum/diff 2-slice separation across all 8 mixed sign configs (B = 6)
    for (s0, s1, s2, s3) in [
        (1, 1, 1, -1), (1, 1, -1, 1), (-1, -1, 1, -1), (-1, -1, -1, 1),
        (1, -1, 1, 1), (-1, 1, 1, 1), (1, -1, -1, -1), (-1, 1, -1, -1),
    ]:
        def _s0_mix(x0, x1, x2, x3):
            a0, b0 = (x0 if s0 == 1 else M6 - x0), (x1 if s1 == 1 else M6 - x1)
            a1, b1 = (x2 if s2 == 1 else M6 - x2), (x3 if s3 == 1 else M6 - x3)
            return (a0 + b0) % M6, (a1 + b1) % M6, (a0 - b0) % M6, (a1 - b1) % M6
        for target_off in (0, 1):
            varied_s2 = set()
            for dv in (1, 2):
                const_other = set()
                us_s2, vs_s2 = set(), set()
                for a in range(H6 - dv + 1):
                    for b in range(H6 + 1):
                        same_is_left = (s0 == s1)
                        if (target_off == 0) == same_is_left:
                            x0, x1, x2, x3 = a + dv, a, b, H6 - b
                        else:
                            x0, x1, x2, x3 = b, H6 - b, a + dv, a
                        u0, v0, u1, v1 = _s0_mix(x0, x1, x2, x3)
                        ou, ov = (u1, v1) if target_off == 0 else (u0, v0)
                        tu, tv = (u0, v0) if target_off == 0 else (u1, v1)
                        assert 1 <= ou < M6 and 1 <= ov < M6
                        const_other.add((ou, ov))
                        if 1 <= tu < M6 and 1 <= tv < M6:
                            us_s2.add(tu); vs_s2.add(tv)
                assert len(const_other) == 1
                varied_s2 |= _varied_b6(sorted(us_s2), sorted(vs_s2))
            assert len(varied_s2) == len(gb6)
            checked += 1

    #   (v) Complete 7-family (F0..F6) ALL-B Cross-stage NAF separation verified at B = 64 AND production B = 32,768!
    def _eval_add1c_gate(kind, idx_g, a_v, b_v, Bv):
        Mv = (1 << Bv) - 1
        if kind == "p": return ((a_v >> idx_g) ^ (b_v >> idx_g)) & 1
        if kind == "g": return ((a_v >> idx_g) & (b_v >> idx_g)) & 1
        if kind == "c":
            mk = (1 << idx_g) - 1
            return 1 if ((a_v & mk) + (b_v & mk)) >= (1 << idx_g) else 0
        if kind == "t":
            mk = (1 << idx_g) - 1
            ci = 1 if ((a_v & mk) + (b_v & mk)) >= (1 << idx_g) else 0
            return (((a_v >> idx_g) ^ (b_v >> idx_g)) & 1) & ci
        if kind == "s": return ((a_v + b_v) >> idx_g) & 1
        if kind == "k":
            st = a_v + b_v
            if st < (1 << Bv): return 0
            mk = (1 << idx_g) - 1
            return 1 if (st & mk) == mk else 0
        return (((a_v + b_v) % Mv) >> idx_g) & 1

    def _rot_sgn(Y, sh, sgn, Bv):
        Mv = (1 << Bv) - 1
        sh %= Bv
        rv = ((Y << sh) | (Y >> (Bv - sh))) & Mv
        return rv if sgn == 1 else (Mv - rv)

    def _iz_sets(Bv):
        full_b, empty_b = frozenset(range(Bv)), frozenset()
        res_iz = {}
        for ii in range(Bv):
            res_iz[("p", ii)] = (full_b, empty_b, full_b, empty_b)
            res_iz[("out", ii)] = (full_b, empty_b, full_b, empty_b)
            res_iz[("g", ii)] = (frozenset([ii]), full_b - frozenset([ii]), full_b - frozenset([ii]), frozenset([ii]))
        for ii in range(1, Bv):
            res_iz[("s", ii)] = (full_b, empty_b, full_b, empty_b)
            zp_t = frozenset(range(ii, Bv)) | (frozenset([0]) if ii == Bv - 1 else empty_b)
            ip_t = frozenset(range(max(0, ii + 4 - Bv), ii))
            zm_t = frozenset([0]) if ii == 1 else empty_b
            res_iz[("t", ii)] = (ip_t, zp_t, full_b - zm_t, zm_t)
            zp_c = frozenset(range(ii + 1, Bv)) | (frozenset([0]) if ii == Bv - 1 else empty_b)
            ip_c = frozenset(range(max(0, ii + 4 - Bv), ii + 1))
            if ii < Bv - 3: zm_c, im_c = empty_b, full_b
            elif ii == Bv - 3: zm_c, im_c = empty_b, frozenset(range(Bv - 2))
            elif ii == Bv - 2: zm_c, im_c = frozenset([Bv - 1]), frozenset(range(1, Bv - 1))
            else: zm_c, im_c = frozenset([0]), frozenset(range(3, Bv))
            res_iz[("c", ii + 1)] = (ip_c, zp_c, im_c, zm_c)
            zp_k = frozenset(range(min(Bv, ii + 1)))
            ip_k = frozenset(range(min(Bv, ii + 3), Bv))
            zm_k = frozenset([Bv - 1]) if ii == Bv - 1 else empty_b
            im_k = frozenset(rr for rr in range(Bv) if ((1 << Bv) - 2 - (1 << rr)) // (1 << ii) >= 4)
            res_iz[("k", ii)] = (ip_k, zp_k, im_k, zm_k)
        return res_iz

    def _classify_f0_f6(k1, k2, Bv, d_n, sig_n):
        t1, i1 = k1; t2, i2 = k2
        if sig_n == -1:
            if t1 == "k" and t2 == "k" and i1 >= Bv - 2 and i2 >= Bv - 2: return "F1"
            if d_n == 2 and k1 == ("c", Bv) and k2 == ("c", Bv - 2): return "F2"
            return None
        if t1 == "g" and t2 == "g" and i2 == (i1 - d_n) % Bv: return "F0"
        if t1 == "k" and t2 == "k" and i1 >= Bv - 3 and i2 >= Bv - 3: return "F1"
        if t1 in ("c", "t") and t2 in ("c", "t") and i1 >= Bv - 2 and i2 >= Bv - 4: return "F2"
        if (k1 == ("g", d_n) and k2 == ("t", 1)) or (k1 == ("t", 1) and k2 == ("g", Bv - d_n)): return "F3"
        if (k1 == ("g", d_n - 1) and t2 == "k" and i2 in (Bv - 3, Bv - 2)) or (t1 == "k" and i1 in (Bv - 3, Bv - 2) and k2 == ("g", Bv - d_n - 1)): return "F4"
        if t1 in ("c", "t") and i1 == d_n and t2 == "k" and (Bv - d_n - 3 <= i2 <= Bv - d_n - 1): return "F5"
        if t1 == "k" and (1 <= i1 <= d_n + 1) and t2 in ("c", "t") and i2 == Bv - d_n: return "F6"
        return None

    def _check_2pt_f0_f6(fam, k1, k2, s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv):
        Mv = (1 << Bv) - 1; d_n = sh2_n - sh1_n; sig_n = s1_n * s2_n
        def _Yvp(rp): return _rot_sgn(1 << rp, (Bv - sh1_n) % Bv, s1_n, Bv)
        def _Yvm(rp): return _rot_sgn(Mv - (1 << rp), (Bv - sh1_n) % Bv, s1_n, Bv)
        def _mk(up_v, Yv):
            assert 1 <= up_v < Mv and 1 <= Yv < Mv
            v1_v = _rot_sgn(Yv, sh1_n, s1_n, Bv); v2_v = _rot_sgn(Yv, sh2_n, s2_n, Bv)
            u_v = (up_v + Delta_n * Yv) % Mv
            assert u_v != 0 and (up_v + v1_v) % Mv != 0 and (u_v + v2_v) % Mv != 0
            return (up_v, v1_v, u_v, v2_v)
        if fam == "F0":
            ii, jj = k1[1], k2[1]
            Yv = _Yvp(jj); Dv = (Delta_n * Yv) % Mv
            mb = (jj + 20) % Bv
            if mb == ii: mb = (jj + 21) % Bv
            for u0_v in (1 << mb, (1 << mb) | (1 << ((ii - 1) % Bv))):
                if (u0_v >> ii) & 1: continue
                up0, up1 = (u0_v - Dv) % Mv, ((u0_v | (1 << ii)) - Dv) % Mv
                if ((up0 >> jj) & 1) == ((up1 >> jj) & 1):
                    p0, p1 = _mk(up0, Yv), _mk(up1, Yv)
                    assert (_eval_add1c_gate("g", ii, p0[2], p0[3], Bv) ^ _eval_add1c_gate("g", jj, p0[0], p0[1], Bv)) != (_eval_add1c_gate("g", ii, p1[2], p1[3], Bv) ^ _eval_add1c_gate("g", jj, p1[0], p1[1], Bv))
                    return
            raise AssertionError("F0")
        elif fam == "F1":
            Yv = _Yvm(10)
            p0, p1 = _mk((1 << (Bv - 1)) + (1 << 10), Yv), _mk(1, Yv)
            assert _eval_add1c_gate(k2[0], k2[1], p0[0], p0[1], Bv) == 1 and _eval_add1c_gate(k1[0], k1[1], p0[2], p0[3], Bv) == 0
            assert _eval_add1c_gate(k2[0], k2[1], p1[0], p1[1], Bv) == 0 and _eval_add1c_gate(k1[0], k1[1], p1[2], p1[3], Bv) == 0
        elif fam == "F2":
            Yv = _Yvp(20)
            if sig_n == -1:
                p0, p1 = _mk((1 << 22) + 1, Yv), _mk(1 << 20, Yv)
                assert _eval_add1c_gate(k1[0], k1[1], p0[2], p0[3], Bv) == 1 and _eval_add1c_gate(k2[0], k2[1], p0[0], p0[1], Bv) == 0
                assert _eval_add1c_gate(k1[0], k1[1], p1[2], p1[3], Bv) == 0 and _eval_add1c_gate(k2[0], k2[1], p1[0], p1[1], Bv) == 0
            else:
                up0 = (1 << (k2[1] + (1 if k2[0] == "t" else 0))) - (1 << 20)
                p0, p1 = _mk(up0, Yv), _mk(1 << 5, Yv)
                assert _eval_add1c_gate(k2[0], k2[1], p0[0], p0[1], Bv) == 1 and _eval_add1c_gate(k1[0], k1[1], p0[2], p0[3], Bv) == 0
                assert _eval_add1c_gate(k2[0], k2[1], p1[0], p1[1], Bv) == 0 and _eval_add1c_gate(k1[0], k1[1], p1[2], p1[3], Bv) == 0
        elif fam == "F3":
            if k1 == ("g", d_n):
                Yv = _Yvp(0); Dv = (Delta_n * Yv) % Mv
                p0, p1 = _mk(((1 << 20) - Dv) % Mv, Yv), _mk((((1 << 20) | (1 << d_n)) - Dv) % Mv, Yv)
                assert _eval_add1c_gate("t", 1, p0[0], p0[1], Bv) == _eval_add1c_gate("t", 1, p1[0], p1[1], Bv)
                assert _eval_add1c_gate("g", d_n, p0[2], p0[3], Bv) != _eval_add1c_gate("g", d_n, p1[2], p1[3], Bv)
            else:
                Yv = _Yvp(Bv - d_n); Dv = (Delta_n * Yv) % Mv
                p0, p1 = _mk((((1 << 20) | 1) - Dv) % Mv, Yv), _mk((((1 << 20) | 3) - Dv) % Mv, Yv)
                assert _eval_add1c_gate("g", Bv - d_n, p0[0], p0[1], Bv) == _eval_add1c_gate("g", Bv - d_n, p1[0], p1[1], Bv)
                assert _eval_add1c_gate("t", 1, p0[2], p0[3], Bv) != _eval_add1c_gate("t", 1, p1[2], p1[3], Bv)
        elif fam == "F4":
            if k1[0] == "g":
                Yv = _Yvp(Bv - 1); Dv = (Delta_n * Yv) % Mv
                p0, p1 = _mk(((1 << 20) - Dv) % Mv, Yv), _mk((((1 << 20) | (1 << (d_n - 1))) - Dv) % Mv, Yv)
                assert _eval_add1c_gate(k2[0], k2[1], p0[0], p0[1], Bv) == 0 and _eval_add1c_gate(k2[0], k2[1], p1[0], p1[1], Bv) == 0
                assert _eval_add1c_gate("g", d_n - 1, p0[2], p0[3], Bv) != _eval_add1c_gate("g", d_n - 1, p1[2], p1[3], Bv)
            else:
                Yv = _Yvp(Bv - d_n - 1)
                p0, p1 = _mk(1 << 20, Yv), _mk((1 << 20) | (1 << (Bv - d_n - 1)), Yv)
                assert _eval_add1c_gate(k1[0], k1[1], p0[2], p0[3], Bv) == 0 and _eval_add1c_gate(k1[0], k1[1], p1[2], p1[3], Bv) == 0
                assert _eval_add1c_gate("g", Bv - d_n - 1, p0[0], p0[1], Bv) != _eval_add1c_gate("g", Bv - d_n - 1, p1[0], p1[1], Bv)
        elif fam == "F5":
            Yv = _Yvp(Bv - d_n); Dv = (Delta_n * Yv) % Mv
            p0 = _mk((((1 << 20) | 1) - Dv) % Mv, Yv)
            p1 = _mk((((1 << 20) | ((1 << (d_n + 1)) - 1)) - Dv) % Mv, Yv)
            assert _eval_add1c_gate(k2[0], k2[1], p0[0], p0[1], Bv) == 0 and _eval_add1c_gate(k2[0], k2[1], p1[0], p1[1], Bv) == 0
            assert _eval_add1c_gate(k1[0], k1[1], p0[2], p0[3], Bv) == 0 and _eval_add1c_gate(k1[0], k1[1], p1[2], p1[3], Bv) == 1
        elif fam == "F6":
            Yv = _Yvp(Bv - d_n - 1); Dv = (Delta_n * Yv) % Mv; b0 = Dv & 1
            p0 = _mk((1 << 20) | b0, Yv)
            p1 = _mk((1 << (Bv - d_n - 1)) | (1 << (Bv - d_n)) | b0, Yv)
            assert _eval_add1c_gate(k1[0], k1[1], p0[2], p0[3], Bv) == 0 and _eval_add1c_gate(k1[0], k1[1], p1[2], p1[3], Bv) == 0
            assert _eval_add1c_gate(k2[0], k2[1], p0[0], p0[1], Bv) == 0 and _eval_add1c_gate(k2[0], k2[1], p1[0], p1[1], Bv) == 1

    # Exhaustively check _iz_sets soundness (>=4 ones & >=4 zeros for I; constant for Z) at B = 8
    B8, M8 = 8, (1 << 8) - 1
    for (kt, ki), (ip8, zp8, im8, zm8) in _iz_sets(B8).items():
        for r8 in range(B8):
            for bv8, is8, zs8 in ((1 << r8, ip8, zp8), (M8 - (1 << r8), im8, zm8)):
                c1 = sum(1 for a8 in range(1, M8) if (a8 + bv8) % M8 != 0 and _eval_add1c_gate(kt, ki, a8, bv8, B8))
                c0 = (M8 - 2) - c1
                if r8 in is8: assert c1 >= 4 and c0 >= 4
                if r8 in zs8: assert c1 == 0 or c0 == 0
    checked += 1

    # Verify completeness of F0..F6 classification at B = 64 for all d in [2..12], sigma in {+1,-1}
    iz64 = _iz_sets(B64)
    for d_c in range(2, 13):
        for sig_c in (+1, -1):
            for k1, (ip1, zp1, im1, zm1) in iz64.items():
                if sig_c == 1:
                    sip1, szp1 = frozenset((x - d_c) % B64 for x in ip1), frozenset((x - d_c) % B64 for x in zp1)
                    sim1, szm1 = frozenset((x - d_c) % B64 for x in im1), frozenset((x - d_c) % B64 for x in zm1)
                else:
                    sip1, szp1 = frozenset((x - d_c) % B64 for x in im1), frozenset((x - d_c) % B64 for x in zm1)
                    sim1, szm1 = frozenset((x - d_c) % B64 for x in ip1), frozenset((x - d_c) % B64 for x in zp1)
                for k2, (ip2, zp2, im2, zm2) in iz64.items():
                    if k1[0] in ("p", "s", "out") and k2[0] in ("p", "s", "out"): continue
                    if (sip1 & zp2) or (ip2 & szp1) or (sim1 & zm2) or (im2 & szm1): continue
                    assert _classify_f0_f6(k1, k2, B64, d_c, sig_c) is not None
    checked += 1

    # Verify ALL closed-form 2-point witnesses across F0..F6 at B = 64 AND production B = W (32,768)!
    multi_coeffs = sorted({fg for sp_s in FAMILY_SPECS.values() for fg, _ in coeff_groups(sp_s["f"]) if len(naf_terms(fg)) >= 2})
    for Bv in (B64, W):
        Mv = (1 << Bv) - 1
        for fg in multi_coeffs:
            terms = naf_terms(fg)
            for idx1 in range(len(terms)):
                for idx2 in range(idx1 + 1, len(terms)):
                    s1_n, sh1_n = terms[idx1]; s2_n, sh2_n = terms[idx2]
                    d_n, sig_n = sh2_n - sh1_n, s1_n * s2_n
                    Delta_n = sum(sg * (1 << sh) for sg, sh in terms[idx1:idx2])
                    sD_n = s1_n * (Delta_n >> sh1_n)
                    if sig_n == -1:
                        for aa in (Bv - 2, Bv - 1):
                            for bb in (Bv - 2, Bv - 1):
                                _check_2pt_f0_f6("F1", ("k", aa), ("k", bb), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        if d_n == 2:
                            _check_2pt_f0_f6("F2", ("c", Bv), ("c", Bv - 2), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                    else:
                        f0_is = range(Bv) if Bv == B64 else (list(range(20)) + list(range(Bv - 20, Bv)) + [Bv // 2])
                        for ii in f0_is:
                            _check_2pt_f0_f6("F0", ("g", ii), ("g", (ii - d_n) % Bv), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        for aa in (Bv - 3, Bv - 2, Bv - 1):
                            for bb in (Bv - 3, Bv - 2, Bv - 1):
                                _check_2pt_f0_f6("F1", ("k", aa), ("k", bb), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        if d_n == 2:
                            for k1_f, k2_f in [(("t", Bv-2), ("c", Bv-4)), (("t", Bv-1), ("c", Bv-3)), (("t", Bv-2), ("t", Bv-4)), (("t", Bv-1), ("t", Bv-3)), (("c", Bv), ("c", Bv-2))]:
                                _check_2pt_f0_f6("F2", k1_f, k2_f, s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        elif d_n == 3:
                            for k1_f, k2_f in [(("t", Bv-1), ("c", Bv-4)), (("t", Bv-1), ("t", Bv-4))]:
                                _check_2pt_f0_f6("F2", k1_f, k2_f, s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        _check_2pt_f0_f6("F3", ("g", d_n), ("t", 1), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        _check_2pt_f0_f6("F3", ("t", 1), ("g", Bv - d_n), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        for bb in (Bv - 3, Bv - 2):
                            _check_2pt_f0_f6("F4", ("g", d_n - 1), ("k", bb), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                            _check_2pt_f0_f6("F4", ("k", bb), ("g", Bv - d_n - 1), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        for t1_f in ("c", "t"):
                            for bb in range(Bv - d_n - 3, Bv - d_n):
                                _check_2pt_f0_f6("F5", (t1_f, d_n), ("k", bb), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                        for t2_f in ("c", "t"):
                            for aa in range(1, d_n + 2):
                                _check_2pt_f0_f6("F6", ("k", aa), (t2_f, Bv - d_n), s1_n, sh1_n, Delta_n, s2_n, sh2_n, Bv)
                    # Verify {p, s, out}^2 (i == j via 4 points) at B = 64 and boundary bits at B = W
                    def _mk_pso(up_v, Yv):
                        v1_v = _rot_sgn(Yv, sh1_n, s1_n, Bv); v2_v = _rot_sgn(Yv, sh2_n, s2_n, Bv)
                        u_v = (up_v + Delta_n * Yv) % Mv
                        if not (1 <= up_v < Mv and u_v != 0 and (up_v + v1_v) % Mv != 0 and (u_v + v2_v) % Mv != 0): return None
                        return (up_v, v1_v, u_v, v2_v)
                    j_list = range(Bv) if Bv == B64 else (list(range(16)) + list(range(Bv - 16, Bv)) + [Bv // 2])
                    for j_b in j_list:
                        m_b = (j_b + 20) % Bv
                        Y1_b = _rot_sgn(1 << j_b, (Bv - sh1_n) % Bv, s1_n, Bv)
                        Y2_b = _rot_sgn(1 << ((j_b - d_n) % Bv), (Bv - sh1_n) % Bv, s1_n, Bv)
                        q_b = 1 if sD_n == 1 else (-sD_n if sD_n < 0 else ((1 << d_n) - sD_n))
                        qr_b = (q_b << ((j_b - d_n) % Bv)) % Mv
                        pts4 = [p for p in (
                            _mk_pso(1 << m_b, Y1_b),
                            _mk_pso(((1 << m_b) | (1 << ((j_b - 1) % Bv))) % Mv, Y1_b),
                            _mk_pso(1 << m_b, Y2_b),
                            _mk_pso(((1 << m_b) + qr_b) % Mv, Y2_b),
                        ) if p is not None]
                        ks_j = [("p", j_b), ("out", j_b)] + ([("s", j_b)] if j_b >= 1 else [])
                        for k1_t, k1_i in ks_j:
                            for k2_t, k2_i in ks_j:
                                assert len({_eval_add1c_gate(k1_t, k1_i, p[2], p[3], Bv) ^ _eval_add1c_gate(k2_t, k2_i, p[0], p[1], Bv) for p in pts4}) == 2
                    checked += 1

    #   (vi) final_add_2x(U', W') separation (exact 2^{3r}-normalized roots realized via REAL Walsh transforms at (11,2,64) + all F at B=64)
    def _real_roots_11_2(db_arr):
        N11 = 1024
        T1r = list(db_arr)
        T2r = [db_arr[sv] if quad_sign_of_s(sv) == 0 else (-db_arr[sv]) for sv in range(N11)]
        for arr_r in (T1r, T2r):
            stp = 1
            while stp < N11:
                for bs in range(0, N11, 2 * stp):
                    for of in range(stp):
                        aa, bb = arr_r[bs + of], arr_r[bs + stp + of]
                        arr_r[bs + of], arr_r[bs + stp + of] = aa + bb, aa - bb
                stp <<= 1
        S1r = S2r = 0
        l1r, l2r = [], []
        f11 = FAMILY_SPECS[(11, 2)]["f"]
        for ds in range(3):
            fd = f11[ds]
            for E in combinations(range(11), ds):
                nu = (sum(1 << p for p in E) >> 1) ^ ((N11 - 1) if (0 in E) else 0)
                v1, v2 = T1r[nu] % M64, T2r[nu] % M64
                l1r.append(v1); l2r.append(v2)
                S1r = (S1r + fd * v1) % M64; S2r = (S2r + fd * v2) % M64
        inv3r = 1 << (B64 - 6)
        Up, Wp = (S1r * inv3r) % M64, (S2r * inv3r) % M64
        assert (Up + Wp) % M64 == (2 * db_arr[0]) % M64
        return tuple(l1r), tuple(l2r), Up, Wp

    # Realize Direction A & Direction B databases through real T1/T2 at (11, 2, 64)
    f0_11 = FAMILY_SPECS[(11, 2)]["f"][0]
    y0_11, u0_11 = 0b11, 0b11111
    for tneg in (1, 4):
        al_r = -((f0_11 + 3) // 4) - 1
        k_r = (-(f0_11 + 4 * al_r)) * (1 << 2) - tneg
        prev_l1 = None
        for vr in (0, (1 << (B64 - 2)) - 1 - k_r - al_r, -((1 << (B64 - 2)) - 1 - abs(al_r))):
            dbr = [(1 << (B64 - 2)) + (k_r if sv == 0 else 0) + al_r * (-1 if ((y0_11 & sv).bit_count() & 1) else 1)
                   + vr * (-1 if ((u0_11 & sv).bit_count() & 1) else 1) for sv in range(1024)]
            assert all(0 <= xv <= (1 << (B64 - 1)) - 1 for xv in dbr)
            l1r, _, Up, _ = _real_roots_11_2(dbr)
            assert Up == M64 - tneg and all(1 <= lv < M64 for lv in l1r)
            if prev_l1 is None: prev_l1 = l1r
            else: assert l1r == prev_l1
    H11 = [sv for sv in range(1024) if all(((sv & dp).bit_count() & 1) == 0 for dp in (0x30, 0xC0, 0x300))]
    K2_11 = (2 - f0_11 * (1 << 4)) % M64
    for kb_r in (0, 1, 7, 62):
        c0_r = 1 << kb_r
        prev_l2 = None
        for x0_r in (0, 1, (1 << (B64 - 1)) - 1):
            dbr = [x0_r if sv in H11 else c0_r for sv in range(1024)]
            _, l2r, _, Wp = _real_roots_11_2(dbr)
            assert Wp == (c0_r * K2_11) % M64 and all(1 <= lv < M64 for lv in l2r)
            if prev_l2 is None: prev_l2 = l2r
            else: assert l2r == prev_l2
    checked += 2

    cf64 = Circuit()
    uf64 = [(cf64.input(), 0) for _ in range(B64)]
    vf64 = [(cf64.input(), 0) for _ in range(B64)]
    final_add_2x(cf64, uf64, vf64)
    gf64 = [i for i, nd in enumerate(cf64.nodes) if nd[0] == "g"]
    def _eval_fa64(pairs_uv):
        seen_f = {g: 0 for g in gf64}
        for uu, vv in pairs_uv:
            val = {ZERO: 0, ONE: 1}
            for idx_i, xv in zip(cf64.inputs, bits_of(uu, B64) + bits_of(vv, B64)): val[idx_i] = xv
            for idx_n, nd in enumerate(cf64.nodes):
                if nd[0] == "g":
                    gv = (nd[1] >> (2 * val[nd[2]] + val[nd[3]])) & 1
                    val[idx_n] = gv; seen_f[idx_n] |= 1 << gv
                elif nd[0] == "not": val[idx_n] = 1 - val[nd[1]]
        return {g for g in gf64 if seen_f[g] == 3}
    for (m_s, r_s), sp_s in FAMILY_SPECS.items():
        f0_s = sp_s["f"][0]
        var_A = set()
        for tneg in (1, 4):
            al_f = -((f0_s + 3) // 4) - 1
            q_f = -(f0_s + 4 * al_f)
            k_f = q_f * (1 << r_s) - tneg
            U_f = (k_f + (f0_s + 4 * al_f) * (1 << r_s)) % M64
            assert U_f == M64 - tneg and 2 * abs(al_f) <= k_f < (1 << (B64 - 4))
            x0_lo = k_f + al_f + abs(al_f) + 1
            x0_hi = (1 << (B64 - 1)) - 1
            xs_f = [x0_lo, x0_hi, x0_hi - 1, x0_hi - 2, 1 << (B64 - 2), (1 << (B64 - 2)) - 1]
            for jb in range(B64 - 1):
                for base_x in (1 << (B64 - 2), x0_hi):
                    cx = base_x ^ (1 << jb)
                    if x0_lo <= cx <= x0_hi: xs_f.append(cx)
            var_A |= _eval_fa64([(U_f, (2 * x0 - U_f) % M64) for x0 in xs_f if (2 * x0 - U_f) % M64 != 0])
        assert len(var_A) == len(gf64)
        K2_s = (2 - f0_s * (1 << (r_s + 2))) % M64
        var_B = set()
        for kb in range(B64 - 1):
            W_f = ((1 << kb) * K2_s) % M64
            assert 2 <= W_f <= M64 - 2
            xs_b = [0, 1, (1 << (B64 - 1)) - 1, (1 << (B64 - 1)) - 2]
            jh = (kb + (0 if f0_s > 0 else 1)) % B64
            for tu in (1, 2, W_f, M64 - W_f, (M64 - W_f) ^ (1 << jh), W_f ^ (1 << jh), (M64 - W_f) ^ (1 << ((jh - 1) % B64))):
                if 1 <= tu < M64:
                    x_s = (((tu + W_f) % M64) * (1 << (B64 - 1))) % M64
                    if x_s < (1 << (B64 - 1)): xs_b.append(x_s)
            var_B |= _eval_fa64([((2 * x0 - W_f) % M64, W_f) for x0 in xs_b if (2 * x0 - W_f) % M64 != 0])
        assert len(var_B) == len(gf64)
        checked += 2

    #   (vii) First-level MUX difference gates d_k = x(0)_{2k} ^ x(0)_{2k+1} vs ALL 6B-6 internal gates of final_add_2x(U', W')
    #         via Lemma 4(b)(2) on constant-x(0) slices x0 in {2^{B-2}, 2^{B-2}-1} (verified on real circuit at B = 64!)
    out_fa64 = {w for w, _ in final_add_2x(cf64, uf64, vf64)} if False else set()
    # Rebuild a clean cf64_dk to separate exact internal vs output gates
    cf64_dk = Circuit()
    uf_dk = [(cf64_dk.input(), 0) for _ in range(B64)]
    vf_dk = [(cf64_dk.input(), 0) for _ in range(B64)]
    of_dk = final_add_2x(cf64_dk, uf_dk, vf_dk)
    out_dk_set = {w for w, _ in of_dk}
    int_dk_gates = [i for i, nd in enumerate(cf64_dk.nodes) if nd[0] == "g" and i not in out_dk_set]
    assert len(int_dk_gates) == 6 * B64 - 6
    var_dk = set()
    for x0_dk, U_dk_list in (
        (1 << (B64 - 2), [1, 2, 1 << (B64 - 2), (1 << (B64 - 1)) + 1] + [1 << j for j in range(1, B64 - 1)]),
        ((1 << (B64 - 2)) - 1, [1, (1 << (B64 - 1)) - 1]),
    ):
        seen_dk = {g: 0 for g in int_dk_gates}
        for U_dk in U_dk_list:
            W_dk = (2 * x0_dk - U_dk) % M64
            assert 1 <= U_dk < M64 and 1 <= W_dk < M64
            val = {ZERO: 0, ONE: 1}
            for idx_i, xv in zip(cf64_dk.inputs, bits_of(U_dk, B64) + bits_of(W_dk, B64)): val[idx_i] = xv
            for idx_n, nd in enumerate(cf64_dk.nodes):
                if nd[0] == "g":
                    gv = (nd[1] >> (2 * val[nd[2]] + val[nd[3]])) & 1
                    val[idx_n] = gv
                    if idx_n in seen_dk: seen_dk[idx_n] |= 1 << gv
                elif nd[0] == "not":
                    val[idx_n] = 1 - val[nd[1]]
        var_dk |= {g for g in int_dk_gates if seen_dk[g] == 3}
    assert len(var_dk) == 6 * B64 - 6
    checked += 1

    #   (viii) Later NAF-fold stages (t >= 2, shared input Y_g) vs earlier coefficient-group wires (Base_1/2/3 x Y_18)
    #          AND safe child-subtree 2-slice sweep (L_A = 2^{B-2}+2, L_B = M - L_A) directly at B = 64 AND production B = W (32,768)!
    def _eval_add1c_masks(a_v, b_v, Bv):
        Mv = (1 << Bv) - 1
        pv = a_v ^ b_v; gv = a_v & b_v; sr = a_v + b_v
        ci = (pv ^ sr) & Mv; cB = 1 if sr >= (1 << Bv) else 0
        s0 = sr & Mv; tv = pv & ci; co = gv | tv; rv = sr % Mv
        if cB == 0: km = 0
        else:
            inv_s0 = (~s0) & Mv; lz = inv_s0 & -inv_s0
            km = ((lz - 1) << 1) & Mv if lz else Mv
        return pv, gv, tv, co, s0, km, rv

    later_stages = []
    for (_, _), sp_s in FAMILY_SPECS.items():
        for fg, _ in coeff_groups(sp_s["f"])[1:]:
            terms = naf_terms(fg)
            if len(terms) >= 2:
                al_s = terms[0][0] * (1 << terms[0][1])
                for idx_t in range(1, len(terms)):
                    st_v, sht_v = terms[idx_t]
                    later_stages.append((fg, idx_t, al_s, st_v, sht_v))
                    al_s += st_v * (1 << sht_v)
    later_stages = sorted(set(later_stages))
    for Bv in (B64, W):
        Mv = (1 << Bv) - 1; m1 = Mv ^ 1
        Y18 = [
            1, Mv - 1, 2, Mv - 2, 3, Mv - 3, 5, Mv - 5,
            Mv // 3, 2 * (Mv // 3), Mv // 5, 2 * (Mv // 5), 3 * (Mv // 5), 4 * (Mv // 5),
            (1 << (Bv - 1)) + 1, (1 << (Bv - 1)) - 1, (1 << (Bv - 2)) + 1, Mv - (1 << (Bv - 2)) - 1,
        ]
        for fg, idx_t, al_s, st_v, sht_v in later_stages:
            B1 = ((1 << (Bv - 1)) + st_v * al_s + (1 << sht_v)) % Mv
            B2 = (1 << (Bv - 2)) + 1
            B3 = Mv // 3
            assert all((1 << (Bv - 2)) <= Bk <= Mv - (1 << (Bv - 2)) for Bk in (B1, B2, B3))
            vp = vg = vt = vc = vs = vk = vo = 0
            for Bk in (B1, B2, B3):
                p0 = p1 = g0 = g1 = t0 = t1 = c0 = c1 = s00 = s01 = k0 = k1 = o0 = o1 = 0
                for Yv in Y18:
                    Lv = (Bk + al_s * Yv) % Mv; Rv = (st_v * (1 << sht_v) * Yv) % Mv
                    if Lv == 0 or Rv == 0 or (Lv + Rv) % Mv == 0: continue
                    pv, gv, tv, co, s0, km, rv = _eval_add1c_masks(Lv, Rv, Bv)
                    p1 |= pv; p0 |= (~pv) & Mv; g1 |= gv; g0 |= (~gv) & Mv
                    t1 |= tv; t0 |= (~tv) & Mv; c1 |= co; c0 |= (~co) & Mv
                    s01 |= s0; s00 |= (~s0) & Mv; k1 |= km; k0 |= (~km) & Mv; o1 |= rv; o0 |= (~rv) & Mv
                vp |= p0 & p1; vg |= g0 & g1; vt |= t0 & t1; vc |= c0 & c1; vs |= s00 & s01; vk |= k0 & k1; vo |= o0 & o1
            assert vp == Mv and vg == Mv and vo == Mv and (vt & m1) == m1 and (vc & m1) == m1 and (vs & m1) == m1 and (vk & m1) == m1
            checked += 1
        LA = (1 << (Bv - 2)) + 2; LB = Mv - LA
        vp = vg = vt = vc = vs = vk = vo = 0
        for Lv in (LA, LB):
            p0 = p1 = g0 = g1 = t0 = t1 = c0 = c1 = s00 = s01 = k0 = k1 = o0 = o1 = 0
            for Rv in (1, 3, (Mv - Lv + 1) % Mv, ((1 << (Bv - 1)) + Mv - Lv) % Mv, Mv - 1, Mv - 3, Mv // 3, 2 * (Mv // 3)):
                if not (1 <= Rv < Mv) or (Lv + Rv) % Mv == 0: continue
                pv, gv, tv, co, s0, km, rv = _eval_add1c_masks(Lv, Rv, Bv)
                p1 |= pv; p0 |= (~pv) & Mv; g1 |= gv; g0 |= (~gv) & Mv
                t1 |= tv; t0 |= (~tv) & Mv; c1 |= co; c0 |= (~co) & Mv
                s01 |= s0; s00 |= (~s0) & Mv; k1 |= km; k0 |= (~km) & Mv; o1 |= rv; o0 |= (~rv) & Mv
            vp |= p0 & p1; vg |= g0 & g1; vt |= t0 & t1; vc |= c0 & c1; vs |= s00 & s01; vk |= k0 & k1; vo |= o0 & o1
        assert vp == Mv and vg == Mv and vo == Mv and (vt & m1) == m1 and (vc & m1) == m1 and (vs & m1) == m1 and (vk & m1) == m1
        checked += 1

    return checked


# ----------------------------------------------------------------------------- Yukon JSON entrypoint
def _yukon_entrypoint():
    raw = sys.stdin.read().strip()
    if not raw:
        for p in native_points():
            s = p["servers"][0]
            Wv = W * s["R"] + s["GA"]
            print(p["id"], "n0=%d" % p["n0"], "W=%d" % Wv, "S=%d" % s["S"],
                  "C=%d" % (s["Cq"] + s["Ca"]), "L=%d" % (p["GQ"] + p["GR"]),
                  "P=%d" % (s["S"] + s["GP"]))
        return
    req = json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test()
        print(json.dumps({"mode": "small_case_test", "passed": True, "checked": checked}))
    elif mode == "size":
        k = int(req["k"])
        out = []
        for p in native_points():
            s1, s2 = p["servers"][0], p["servers"][1]
            out.append({
                "id": p["id"],
                "n0": str(p["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(p["GQ"]),
                "gr": str(p["GR"]),
                "kc": "p" if p["kc"] == "perfect" else str(p["kc"]),
                "kp": "p" if p["kp"] == "perfect" else str(p["kp"]),
            })
        print(json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
