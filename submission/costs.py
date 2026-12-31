"""Cost script for Antipodal Even-Odd Hadamard over One's-Complement Z_{2^B - 1} (aeh4-1c-4KiB, rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact closed-form cost theorem of proof.md (§0, §5)
for every power-of-two lane width B in {256, 512, 1024, 2048, 4096, 8192, 16384, 32768} (m_w = w / B lanes per 4 KiB
page, w = 32768), together with the split half-download primitive (split_download, n0 = 2w). Every circuit
(Preprocess, Query, Answer, Reconstruct) has an exact closed-form gate count with zero procedure-defined counts and
zero §5 padding.

Parameters:
  aeh4_B{B}: m_w = w // B lanes of B bits each (m_w = 2^d >= 1, B >= 4, m_w * B = w = 32768).
    n0 = 4 * m_w * (B - 1)
    per server (both identical):
      S  = 4 * w,  R = B_blk = 1,  U = w,  GA = 0,  GP = m_w * (52 * B - 54),  Cq = 2,  Ca = w
    client:
      GQ = 2,  GR = 6 * w + 6 * B - 5
  split_download:
    n0 = 2 * w
    per server (both identical):
      S  = w,  R = B_blk = 1,  U = w,  GA = 0,  GP = 0,  Cq = 0,  Ca = w
    client:
      GQ = 0,  GR = 6 * w - 3
  errors: perfect correctness (eps_c = 0), perfect one-server privacy (eps_p = 0).
"""
import json
import sys

W = 32768
ZERO, ONE = -1, -2


# ----------------------------------------------------------------------------- exact gate-level circuit builder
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
                x = consts[a]
                g0, g1 = f(x, 0), f(x, 1)
                w = b
            else:
                y = consts[b]
                g0, g1 = f(0, y), f(1, y)
                w = a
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
            if table == 0b1100:
                return a
            if table == 0b0011:
                return self.NOT(a)
            if table == 0b1010:
                return b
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

    def AND(self, a, b):
        return self.gate(0b1000, a, b)

    def OR(self, a, b):
        return self.gate(0b1110, a, b)

    def XOR(self, a, b):
        return self.gate(0b0110, a, b)

    def XNOR(self, a, b):
        return self.gate(0b1001, a, b)

    def MUX(self, s, a, b):
        return self.XOR(a, self.AND(s, self.XOR(a, b)))

    def size(self, outputs):
        seen, stack = set(), [o for o in outputs if o >= 0]
        while stack:
            v = stack.pop()
            if v in seen:
                continue
            seen.add(v)
            node = self.nodes[v]
            if node[0] == "g":
                stack += [u for u in node[2:] if u >= 0]
            elif node[0] == "not" and node[1] >= 0:
                stack.append(node[1])
        return sum(1 for v in seen if self.nodes[v][0] != "in")

    def evaluate(self, values, outputs):
        val = {ZERO: 0, ONE: 1}
        for idx, v in zip(self.inputs, values):
            val[idx] = v
        for i, node in enumerate(self.nodes):
            if node[0] == "g":
                val[i] = (node[1] >> (2 * val[node[2]] + val[node[3]])) & 1
            elif node[0] == "not":
                val[i] = 1 - val[node[1]]
        return [val[o] for o in outputs]


# ----------------------------------------------------------------------------- one's-complement building blocks
def mux_tree(c, leaves, sel_bits):
    """Exact M-to-1 MUX tree for any M >= 1 using 3*(M - 1) gates (sel_bits LSB first)."""
    cur = list(leaves)
    lvl = 0
    while len(cur) > 1:
        s = sel_bits[lvl]
        nxt = []
        for i in range(0, len(cur), 2):
            if i + 1 < len(cur):
                nxt.append(c.MUX(s, cur[i], cur[i + 1]))
            else:
                nxt.append(cur[i])
        cur = nxt
        lvl += 1
    return cur[0]


def lgate_pos(c, table, la, lb):
    """Apply 4-bit truth table to signed literals la=(wa,na), lb=(wb,nb), returning a positive wire."""
    wa, na = la
    wb, nb = lb
    if na:
        table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    if nb:
        table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    return c.gate(table, wa, wb)


def add_unsigned(c, a, b):
    """Add two (B-1)-bit unsigned integers -> B signed literals (all positive). Gates: 5*(B-1) - 3 = 5B - 8."""
    n = len(a)
    s = [(c.XOR(a[0], b[0]), 0)]
    cy = c.AND(a[0], b[0])
    for j in range(1, n):
        p = c.XOR(a[j], b[j])
        s.append((c.XOR(p, cy), 0))
        cy = c.OR(c.AND(a[j], b[j]), c.AND(p, cy))
    s.append((cy, 0))
    return s


def sub_unsigned_1c(c, a, b):
    """Compute (a - b) mod (2^B - 1) for two (B-1)-bit unsigned inputs -> B signed literals, MSB=(cy, 1).
    Gates: 5*(B-1) - 3 + 2*(B-1) - 1 = 7B - 11 (zero standalone NOT gate; ~cy absorbs into Stage 2)."""
    n = len(a)
    t = [c.XNOR(a[0], b[0])]
    cy = c.gate(0b0100, a[0], b[0])  # a_0 & ~b_0
    for j in range(1, n):
        p = c.XNOR(a[j], b[j])
        t.append(c.XOR(p, cy))
        cy = c.OR(c.gate(0b0100, a[j], b[j]), c.AND(p, cy))
    s = [(c.XOR(t[0], cy), 0)]
    d = c.AND(t[0], cy)
    for j in range(1, n - 1):
        s.append((c.XOR(t[j], d), 0))
        d = c.AND(t[j], d)
    if n >= 2:
        s.append((c.XOR(t[n - 1], d), 0))
    s.append((cy, 1))
    return s


def add_1c_lit(c, a, b, sub_b=False):
    """Compute (a + b) or (a - b) mod (2^B - 1) on B-bit signed literals -> B positive wires. Gates: 7B - 4."""
    B = len(a)
    b_eff = [(w, nb ^ (1 if sub_b else 0)) for w, nb in b]
    t = [lgate_pos(c, 0b0110, a[0], b_eff[0])]
    cy = lgate_pos(c, 0b1000, a[0], b_eff[0])
    for j in range(1, B):
        p = lgate_pos(c, 0b0110, a[j], b_eff[j])
        t.append(c.XOR(p, cy))
        cy = c.OR(lgate_pos(c, 0b1000, a[j], b_eff[j]), c.AND(p, cy))
    s = [c.XOR(t[0], cy)]
    d = c.AND(t[0], cy)
    for j in range(1, B - 1):
        s.append(c.XOR(t[j], d))
        d = c.AND(t[j], d)
    s.append(c.XOR(t[B - 1], d))
    return s


def build_aeh4_preprocess_lane(B, server):
    """Build single-lane Preprocess circuit for server in {1, 2}. Exact gates: 52*B - 54."""
    c = Circuit()
    xs = [[c.input() for _ in range(B - 1)] for _ in range(4)]
    p12, m12 = add_unsigned(c, xs[0], xs[1]), sub_unsigned_1c(c, xs[0], xs[1])
    p34, m34 = add_unsigned(c, xs[2], xs[3]), sub_unsigned_1c(c, xs[2], xs[3])
    if server == 1:
        outs = [
            add_1c_lit(c, p12, p34, False),  # A_00 = +x0 + x1 + x2 + x3
            add_1c_lit(c, p12, p34, True),   # A_01 = +x0 + x1 - x2 - x3
            add_1c_lit(c, m12, m34, False),  # A_10 = +x0 - x1 + x2 - x3
            add_1c_lit(c, m12, m34, True),   # A_11 = +x0 - x1 - x2 + x3
        ]
    else:
        outs = [
            add_1c_lit(c, p12, m34, False),  # B_00 = +x0 + x1 + x2 - x3
            add_1c_lit(c, p12, m34, True),   # B_01 = +x0 + x1 - x2 + x3
            add_1c_lit(c, m12, p34, False),  # B_10 = +x0 - x1 + x2 + x3
            add_1c_lit(c, m12, p34, True),   # B_11 = +x0 - x1 - x2 - x3
        ]
    flat = [w for blk in outs for w in blk]
    return c, flat


def build_aeh4_query():
    """Build Query circuit for AEH_4: inputs (r0, r1, u0, u1) -> outputs (q1_0, q1_1, q2_0, q2_1). Exact gates: 2."""
    c = Circuit()
    r0, r1 = c.input(), c.input()
    u0, u1 = c.input(), c.input()
    v0 = c.XOR(u0, r0)
    v1 = c.XOR(u1, r1)
    return c, [u0, u1, v0, v1]


def build_aeh4_reconstruct(m_w, B):
    """Build single-bit Reconstruct circuit for AEH_4 (m_w = 2^d >= 1 lanes of B >= 4 bits).
    Inputs: r0, r1, lane_bits (d bits), pos_bits (ceil(log2(B-1)) bits), u0, u1, A (m_w*B bits), B_ans (m_w*B bits).
    Exact gates: 6 * m_w * B + 6 * B - 5."""
    assert m_w >= 1 and (m_w & (m_w - 1)) == 0 and B >= 4
    d = m_w.bit_length() - 1
    p_len = (B - 2).bit_length()
    c = Circuit()
    r0, r1 = c.input(), c.input()
    lane_bits = [c.input() for _ in range(d)]
    pos_bits = [c.input() for _ in range(p_len)]
    u0, u1 = c.input(), c.input()
    A_all = [c.input() for _ in range(m_w * B)]
    B_all = [c.input() for _ in range(m_w * B)]
    if m_w > 1:
        Aw = [mux_tree(c, [A_all[l * B + j] for l in range(m_w)], lane_bits) for j in range(B)]
        Bw = [mux_tree(c, [B_all[l * B + j] for l in range(m_w)], lane_bits) for j in range(B)]
    else:
        Aw, Bw = A_all, B_all
    add_flag = c.AND(r1, r0)
    neg_flag = c.XOR(c.gate(0b0100, u1, r0), c.gate(0b0100, u0, r1))
    flip_B = c.XNOR(neg_flag, add_flag)
    Ap = [c.XOR(w, neg_flag) for w in Aw]
    Bp = [c.XOR(w, flip_B) for w in Bw]
    t = [c.XOR(Ap[0], Bp[0])]
    cy = c.AND(Ap[0], Bp[0])
    for j in range(1, B):
        p = c.XOR(Ap[j], Bp[j])
        t.append(c.XOR(p, cy))
        cy = c.OR(c.AND(Ap[j], Bp[j]), c.AND(p, cy))
    S0 = c.XOR(t[0], cy)
    d_cy = cy
    S_hi = []
    for j in range(1, B - 1):
        S_hi.append(c.XOR(t[j], d_cy))
        d_cy = c.AND(t[j], d_cy)
    S_hi.append(c.XOR(t[B - 1], d_cy))
    sel = mux_tree(c, S_hi, pos_bits)
    out = c.gate(0b0100, sel, S0)
    return c, [out]


def build_split_download_reconstruct(w_s):
    """Build single-bit Reconstruct circuit for split_download (n0 = 2*w_s, w_s = 2^d >= 2). Exact gates: 6*w_s - 3."""
    assert w_s >= 2 and (w_s & (w_s - 1)) == 0
    d = w_s.bit_length() - 1
    c = Circuit()
    r = c.input()
    pos_bits = [c.input() for _ in range(d)]
    A1 = [c.input() for _ in range(w_s)]
    A2 = [c.input() for _ in range(w_s)]
    b1 = mux_tree(c, A1, pos_bits)
    b2 = mux_tree(c, A2, pos_bits)
    out = c.MUX(r, b1, b2)
    return c, [out]


# ----------------------------------------------------------------------------- exact cost formulas
def point_aeh4(B):
    assert B >= 4 and (B & (B - 1)) == 0 and W % B == 0
    m_w = W // B
    n0 = 4 * m_w * (B - 1)
    S = 4 * W
    R = 1
    B_blk = 1
    U = W
    GA = 0
    GP = m_w * (52 * B - 54)
    Cq = 2
    Ca = W
    GQ = 2
    GR = 6 * W + 6 * B - 5
    return {
        "name": f"aeh4_B{B}",
        "params": {"kind": "aeh4", "B": B, "m_w": m_w, "w": W},
        "n0": n0,
        "S": [S, S],
        "R": [R, R],
        "B": [B_blk, B_blk],
        "U": [U, U],
        "GA": [GA, GA],
        "GP": [GP, GP],
        "Cq": [Cq, Cq],
        "Ca": [Ca, Ca],
        "GQ": GQ,
        "GR": GR,
        "eps_c": 0.0,
        "eps_p": 0.0,
    }


def point_split_download():
    n0 = 2 * W
    return {
        "name": "split_download",
        "params": {"kind": "split_download", "w": W},
        "n0": n0,
        "S": [W, W],
        "R": [1, 1],
        "B": [1, 1],
        "U": [W, W],
        "GA": [0, 0],
        "GP": [0, 0],
        "Cq": [0, 0],
        "Ca": [W, W],
        "GQ": 0,
        "GR": 6 * W - 3,
        "eps_c": 0.0,
        "eps_p": 0.0,
    }


LANES_B = [256, 512, 1024, 2048, 4096, 8192, 16384, 32768]

NOMINATED_DIRECT_SUMS = [
    {
        "name": "ds_aeh4_B4096_sd_1n",
        "components": [
            {"point": "aeh4_B4096", "copies": 7627532340},
            {"point": "split_download", "copies": 7448764},
        ],
    },
    {
        "name": "ds_aeh4_B32768_sd_1n",
        "components": [
            {"point": "aeh4_B32768", "copies": 7629161707},
            {"point": "split_download", "copies": 931296},
        ],
    },
]


def points_for_size(k):
    pts = [point_split_download()] + [point_aeh4(B) for B in LANES_B]
    return {
        "mode": "size",
        "k": k,
        "n": 10 ** k,
        "scheme": "aeh4-1c-4KiB",
        "points": pts,
        "direct_sums": NOMINATED_DIRECT_SUMS if k == 15 else [],
    }


# ----------------------------------------------------------------------------- exhaustive small-case test
def small_case_test():
    checked = 0

    # 1. Exact gate counts and exhaustive end-to-end verification at (m_w=1, B=4):
    #    4096 databases x 4 records x 3 bit positions x 4 coins = 196,608 executions.
    B = 4
    M = (1 << B) - 1
    c_p1, o_p1 = build_aeh4_preprocess_lane(B, 1)
    c_p2, o_p2 = build_aeh4_preprocess_lane(B, 2)
    c_q, o_q = build_aeh4_query()
    c_r, o_r = build_aeh4_reconstruct(1, B)
    assert c_p1.size(o_p1) == 52 * B - 54
    assert c_p2.size(o_p2) == 52 * B - 54
    assert c_q.size(o_q) == 2
    assert c_r.size(o_r) == 6 * 1 * B + 6 * B - 5

    signs_A = [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]
    signs_B = [(1, 1, 1, -1), (1, 1, -1, 1), (1, -1, 1, 1), (1, -1, -1, -1)]
    for db in range(1 << (4 * (B - 1))):
        bits = [(db >> i) & 1 for i in range(4 * (B - 1))]
        xvals = [sum(bits[k * (B - 1) + j] << j for j in range(B - 1)) for k in range(4)]
        out1 = c_p1.evaluate(bits, o_p1)
        out2 = c_p2.evaluate(bits, o_p2)
        A_tab = [out1[u * B:(u + 1) * B] for u in range(4)]
        B_tab = [out2[u * B:(u + 1) * B] for u in range(4)]
        for u in range(4):
            va = sum(b << j for j, b in enumerate(A_tab[u])) % M
            vb = sum(b << j for j, b in enumerate(B_tab[u])) % M
            assert va == sum(signs_A[u][k] * xvals[k] for k in range(4)) % M
            assert vb == sum(signs_B[u][k] * xvals[k] for k in range(4)) % M
        for r_idx in range(4):
            rv0, rv1 = r_idx & 1, (r_idx >> 1) & 1
            rec_bits = bits[(3 - r_idx) * (B - 1):(4 - r_idx) * (B - 1)]
            for pos in range(B - 1):
                pb = [(pos >> k) & 1 for k in range((B - 2).bit_length())]
                for u_idx in range(4):
                    uv0, uv1 = u_idx & 1, (u_idx >> 1) & 1
                    q1_0, q1_1, q2_0, q2_1 = c_q.evaluate([rv0, rv1, uv0, uv1], o_q)
                    a_idx = q1_0 + 2 * q1_1
                    b_idx = q2_0 + 2 * q2_1
                    got = c_r.evaluate([rv0, rv1] + pb + [uv0, uv1] + A_tab[a_idx] + B_tab[b_idx], o_r)[0]
                    assert got == rec_bits[pos]
                    checked += 1

    # 2. Exact gate-count verification across larger B and multi-lane m_w = 2, 4, 8:
    for B_t in (5, 6, 8, 16):
        cp1, op1 = build_aeh4_preprocess_lane(B_t, 1)
        cp2, op2 = build_aeh4_preprocess_lane(B_t, 2)
        assert cp1.size(op1) == 52 * B_t - 54
        assert cp2.size(op2) == 52 * B_t - 54
        checked += 2
    for m_w_t, B_t in ((2, 4), (4, 4), (8, 4), (2, 8), (8, 16)):
        cr, or_ = build_aeh4_reconstruct(m_w_t, B_t)
        assert cr.size(or_) == 6 * m_w_t * B_t + 6 * B_t - 5
        checked += 1

    # 3. Multi-lane end-to-end simulation at (m_w=2, B=4) across 64 deterministic databases x 24 indices x 4 coins:
    c_r2, o_r2 = build_aeh4_reconstruct(2, 4)
    for seed in range(64):
        db0 = (seed * 137 + 19) & 4095
        db1 = (seed * 389 + 73) & 4095
        lanes_bits = [[(db >> i) & 1 for i in range(12)] for db in (db0, db1)]
        p1s = [c_p1.evaluate(lb, o_p1) for lb in lanes_bits]
        p2s = [c_p2.evaluate(lb, o_p2) for lb in lanes_bits]
        A_blk = [p1s[0][u * 4:(u + 1) * 4] + p1s[1][u * 4:(u + 1) * 4] for u in range(4)]
        B_blk = [p2s[0][u * 4:(u + 1) * 4] + p2s[1][u * 4:(u + 1) * 4] for u in range(4)]
        for r_idx in range(4):
            rv0, rv1 = r_idx & 1, (r_idx >> 1) & 1
            for lane in range(2):
                rec_bits = lanes_bits[lane][(3 - r_idx) * 3:(4 - r_idx) * 3]
                for pos in range(3):
                    pb = [pos & 1, (pos >> 1) & 1]
                    for u_idx in range(4):
                        uv0, uv1 = u_idx & 1, (u_idx >> 1) & 1
                        got = c_r2.evaluate([rv0, rv1, lane] + pb + [uv0, uv1] + A_blk[u_idx] + B_blk[u_idx ^ r_idx], o_r2)[0]
                        assert got == rec_bits[pos]
                        checked += 1

    # 4. Exhaustive verification of split_download at w_s = 4 (256 DBs x 8 indices = 2048) and gate count at w_s = 8, 16:
    c_sd, o_sd = build_split_download_reconstruct(4)
    assert c_sd.size(o_sd) == 6 * 4 - 3
    for db in range(256):
        bits = [(db >> i) & 1 for i in range(8)]
        A1, A2 = bits[:4], bits[4:]
        for r in range(2):
            for pos in range(4):
                got = c_sd.evaluate([r, pos & 1, (pos >> 1) & 1] + A1 + A2, o_sd)[0]
                assert got == bits[4 * r + pos]
                checked += 1
    for w_s in (8, 16, 32):
        cs, os_ = build_split_download_reconstruct(w_s)
        assert cs.size(os_) == 6 * w_s - 3
        checked += 1

    return {"mode": "small_case_test", "passed": True, "checked": checked}


def main():
    req = json.load(sys.stdin)
    mode = req.get("mode")
    if mode == "small_case_test":
        out = small_case_test()
    elif mode == "size":
        out = points_for_size(int(req["k"]))
    else:
        raise ValueError(f"unknown mode: {mode!r}")
    json.dump(out, sys.stdout)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
