"""Cost script for Antipodal Even-Odd Hadamard over One's-Complement Z_{2^B - 1} (aeh4-1c-4KiB, rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact closed-form cost theorem of proof.md (§0, §5)
for lane width B = 32768 (m_w = w / B = 1 lane per 4 KiB
page, w = 32768), together with the split half-download primitive (split_download, n0 = 2w). Every circuit
(Preprocess, Query, Answer, Reconstruct) has an exact closed-form gate count with zero procedure-defined counts and
zero §5 padding (verified 0 findings under checkers/odc_scan.py with full=True).

Parameters:
  aeh4_B{B}: m_w = w // B lanes of B bits each (m_w = 2^d >= 1, B >= 4, m_w * B = w = 32768).
    n0 = 4 * m_w * (B - 1)
    per server (both identical):
      S  = 4 * w,  R = B_blk = 1,  U = w,  GA = 0,  GP = m_w * (48 * B - 52),  Cq = 2,  Ca = w
    client:
      GQ = 2,  GR = 6 * w + 6 * B - 8
  split_download:
    n0 = 2 * w
    per server (both identical):
      S  = w,  R = B_blk = 1,  U = w,  GA = 0,  GP = 0,  Cq = 0,  Ca = w
    client:
      GQ = 0,  GR = 6 * w - 3
  errors: perfect correctness (eps_c = 0), perfect one-server privacy (eps_p = 0).
"""
W = 32768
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

    def AND(self, a, b): return self.gate(0b1000, a, b)
    def OR(self, a, b): return self.gate(0b1110, a, b)
    def XOR(self, a, b): return self.gate(0b0110, a, b)
    def XNOR(self, a, b): return self.gate(0b1001, a, b)
    def MUX(self, s, a, b): return self.XOR(a, self.AND(s, self.XOR(a, b)))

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


def mux_tree(c, leaves, sel_bits):
    cur = list(leaves)
    lvl = 0
    while len(cur) > 1:
        s = sel_bits[lvl]
        nxt = []
        for i in range(0, len(cur), 2):
            nxt.append(c.MUX(s, cur[i], cur[i + 1]) if i + 1 < len(cur) else cur[i])
        cur = nxt
        lvl += 1
    return cur[0]


def lgate_pos(c, table, la, lb):
    wa, na = la
    wb, nb = lb
    if na:
        table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    if nb:
        table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    return c.gate(table, wa, wb)


def butterfly_unsigned(c, a, b):
    """Shared-parity unsigned (a+b, (a-b) mod (2^B-1)) butterfly on (B-1)-bit inputs. Exact gates: 11*B - 18."""
    n = len(a)
    p = [c.XOR(a[j], b[j]) for j in range(n)]
    s_add = [(p[0], 0)]
    cy_a = c.AND(a[0], b[0])
    for j in range(1, n):
        s_add.append((c.XOR(p[j], cy_a), 0))
        cy_a = c.OR(c.AND(a[j], b[j]), c.AND(p[j], cy_a))
    s_add.append((cy_a, 0))
    t_sub0 = (p[0], 1)
    cy_s = c.gate(0b0100, a[0], b[0])
    t_sub = [None]
    for j in range(1, n):
        t_sub.append(c.XNOR(p[j], cy_s))
        cy_s = c.OR(c.gate(0b0100, a[j], b[j]), c.gate(0b0010, p[j], cy_s))
    s_sub = [(lgate_pos(c, 0b0110, t_sub0, (cy_s, 0)), 0)]
    d = lgate_pos(c, 0b1000, t_sub0, (cy_s, 0))
    for j in range(1, n - 1):
        s_sub.append((c.XOR(t_sub[j], d), 0))
        d = c.AND(t_sub[j], d)
    if n >= 2:
        s_sub.append((c.XOR(t_sub[n - 1], d), 0))
    s_sub.append((cy_s, 1))
    return s_add, s_sub


def butterfly_1c(c, a, b):
    """Shared-parity one's-complement (a+b, a-b) mod (2^B-1) butterfly on B-bit signed literals. Exact gates: 13*B - 8."""
    B = len(a)
    p = [lgate_pos(c, 0b0110, a[j], b[j]) for j in range(B)]
    t_a = [p[0]]
    cy_a = lgate_pos(c, 0b1000, a[0], b[0])
    for j in range(1, B):
        t_a.append(c.XOR(p[j], cy_a))
        cy_a = c.OR(lgate_pos(c, 0b1000, a[j], b[j]), c.AND(p[j], cy_a))
    s_a = [c.XOR(t_a[0], cy_a)]
    da = c.AND(t_a[0], cy_a)
    for j in range(1, B - 1):
        s_a.append(c.XOR(t_a[j], da))
        da = c.AND(t_a[j], da)
    s_a.append(c.XOR(t_a[B - 1], da))
    b_neg = [(w, nb ^ 1) for w, nb in b]
    t_s0 = (p[0], 1)
    cy_s = lgate_pos(c, 0b1000, a[0], b_neg[0])
    t_s = [None]
    for j in range(1, B):
        t_s.append(c.XNOR(p[j], cy_s))
        cy_s = c.OR(lgate_pos(c, 0b1000, a[j], b_neg[j]), c.gate(0b0010, p[j], cy_s))
    s_s = [lgate_pos(c, 0b0110, t_s0, (cy_s, 0))]
    ds = lgate_pos(c, 0b1000, t_s0, (cy_s, 0))
    for j in range(1, B - 1):
        s_s.append(c.XOR(t_s[j], ds))
        ds = c.AND(t_s[j], ds)
    s_s.append(c.XOR(t_s[B - 1], ds))
    return s_a, s_s


def build_aeh4_preprocess_lane(B, server):
    """Exact gates: 2*(11B - 18) + 2*(13B - 8) = 48*B - 52 (identical on both servers)."""
    c = Circuit()
    xs = [[c.input() for _ in range(B - 1)] for _ in range(4)]
    p12, m12 = butterfly_unsigned(c, xs[0], xs[1])
    p34, m34 = butterfly_unsigned(c, xs[2], xs[3])
    if server == 1:
        o0, o1 = butterfly_1c(c, p12, p34)
        o2, o3 = butterfly_1c(c, m12, m34)
    else:
        o0, o1 = butterfly_1c(c, p12, m34)
        o2, o3 = butterfly_1c(c, m12, p34)
    return c, o0 + o1 + o2 + o3


def build_aeh4_query():
    c = Circuit()
    r0, r1 = c.input(), c.input()
    u0, u1 = c.input(), c.input()
    return c, [u0, u1, c.XOR(u0, r0), c.XOR(u1, r1)]


def build_aeh4_reconstruct(m_w, B):
    """Exact gates: 6 * m_w * B + 6 * B - 8 (zero full-ODC redundancy)."""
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
    for j in range(1, B - 1):
        p = c.XOR(Ap[j], Bp[j])
        t.append(c.XOR(p, cy))
        cy = c.OR(c.AND(Ap[j], Bp[j]), c.AND(p, cy))
    t.append(c.XOR(c.XOR(Ap[B - 1], Bp[B - 1]), cy))
    d_cy = c.OR(t[0], c.AND(Ap[B - 1], Bp[B - 1]))
    S_hi = []
    for j in range(1, B - 1):
        S_hi.append(c.XOR(t[j], d_cy))
        d_cy = c.AND(t[j], d_cy)
    S_hi.append(c.XOR(t[B - 1], d_cy))
    out = mux_tree(c, S_hi, pos_bits)
    return c, out


def build_split_download_reconstruct(w_s):
    assert w_s >= 2 and (w_s & (w_s - 1)) == 0
    d = w_s.bit_length() - 1
    c = Circuit()
    r = c.input()
    pos_bits = [c.input() for _ in range(d)]
    A1 = [c.input() for _ in range(w_s)]
    A2 = [c.input() for _ in range(w_s)]
    return c, c.MUX(r, mux_tree(c, A1, pos_bits), mux_tree(c, A2, pos_bits))


LANES_B = [32768]


def point_aeh4(B, w=W):
    assert B >= 4 and (B & (B - 1)) == 0 and w % B == 0
    m_w = w // B
    server = dict(S=4 * w, R=1, B=1, U=w, GA=0, GP=m_w * (48 * B - 52), Cq=2, Ca=w)
    return dict(
        family="hadamard",
        variant="aeh4-1c-4KiB",
        params=dict(B=B, m_w=m_w, w=w),
        source_stated=True,
        n0=4 * m_w * (B - 1),
        servers=[dict(server), dict(server)],
        GQ=2,
        GR=6 * w + 6 * B - 8,
        kc="perfect",
        kp="perfect",
    )


def point_split_download(w=W):
    server = dict(S=w, R=1, B=1, U=w, GA=0, GP=0, Cq=0, Ca=w)
    return dict(
        family="hadamard",
        variant="split-download-4KiB",
        params=dict(w=w),
        source_stated=True,
        n0=2 * w,
        servers=[dict(server), dict(server)],
        GQ=0,
        GR=6 * w - 3,
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, w=W):
    return [point_split_download(w)] + [point_aeh4(B, w) for B in LANES_B]


def all_native_points(w=W):
    return [("split_download", point_split_download(w))] + [(f"aeh4_B{B}", point_aeh4(B, w)) for B in LANES_B]


NOMINATED_DIRECT_SUMS = {
    15: [
        {"x": "aeh4_B32768", "a": 7629161707, "y": "split_download", "b": 931296},
    ],
}


def nominated_direct_sums(k=15):
    return [dict(ds) for ds in NOMINATED_DIRECT_SUMS.get(int(k), [])]




def _full_odc_check(c, outputs, input_vectors):
    """Exact bit-sliced single-gate full-ODC check against {0, 1, w, ~w} for all non-descendant wires w
    plus absorbable standalone NOT check. Returns number of removable gates (must be 0)."""
    out_list = list(outputs)
    out_set = set(out_list)
    # Reachable nodes from outputs
    reach = set()
    stack = [o for o in out_list if o >= 0]
    while stack:
        v = stack.pop()
        if v in reach:
            continue
        reach.add(v)
        nd = c.nodes[v]
        if nd[0] == "g":
            if nd[2] >= 0: stack.append(nd[2])
            if nd[3] >= 0: stack.append(nd[3])
        elif nd[0] == "not" and nd[1] >= 0:
            stack.append(nd[1])

    # Build consumer adjacency & descendants on reachable graph
    consumers = {v: [] for v in reach}
    for v in reach:
        nd = c.nodes[v]
        if nd[0] == "g":
            if nd[2] >= 0: consumers[nd[2]].append(v)
            if nd[3] >= 0: consumers[nd[3]].append(v)
        elif nd[0] == "not" and nd[1] >= 0:
            consumers[nd[1]].append(v)

    N = len(input_vectors)
    ALL1 = (1 << N) - 1
    # Pack input bit-slices
    n_in = len(c.inputs)
    val = {ZERO: 0, ONE: ALL1}
    for k, idx in enumerate(c.inputs):
        mask = 0
        for t, vec in enumerate(input_vectors):
            if (vec >> k) & 1:
                mask |= (1 << t)
        val[idx] = mask

    def eval_gate_bits(table, va, vb):
        res = 0
        if table & 1: res |= (~va & ~vb) & ALL1
        if table & 2: res |= (~va & vb) & ALL1
        if table & 4: res |= (va & ~vb) & ALL1
        if table & 8: res |= (va & vb) & ALL1
        return res

    reach_sorted = sorted(reach)
    for v in reach_sorted:
        nd = c.nodes[v]
        if nd[0] == "g":
            val[v] = eval_gate_bits(nd[1], val[nd[2]], val[nd[3]])
        elif nd[0] == "not":
            val[v] = ALL1 ^ val[nd[1]]

    # Exact observability mask for each gate v (bit t is 1 iff flipping v changes >=1 output on vector t)
    findings = 0
    for g in reach_sorted:
        nd = c.nodes[g]
        if nd[0] == "in":
            continue
        # Check absorbable NOT
        if nd[0] == "not" and g not in out_set and consumers[g] and all(c.nodes[u][0] == "g" for u in consumers[g]):
            findings += 1
            continue
        # Descendants of g
        desc = set([g])
        q = [g]
        while q:
            u = q.pop()
            for w in consumers[u]:
                if w not in desc:
                    desc.add(w); q.append(w)
        desc_sorted = sorted(desc)
        # Re-evaluate with g flipped to get exact observability mask obs_g
        fval = dict(val)
        fval[g] = ALL1 ^ val[g]
        for u in desc_sorted:
            if u == g:
                continue
            un = c.nodes[u]
            if un[0] == "g":
                fval[u] = eval_gate_bits(un[1], fval[un[2]], fval[un[3]])
            elif un[0] == "not":
                fval[u] = ALL1 ^ fval[un[1]]
        obs = 0
        for o in out_list:
            obs |= (val[o] ^ fval[o])
        vg = val[g]
        # Test constants 0 and 1
        if ((vg & obs) == 0) or (((ALL1 ^ vg) & obs) == 0):
            findings += 1
            continue
        # Test all non-descendant existing wires w and ~w (exempting ~w when g is a primary output)
        is_po = g in out_set
        for w in reach_sorted:
            if w in desc:
                continue
            vw = val[w]
            if ((vg ^ vw) & obs) == 0:
                findings += 1
                break
            if (not is_po) and (((vg ^ vw ^ ALL1) & obs) == 0):
                findings += 1
                break
    return findings


def small_case_test():
    checked = 0
    B = 4
    M = (1 << B) - 1
    c_p1, o_p1 = build_aeh4_preprocess_lane(B, 1)
    c_p2, o_p2 = build_aeh4_preprocess_lane(B, 2)
    c_q, o_q = build_aeh4_query()
    c_r, o_r = build_aeh4_reconstruct(1, B)
    assert c_p1.size(o_p1) == 48 * B - 52
    assert c_p2.size(o_p2) == 48 * B - 52
    assert c_q.size(o_q) == 2
    assert c_r.size([o_r]) == 6 * 1 * B + 6 * B - 8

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
            assert sum(b << j for j, b in enumerate(A_tab[u])) % M == sum(signs_A[u][k] * xvals[k] for k in range(4)) % M
            assert sum(b << j for j, b in enumerate(B_tab[u])) % M == sum(signs_B[u][k] * xvals[k] for k in range(4)) % M
        for r_idx in range(4):
            rv0, rv1 = r_idx & 1, (r_idx >> 1) & 1
            rec_bits = bits[(3 - r_idx) * (B - 1):(4 - r_idx) * (B - 1)]
            for pos in range(B - 1):
                pb = [(pos >> k) & 1 for k in range((B - 2).bit_length())]
                for u_idx in range(4):
                    uv0, uv1 = u_idx & 1, (u_idx >> 1) & 1
                    q1_0, q1_1, q2_0, q2_1 = c_q.evaluate([rv0, rv1, uv0, uv1], o_q)
                    got = c_r.evaluate([rv0, rv1] + pb + [uv0, uv1] + A_tab[q1_0 + 2 * q1_1] + B_tab[q2_0 + 2 * q2_1], [o_r])[0]
                    assert got == rec_bits[pos]
                    checked += 1

    for B_t in (5, 6, 8, 16):
        cp1, op1 = build_aeh4_preprocess_lane(B_t, 1)
        cp2, op2 = build_aeh4_preprocess_lane(B_t, 2)
        assert cp1.size(op1) == 48 * B_t - 52
        assert cp2.size(op2) == 48 * B_t - 52
        checked += 2
    for m_w_t, B_t in ((2, 4), (4, 4), (8, 4), (2, 8), (8, 16)):
        cr, or_ = build_aeh4_reconstruct(m_w_t, B_t)
        assert cr.size([or_]) == 6 * m_w_t * B_t + 6 * B_t - 8
        checked += 1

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
                        got = c_r2.evaluate([rv0, rv1, lane] + pb + [uv0, uv1] + A_blk[u_idx] + B_blk[u_idx ^ r_idx], [o_r2])[0]
                        assert got == rec_bits[pos]
                        checked += 1

    c_sd, o_sd = build_split_download_reconstruct(4)
    assert c_sd.size([o_sd]) == 6 * 4 - 3
    for db in range(256):
        bits = [(db >> i) & 1 for i in range(8)]
        A1, A2 = bits[:4], bits[4:]
        for r in range(2):
            for pos in range(4):
                got = c_sd.evaluate([r, pos & 1, (pos >> 1) & 1] + A1 + A2, [o_sd])[0]
                assert got == bits[4 * r + pos]
                checked += 1
    for w_s in (8, 16, 32):
        cs, os_ = build_split_download_reconstruct(w_s)
        assert cs.size([os_]) == 6 * w_s - 3
        checked += 1

    # Exact full-ODC single-gate replacement verification across Preprocess, Query, Reconstruct, and Split-Download
    import random as _random
    # 1. Preprocess B=4 (exhaustive 4096 DBs) and B=8 (explicit carry-chain + seeded DBs)
    vecs_b4 = list(range(1 << 12))
    assert _full_odc_check(c_p1, o_p1, vecs_b4) == 0
    assert _full_odc_check(c_p2, o_p2, vecs_b4) == 0
    checked += 2
    B8 = 8
    H8 = 1 << (B8 - 1)
    extra8 = [
        (0, 0, 0, 0), (H8 - 1, H8 - 1, H8 - 1, H8 - 1),
        (H8 - 1, H8 - 1, 1, 0), (H8 - 1, 1, H8 - 1, 0), (1, H8 - 1, H8 - 1, 0),
        (H8 - 1, H8 - 1, 1, 1), (H8 - 1, 1, H8 - 1, 1), (1, H8 - 1, H8 - 1, 1),
        (H8 - 1, H8 - 1, H8 - 1, 1), (H8 - 1, H8 - 1, H8 - 1, 2),
    ]
    for j in range(B8 - 1):
        m_lo, bj = (1 << j) - 1, 1 << j
        extra8 += [(m_lo, 1, bj, 0), (bj, m_lo, 1, 0), (H8 - 1, bj, m_lo, 0), (H8 - 1, m_lo, bj, 0),
                   ((H8 - 1) ^ bj, bj, 1, 0), (H8 - 1, H8 - 1, bj, 0)]
    rng8 = _random.Random(42)
    extra8_ints = [sum(((x >> j) & 1) << (k * (B8 - 1) + j) for k, x in enumerate(t) for j in range(B8 - 1)) for t in extra8]
    vecs_b8 = list(dict.fromkeys(extra8_ints + [rng8.randrange(1 << 28) for _ in range(1024)]))
    cp1_8, op1_8 = build_aeh4_preprocess_lane(B8, 1)
    cp2_8, op2_8 = build_aeh4_preprocess_lane(B8, 2)
    assert _full_odc_check(cp1_8, op1_8, vecs_b8) == 0
    assert _full_odc_check(cp2_8, op2_8, vecs_b8) == 0
    checked += 2
    # 2. Query (exhaustive 16 inputs)
    assert _full_odc_check(c_q, o_q, list(range(16))) == 0
    checked += 1
    # 3. Reconstruct (m_w=1, B=4) and (m_w=2, B=4) on real Preprocess-generated parametric valid executions
    H4 = 8
    tups4 = [(0, 0, 0, 0), (7, 0, 0, 0), (1, 7, 7, 0), (7, 7, 7, 7), (7, 7, 1, 0), (7, 1, 7, 0), (7, 7, 1, 1), (7, 7, 6, 1)]
    for v in range(8):
        tups4 += [(v, 0, 0, 0), (0, v, 0, 0), (0, 0, v, 0), (0, 0, 0, v), (v, v, 0, 0), (v, 7, 0, 0), (1, v, 7, 0), (v, 1, 7, 0)]
    for j in range(3):
        m_lo, bj = (1 << j) - 1, 1 << j
        tups4 += [(m_lo, 1, bj, 0), (bj, m_lo, 1, 0), (7, bj, m_lo, 0), (7, m_lo, bj, 0), (7 ^ bj, bj, 1, 0), (7, 7, bj, 0)]
    tups4 = list(dict.fromkeys(tups4))
    prep4 = {}
    for x in tups4:
        ib = [((xv >> j) & 1) for xv in x for j in range(3)]
        v1 = c_p1.evaluate(ib, o_p1); v2 = c_p2.evaluate(ib, o_p2)
        prep4[x] = ([sum(v1[k * 4 + j] << j for j in range(4)) for k in range(4)],
                    [sum(v2[k * 4 + j] << j for j in range(4)) for k in range(4)])
    for mw_t, cr_t, or_t in ((1, c_r, o_r), (2, c_r2, o_r2)):
        d_t = mw_t.bit_length() - 1
        rvecs = []
        for x in tups4:
            A, Bv = prep4[x]
            other = (7, 0, 0, 0) if x == (0, 0, 0, 0) else (0, 0, 0, 0)
            Ao, Bo = prep4[other]
            for rp in range(4):
                for u in range(4):
                    v = u ^ rp
                    for pos in range(3):
                        for ell in range(mw_t):
                            bits = [rp & 1, (rp >> 1) & 1] + [(ell >> j) & 1 for j in range(d_t)] + [pos & 1, (pos >> 1) & 1, u & 1, (u >> 1) & 1]
                            for l in range(mw_t):
                                wA = A[u] if l == ell else Ao[u]
                                bits += [(wA >> j) & 1 for j in range(4)]
                            for l in range(mw_t):
                                wB = Bv[v] if l == ell else Bo[v]
                                bits += [(wB >> j) & 1 for j in range(4)]
                            rvecs.append(sum(b << idx for idx, b in enumerate(bits)))
        assert _full_odc_check(cr_t, [or_t], rvecs) == 0
        checked += 1
    # 4. Split-download Reconstruct (w_s=4)
    sd_vecs = []
    for db in range(256):
        for r in range(2):
            for pos in range(4):
                bits = [r, pos & 1, (pos >> 1) & 1] + [(db >> i) & 1 for i in range(8)]
                sd_vecs.append(sum(b << idx for idx, b in enumerate(bits)))
    assert _full_odc_check(c_sd, [o_sd], sd_vecs) == 0
    checked += 1
    return checked


def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for pid, p in all_native_points():
            s = p["servers"][0]
            print(pid, "n0=%.3g" % p["n0"], "W=%.4g" % (W * s["R"] + s["GA"]), "S=%.4g" % s["S"])
        for k_ds, ds_list in sorted(NOMINATED_DIRECT_SUMS.items()):
            print(f"nominated_direct_sums[10^{k_ds}]:", ds_list)
        return
    req = _json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test()
        print(_json.dumps({"mode": "small_case_test", "passed": True, "checked": checked}))
    elif mode == "size":
        k = int(req["k"])
        out = []
        for pid, p in all_native_points():
            s1, s2 = p["servers"][0], p["servers"][1]
            out.append({
                "id": pid,
                "n0": str(p["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(p["GQ"]),
                "gr": str(p["GR"]),
                "kc": "p" if p["kc"] == "perfect" else str(p["kc"]),
                "kp": "p" if p["kp"] == "perfect" else str(p["kp"]),
            })
        print(_json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out, "direct_sums": nominated_direct_sums(k)}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
