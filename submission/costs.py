"""Cost script for Telescoping Four-Russians 3D power-of-two cube two-server PIR over F_2 (rules.md rev 6.4).

Standard library only, exact integers, deterministic. It evaluates exactly the closed-form cost theorem of
proof.md (§5) for integers k1 >= 15 (so w = 32768 divides L1 = 2^k1), k2, k3 >= 3, and group size b >= 2 with
Gp2 = ceil(L2 / b) >= 3 and Gp3 = ceil(L3 / b) >= 3.

In each axis-2 and axis-3 group g in {0, ..., G' - 1} of size s_g in {b, L mod b}, both servers store the 2^{s_g}
telescoping group-XOR blocks:
    T_g[w_0, ..., w_{s_g - 1}] = X_{(g+1) mod G', 0} XOR (1 XOR w_0) X_{g, 0} XOR_{t=1..s_g-1} w_t X_{g, t}.
Because G' >= 3, every stored block is a distinct non-zero linear combination of database bits (no zero block, no
padding), the Gray-code preprocessing circuit has exact gate count GP = L1 * (L2*(B3 - Gp3) + L3*(B2 - Gp2)),
every read offset is directly the s_g query bits (zero address gates, zero non-zero masking gates), and the
telescoping shift X_{(g+1) mod G', 0} XOR X_{g, 0} cancels identically when the G' group reads are XORed.
"""

W = 32768
ZERO, ONE = -1, -2


def ceil_div(a, b):
    return (a + b - 1) // b


def T_full(k):
    """Exact gate count of the balanced tensor 1-hot decoder build_full_decoder for k >= 1 bits."""
    if k < 1:
        raise ValueError("k must be >= 1")
    if k == 1:
        return 1
    k1 = k // 2
    k2 = k - k1
    sub1 = 0 if k1 == 1 else T_full(k1)
    sub2 = 0 if k2 == 1 else T_full(k2)
    return sub1 + sub2 + (1 << k)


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
    def XOR(self, a, b): return self.gate(0b0110, a, b)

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
            elif node[0] == "not":
                if node[1] >= 0:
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


def bits_of(value, width):
    return [(value >> p) & 1 for p in range(width)]


def gray_order(s):
    """Shifted binary reflected Gray code of length 2^s starting at mask 1 (w_0=1, others=0)."""
    return [(g ^ (g >> 1)) ^ 1 for g in range(1 << s)]


def group_stats(L, b):
    """Return (G_full, rem, G_prime, B_blocks) for partitioning L elements into groups of size b (and optional tail rem)."""
    G_full, rem = divmod(L, b)
    G_prime = G_full + (1 if rem else 0)
    B_blocks = G_full * (1 << b) + ((1 << rem) if rem else 0)
    return G_full, rem, G_prime, B_blocks


def build_full_decoder(c, bits):
    k = len(bits)
    if k == 1:
        return [(bits[0], 1), (bits[0], 0)]
    k1 = k // 2
    lo = build_full_decoder(c, bits[:k1])
    hi = build_full_decoder(c, bits[k1:])
    out = []
    for wh, nh in hi:
        for wl, nl in lo:
            tab = 0
            for x in (0, 1):
                for y in (0, 1):
                    if (x ^ nl) & (y ^ nh):
                        tab |= 1 << (2 * x + y)
            out.append((c.gate(tab, wl, wh), 0))
    return out


def build_query(k1, k2, k3):
    L1, L2, L3 = 1 << k1, 1 << k2, 1 << k3
    c = Circuit()
    i_wires = [c.input() for _ in range(k1 + k2 + k3)]
    u_coins = [c.input() for _ in range(L1)]
    v_coins = [c.input() for _ in range(L2)]
    w_coins = [c.input() for _ in range(L3)]
    ea = [w for w, _ in build_full_decoder(c, i_wires[:k1])]
    eb = [w for w, _ in build_full_decoder(c, i_wires[k1:k1 + k2])]
    ec = [w for w, _ in build_full_decoder(c, i_wires[k1 + k2:])]
    q2_u = [c.XOR(u, e) for u, e in zip(u_coins, ea)]
    q2_v = [c.XOR(v, e) for v, e in zip(v_coins, eb)]
    q2_w = [c.XOR(w, e) for w, e in zip(w_coins, ec)]
    return c, i_wires, u_coins + v_coins + w_coins, ea + eb + ec, q2_u + q2_v + q2_w


def build_reconstruct(k1, k2, k3):
    M = (1 << k1) + (1 << k2) + (1 << k3)
    c = Circuit()
    st = [c.input() for _ in range(M)]
    a1 = [c.input() for _ in range(M)]
    a2 = [c.input() for _ in range(M)]
    acc = c.AND(st[0], c.XOR(a1[0], a2[0]))
    for j in range(1, M):
        acc = c.XOR(acc, c.AND(st[j], c.XOR(a1[j], a2[j])))
    return c, st, a1, a2, acc


def point(k1, k2, k3, b, w=W):
    if k1 < 15 or k2 < 3 or k3 < 3 or b < 2:
        raise ValueError("requires k1 >= 15, k2 >= 3, k3 >= 3, b >= 2")
    L1, L2, L3 = 1 << k1, 1 << k2, 1 << k3
    _, _, Gp2, B2 = group_stats(L2, b)
    _, _, Gp3, B3 = group_stats(L3, b)
    if Gp2 < 3 or Gp3 < 3:
        raise ValueError("requires ceil(L2 / b) >= 3 and ceil(L3 / b) >= 3")
    A = L1 // w
    n0 = L1 * L2 * L3
    M = L1 + L2 + L3
    S = L1 * (L2 * B3 + L3 * B2)
    R = A * (L2 * Gp3 + L3 * Gp2)
    U = w * R
    GA = L1 * L2 * (Gp3 + 3) + L1 * L3 * (Gp2 + 1) - M
    GP = L1 * (L2 * (B3 - Gp3) + L3 * (B2 - Gp2))
    GQ = T_full(k1) + T_full(k2) + T_full(k3) + M
    GR = 3 * M - 1
    server = dict(S=S, R=R, B=R, U=U, GA=GA, GP=GP, Cq=M, Ca=M)
    return dict(
        family="cube-3d-t4r",
        variant="cube3d-telescoping-4r",
        params=dict(k1=k1, k2=k2, k3=k3, b=b),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


# Selected native points for grid sizes k = 15..24 (with k1 >= 15) across b in {4, 8, 12}
PARAMS = [
    (16, 17, 17, 4),
    (16, 17, 17, 8),
    (16, 17, 17, 12),
    (18, 18, 18, 12),
    (20, 20, 20, 12),
    (22, 22, 23, 12),
    (24, 25, 25, 12),
    (26, 27, 27, 12),
]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(k1, k2, k3, b, w) for k1, k2, k3, b in PARAMS]


def small_case_test():
    """Verify exact Gray-code Preprocess gate count GP, Telescoping-4R Answer gate count GA, Query GQ,
    Reconstruct GR, and full end-to-end PIR recovery across small cubes (including exact divisibility
    and non-divisible tail groups with G' >= 3)."""
    checked = 0

    def make_groups(L, b):
        grps, pos = [], 0
        while pos < L:
            sz = min(b, L - pos)
            grps.append((pos, sz))
            pos += sz
        return grps

    for k1, k2, k3, b, w_sm in [(2, 3, 3, 2, 2), (2, 3, 3, 3, 2), (2, 4, 4, 4, 4), (2, 4, 4, 5, 4)]:
        L1, L2, L3 = 1 << k1, 1 << k2, 1 << k3
        n0 = L1 * L2 * L3
        M = L1 + L2 + L3
        grps2, grps3 = make_groups(L2, b), make_groups(L3, b)
        Gp2, Gp3 = len(grps2), len(grps3)
        B2 = sum(1 << sz for _, sz in grps2)
        B3 = sum(1 << sz for _, sz in grps3)
        assert Gp2 >= 3 and Gp3 >= 3

        # 1. Gray-code Preprocess circuit
        cp = Circuit()
        x_in = [[[cp.input() for _ in range(L3)] for _ in range(L2)] for _ in range(L1)]
        T1_wires, T2_wires = [], []
        for a in range(L1):
            for bi in range(L2):
                for g, (c0, sz) in enumerate(grps3):
                    c_next = grps3[(g + 1) % Gp3][0]
                    order = gray_order(sz)
                    cur = x_in[a][bi][c_next]
                    d = {order[0]: cur}
                    for pm, nm in zip(order, order[1:]):
                        cur = cp.XOR(cur, x_in[a][bi][c0 + (pm ^ nm).bit_length() - 1])
                        d[nm] = cur
                    T1_wires.extend(d[m] for m in range(1 << sz))
            for ci in range(L3):
                for g, (b0, sz) in enumerate(grps2):
                    b_next = grps2[(g + 1) % Gp2][0]
                    order = gray_order(sz)
                    cur = x_in[a][b_next][ci]
                    d = {order[0]: cur}
                    for pm, nm in zip(order, order[1:]):
                        cur = cp.XOR(cur, x_in[a][b0 + (pm ^ nm).bit_length() - 1][ci])
                        d[nm] = cur
                    T2_wires.extend(d[m] for m in range(1 << sz))
        want_gp = L1 * (L2 * (B3 - Gp3) + L3 * (B2 - Gp2))
        assert cp.size(T1_wires + T2_wires) == want_gp, ("GP", k1, k2, k3, b)

        # 2. Answer circuit
        ca = Circuit()
        r1 = [[[ca.input() for _ in range(Gp3)] for _ in range(L2)] for _ in range(L1)]
        r2 = [[[ca.input() for _ in range(Gp2)] for _ in range(L3)] for _ in range(L1)]
        u = [ca.input() for _ in range(L1)]
        v = [ca.input() for _ in range(L2)]
        w_q = [ca.input() for _ in range(L3)]
        Y = []
        for a in range(L1):
            row = []
            for bi in range(L2):
                acc = r1[a][bi][0]
                for g in range(1, Gp3):
                    acc = ca.XOR(acc, r1[a][bi][g])
                row.append(acc)
            Y.append(row)
        U = []
        for a in range(L1):
            acc = ca.AND(Y[a][0], v[0])
            for bi in range(1, L2):
                acc = ca.XOR(acc, ca.AND(Y[a][bi], v[bi]))
            U.append(acc)
        V_out = []
        for bi in range(L2):
            acc = ca.AND(Y[0][bi], u[0])
            for a in range(1, L1):
                acc = ca.XOR(acc, ca.AND(Y[a][bi], u[a]))
            V_out.append(acc)
        Z = []
        for a in range(L1):
            row = []
            for ci in range(L3):
                acc = r2[a][ci][0]
                for g in range(1, Gp2):
                    acc = ca.XOR(acc, r2[a][ci][g])
                row.append(acc)
            Z.append(row)
        W_out = []
        for ci in range(L3):
            acc = ca.AND(Z[0][ci], u[0])
            for a in range(1, L1):
                acc = ca.XOR(acc, ca.AND(Z[a][ci], u[a]))
            W_out.append(acc)
        want_ga = L1 * L2 * (Gp3 + 3) + L1 * L3 * (Gp2 + 1) - M
        assert ca.size(U + V_out + W_out) == want_ga, ("GA", k1, k2, k3, b)

        # 3. Query & Reconstruct gate counts
        cq, iw, coins, st, q2 = build_query(k1, k2, k3)
        assert cq.size(st + q2) == T_full(k1) + T_full(k2) + T_full(k3) + M
        cr, rst, ra1, ra2, out = build_reconstruct(k1, k2, k3)
        assert cr.size([out]) == 3 * M - 1

        # 4. Full end-to-end PIR recovery (Preprocess -> Query -> Telescoping Read -> Answer -> Reconstruct)
        h = 0x517CC1B727220A95 ^ (k1 << 12) ^ (k2 << 8) ^ (k3 << 4) ^ b
        db = []
        for _ in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            db.append((h >> 33) & 1)
        # x[a][bi][ci] = db[a + L1*(bi + L2*ci)]
        db_abc = [db[a + L1 * (bi + L2 * ci)] for a in range(L1) for bi in range(L2) for ci in range(L3)]
        t_vals = cp.evaluate(db_abc, T1_wires + T2_wires)
        idx_p = 0
        tbl1, tbl2 = {}, {}
        for a in range(L1):
            for bi in range(L2):
                for g, (_, sz) in enumerate(grps3):
                    for m in range(1 << sz):
                        tbl1[(a, bi, g, m)] = t_vals[idx_p]; idx_p += 1
        for a in range(L1):
            for ci in range(L3):
                for g, (_, sz) in enumerate(grps2):
                    for m in range(1 << sz):
                        tbl2[(a, ci, g, m)] = t_vals[idx_p]; idx_p += 1

        def run_server(q_bits):
            uv, vv, wv = q_bits[:L1], q_bits[L1:L1 + L2], q_bits[L1 + L2:]
            r1_v = [tbl1[(a, bi, g, sum(wv[c0 + t] << t for t in range(sz)))]
                    for a in range(L1) for bi in range(L2) for g, (c0, sz) in enumerate(grps3)]
            r2_v = [tbl2[(a, ci, g, sum(vv[b0 + t] << t for t in range(sz)))]
                    for a in range(L1) for ci in range(L3) for g, (b0, sz) in enumerate(grps2)]
            return ca.evaluate(r1_v + r2_v + uv + vv + wv, U + V_out + W_out)

        idx_step = 1 if n0 <= 256 else 17
        masks = [0, (1 << M) - 1, 0x5A5A5A5A & ((1 << M) - 1)]
        for iv in range(0, n0, idx_step):
            ib = bits_of(iv, k1 + k2 + k3)
            for mv in masks:
                q1_b = bits_of(mv, M)
                q_out = cq.evaluate(ib + q1_b, st + q2)
                st_b, q2_b = q_out[:M], q_out[M:]
                a1_b = run_server(q1_b)
                a2_b = run_server(q2_b)
                got = cr.evaluate(st_b + a1_b + a2_b, [out])[0]
                assert got == db[iv], ("e2e", k1, k2, k3, b, iv, mv)
                checked += 1

    return checked


def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for p in native_points():
            s = p["servers"][0]
            Wv = W * s["R"] + s["GA"]
            print(p["params"], "n0=%d" % p["n0"], "W=%d" % Wv, "S=%d" % s["S"],
                  "C=%d" % (s["Cq"] + s["Ca"]), "L=%d" % (p["GQ"] + p["GR"]),
                  "P=%d" % (s["S"] + s["GP"]))
        return
    req = _json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test()
        print(_json.dumps({"mode": "small_case_test", "passed": True, "checked": checked}))
    elif mode == "size":
        k = int(req["k"])
        pts = native_points()
        out = []
        for p in pts:
            s1, s2 = p["servers"][0], p["servers"][1]
            pr = p["params"]
            out.append({
                "id": f"c_{pr['k1']}_{pr['k2']}_{pr['k3']}_b{pr['b']}",
                "n0": str(p["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(p["GQ"]), "gr": str(p["GR"]),
                "kc": "p" if p["kc"] == "perfect" else str(p["kc"]),
                "kp": "p" if p["kp"] == "perfect" else str(p["kp"]),
            })
        print(_json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
