"""Cost script for 3D power-of-two cube two-server PIR over F_2 (rules.md revision 6.4).

Standard library only, exact integers, deterministic. It evaluates exactly the closed-form cost theorem of
proof.md (§5) and lists native points across grid sizes n = 10^9..10^24. small_case_test() explicitly builds
Query, Answer, and Reconstruct circuits on small parameters, verifies exact gate counts against the closed forms,
and runs exhaustive and end-to-end PIR recovery checks.

Parameters: integers k1, k2, k3 >= 2; L1 = 2^k1, L2 = 2^k2, L3 = 2^k3, n0 = L1 * L2 * L3, M = L1 + L2 + L3.
    per server (both identical):
      S = n0,  R = B = ceil(n0 / w),  U = n0,
      GA = 4 * n0 + 3 * L1 * L2 + L1 * L3 - M,  GP = 0,
      Cq = M,  Ca = M
    client:
      GQ = T_full(k1) + T_full(k2) + T_full(k3) + M
      GR = 3 * M - 1
    errors: perfect correctness, perfect privacy.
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


def build_full_decoder(c, bits):
    """Balanced tensor 1-hot decoder for k = len(bits) >= 1 wires (LSB first)."""
    k = len(bits)
    if k < 1:
        raise ValueError("bits must be non-empty")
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
    """Query circuit of proof.md §4.3 for k1, k2, k3 >= 2."""
    if min(k1, k2, k3) < 2:
        raise ValueError("requires k1, k2, k3 >= 2")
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


def build_answer(k1, k2, k3):
    """Factored two-pass answer circuit of proof.md §4.2 for k1, k2, k3 >= 2."""
    if min(k1, k2, k3) < 2:
        raise ValueError("requires k1, k2, k3 >= 2")
    L1, L2, L3 = 1 << k1, 1 << k2, 1 << k3
    c = Circuit()
    x = [[[c.input() for _ in range(L3)] for _ in range(L2)] for _ in range(L1)]
    u = [c.input() for _ in range(L1)]
    v = [c.input() for _ in range(L2)]
    w = [c.input() for _ in range(L3)]

    # Pass 1: Y[a][b] = XOR_c (x[a][b][c] AND w[c])
    Y = []
    for a in range(L1):
        row = []
        for b in range(L2):
            acc = c.AND(x[a][b][0], w[0])
            for cc in range(1, L3):
                acc = c.XOR(acc, c.AND(x[a][b][cc], w[cc]))
            row.append(acc)
        Y.append(row)

    # U[a] = XOR_b (Y[a][b] AND v[b])
    U = []
    for a in range(L1):
        acc = c.AND(Y[a][0], v[0])
        for b in range(1, L2):
            acc = c.XOR(acc, c.AND(Y[a][b], v[b]))
        U.append(acc)

    # V[b] = XOR_a (Y[a][b] AND u[a])
    V_out = []
    for b in range(L2):
        acc = c.AND(Y[0][b], u[0])
        for a in range(1, L1):
            acc = c.XOR(acc, c.AND(Y[a][b], u[a]))
        V_out.append(acc)

    # Pass 2: Z[a][c] = XOR_b (x[a][b][c] AND v[b])
    Z = []
    for a in range(L1):
        row = []
        for cc in range(L3):
            acc = c.AND(x[a][0][cc], v[0])
            for b in range(1, L2):
                acc = c.XOR(acc, c.AND(x[a][b][cc], v[b]))
            row.append(acc)
        Z.append(row)

    # W[c] = XOR_a (Z[a][c] AND u[a])
    W_out = []
    for cc in range(L3):
        acc = c.AND(Z[0][cc], u[0])
        for a in range(1, L1):
            acc = c.XOR(acc, c.AND(Z[a][cc], u[a]))
        W_out.append(acc)

    return c, x, u, v, w, U + V_out + W_out


def build_reconstruct(k1, k2, k3):
    """XOR-first reconstruction circuit of proof.md §4.4 for k1, k2, k3 >= 2."""
    if min(k1, k2, k3) < 2:
        raise ValueError("requires k1, k2, k3 >= 2")
    M = (1 << k1) + (1 << k2) + (1 << k3)
    c = Circuit()
    st = [c.input() for _ in range(M)]
    a1 = [c.input() for _ in range(M)]
    a2 = [c.input() for _ in range(M)]
    acc = c.AND(st[0], c.XOR(a1[0], a2[0]))
    for j in range(1, M):
        acc = c.XOR(acc, c.AND(st[j], c.XOR(a1[j], a2[j])))
    return c, st, a1, a2, acc


def point(k1, k2, k3, w=W):
    if min(k1, k2, k3) < 2:
        raise ValueError("requires k1, k2, k3 >= 2")
    L1, L2, L3 = 1 << k1, 1 << k2, 1 << k3
    n0 = L1 * L2 * L3
    M = L1 + L2 + L3
    R_blk = ceil_div(n0, w)
    GA = 4 * n0 + 3 * L1 * L2 + L1 * L3 - M
    GQ = T_full(k1) + T_full(k2) + T_full(k3) + M
    GR = 3 * M - 1
    server = dict(S=n0, R=R_blk, B=R_blk, U=n0, GA=GA, GP=0, Cq=M, Ca=M)
    return dict(
        family="cube-3d",
        variant="cube3d-pow2",
        params=dict(k1=k1, k2=k2, k3=k3),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


def _balanced_triple(grid_k):
    """Smallest power-of-two triple (k1 <= k2 <= k3) with 2^(k1+k2+k3) >= 10^grid_k."""
    ell = (10 ** grid_k - 1).bit_length()
    k1 = ell // 3
    rem = ell - k1
    k2 = rem // 2
    k3 = rem - k2
    return (k1, k2, k3)


PARAMS = sorted(set(_balanced_triple(gk) for gk in range(9, 25)))


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(k1, k2, k3, w) for k1, k2, k3 in PARAMS]


def _slice(table, x, y, mask):
    out = 0
    if table & 1:
        out |= ~x & ~y
    if table & 2:
        out |= ~x & y
    if table & 4:
        out |= x & ~y
    if table & 8:
        out |= x & y
    return out & mask


def evaluate_sliced(c, columns, outputs):
    count = max((col.bit_length() for col in columns), default=0)
    mask = (1 << count) - 1 if count else 0
    val = {ZERO: 0, ONE: mask}
    for wire, col in zip(c.inputs, columns):
        val[wire] = col
    for idx, node in enumerate(c.nodes):
        if node[0] == "g":
            val[idx] = _slice(node[1], val[node[2]] & mask, val[node[3]] & mask, mask)
        elif node[0] == "not":
            val[idx] = ~val[node[1]] & mask
    return [val[o] & mask for o in outputs]


def small_case_test():
    """Verify exact gate counts of Query, Answer, and Reconstruct across small (k1, k2, k3) triples,
    exhaustively evaluate build_full_decoder for k = 2..10, exhaustively evaluate Query on all (i, mask)
    pairs for (2, 2, 2), and run end-to-end PIR recovery across all indices and diverse databases/masks."""
    checked = 0

    # 1. Exact decoder checks for k = 2..14
    for k in range(2, 15):
        c = Circuit()
        b = [c.input() for _ in range(k)]
        lits = build_full_decoder(c, b)
        assert all(ng == 0 for _, ng in lits)
        outs = [w for w, _ in lits]
        assert c.size(outs) == T_full(k), ("T_full", k, c.size(outs), T_full(k))
        if k <= 10:
            n_in = 1 << k
            cols = []
            for bit in range(k):
                step = 1 << bit
                pat, plen = ((1 << step) - 1) << step, step << 1
                while plen < n_in:
                    pat |= pat << plen
                    plen <<= 1
                cols.append(pat & ((1 << n_in) - 1))
            got = evaluate_sliced(c, cols, outs)
            for idx_o, col_v in enumerate(got):
                assert col_v == (1 << idx_o), ("decoder", k, idx_o, col_v)
            checked += n_in * n_in

    # 2. Exact gate count checks for Query, Answer, Reconstruct
    for k1, k2, k3 in [(2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3), (2, 3, 4)]:
        L1, L2, L3 = 1 << k1, 1 << k2, 1 << k3
        n0 = L1 * L2 * L3
        M = L1 + L2 + L3
        cq, iw, coins, st, q2 = build_query(k1, k2, k3)
        want_gq = T_full(k1) + T_full(k2) + T_full(k3) + M
        assert cq.size(st + q2) == want_gq, ("GQ", k1, k2, k3, cq.size(st + q2), want_gq)

        ca, x, u, v, w, ans = build_answer(k1, k2, k3)
        want_ga = 4 * n0 + 3 * L1 * L2 + L1 * L3 - M
        assert ca.size(ans) == want_ga, ("GA", k1, k2, k3, ca.size(ans), want_ga)

        cr, rst, ra1, ra2, out = build_reconstruct(k1, k2, k3)
        want_gr = 3 * M - 1
        assert cr.size([out]) == want_gr, ("GR", k1, k2, k3, cr.size([out]), want_gr)

    # 3. Exhaustive Query check on (2, 2, 2) over ALL 64 indices x ALL 2^12 = 4096 coin masks (262,144 vectors)
    k1, k2, k3 = 2, 2, 2
    L1, L2, L3 = 4, 4, 4
    M = 12
    cq, iw, coins, st, q2 = build_query(k1, k2, k3)
    n_mask = 1 << M
    ones_m = (1 << n_mask) - 1
    z_cols = []
    for bit in range(M):
        step = 1 << bit
        pat, plen = ((1 << step) - 1) << step, step << 1
        while plen < n_mask:
            pat |= pat << plen
            plen <<= 1
        z_cols.append(pat & ones_m)
    for iv in range(64):
        i_cols = [ones_m if ((iv >> p) & 1) else 0 for p in range(6)]
        outs = evaluate_sliced(cq, i_cols + z_cols, st + q2)
        a_i = iv & 3
        b_i = (iv >> 2) & 3
        c_i = (iv >> 4) & 3
        hot = {a_i, 4 + b_i, 8 + c_i}
        for j in range(M):
            want_st = ones_m if j in hot else 0
            want_q2 = (ones_m ^ z_cols[j]) if j in hot else z_cols[j]
            assert outs[j] == want_st, ("exh_st", iv, j)
            assert outs[M + j] == want_q2, ("exh_q2", iv, j)
            checked += 2 * n_mask

    # 4. End-to-end PIR recovery on (2, 2, 2), (2, 2, 3), and (2, 3, 3) across ALL indices and multiple DBs/masks
    for k1, k2, k3 in [(2, 2, 2), (2, 2, 3), (2, 3, 3)]:
        L1, L2, L3 = 1 << k1, 1 << k2, 1 << k3
        n0 = L1 * L2 * L3
        M = L1 + L2 + L3
        cq, iw, coins, st, q2 = build_query(k1, k2, k3)
        ca, x, u, v, w, ans = build_answer(k1, k2, k3)
        cr, rst, ra1, ra2, out = build_reconstruct(k1, k2, k3)
        h = 0x9E3779B97F4A7C15 ^ (k1 << 8) ^ (k2 << 4) ^ k3
        db = []
        for _ in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            db.append((h >> 33) & 1)
        # x[a][b][c] corresponds to bit index i = a + L1 * (b + L2 * c)
        db_abc = [db[a + L1 * (b + L2 * cc)] for a in range(L1) for b in range(L2) for cc in range(L3)]
        masks = [0, (1 << M) - 1, 0xAAAA5555 & ((1 << M) - 1), 0x5555AAAA & ((1 << M) - 1)]
        for iv in range(n0):
            ib = bits_of(iv, k1 + k2 + k3)
            for mv in masks:
                q1_vals = bits_of(mv, M)
                q_out = cq.evaluate(ib + q1_vals, st + q2)
                st_vals, q2_vals = q_out[:M], q_out[M:]
                a1_vals = ca.evaluate(db_abc + q1_vals, ans)
                a2_vals = ca.evaluate(db_abc + q2_vals, ans)
                got = cr.evaluate(st_vals + a1_vals + a2_vals, [out])[0]
                assert got == db[iv], ("e2e", k1, k2, k3, iv, mv, got, db[iv])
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
                "id": f"c_{pr['k1']}_{pr['k2']}_{pr['k3']}",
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
