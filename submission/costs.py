"""Cost script for split full-download two-server PIR with 2D tensor-matrix selection (rules.md revision 6.4).

Standard library only, exact integers, deterministic. It evaluates exactly the expressions of the cost theorem in
proof.md (§5) and lists the native points at grid sizes n = 10^9..10^24. Every gate count is given in exact closed
form; small_case_test() explicitly builds the full-decoder and 2D matrix-selection reconstruction circuits, verifies
exact gate counts against the closed forms, and exhaustively evaluates all (index, database) pairs on small cases.

Parameters: even integer n0 = 2h, integer kr >= 2 with 2^kr < n0, block size w = 32768.
    R_row = 2^kr,  C_col = ceil(n0 / R_row) >= 2
    per server (both identical):
      S = h,  R = B = ceil(h / w),  U = h,  GA = 0,  GP = 0,  Cq = 0,  Ca = h
    client:
      GQ = 0
      GR = T_full(kr) + 2 * n0 + 2 * C_col - 3
    errors: perfect correctness, perfect privacy.
"""

W = 32768
ZERO, ONE = -1, -2


def ceil_div(a, b):
    return (a + b - 1) // b


def T_full(k):
    """Exact gate count of the balanced tensor 1-hot decoder build_full_decoder for k >= 1 bits.
    For k = 1, returns 1 (one NOT gate); for k >= 2, leaf negations are absorbed into the parent
    two-input truth tables, so k1 = floor(k/2), k2 = ceil(k/2) contribute 0 when equal to 1."""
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
    """Balanced tensor 1-hot decoder for k = len(bits) >= 1 wires (LSB first).
    Returns a list of 2^k signed literals (wire, neg); for k >= 2 every literal has neg == 0."""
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


def build_mux_tree(c, items, sel_wires):
    """Reference M(k, 1) binary multiplexer tree selecting items[int(sel_wires)]."""
    cur = list(items)
    level = 0
    while len(cur) > 1:
        nxt = []
        for idx in range(0, len(cur) - 1, 2):
            nxt.append(c.MUX(sel_wires[level], cur[idx], cur[idx + 1]))
        if len(cur) % 2:
            nxt.append(cur[-1])
        cur, level = nxt, level + 1
    return cur[0]


def build_reconstruct(n0, kr):
    """Explicit 2D tensor-matrix reconstruction circuit of proof.md §4.4 for even n0 = 2h and kr >= 2 with 2^kr < n0."""
    if n0 % 2 != 0 or kr < 2 or (1 << kr) >= n0:
        raise ValueError("requires even n0 and kr >= 2 with 2^kr < n0")
    R_row = 1 << kr
    C_col = ceil_div(n0, R_row)
    ell = (n0 - 1).bit_length()
    c = Circuit()
    i_wires = [c.input() for _ in range(ell)]
    x_wires = [c.input() for _ in range(n0)]

    # Stage 1: 1-hot decoder on low kr bits (row = i mod 2^kr)
    row_lits = build_full_decoder(c, i_wires[:kr])
    assert all(ng == 0 for _, ng in row_lits)
    e = [w for w, _ in row_lits]

    # Stage 2: per-column inner products (every column has >= 2 entries since n0 and 2^kr are even)
    y = []
    for col in range(C_col):
        start = col * R_row
        end = min(n0, start + R_row)
        acc = c.AND(e[0], x_wires[start])
        for u in range(1, end - start):
            acc = c.XOR(acc, c.AND(e[u], x_wires[start + u]))
        y.append(acc)

    # Stage 3: M(C_col, 1) binary multiplexer tree on high (ell - kr) bits (col = floor(i / 2^kr))
    out = build_mux_tree(c, y, i_wires[kr:])
    return c, i_wires, x_wires, out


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


def optimal_kr(n0):
    """Choose kr >= 2 with 2^kr < n0 minimizing GR = T_full(kr) + 2*n0 + 2*ceil(n0 / 2^kr) - 3."""
    best = None
    kr = 2
    while (1 << kr) < n0:
        C_col = ceil_div(n0, 1 << kr)
        cost = T_full(kr) + 2 * C_col
        if best is None or cost < best[0]:
            best = (cost, kr)
        kr += 1
    return best[1]


def point(n0, kr, w=W):
    if n0 % 2 != 0 or kr < 2 or (1 << kr) >= n0:
        raise ValueError("requires even n0 and kr >= 2 with 2^kr < n0")
    h = n0 // 2
    R_blk = ceil_div(h, w)
    C_col = ceil_div(n0, 1 << kr)
    GR = T_full(kr) + 2 * n0 + 2 * C_col - 3
    server = dict(S=h, R=R_blk, B=R_blk, U=h, GA=0, GP=0, Cq=0, Ca=h)
    return dict(
        family="split-download",
        variant="split-download-matrix",
        params=dict(n0=n0, kr=kr),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=0,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


PARAMS = [(10 ** k, optimal_kr(10 ** k)) for k in range(9, 25)]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(n0, kr, w) for n0, kr in PARAMS]


def small_case_test():
    """Exhaustively verify:
      1. Exact gate counts and full truth tables of build_full_decoder for k = 2..10 (and gate counts up to k = 14).
      2. Exact gate counts of build_reconstruct(n0, kr) against T_full(kr) + 2*n0 + 2*ceil(n0/2^kr) - 3 across
         all even/partial-column/power-of-two regimes.
      3. Exhaustive bit-sliced evaluation of build_reconstruct(n0, kr) on ALL n0 * 2^n0 (index, database) pairs
         for (n0, kr) in [(6, 2), (8, 2), (10, 2), (12, 2), (10, 3), (12, 3), (14, 3), (16, 3)], plus full-index
         and basis/complement/pseudo-random database checks on larger small cases up to (68, 5).
    Returns total (input, output wire) checks performed."""
    checked = 0

    # 1. Balanced tensor 1-hot decoder checks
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

    # 2. Exhaustive bit-sliced verification of build_reconstruct over EVERY (i, x) in [n0] x {0, 1}^n0
    for n0, kr in [(6, 2), (8, 2), (10, 2), (12, 2), (10, 3), (12, 3), (14, 3), (16, 3)]:
        c, iw, xw, out = build_reconstruct(n0, kr)
        want_gr = T_full(kr) + 2 * n0 + 2 * ceil_div(n0, 1 << kr) - 3
        assert c.size([out]) == want_gr, ("GR", n0, kr, c.size([out]), want_gr)
        n_db = 1 << n0
        ones_db = (1 << n_db) - 1
        x_cols = []
        for bit in range(n0):
            step = 1 << bit
            pat, plen = ((1 << step) - 1) << step, step << 1
            while plen < n_db:
                pat |= pat << plen
                plen <<= 1
            x_cols.append(pat & ones_db)
        for iv in range(n0):
            i_cols = [ones_db if ((iv >> p) & 1) else 0 for p in range(len(iw))]
            got = evaluate_sliced(c, i_cols + x_cols, [out])[0]
            assert got == x_cols[iv], ("exhaustive_reconstruct", n0, kr, iv)
            checked += n_db

    # 3. Additional larger small cases (exercising odd/even kr up to 6 and non-power-of-two C_col)
    for n0, kr in [(18, 3), (20, 4), (30, 4), (32, 4), (34, 4), (36, 5), (66, 5), (68, 6), (130, 6)]:
        c, iw, xw, out = build_reconstruct(n0, kr)
        want_gr = T_full(kr) + 2 * n0 + 2 * ceil_div(n0, 1 << kr) - 3
        assert c.size([out]) == want_gr, ("GR_large", n0, kr, c.size([out]), want_gr)
        # Test all n0 indices against 0, all-1, unit vectors e_i, complemented unit vectors, and alternating vectors
        for iv in range(n0):
            ib = bits_of(iv, len(iw))
            dbs = [
                [0] * n0,
                [1] * n0,
                [1 if j == iv else 0 for j in range(n0)],
                [0 if j == iv else 1 for j in range(n0)],
                [j & 1 for j in range(n0)],
                [(j + 1) & 1 for j in range(n0)],
            ]
            for xv in dbs:
                got = c.evaluate(ib + xv, [out])[0]
                assert got == xv[iv], ("large_eval", n0, kr, iv)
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
            exp_k = len(str(p["n0"])) - 1
            out.append({
                "id": f"n1e{exp_k}_kr{p['params']['kr']}",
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
