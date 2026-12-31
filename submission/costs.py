"""Cost script for Symmetrized Even-Odd Hadamard two-server PIR with 4 KiB records (rules.md revision 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact closed-form cost theorem of proof.md (§0, §5)
for every parameter k in {1, 3} U {2^d : d >= 2} with block size w = 32768 (4 KiB records). Every circuit (Preprocess,
Query, Answer, Reconstruct) has an exact closed-form gate count with zero procedure-defined counts and zero §5 padding.

Parameters: k in {1, 3} U {2^d : d >= 2}, w = 32768.
  k = 1 (split half-download primitive):
    n0 = 2w, S = w, R = B = 1, U = w, GA = GP = Cq = GQ = 0, Ca = w, GR = 6w - 3.
  k in {3} U {2^d : d >= 2}:
    n0 = 2 k w
    per server (both identical):
      S  = (2^k - 1) w
      R  = B = 2
      U  = 2 w
      GA = 2k - 3
      GP = (5 * 2^(k - 2) - k - 2) w
      Cq = 2(k - 1)
      Ca = 2 w
    client:
      GQ = 6k - 9
      GR = 10 w + 2k - 1
    errors: perfect correctness, perfect privacy.
"""
import itertools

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
        if self.nodes[a][0] == "not":
            return self.nodes[a][1]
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
        if a > b:
            a, b = b, a
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table == 0:
            return ZERO
        if table == 15:
            return ONE
        if table == 0b1100:
            return a
        if table == 0b0011:
            return self.NOT(a)
        if table == 0b1010:
            return b
        if table == 0b0101:
            return self.NOT(b)
        key = ("g", table, a, b)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def AND(self, a, b): return self.gate(0b1000, a, b)
    def OR(self, a, b): return self.gate(0b1110, a, b)
    def XOR(self, a, b): return self.gate(0b0110, a, b)
    def ANDNOT(self, a, b): return self.gate(0b0100, a, b)   # a & ~b
    def NOR(self, a, b): return self.gate(0b0001, a, b)
    def MUX(self, s, a, b): return self.XOR(a, self.AND(s, self.XOR(a, b)))

    def size(self, outputs):
        seen, stack = set(), [o for o in outputs if o >= 0]
        while stack:
            v = stack.pop()
            if v in seen or v < 0:
                continue
            seen.add(v)
            nd = self.nodes[v]
            if nd[0] == "g":
                stack.extend((nd[2], nd[3]))
            elif nd[0] == "not":
                stack.append(nd[1])
        return sum(1 for v in seen if self.nodes[v][0] in ("g", "not"))

    def evaluate(self, values, outputs):
        val = {ZERO: 0, ONE: 1}
        for w, v in zip(self.inputs, values):
            val[w] = v & 1
        for idx, nd in enumerate(self.nodes):
            if nd[0] == "g":
                val[idx] = (nd[1] >> (2 * val[nd[2]] + val[nd[3]])) & 1
            elif nd[0] == "not":
                val[idx] = 1 - val[nd[1]]
        return [val[o] for o in outputs]


def valid_k(k):
    return k == 1 or k == 3 or (k >= 4 and (k & (k - 1)) == 0)


def build_full_decoder(c, bits):
    """Exact binary decoder on d >= 2 bits: 2^(d+1) - 4 gates, zero ODCs."""
    d = len(bits)
    assert d >= 2
    b0, b1 = bits[0], bits[1]
    cur = [
        c.gate(0b0001, b1, b0),  # 00: ~b1 & ~b0
        c.gate(0b0010, b1, b0),  # 01: ~b1 & b0
        c.gate(0b0100, b1, b0),  # 10: b1 & ~b0
        c.gate(0b1000, b1, b0),  # 11: b1 & b0
    ]
    for lv in range(2, d):
        bl = bits[lv]
        cur = [c.gate(0b0100, w, bl) for w in cur] + [c.gate(0b1000, w, bl) for w in cur]
    return cur


def build_preprocess_s1(k):
    """One bit-slice of Server 1 preprocessing for k in {3} U {2^d : d >= 2}: (5*2^(k-2) - k - 2) XOR gates.
    Outputs: Table A1 (non-zero even-weight subsets of X[0..k-1], indexed by int(~u_lo) in [0, 2^(k-1)-2])
    followed by Table B1 (odd-weight subsets of Y[0..k-1], indexed by int(v_lo) in [0, 2^(k-1)-1])."""
    assert k >= 3 and valid_k(k)
    c = Circuit()
    X = [c.input() for _ in range(k)]
    Y = [c.input() for _ in range(k)]

    # Table A1: all 2^(k-1) - 1 non-zero even-weight subsets of X
    even_tbl = {}
    for sz in range(2, k + 1, 2):
        for S in itertools.combinations(range(k), sz):
            even_tbl[S] = c.XOR(X[S[0]], X[S[1]]) if sz == 2 else c.XOR(even_tbl[S[:-2]], even_tbl[S[-2:]])
    a1_outs = [None] * ((1 << (k - 1)) - 1)
    for u_lo in range(1, 1 << (k - 1)):
        S = tuple(t for t in range(k - 1) if (u_lo >> t) & 1)
        if len(S) % 2 == 1:
            S = S + (k - 1,)
        addr = ((1 << (k - 1)) - 1) ^ u_lo
        a1_outs[addr] = even_tbl[S]

    # Table B1: all 2^(k-1) odd-weight subsets of Y
    sub_y = {(t,): Y[t] for t in range(k - 1)}
    for sz in range(2, k):
        for S in itertools.combinations(range(k - 1), sz):
            sub_y[S] = c.XOR(sub_y[S[:-1]], Y[S[-1]])
    b1_outs = [None] * (1 << (k - 1))
    b1_outs[0] = Y[k - 1]
    for v_lo in range(1, 1 << (k - 1)):
        S = tuple(t for t in range(k - 1) if (v_lo >> t) & 1)
        b1_outs[v_lo] = sub_y[S] if len(S) % 2 == 1 else c.XOR(sub_y[S], Y[k - 1])

    return c, a1_outs, b1_outs


def build_query(k):
    """Query circuit for k in {3} U {2^d : d >= 2}: 6k - 9 gates."""
    assert k >= 3 and valid_k(k)
    c = Circuit()
    d = (k - 1).bit_length()
    b = c.input()
    r = [c.input() for _ in range(d)]
    u = [c.input() for _ in range(k - 1)]
    v = [c.input() for _ in range(k - 1)]
    e_r = [c.NOR(r[1], r[0]), r[0]] if k == 3 else build_full_decoder(c, r)[:k - 1]
    u2 = [c.XOR(u[t], c.ANDNOT(e_r[t], b)) for t in range(k - 1)]
    v1 = [c.XOR(v[t], c.AND(b, e_r[t])) for t in range(k - 1)]
    return c, u + v1, u2 + v


def build_answer_addr(k):
    """Even-table read address circuit for k in {3} U {2^d : d >= 2}: 2k - 3 gates."""
    assert k >= 3 and valid_k(k)
    c = Circuit()
    u = [c.input() for _ in range(k - 1)]
    nz = u[0]
    for t in range(1, k - 1):
        nz = c.OR(nz, u[t])
    addr = [c.ANDNOT(nz, u[t]) for t in range(k - 1)]
    return c, addr


def build_reconstruct(k, w):
    """Reconstruction circuit for k in {1, 3} U {2^d : d >= 2} and power-of-two w >= 4."""
    assert valid_k(k) and w >= 4 and (w & (w - 1)) == 0
    logw = (w - 1).bit_length()
    c = Circuit()
    b = c.input()
    cb = [c.input() for _ in range(logw)]
    if k == 1:
        A1 = [c.input() for _ in range(w)]
        B2 = [c.input() for _ in range(w)]
        ec = build_full_decoder(c, cb)
        def sel(blk):
            acc = c.AND(ec[0], blk[0])
            for i in range(1, w):
                acc = c.OR(acc, c.AND(ec[i], blk[i]))
            return acc
        return c, c.MUX(b, sel(A1), sel(B2))

    u = [c.input() for _ in range(k - 1)]
    v = [c.input() for _ in range(k - 1)]
    A1 = [c.input() for _ in range(w)]
    A2 = [c.input() for _ in range(w)]
    B1 = [c.input() for _ in range(w)]
    B2 = [c.input() for _ in range(w)]
    nz_u = u[0]
    for t in range(1, k - 1):
        nz_u = c.OR(nz_u, u[t])
    nz_v = v[0]
    for t in range(1, k - 1):
        nz_v = c.OR(nz_v, v[t])
    ec = build_full_decoder(c, cb)
    def sel(blk):
        acc = c.AND(ec[0], blk[0])
        for i in range(1, w):
            acc = c.OR(acc, c.AND(ec[i], blk[i]))
        return acc
    a1, a2, b1, b2 = sel(A1), sel(A2), sel(B1), sel(B2)
    ev = c.MUX(b, a1, b2)
    od = c.MUX(b, a2, b1)
    nz = c.MUX(b, nz_u, nz_v)
    return c, c.XOR(od, c.AND(nz, ev))


def point(k, w=W):
    if not valid_k(k):
        raise ValueError("requires k in {1, 3} U {2^d : d >= 2}")
    if k == 1:
        server = dict(S=w, R=1, B=1, U=w, GA=0, GP=0, Cq=0, Ca=w)
        return dict(
            family="hadamard",
            variant="eoh-4KiB",
            params=dict(k=1, w=w),
            source_stated=True,
            n0=2 * w,
            servers=[dict(server), dict(server)],
            GQ=0,
            GR=6 * w - 3,
            kc="perfect",
            kp="perfect",
        )
    s_bits = ((1 << k) - 1) * w
    gp_bits = (5 * (1 << (k - 2)) - k - 2) * w
    server = dict(
        S=s_bits,
        R=2,
        B=2,
        U=2 * w,
        GA=2 * k - 3,
        GP=gp_bits,
        Cq=2 * (k - 1),
        Ca=2 * w,
    )
    return dict(
        family="hadamard",
        variant="eoh-4KiB",
        params=dict(k=k, w=w),
        source_stated=True,
        n0=2 * k * w,
        servers=[dict(server), dict(server)],
        GQ=6 * k - 9,
        GR=10 * w + 2 * k - 1,
        kc="perfect",
        kp="perfect",
    )


K_PARAMS = [1, 3, 4, 8]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(k, w) for k in K_PARAMS]


# Nominated direct sums per grid size k (n = 10^k), rules.md §5.3 & §8.5
NOMINATED_DIRECT_SUMS = {
    15: [
        {"x": "eoh_k3", "a": 4577636718, "y": "eoh_k1", "b": 1525878909},
        {"x": "eoh_k3", "a": 3814697265, "y": "eoh_k1", "b": 3814697268},
    ],
}


def nominated_direct_sums(k=15):
    return [dict(ds) for ds in NOMINATED_DIRECT_SUMS.get(int(k), [])]


def small_case_test():
    """Exhaustively verifies gate counts, privacy uniformity, and end-to-end PIR correctness at small parameters."""
    checked = 0
    # 1. Exact closed-form gate counts across k in {1, 3, 4, 8}
    for ws in (4, 8):
        cr1, o1 = build_reconstruct(1, ws)
        assert cr1.size([o1]) == 6 * ws - 3
        checked += 1
    for k in (3, 4, 8):
        cp, a1o, b1o = build_preprocess_s1(k)
        assert cp.size(a1o + b1o) == 5 * (1 << (k - 2)) - k - 2
        cq, q1o, q2o = build_query(k)
        assert cq.size(q1o + q2o) == 6 * k - 9
        ca, ao = build_answer_addr(k)
        assert ca.size(ao) == 2 * k - 3
        for ws in (4, 8):
            cr, ro = build_reconstruct(k, ws)
            assert cr.size([ro]) == 10 * ws + 2 * k - 1
        checked += 5

    # 2. Exhaustive end-to-end PIR simulation for k = 1, 3, 4 with w = 4
    ws = 4
    logw = 2
    # k = 1 exhaustive over all indices i in [2*ws] on deterministic DB
    cr1, o1 = build_reconstruct(1, ws)
    X1 = [1, 0, 1, 1]
    Y1 = [0, 1, 1, 0]
    for b in (0, 1):
        for ci in range(ws):
            cb = [(ci >> t) & 1 for t in range(logw)]
            got = cr1.evaluate([b] + cb + X1 + Y1, [o1])[0]
            assert got == (Y1[ci] if b else X1[ci])
            checked += 1

    # k = 3 and k = 4 exhaustive over ALL valid (b, r, c) and ALL coin strings (u, v)
    for k in (3, 4):
        d = (k - 1).bit_length()
        cp, a1o, b1o = build_preprocess_s1(k)
        cq, q1o, q2o = build_query(k)
        ca, ao = build_answer_addr(k)
        cr, ro = build_reconstruct(k, ws)

        # Deterministic database X[0..k-1][0..ws-1], Y[0..k-1][0..ws-1]
        h = 0x9E3779B97F4A7C15 ^ (k << 4)
        X = []
        Y = []
        for _ in range(k):
            row_x, row_y = [], []
            for _ in range(ws):
                h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                row_x.append((h >> 33) & 1)
                h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                row_y.append((h >> 33) & 1)
            X.append(row_x)
            Y.append(row_y)

        # Preprocess both servers via the exact circuit bit-by-bit
        n_even = (1 << (k - 1)) - 1
        n_odd = 1 << (k - 1)
        A1_tbl = [[0] * ws for _ in range(n_even)]
        B1_tbl = [[0] * ws for _ in range(n_odd)]
        A2_tbl = [[0] * ws for _ in range(n_odd)]
        B2_tbl = [[0] * ws for _ in range(n_even)]
        for ci in range(ws):
            x_sl = [X[t][ci] for t in range(k)]
            y_sl = [Y[t][ci] for t in range(k)]
            vals_s1 = cp.evaluate(x_sl + y_sl, a1o + b1o)
            for idx in range(n_even):
                A1_tbl[idx][ci] = vals_s1[idx]
            for idx in range(n_odd):
                B1_tbl[idx][ci] = vals_s1[n_even + idx]
            # Server 2 swaps (X, Y) roles: B2 = even(Y), A2 = odd(X)
            vals_s2 = cp.evaluate(y_sl + x_sl, a1o + b1o)
            for idx in range(n_even):
                B2_tbl[idx][ci] = vals_s2[idx]
            for idx in range(n_odd):
                A2_tbl[idx][ci] = vals_s2[n_even + idx]

        # Exhaustive over every (b, r) and every coin pair (u, v)
        for b in (0, 1):
            for rv in range(k):
                rb = [(rv >> t) & 1 for t in range(d)]
                seen_q1, seen_q2 = set(), set()
                for uv in range(1 << (k - 1)):
                    ub = [(uv >> t) & 1 for t in range(k - 1)]
                    for vv in range(1 << (k - 1)):
                        vb = [(vv >> t) & 1 for t in range(k - 1)]
                        q_out = cq.evaluate([b] + rb + ub + vb, q1o + q2o)
                        q1 = q_out[:2 * (k - 1)]
                        q2 = q_out[2 * (k - 1):]
                        seen_q1.add(tuple(q1))
                        seen_q2.add(tuple(q2))
                        # Server 1 reads
                        a1_addr_bits = ca.evaluate(q1[:k - 1], ao)
                        a1_addr = sum(bit << t for t, bit in enumerate(a1_addr_bits))
                        b1_addr = sum(bit << t for t, bit in enumerate(q1[k - 1:]))
                        assert 0 <= a1_addr < n_even and 0 <= b1_addr < n_odd
                        # Server 2 reads
                        a2_addr = sum(bit << t for t, bit in enumerate(q2[:k - 1]))
                        b2_addr_bits = ca.evaluate(q2[k - 1:], ao)
                        b2_addr = sum(bit << t for t, bit in enumerate(b2_addr_bits))
                        assert 0 <= a2_addr < n_odd and 0 <= b2_addr < n_even

                        blk_A1 = A1_tbl[a1_addr]
                        blk_B1 = B1_tbl[b1_addr]
                        blk_A2 = A2_tbl[a2_addr]
                        blk_B2 = B2_tbl[b2_addr]
                        for ci in range(ws):
                            cb = [(ci >> t) & 1 for t in range(logw)]
                            got = cr.evaluate([b] + cb + ub + vb + blk_A1 + blk_A2 + blk_B1 + blk_B2, [ro])[0]
                            want = Y[rv][ci] if b else X[rv][ci]
                            assert got == want, (k, b, rv, uv, vv, ci, got, want)
                            checked += 1
                # Exact bijectivity -> perfect 1-server privacy!
                assert len(seen_q1) == (1 << (2 * (k - 1)))
                assert len(seen_q2) == (1 << (2 * (k - 1)))
    return checked


def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for p in native_points():
            s = p["servers"][0]
            Wv = W * s["R"] + s["GA"]
            print(p["params"], "n0=%.3g" % p["n0"], "W=%.4g" % Wv, "S=%.4g" % s["S"],
                  "C=%.4g" % (s["Cq"] + s["Ca"]), "L=%.4g" % (p["GQ"] + p["GR"]),
                  "P=%.4g" % (s["S"] + s["GP"]))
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
        pts = native_points()
        out = []
        for p in pts:
            s1, s2 = p["servers"][0], p["servers"][1]
            out.append({
                "id": f"eoh_k{p['params']['k']}",
                "n0": str(p["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(p["GQ"]), "gr": str(p["GR"]),
                "kc": "p" if p["kc"] == "perfect" else str(p["kc"]),
                "kp": "p" if p["kp"] == "perfect" else str(p["kp"]),
            })
        ds_list = nominated_direct_sums(k)
        print(_json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out, "direct_sums": ds_list}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
