"""Cost script: quadratic-phase half-cube Hadamard PIR over Z_{2^B - 1} with lanes (qp7) + split download.

Standard library only, exact integers, deterministic (rules.md revision 6.4, proof.md).

Scheme qp_m (m in {3, 7}, d = m - 1, N = 2^d records per lane), lane width B (power of two, 2 <= B <= w),
m_w = w / B lanes per block.  For m = 7 (the listed instance):
    n0  = 64 * m_w * (B - 1)
    per server j:  S = 64 w,  R = B = 8,  U = 8 w,  GA = 6,  GP_j = m_w * G_lane_j(B),  Cq = 6,  Ca = 8 w
    client:        GQ = 16 (procedure-defined, = 3d - 2),  GR = G_core(B) + 16 * M(m_w, B)
where G_lane_j(B) (preprocessing of one lane) and G_core(B) (reconstruction of the single-lane client, including
the reference multiplexer M(B - 1, 1) that selects the output bit) are procedure-defined counts of the circuits built
by build_pre_lane and build_client below, and M(k, b) = 3 (k - 1) b is the reference multiplexer of rules §5.
Split download (n0 = 2w): S = w, R = B = 1, U = w, GA = GP = Cq = 0, Ca = w, GQ = 0, GR = M(2w, 1) = 6w - 3.
Both points: perfect correctness, perfect privacy.

Modes (stdin JSON): {"mode": "small_case_test", "k": 15} (tests + client certificate), {"mode": "size", "k": 15}
(native points, nominated direct sum, and both preprocessing certificates), {"mode": "certify_pre1"},
{"mode": "certify_pre2"}, {"mode": "certify_client"}.
"""
import json
import random
import sys
import time

W = 32768
LISTED_B = 32          # lane width of the listed qp7 point

# ============================================================================================ circuit builder
# Literal-based Boolean circuit builder: 2-input gates cost 1; wires, fan-out and constants are free.
# A literal is 2 * node + neg; node 0 is the constant 0 (literal 0 = constant 0, literal 1 = constant 1).
# gate(table, a, b): table bit (2 x + y) is f(x, y).  Negated input literals are absorbed into the table; constant
# and repeated inputs are folded; a gate depending on one argument is replaced by that argument (possibly negated);
# a stored gate is normalised to f(0, 0) = 0 (a gate with f(0, 0) = 1 is stored as its complement and returned as a
# negated literal, so its consumers absorb the negation); identical stored gates are merged.  The gate count of a
# circuit is the number of stored gates that feed an output, plus one NOT gate for each node that must be presented
# negated at an output and cannot be stored complemented (output_nots; it is 0 for every circuit of this script).
ZERO, ONE = 0, 1


def _swap_rows(t):      # f(x, y) -> f(~x, y)
    return ((t >> 2) & 3) | ((t & 3) << 2)


def _swap_cols(t):      # f(x, y) -> f(x, ~y)
    return ((t >> 1) & 5) | ((t & 5) << 1)


def _transpose(t):      # f(x, y) -> f(y, x)
    return (t & 9) | ((t & 2) << 1) | ((t & 4) >> 1)


class Circuit:
    def __init__(self):
        self.kind = [0]          # 0 constant, 1 input, 2 gate
        self.ta = [0]
        self.ia = [0]
        self.ib = [0]
        self.memo = {}
        self.inputs = []

    def input(self):
        self.kind.append(1); self.ta.append(0); self.ia.append(0); self.ib.append(0)
        nid = len(self.kind) - 1
        self.inputs.append(nid)
        return 2 * nid

    def gate(self, t, la, lb):
        if la & 1:
            t = _swap_rows(t)
        if lb & 1:
            t = _swap_cols(t)
        a, b = la >> 1, lb >> 1
        if a == 0 and b == 0:
            return t & 1
        if a == 0 or b == 0 or a == b:
            if a == b:
                g0, g1, w = t & 1, (t >> 3) & 1, a
            elif a == 0:
                g0, g1, w = t & 1, (t >> 1) & 1, b
            else:
                g0, g1, w = t & 1, (t >> 2) & 1, a
            if g0 == g1:
                return g0
            return 2 * w + g0
        if a > b:
            a, b = b, a
            t = _transpose(t)
        if t in (0, 15):
            return t & 1
        if t == 0b1100:
            return 2 * a
        if t == 0b0011:
            return 2 * a + 1
        if t == 0b1010:
            return 2 * b
        if t == 0b0101:
            return 2 * b + 1
        neg = t & 1
        if neg:
            t ^= 15
        key = (t, a, b)
        nid = self.memo.get(key)
        if nid is None:
            self.kind.append(2); self.ta.append(t); self.ia.append(a); self.ib.append(b)
            nid = len(self.kind) - 1
            self.memo[key] = nid
        return 2 * nid + neg

    def AND(self, a, b): return self.gate(0b1000, a, b)
    def OR(self, a, b): return self.gate(0b1110, a, b)
    def XOR(self, a, b): return self.gate(0b0110, a, b)

    def MUX(self, s, a, b):
        """Reference multiplexer (checkers/reference_circuits.py): s ? b : a = a XOR (s AND (a XOR b))."""
        return self.XOR(a, self.AND(s, self.XOR(a, b)))

    def reach(self, lits):
        """Set of gate nodes that feed the given literals."""
        seen = set()
        stack = [l >> 1 for l in lits]
        kind, ia, ib = self.kind, self.ia, self.ib
        while stack:
            v = stack.pop()
            if v in seen or kind[v] != 2:
                continue
            seen.add(v)
            stack.append(ia[v]); stack.append(ib[v])
        return seen

    def output_nots(self, outs, gates):
        consumers = {}
        for v in gates:
            for u in (self.ia[v], self.ib[v]):
                consumers[u] = consumers.get(u, 0) + 1
        pos = {l >> 1 for l in outs if not l & 1}
        negs = {l >> 1 for l in outs if l & 1 and l > 1}
        return {v for v in negs if self.kind[v] != 2 or consumers.get(v, 0) or v in pos}

    def size(self, outs):
        g = self.reach(outs)
        return len(g) + len(self.output_nots(outs, g))


def mux_tree(c, strings, t):
    """Reference construction of M(k, b) (checkers/reference_circuits.py build_mux_tree), LSB-first index t."""
    items = list(strings)
    level = 0
    while len(items) > 1:
        nxt = []
        for a in range(0, len(items) - 1, 2):
            nxt.append([c.MUX(t[level], u, v) for u, v in zip(items[a], items[a + 1])])
        if len(items) % 2:
            nxt.append(items[-1])
        items, level = nxt, level + 1
    return items[0]


def M_ref(k, b):
    return 3 * (k - 1) * b


def evaluate(c, input_vals, mask):
    """Bit-sliced evaluation: input_vals[i] holds the sample bits of input i; returns the list of node values."""
    n = len(c.kind)
    val = [0] * n
    for nid, v in zip(c.inputs, input_vals):
        val[nid] = v & mask
    kind, ta, ia, ib = c.kind, c.ta, c.ia, c.ib
    for v in range(1, n):
        if kind[v] == 2:
            x, y, t = val[ia[v]], val[ib[v]], ta[v]
            if t == 8:
                r = x & y
            elif t == 6:
                r = x ^ y
            elif t == 14:
                r = x | y
            elif t == 4:
                r = x & ~y & mask
            elif t == 2:
                r = ~x & y & mask
            else:
                r = 0
                if t & 2: r |= ~x & y
                if t & 4: r |= x & ~y
                if t & 8: r |= x & y
                r &= mask
            val[v] = r
    return val


def litval(val, l, mask):
    return val[l >> 1] ^ (mask if l & 1 else 0)


# ============================================================================================ integer model
def pc(v):
    return bin(v).count("1")


def phi_neg(s):
    """phi(s) = (-1)^{|S|/2} for S = (parity(s), s) in the even-weight half cube; True iff phi(s) = -1."""
    wt = pc(s)
    wt += wt & 1
    return (wt // 2) % 2 == 1


def oc_add_int(a, b, B):
    """Pattern-exact one's-complement addition of B-bit patterns: s = a + b; if s >= 2^B then s - 2^B + 1."""
    s = a + b
    if s >= (1 << B):
        s = s - (1 << B) + 1
    return s


def wht_int(vals, B, server, d):
    """Pattern-exact stored words of one lane: the in-place butterfly recursion of proof.md §2.2."""
    N = 1 << d
    M1 = (1 << B) - 1
    words = [(M1 - vals[s]) if (server == 2 and phi_neg(s)) else vals[s] for s in range(N)]
    for k in range(d):
        bit = 1 << k
        for i in range(N):
            if not i & bit:
                u, v = words[i], words[i | bit]
                words[i], words[i | bit] = oc_add_int(u, v, B), oc_add_int(u, M1 - v, B)
    return words


def read_addrs(q, d):
    """Read order: q, q ^ 2^j (j = 0..d-1), ~q."""
    return [q] + [q ^ (1 << j) for j in range(d)] + [q ^ ((1 << d) - 1)]


def query_int(rho, coins, d):
    p = pc(rho) & 1
    return coins, coins ^ rho ^ (((1 << d) - 1) if p else 0)


def rot_of(m):
    """Y = 2^((m+1)/2 + 1) x(s*) for m in {3, 7}; rotating right by (m + 5) / 4 leaves 2 x(s*)."""
    assert m in (3, 7)
    return (m + 5) // 4


def check_params(m, B, mw):
    assert m in (3, 7), "qp_m is defined for m in {3, 7}"
    assert B >= 2 and B & (B - 1) == 0, "B must be a power of two >= 2"
    assert mw >= 1 and mw & (mw - 1) == 0, "m_w must be a power of two"


# ============================================================================================ circuits
def oc_add(c, a, b, p):
    """One's-complement sum modulo 2^B - 1 of B-bit literal words a, b given shared parities p_j = a_j XOR b_j:
    ripple-carry pass s = (a + b) mod 2^B with carry-out co, then the increment s + co (end-around carry)."""
    B = len(a)
    carry = ZERO
    s = []
    for j in range(B):
        s.append(c.XOR(p[j], carry))
        carry = c.OR(c.AND(a[j], b[j]), c.AND(p[j], carry))
    # Mixed constant top bits {0, 1} (first stage, exactly one operand complemented): when the end-around carry is 1,
    # the low B-1 bits of s are at most 2^(B-1) - 2, so the increment chain stops below bit B-1 (proof.md Lemma 3).
    mixed = {a[B - 1], b[B - 1]} == {ZERO, ONE}
    k = carry
    r = []
    for j in range(B):
        r.append(c.XOR(s[j], k))
        if j < B - 1:
            k = c.AND(s[j], k) if not (mixed and j == B - 2) else ZERO
    return r


def butterfly(c, u, v):
    """(u, v) -> (u + v, u - v) modulo 2^B - 1, where -v is the bitwise complement of v; the parities of the
    difference adder are the complements of those of the sum adder (shared gates)."""
    p = [c.XOR(x, y) for x, y in zip(u, v)]
    nv = [l ^ 1 for l in v]
    npar = [l ^ 1 for l in p]
    return oc_add(c, u, v, p), oc_add(c, u, nv, npar)


def build_pre_lane(m, B, server):
    """Preprocessing circuit of one lane of server 1 or 2.  Inputs: N = 2^(m-1) records of B-1 bits (LSB first).
    Outputs: N words of B bits; word y is the pattern T_server(y) of wht_int."""
    d = m - 1
    N = 1 << d
    c = Circuit()
    x = [[c.input() for _ in range(B - 1)] for _ in range(N)]
    words = []
    for s in range(N):
        wd = x[s] + [ZERO]
        if server == 2 and phi_neg(s):
            wd = [l ^ 1 for l in wd]
        words.append(wd)
    bfly = []
    for k in range(d):
        bit = 1 << k
        for i in range(N):
            if not i & bit:
                start = len(c.kind)
                words[i], words[i | bit] = butterfly(c, words[i], words[i | bit])
                bfly.append((k, start, len(c.kind), words[i], words[i | bit]))
    outs = [l for wd in words for l in wd]
    c.bfly = bfly
    return c, x, words, outs


def build_client(m, B, mw):
    """Query + Reconstruct of qp_m with m_w lanes of B bits per block.  Inputs: index i (L bits), d coins, and the
    2 (m+1) answer blocks of m_w B bits.  Returns literals of q1, q2 (queries) and out (output bit)."""
    check_params(m, B, mw)
    d = m - 1
    N = 1 << d
    NREAD = m + 1
    c = Circuit()
    dl = mw.bit_length() - 1
    n0 = N * mw * (B - 1)
    L = max(1, (n0 - 1).bit_length())
    idx = [c.input() for _ in range(L)]
    coins = [c.input() for _ in range(d)]
    wblk = mw * B
    a1 = [[c.input() for _ in range(wblk)] for _ in range(NREAD)]
    a2 = [[c.input() for _ in range(wblk)] for _ in range(NREAD)]
    rho = idx[0:d]
    lane = idx[d:d + dl]
    pos = idx[d + dl:]
    # ---------------- Query: par_j = rho_0 ^ ... ^ rho_j, p = par_{d-1}, t_j = rho_j ^ p (t_{d-1} = par_{d-2}),
    # q1 = coins, q2 = coins ^ t.
    par = [rho[0]]
    for j in range(1, d):
        par.append(c.XOR(par[-1], rho[j]))
    p = par[d - 1]
    t = [c.XOR(rho[j], p) for j in range(d - 1)] + [par[d - 2]]
    q2 = [c.XOR(coins[j], t[j]) for j in range(d)]
    q1 = list(coins)
    # ---------------- Reconstruct: control bits
    e2 = c.AND(rho[0], rho[1])                       # e2 = second elementary symmetric function of rho (mod 2)
    for j in range(2, d):
        e2 = c.XOR(e2, c.AND(par[j - 1], rho[j]))
    sigma = c.XOR(e2, p)                             # sigma = 1 iff popcount(rho) mod 4 in {1, 2}
    kap = c.AND(coins[0], rho[0])                    # kappa = <coins, rho> mod 2
    for j in range(1, d):
        kap = c.XOR(kap, c.AND(coins[j], rho[j]))
    ks = c.XOR(kap, sigma)
    sg1 = [kap] + [c.XOR(kap, rho[j]) for j in range(d)] + [c.XOR(kap, p)]
    sg2 = [ks] + [c.XOR(ks, rho[j]) for j in range(d)] + [c.XOR(ks, p)]
    # ---------------- lane selection (reference M(m_w, B) per block) and signs
    leaves = []
    for k in range(NREAD):
        for blk, sg in ((a1[k], sg1[k]), (a2[k], sg2[k])):
            word = mux_tree(c, [blk[l * B:(l + 1) * B] for l in range(mw)], lane) if mw > 1 else list(blk)
            leaves.append([c.XOR(bv, sg) for bv in word])
    # ---------------- cyclic carry-save reduction 2(m+1) -> 2 (FIFO of words)
    queue = list(leaves)
    while len(queue) > 2:
        X, Y, Z = queue.pop(0), queue.pop(0), queue.pop(0)
        S = [None] * B
        C = [None] * B
        for j in range(B):
            pp = c.XOR(X[j], Y[j])
            S[j] = c.XOR(pp, Z[j])
            C[(j + 1) % B] = c.OR(c.AND(X[j], Y[j]), c.AND(pp, Z[j]))
        queue.append(S)
        queue.append(C)
    P0, Q0 = queue
    r = rot_of(m)
    P = [P0[(j + r) % B] for j in range(B)]          # multiply by 2^-r: P + Q = 2 x(s*) (mod 2^B - 1)
    Q = [Q0[(j + r) % B] for j in range(B)]
    # ---------------- final stage: t = (P + Q) mod 2^B, d1 = t_0 | (P_{B-1} & Q_{B-1}), Sv = t[1..B-1] + d1
    tt = [c.XOR(P[0], Q[0])]
    cy = c.AND(P[0], Q[0])
    for j in range(1, B - 1):
        pp = c.XOR(P[j], Q[j])
        tt.append(c.XOR(pp, cy))
        cy = c.OR(c.AND(P[j], Q[j]), c.AND(pp, cy))
    tt.append(c.XOR(c.XOR(P[B - 1], Q[B - 1]), cy))
    gtop = c.AND(P[B - 1], Q[B - 1])
    d1 = c.OR(tt[0], gtop)
    Sv = []
    k = d1
    for j in range(1, B):
        Sv.append(c.XOR(tt[j], k))
        if j < B - 1:
            k = c.AND(tt[j], k)
    mark = len(c.kind)
    out = mux_tree(c, [[b] for b in Sv], pos)[0] if len(Sv) > 1 else Sv[0]
    return dict(c=c, m=m, d=d, B=B, mw=mw, n0=n0, L=L, idx=idx, coins=coins, a1=a1, a2=a2, q1=q1, q2=q2,
                out=out, Sv=Sv, mark=mark, dl=dl)


def client_counts(cl):
    c = cl["c"]
    gq = c.size(cl["q2"])
    tot = c.size(cl["q2"] + [cl["out"]])
    return gq, tot - gq


# ============================================================================================ cost theorem
_CACHE = {}


def lane_gates(m, B, server):
    key = ("lane", m, B, server)
    if key not in _CACHE:
        c, x, words, outs = build_pre_lane(m, B, server)
        _CACHE[key] = c.size(outs)
    return _CACHE[key]


def core_counts(m, B):
    """(GQ, G_core): gate counts of the single-lane client (m_w = 1)."""
    key = ("core", m, B)
    if key not in _CACHE:
        _CACHE[key] = client_counts(build_client(m, B, 1))
    return _CACHE[key]


def point_qp(m, B, w=W):
    check_params(m, B, w // B)
    assert w % B == 0
    d = m - 1
    N = 1 << d
    mw = w // B
    gq, gcore = core_counts(m, B)
    gr = gcore + 2 * (m + 1) * M_ref(mw, B)
    servers = []
    for j in (1, 2):
        servers.append(dict(S=N * w, R=m + 1, B=m + 1, U=(m + 1) * w, GA=d, GP=mw * lane_gates(m, B, j), Cq=d,
                            Ca=(m + 1) * w))
    return dict(family="hadamard", variant=f"qp{m}-halfcube-1c-lanes", params=dict(m=m, B=B, m_w=mw),
                n0=N * mw * (B - 1), servers=servers, GQ=gq, GR=gr, kc="perfect", kp="perfect")


def point_sd(w=W):
    s = dict(S=w, R=1, B=1, U=w, GA=0, GP=0, Cq=0, Ca=w)
    return dict(family="download", variant="split-download-4KiB", params=dict(w=w), n0=2 * w,
                servers=[dict(s), dict(s)], GQ=0, GR=M_ref(2 * w, 1), kc="perfect", kp="perfect")


def all_native_points(w=W):
    return [(f"qp7_B{LISTED_B}", point_qp(7, LISTED_B, w)), ("split_download", point_sd(w))]


def native_points(grid_sizes=None, cap=None, w=W):
    return [p for _, p in all_native_points(w)]


def best_direct_sum(n, px, py, w=W):
    """Largest a (then smallest b) with a n_X + b n_Y >= n and S = a S_X + b S_Y <= n (both S multiples of w)."""
    sx = max(s["S"] for s in px["servers"])
    sy = max(s["S"] for s in py["servers"])
    nx, ny = px["n0"], py["n0"]
    best = None
    # coverage a nx + b ny >= n with b = ceil((n - a nx) / ny); storage a sx + b sy <= n
    hi = n // sx
    lo, a = 1, None
    while lo <= hi:                 # storage(a) with minimal b is increasing in a here (sx > (nx/ny) sy is false)
        mid = (lo + hi) // 2
        b = max(1, -(-(n - mid * nx) // ny))
        if mid * sx + b * sy <= n:
            a, lo = mid, mid + 1
        else:
            hi = mid - 1
    if a is None:
        return None
    b = max(1, -(-(n - a * nx) // ny))
    return a, b


def nominated_direct_sums(k=15, w=W):
    n = 10 ** k
    pts = dict(all_native_points(w))
    ab = best_direct_sum(n, pts[f"qp7_B{LISTED_B}"], pts["split_download"], w)
    if ab is None:
        return []
    return [{"n": str(n), "X": f"qp7_B{LISTED_B}", "a": str(ab[0]), "Y": "split_download", "b": str(ab[1])}]


# ============================================================================================ small-case tests
def test_pre_exhaustive(m, B):
    """Every database of one lane (2^(N (B-1)) of them): circuit words == wht_int patterns, both servers."""
    d = m - 1
    N = 1 << d
    nb = N * (B - 1)
    K = 1 << nb
    mask = (1 << K) - 1
    checked = 0
    # column of input bit t over all samples k: bit t of k
    cols = []
    for tbit in range(nb):
        blk = (1 << (1 << tbit)) - 1                 # run of 2^t ones
        period = 1 << (tbit + 1)
        pat = blk << (1 << tbit)                     # bit k of the column is bit t of k
        rep = 0
        for st in range(0, K, period):
            rep |= pat << st
        cols.append(rep & mask)
    for server in (1, 2):
        c, x, words, outs = build_pre_lane(m, B, server)
        val = evaluate(c, cols, mask)
        wv = [[litval(val, l, mask) for l in wd] for wd in words]
        for k in range(K):
            db = [(k >> (s * (B - 1))) & ((1 << (B - 1)) - 1) for s in range(N)]
            ref = wht_int(db, B, server, d)
            for y in range(N):
                got = 0
                for j in range(B):
                    got |= ((wv[y][j] >> k) & 1) << j
                assert got == ref[y], ("pre", m, B, server, k, y, got, ref[y])
                checked += 1
    return checked


def run_protocol(m, B, mw, execs):
    """Evaluate the client circuit (with the answers produced from the preprocessing circuits' stored words) on the
    list of executions (lane databases, i, coins); returns (output column, wanted column, K, circuit dict)."""
    d = m - 1
    N = 1 << d
    cl = build_client(m, B, mw)
    c = cl["c"]
    K = len(execs)
    mask = (1 << K) - 1
    pre = [build_pre_lane(m, B, s) for s in (1, 2)]
    # stored words via the preprocessing circuits (bit-sliced over executions, one lane at a time)
    stored = []                                       # stored[server][lane][y] = list of B column ints
    for si, (pc_, x, words, outs) in enumerate(pre):
        per_lane = []
        for lane in range(mw):
            cols = []
            for s in range(N):
                for j in range(B - 1):
                    col = 0
                    for kk in range(K - 1, -1, -1):
                        col = (col << 1) | ((execs[kk][0][lane][s] >> j) & 1)
                    cols.append(col)
            val = evaluate(pc_, cols, mask)
            per_lane.append([[litval(val, l, mask) for l in wd] for wd in words])
        stored.append(per_lane)
    cols = {}

    def setcol(lit, colv):
        cols[lit >> 1] = colv

    # index, coins columns
    for j, l in enumerate(cl["idx"]):
        setcol(l, sum(((e[1] >> j) & 1) << kk for kk, e in enumerate(execs)))
    for j, l in enumerate(cl["coins"]):
        setcol(l, sum(((e[2] >> j) & 1) << kk for kk, e in enumerate(execs)))
    # answers: block address of read r for execution kk depends on the query; build per-read columns by selection
    addr1 = [read_addrs(query_int(e[1] & (N - 1), e[2], d)[0], d) for e in execs]
    addr2 = [read_addrs(query_int(e[1] & (N - 1), e[2], d)[1], d) for e in execs]
    for r in range(m + 1):
        for si, (blocks, addrs) in enumerate(((cl["a1"], addr1), (cl["a2"], addr2))):
            groups = {}
            for kk in range(K):
                groups.setdefault(addrs[kk][r], 0)
                groups[addrs[kk][r]] |= 1 << kk
            for lane in range(mw):
                for j in range(B):
                    colv = 0
                    for y, gm in groups.items():
                        colv |= stored[si][lane][y][j] & gm
                    setcol(blocks[r][lane * B + j], colv)
    val = evaluate(c, [cols.get(nid, 0) for nid in c.inputs], mask)
    got = litval(val, cl["out"], mask)
    want = 0
    for kk, (dbs, i, coins) in enumerate(execs):
        rho = i & (N - 1)
        lane = (i >> d) & (mw - 1)
        posv = i >> (d + cl["dl"])
        want |= ((dbs[lane][rho] >> posv) & 1) << kk
    # queries: q1 = coins, q2 = coins ^ rho ^ (p ? all-ones : 0)
    for j in range(d):
        gq2 = litval(val, cl["q2"][j], mask)
        wq2 = sum(((query_int(e[1] & (N - 1), e[2], d)[1] >> j) & 1) << kk for kk, e in enumerate(execs))
        assert gq2 == wq2, ("q2", m, B, mw, j)
    return got, want, K, cl


def test_client_exhaustive(m, B, mw):
    """Every database, every index i < n0 and every coin value: output == x_i."""
    d = m - 1
    N = 1 << d
    n0 = N * mw * (B - 1)
    nb = mw * N * (B - 1)
    execs = []
    for db in range(1 << nb):
        dbs = [[(db >> ((l * N + s) * (B - 1))) & ((1 << (B - 1)) - 1) for s in range(N)] for l in range(mw)]
        for i in range(n0):
            for coins in range(N):
                execs.append((dbs, i, coins))
    checked = 0
    CH = 1 << 16
    for st in range(0, len(execs), CH):
        part = execs[st:st + CH]
        got, want, K, cl = run_protocol(m, B, mw, part)
        assert got == want, ("client", m, B, mw, st)
        checked += K
    return checked


def test_client_random(m, B, mw, K, seed):
    rnd = random.Random(seed)
    N = 1 << (m - 1)
    H = 1 << (B - 1)
    n0 = N * mw * (B - 1)
    execs = []
    for kk in range(K):
        dbs = [[rnd.randrange(H) for _ in range(N)] for _ in range(mw)]
        if kk % 8 == 0:
            dbs = [[rnd.choice((0, H - 1)) for _ in range(N)] for _ in range(mw)]
        execs.append((dbs, rnd.randrange(n0), rnd.randrange(N)))
    got, want, K, cl = run_protocol(m, B, mw, execs)
    assert got == want, ("client-random", m, B, mw)
    return K


def test_client_all_idx_coins(m, B, mw, ndb, seed):
    """Every index i < n0 and every coin value, for ndb databases (all-zero, all-max, and seeded ones)."""
    rnd = random.Random(seed)
    N = 1 << (m - 1)
    H = 1 << (B - 1)
    n0 = N * mw * (B - 1)
    dblist = [[[0] * N for _ in range(mw)], [[H - 1] * N for _ in range(mw)]]
    while len(dblist) < ndb:
        dblist.append([[rnd.randrange(H) for _ in range(N)] for _ in range(mw)])
    checked = 0
    for dbs in dblist:
        execs = [(dbs, i, coins) for i in range(n0) for coins in range(N)]
        got, want, K, cl = run_protocol(m, B, mw, execs)
        assert got == want, ("client-all-idx", m, B, mw)
        checked += K
    return checked


def test_count_identity(m, B, mw):
    """Full client (with lane multiplexers) has GQ = core GQ and GR = G_core + 2 (m+1) M(m_w, B)."""
    gq, gr = client_counts(build_client(m, B, mw))
    gq0, g0 = core_counts(m, B)
    assert gq == gq0 == 3 * (m - 1) - 2, ("GQ", m, B, mw, gq, gq0)
    assert gr == g0 + 2 * (m + 1) * M_ref(mw, B), ("GR", m, B, mw, gr, g0)
    return 1


def test_mux_ref():
    """mux_tree has M(k, b) = 3 (k - 1) b gates on distinct leaves."""
    for k in (2, 3, 5, 31, 32):
        c = Circuit()
        t = [c.input() for _ in range(max(1, (k - 1).bit_length()))]
        leaves = [[c.input() for _ in range(2)] for _ in range(k)]
        o = mux_tree(c, leaves, t)
        assert c.size(o) == M_ref(k, 2), (k, c.size(o))
    return 5


def small_case_test():
    t0 = time.time()
    rep = {}
    rep["mux_ref"] = test_mux_ref()
    # preprocessing: every database, both servers, m = 3 at B = 2, 4
    rep["pre_m3_B2"] = test_pre_exhaustive(3, 2)
    rep["pre_m3_B4"] = test_pre_exhaustive(3, 4)
    # full protocol: every database, index and coin value
    rep["proto_m3_B2_mw1"] = test_client_exhaustive(3, 2, 1)
    rep["proto_m3_B2_mw2"] = test_client_exhaustive(3, 2, 2)
    rep["proto_m3_B2_mw4_random"] = test_client_random(3, 2, 4, 4096, 3)
    rep["proto_m3_B4_mw1"] = test_client_exhaustive(3, 4, 1)
    # m = 7 end-to-end on seeded databases (the exhaustive domain is too large), incl. listed B
    rep["proto_m7_B4_mw1_all_idx_coins"] = test_client_all_idx_coins(7, 4, 1, 6, 4)
    rep["proto_m7_B4_mw2_random"] = test_client_random(7, 4, 2, 2048, 1)
    rep["proto_m7_B32_mw2_random"] = test_client_random(7, LISTED_B, 2, 1024, 2)
    # counting identities GR(m_w) = G_core + 2(m+1) M(m_w, B)
    ids = 0
    for (m, B, mws) in ((3, 2, (1, 2, 4, 8)), (3, 4, (1, 2, 4)), (7, 4, (1, 2, 4)), (7, LISTED_B, (1, 2, 4, 8, 16))):
        for mw in mws:
            ids += test_count_identity(m, B, mw)
    rep["count_identities"] = ids
    # closed forms of the procedure-defined counts (m = 7, B >= 4), proof.md §5.2
    for B in (4, 8, 16, 32, 64):
        assert lane_gates(7, B, 1) == 2432 * B - 1856, ("lane1", B)
        assert lane_gates(7, B, 2) == 2464 * B - 1904, ("lane2", B)
        assert core_counts(7, B) == (16, 96 * B + 23), ("core", B)
    rep["closed_forms_B"] = [4, 8, 16, 32, 64]
    rep["seconds"] = round(time.time() - t0, 1)
    return rep


# ============================================================================================ certificates
# Mechanical no-padding certificates at the listed parameters (proof.md §6): over explicit honest executions,
# (a) every counted gate takes both values, (b) no two wires (counted gates and the circuit inputs they read) are
# equal or complementary on all sampled executions, (c) own-input ODC: for every counted gate no replacement in
# {0, 1, a, ~a, b, ~b} agrees with it on all sampled executions where flipping the gate is observable.


def distinctness(c, val, mask, outs, extra_wires=()):
    gates = c.reach(outs)
    wires = set(gates)
    for v in gates:
        for u in (c.ia[v], c.ib[v]):
            if c.kind[u] == 1:
                wires.add(u)
    for l in outs:
        if c.kind[l >> 1] == 1:
            wires.add(l >> 1)
    wires |= set(extra_wires)
    consts = [v for v in gates if val[v] == 0 or val[v] == mask]
    seen = {}
    coll = []
    for v in sorted(wires):
        x = val[v]
        key = x if not x & 1 else x ^ mask
        if key in seen:
            coll.append((seen[key], v))
        else:
            seen[key] = v
    return gates, len(wires), consts, coll


def _fanout(c, nodes):
    fo = {}
    for v in nodes:
        for u in (c.ia[v], c.ib[v]):
            fo.setdefault(u, []).append(v)
    return fo


def _gate_eval(t, x, y, mask):
    r = 0
    if t & 2: r |= ~x & y
    if t & 4: r |= x & ~y
    if t & 8: r |= x & y
    return r & mask


def flip_propagate(c, val, mask, g, fo, allowed, watch):
    """Complement node g on all samples, re-evaluate the gates of `allowed` downstream (event-driven in topological
    = node order) and return {node: new value} for the changed nodes among `watch`."""
    import heapq
    new = {g: val[g] ^ mask}
    heap = [w for w in fo.get(g, ()) if w in allowed]
    heapq.heapify(heap)
    queued = set(heap)
    ta, ia, ib = c.ta, c.ia, c.ib
    while heap:
        v = heapq.heappop(heap)
        queued.discard(v)
        a, b = ia[v], ib[v]
        r = _gate_eval(ta[v], new.get(a, val[a]), new.get(b, val[b]), mask)
        if r != val[v]:
            new[v] = r
            for w in fo.get(v, ()):
                if w in allowed and w not in queued:
                    heapq.heappush(heap, w)
                    queued.add(w)
        elif v in new:
            del new[v]
    return {v: new[v] for v in watch if v in new}


def own_input_odc(c, val, mask, gates, obs_fn):
    bad = []
    for g in gates:
        obs = obs_fn(g)
        vg = val[g]
        va, vb = val[c.ia[g]], val[c.ib[g]]
        for name, vr in (("0", 0), ("1", mask), ("a", va), ("~a", va ^ mask), ("b", vb), ("~b", vb ^ mask)):
            if not ((vg ^ vr) & obs):
                bad.append((g, name))
    return bad


# ---- honest databases for the preprocessing certificate
def _stage_words(x, B, server, k, d):
    M1 = (1 << B) - 1
    N = 1 << d
    words = [(M1 - v) if (server == 2 and phi_neg(s)) else v for s, v in enumerate(x)]
    for kk in range(k):
        bit = 1 << kk
        for i in range(N):
            if not i & bit:
                u, v = words[i], words[i | bit]
                words[i], words[i | bit] = oc_add_int(u, v, B), oc_add_int(u, M1 - v, B)
    return words


def _solve_side(rnd, x, B, server, k, pos, target, d):
    """Set the 2^k records feeding word `pos` before stage k so that its residue mod 2^B - 1 is that of `target`
    and its pattern equals `target` (first stage: the record literal itself)."""
    M1 = (1 << B) - 1
    H = 1 << (B - 1)
    lowmask = (1 << k) - 1
    plow, phigh = pos & lowmask, pos & ~lowmask
    sup = [sg | phigh for sg in range(1 << k)]
    if k == 0:
        s = sup[0]
        v = (M1 - target) if (server == 2 and phi_neg(s)) else target
        if 0 <= v < H:
            x[s] = v
            return True
        return False
    if target in (0, M1):
        return False
    for _ in range(40):
        for s in sup:
            x[s] = rnd.randrange(H) if rnd.random() < 0.5 else 0
        order = list(range(1 << k))
        rnd.shuffle(order)
        for sg0 in order:
            s0 = sg0 | phigh
            rest = 0
            for sg in range(1 << k):
                if sg == sg0:
                    continue
                s = sg | phigh
                xv = -x[s] if (server == 2 and phi_neg(s)) else x[s]
                rest += (-1) ** pc(plow & sg) * xv
            xp = ((-1) ** pc(plow & sg0) * (target - rest)) % M1
            if server == 2 and phi_neg(s0):
                xp = (-xp) % M1
            if xp < H:
                x[s0] = xp
                return True
    return False


def _pattern_range(B, server, k, pos):
    M1 = (1 << B) - 1
    H = 1 << (B - 1)
    if k == 0:
        return (H, M1) if (server == 2 and phi_neg(pos)) else (0, H - 1)
    return (1, M1 - 1)


def _event_targets(rnd, B, typ, L, ra, rb):
    """Operand patterns (a, b) in ranges ra, rb for which the sum (typ 0) or difference (typ 1) adder has an
    end-around increment chain of exact length L."""
    T = (1 << B) + (1 << L) - 1
    if typ == 0:
        lo, hi = max(ra[0], T - rb[1]), min(ra[1], T - rb[0])
    else:
        lo, hi = max(rb[0], ra[0] - (1 << L)), min(rb[1], ra[1] - (1 << L))
    if lo > hi:
        return
    for _ in range(60):
        t = rnd.randint(lo, hi)
        yield (t, T - t) if typ == 0 else (t + (1 << L), t)


def _targeted_db(rnd, B, server, k, typ, L0, slot, d, perm=None):
    H = 1 << (B - 1)
    N = 1 << d
    x = [rnd.randrange(H) for _ in range(N)]
    bit = 1 << k
    wanted = {}
    for g in range(N >> (k + 1)):
        i = (g << (k + 1)) + slot
        L = (L0 + g) % B if perm is None else perm[(L0 + g) % len(perm)] % B
        for a, b in _event_targets(rnd, B, typ, L, _pattern_range(B, server, k, i),
                                   _pattern_range(B, server, k, i | bit)):
            save = list(x)
            if _solve_side(rnd, x, B, server, k, i, a, d) and _solve_side(rnd, x, B, server, k, i | bit, b, d):
                wanted[i] = (a, b)
                break
            x[:] = save
    w = _stage_words(x, B, server, k, d)
    for i, (a, b) in wanted.items():
        assert (w[i], w[i | bit]) == (a, b)
    return x, len(wanted)


def pre_cert_dbs(B, server, d=6, n_random=64, seed=11):
    rnd = random.Random(seed)
    H = 1 << (B - 1)
    N = 1 << d
    dbs = [[0] * N, [H - 1] * N]
    for _ in range(n_random - 2):
        dbs.append([rnd.randrange(H) for _ in range(N)])
    hits = 0
    for k in range(d):
        for slot in range(1 << k):
            for typ in (0, 1):
                for L0 in range(B):
                    db, h = _targeted_db(rnd, B, server, k, typ, L0, slot, d)
                    hits += h
                    dbs.append(db)
                    perm = [rnd.randrange(B) for _ in range(N)]
                    db, h = _targeted_db(rnd, B, server, k, typ, L0, slot, d, perm)
                    hits += h
                    dbs.append(db)
    for k in range(2):
        for slot in range(1 << k):
            for typ in (0, 1):
                for L0 in range(B):
                    for _ in range(2):
                        perm = [rnd.randrange(B) for _ in range(N)]
                        db, h = _targeted_db(rnd, B, server, k, typ, L0, slot, d, perm)
                        hits += h
                        dbs.append(db)
    return dbs, hits


def certify_pre(server, B=LISTED_B, m=7):
    t0 = time.time()
    d = m - 1
    N = 1 << d
    c, x, words, outs = build_pre_lane(m, B, server)
    dbs, hits = pre_cert_dbs(B, server, d)
    K = len(dbs)
    mask = (1 << K) - 1
    ins = []
    for s in range(N):
        for j in range(B - 1):
            col = 0
            for kk in range(K - 1, -1, -1):
                col = (col << 1) | ((dbs[kk][s] >> j) & 1)
            ins.append(col)
    val = evaluate(c, ins, mask)
    # functional check on every sampled database
    wv = [[litval(val, l, mask) for l in wd] for wd in words]
    for kk in range(K):
        ref = wht_int(dbs[kk], B, server, d)
        for y in range(N):
            got = 0
            for j in range(B):
                got |= ((wv[y][j] >> kk) & 1) << j
            assert got == ref[y]
    gates, nw, consts, coll = distinctness(c, val, mask, outs)
    owner = {}
    for bi, (k, st, en, w1, w2) in enumerate(c.bfly):
        for v in range(st, en):
            owner[v] = bi
    # structure used by proof.md Lemma 9: every counted gate was created while building exactly one butterfly;
    # its inputs are gates of the same butterfly, circuit inputs (stage 0), constants, or output-word nodes of the
    # previous stage; a gate is read outside its butterfly only if it is one of the butterfly's output-word nodes.
    prev_out = {}
    for bi, (k, st, en, w1, w2) in enumerate(c.bfly):
        for l in w1 + w2:
            prev_out[l >> 1] = bi
    for v in gates:
        bi = owner[v]
        k = c.bfly[bi][0]
        outn = {l >> 1 for l in c.bfly[bi][3] + c.bfly[bi][4]}
        for u in (c.ia[v], c.ib[v]):
            if c.kind[u] == 2 and owner[u] != bi:
                assert c.bfly[owner[u]][0] == k - 1 and u in prev_out, ("structure", v, u)
                assert u in {l >> 1 for l in c.bfly[owner[u]][3] + c.bfly[owner[u]][4]}
            if c.kind[u] == 1:
                assert k == 0
    for v in gates:
        for u in (c.ia[v], c.ib[v]):
            if c.kind[u] == 2 and owner[u] != owner[v]:
                assert u in {l >> 1 for l in c.bfly[owner[u]][3] + c.bfly[owner[u]][4]}
    fo = _fanout(c, gates)

    def words_mask(new, wd):
        diff = 0; o0 = mask; o1 = mask; n0_ = mask; n1 = mask
        for l in wd:
            nid = l >> 1
            ov = litval(val, l, mask)
            nv = new.get(nid, val[nid]) ^ (mask if l & 1 else 0)
            diff |= ov ^ nv; o0 &= ~ov; o1 &= ov; n0_ &= ~nv; n1 &= nv
        swap = (o0 & n1) | (o1 & n0_)        # pattern changed between 0...0 and 1...1: same residue
        return diff & mask, diff & ~swap & mask

    def obs(g):
        bi = owner[g]
        k, st, en, w1, w2 = c.bfly[bi]
        new = flip_propagate(c, val, mask, g, fo, range(st, en), [l >> 1 for l in w1 + w2])
        r = 0
        for wd in (w1, w2):
            pat, res = words_mask(new, wd)
            r |= pat if k == d - 1 else res
        return r

    bad = own_input_odc(c, val, mask, sorted(gates), obs)
    return {"mode": f"certify_pre{server}", "m": m, "B": B, "samples": K, "targeted_events": hits,
            "lane_gates": len(gates), "output_nots": len(c.output_nots(outs, gates)), "wires": nw,
            "functional_mismatches": 0, "constant_gates": len(consts), "equal_or_complementary_pairs": len(coll),
            "own_input_odc_removable": len(bad), "passed": not consts and not coll and not bad,
            "seconds": round(time.time() - t0, 1)}


def client_cert_execs(B, d=6, nrand=2048, seed=5):
    rnd = random.Random(seed)
    H = 1 << (B - 1)
    N = 1 << d
    ex = []
    for _ in range(nrand):
        ex.append(([rnd.randrange(H) for _ in range(N)], rnd.randrange(N), rnd.randrange(N)))
    for j in range(B - 1):                       # selected record with many trailing zeros / ones
        for _ in range(24):
            rho = rnd.randrange(N)
            db = [rnd.randrange(H) for _ in range(N)]
            v = (rnd.randrange(H) >> j) << j
            db[rho] = (v if rnd.random() < 0.5 else (H - 1 - v)) & (H - 1)
            ex.append((db, rho, rnd.randrange(N)))
    for _ in range(64):
        rho = rnd.randrange(N)
        db = [rnd.randrange(H) for _ in range(N)]
        db[rho] = rnd.choice([0, H - 1])
        ex.append((db, rho, rnd.randrange(N)))
    ex.append(([0] * N, 0, 0))
    ex.append(([H - 1] * N, N - 1, N - 1))
    for rho in range(N):                         # zero database: includes executions with P = Q = 1...1
        for coins in range(N):
            if rnd.random() < 0.25 or rho == 0:
                ex.append(([0] * N, rho, coins))
    return ex


def certify_client(B=LISTED_B, m=7):
    t0 = time.time()
    d = m - 1
    cl = build_client(m, B, 1)
    c = cl["c"]
    mark = cl["mark"]
    ex = client_cert_execs(B, d)
    K = len(ex)
    mask = (1 << K) - 1
    cols = {}

    def setbit(lit, kk, b):
        if b:
            cols[lit >> 1] = cols.get(lit >> 1, 0) | (1 << kk)

    for kk, (db, rho, coins) in enumerate(ex):
        for j in range(d):
            setbit(cl["idx"][j], kk, (rho >> j) & 1)
            setbit(cl["coins"][j], kk, (coins >> j) & 1)
        q1, q2 = query_int(rho, coins, d)
        T1 = wht_int(db, B, 1, d)
        T2 = wht_int(db, B, 2, d)
        for r, (ad1, ad2) in enumerate(zip(read_addrs(q1, d), read_addrs(q2, d))):
            for j in range(B):
                setbit(cl["a1"][r][j], kk, (T1[ad1] >> j) & 1)
                setbit(cl["a2"][r][j], kk, (T2[ad2] >> j) & 1)
    val = evaluate(c, [cols.get(nid, 0) for nid in c.inputs], mask)
    for kk, (db, rho, coins) in enumerate(ex):     # Sv is the whole selected record
        got = sum(((litval(val, l, mask) >> kk) & 1) << j for j, l in enumerate(cl["Sv"]))
        assert got == db[rho]
    outs = cl["q2"] + cl["Sv"]
    gates = c.reach(outs)
    assert all(v < mark for v in gates)
    extra = [l >> 1 for l in cl["idx"][:d] + cl["coins"]]
    extra += [l >> 1 for r in range(m + 1) for l in cl["a1"][r] + cl["a2"][r]]
    gates, nw, consts, coll = distinctness(c, val, mask, outs, extra)
    fo = _fanout(c, gates)
    gs = set(gates)
    watch = [l >> 1 for l in outs]

    def obs(g):
        new = flip_propagate(c, val, mask, g, fo, gs, watch)
        r = 0
        for l in outs:
            nid = l >> 1
            if nid in new:
                r |= new[nid] ^ val[nid]
        return r

    bad = own_input_odc(c, val, mask, sorted(gates), obs)
    gq, gcore = core_counts(m, B)
    return {"mode": "certify_client", "m": m, "B": B, "samples": K, "certified_gates": len(gates),
            "GQ": gq, "G_core": gcore, "pos_mux_reference_gates": M_ref(B - 1, 1),
            "certified_equals_core_minus_pos_mux": len(gates) == gq + gcore - M_ref(B - 1, 1),
            "wires": nw, "constant_gates": len(consts), "equal_or_complementary_pairs": len(coll),
            "own_input_odc_removable": len(bad),
            "passed": not consts and not coll and not bad and len(gates) == gq + gcore - M_ref(B - 1, 1),
            "seconds": round(time.time() - t0, 1)}


# ============================================================================================ entrypoint
def _pt_json(pid, p):
    s1, s2 = p["servers"]
    f = ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")
    return {"id": pid, "n0": str(p["n0"]), "s1": [str(s1[k]) for k in f], "s2": [str(s2[k]) for k in f],
            "gq": str(p["GQ"]), "gr": str(p["GR"]),
            "kc": "p" if p["kc"] == "perfect" else str(p["kc"]),
            "kp": "p" if p["kp"] == "perfect" else str(p["kp"])}


def _cert_worker(server):
    return certify_pre(server)


def _run_pre_certificates():
    """Both preprocessing certificates, in parallel on two processes when available (2 CPUs in the sandbox)."""
    try:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(2) as pool:
            return pool.map(_cert_worker, [1, 2])
    except Exception:
        return [certify_pre(1), certify_pre(2)]


def _yukon_entrypoint():
    raw = sys.stdin.read().strip()
    if not raw:
        for pid, p in all_native_points():
            print(json.dumps(_pt_json(pid, p)))
        print(json.dumps(nominated_direct_sums(15)))
        return
    req = json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        rep = small_case_test()
        cert = certify_client()
        print(json.dumps({"mode": "small_case_test", "passed": cert["passed"], "report": rep,
                          "certify_client": cert}))
    elif mode == "size":
        k = int(req.get("k", 15))
        out = [_pt_json(pid, p) for pid, p in all_native_points()]
        certs = _run_pre_certificates()
        print(json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out,
                          "direct_sums": nominated_direct_sums(k), "certify_pre": certs}))
    elif mode == "certify_pre1":
        print(json.dumps(certify_pre(1)))
    elif mode == "certify_pre2":
        print(json.dumps(certify_pre(2)))
    elif mode == "certify_client":
        print(json.dumps(certify_client()))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
