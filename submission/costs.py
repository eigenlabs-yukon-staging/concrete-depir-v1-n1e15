"""Cost script: Krawtchouk-weighted quadratic-phase half-cube Hadamard PIR qp(m, r, g) over Z_{2^B - 1} with lanes,
plus split download.  Standard library only, exact integers, deterministic (rules.md revision 6.4, proof.md).

Scheme qp(m, r, g): d = m - 1, N = 2^d records of B - 1 bits per lane, m_w = w / B lanes per block, reads at all
|e| <= r (E = that set), nonzero integer layer coefficients g_k with f(D) = sum_k g_k K_k(D; m) = 0 for every
D = 0 (mod 4), 0 < D <= m, and f(0) = 2^rot.  |g_k| = sum_{t in T_k} 2^t: a read of weight k enters the client as
|T_k| rotated copies of one sign-corrected word (L_f = 2 sum_e |T_|e|| carry-save leaves).
Listed instance: qp15 = (15, 3, (-3, -3, 1, 1)) at B = 32 (576 reads, f(0) = 512, L_f = 1184).
    n0  = N m_w (B - 1)
    per server j:  S = N w,  R = B = |E|,  U = |E| w,  GA = d,  GP_j = m_w G_lane_j(B),  Cq = d,  Ca = |E| w
    client:        GQ = 3d - 2,  GR = G_core(B) + 2|E| M(m_w, B)
    G_lane_1 = 2^(d-1) (11B - 18) + (d - 1) 2^(d-1) (13B - 8),  G_lane_2 = G_lane_1 + c_phi(d) (2B - 3)
    G_core   = 2|E| (B + 1) + 4d - 4 + 5B (L_f - 2) + 10B - 15 + 2[g_0 > 0]   (includes M(B - 1, 1))
G_lane_j, G_core, GQ are procedure-defined counts of the circuits built below; the closed forms are asserted (the
46-million-gate m = 15 lanes are built butterfly by butterfly by stream_lane, which counts them).
Split download (n0 = 2w): S = w, R = B = 1, U = w, GA = GP = Cq = 0, Ca = w, GQ = 0, GR = M(2w, 1) = 6w - 3.
All points: perfect correctness, perfect privacy.

Modes (stdin JSON): small_case_test (client certificate, then all small-case tests), size (points, nominated direct
sum, template and block certificates, stream_lane(15, 32, 1)), stream_lane2; also certify_client, lane_local,
stream_lane1, rare_check.
"""
import json
import random
import sys
import time

W = 32768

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


SCHEME_QP7 = (7, 1, (1, 1))
SCHEME_QP11 = (11, 2, (-2, 1, 1))
SCHEME_QP15 = (15, 3, (-3, -3, 1, 1))
TEST_SCHEMES = ((3, 1, (1, 1)), (3, 2, (-2, 1, 1)), (3, 1, (-1, 3)), (3, 1, (5, 1)))  # small instances (4 records)
LISTED = (("qp15_B32", SCHEME_QP15, 32),)


def reads_of(m, r):
    """Read set E: vectors e in {0,1}^m with |e| <= r, as integers (bit 0 = parity coordinate, i.e. the antipode;
    bit t+1 = query bit t), ordered by weight, then lexicographically by coordinate tuple."""
    from itertools import combinations
    out = []
    for wt in range(r + 1):
        for cs in combinations(range(m), wt):
            out.append(sum(1 << c_ for c_ in cs))
    return out


def addr_of(q, e, d):
    """Block read for vector e on query q: q XOR (query part of e), complemented if e has the parity coordinate."""
    a = q ^ (e >> 1)
    if e & 1:
        a ^= (1 << d) - 1
    return a


def query_int(rho, coins, d):
    p = pc(rho) & 1
    return coins, coins ^ rho ^ (((1 << d) - 1) if p else 0)


def kraw(k, D, m):
    """Krawtchouk polynomial K_k(D; m) = sum_j (-1)^j C(D, j) C(m - D, k - j)."""
    from math import comb
    return sum((-1) ** j * comb(D, j) * comb(m - D, k - j) for j in range(k + 1))


def f_of(scheme, D):
    m, r, g = scheme
    return sum(g[k] * kraw(k, D, m) for k in range(r + 1))


def coef(g):
    """g_k = (-1)^neg sum_{t in ts} 2^t (binary expansion of |g_k|)  ->  [(neg, ts)].  Multiplying a word by 2^t is a
    rotation (wiring), so a read with weight g_k contributes len(ts) rotated copies of one sign-corrected word."""
    out = []
    for gk in g:
        assert type(gk) is int and gk != 0, "layer coefficients must be nonzero integers"
        a = abs(gk)
        out.append((gk < 0, [t for t in range(a.bit_length()) if (a >> t) & 1]))
    return out


def n_leaves(scheme):
    """Number of carry-save leaves of the single-lane client: 2 sum_e |ts(g_|e|)|."""
    m, r, g = scheme
    cf = coef(g)
    return 2 * sum(len(cf[pc(e)][1]) for e in reads_of(m, r))


def rot_amount(scheme):
    """Y = 2 f(0) x(s*); rotating right by log2 f(0) leaves 2 x(s*)."""
    F = f_of(scheme, 0)
    t = F.bit_length() - 1
    assert F > 0 and F == 1 << t
    return t


def check_scheme(scheme):
    m, r, g = scheme
    assert m >= 3 and m % 2 == 1 and len(g) == r + 1 and r >= 1
    coef(g)
    for D in range(4, m + 1, 4):
        assert f_of(scheme, D) == 0, ("cancellation fails", scheme, D)
    rot_amount(scheme)


def check_params(scheme, B, mw):
    check_scheme(scheme)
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
    Outputs: N words of B bits; word y is the pattern T_server(y) of wht_int.  The gate arrays are compact and the
    hash-consing memo is cleared after each butterfly: gates of distinct butterflies never coincide (their inputs
    differ), so this changes nothing but memory.  c.bfly records, per butterfly: stage k, gate range [start, end),
    output words, input words, template type, and position i."""
    return build_lane_flags(m - 1, B, [server == 2 and phi_neg(s) for s in range(1 << (m - 1))])


def build_lane_flags(d, B, flags):
    """The lane builder proper: records s < 2^d enter as x_s || 0, complemented iff flags[s] (server 2: phi(s) = -1),
    followed by stages 0..d-1 of butterflies.  build_pre_lane and the block certificates (certify_block) both call
    this function."""
    from array import array
    assert 2 <= B <= 32, "claimed and tested range: B <= 32"
    N = 1 << d
    c = Circuit()
    c.kind = array('b', c.kind); c.ta = array('b', c.ta); c.ia = array('q', c.ia); c.ib = array('q', c.ib)
    x = [[c.input() for _ in range(B - 1)] for _ in range(N)]
    words = []
    for s in range(N):
        wd = x[s] + [ZERO]
        if flags[s]:
            wd = [l ^ 1 for l in wd]
        words.append(wd)
    bfly = []
    for k in range(d):
        bit = 1 << k
        for i in range(N):
            if not i & bit:
                start = len(c.kind)
                u, v = words[i], words[i | bit]
                typ = "g" if k else (int(flags[i]), int(flags[i | bit]))
                words[i], words[i | bit] = butterfly(c, u, v)
                bfly.append((k, start, len(c.kind), words[i], words[i | bit], u, v, typ, i))
                c.memo = {}
    outs = [l for wd in words for l in wd]
    c.bfly = bfly
    return c, x, words, outs


def build_client(scheme, B, mw):
    """Query + Reconstruct of qp(m, r, g) with m_w lanes of B bits per block.  Inputs: index i (L bits), d coins,
    and the 2|E| answer blocks of m_w B bits (server 1 then server 2, each in read order E).  Returns literals of
    q1, q2 (queries) and out (output bit)."""
    check_params(scheme, B, mw)
    m, r, g = scheme
    d = m - 1
    N = 1 << d
    E = reads_of(m, r)
    NREAD = len(E)
    cf = coef(g)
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
    mark_q = len(c.kind)
    # ---------------- Reconstruct: control bits
    e2 = c.AND(rho[0], rho[1])                       # e2 = second elementary symmetric function of rho (mod 2)
    for j in range(2, d):
        e2 = c.XOR(e2, c.AND(par[j - 1], rho[j]))
    sigma = c.XOR(e2, p)                             # sigma = 1 iff popcount(rho) mod 4 in {1, 2}
    kap = c.AND(coins[0], rho[0])                    # kappa = <coins, rho> mod 2
    for j in range(1, d):
        kap = c.XOR(kap, c.AND(coins[j], rho[j]))
    ks = c.XOR(kap, sigma)
    nuc = [p] + list(rho)                            # nu of coordinate 0 (parity) is p, of coordinate t+1 is rho_t

    def signs(base):
        """sign[e] = base XOR nu_e, nu_e = XOR of nu over the coordinates of e; one XOR per nonzero e, built from the
        sign of e minus its highest coordinate."""
        sg = {0: base}
        for e in E:
            if e:
                hi = e.bit_length() - 1
                sg[e] = c.XOR(sg[e & ~(1 << hi)], nuc[hi])
        return sg

    sg1 = signs(kap)
    sg2 = signs(ks)
    mark_ctl = len(c.kind)
    xws = []                                          # (read index, server, xw literals, ts, sign literal)
    # ---------------- lane selection (reference M(m_w, B) per block), multiplication by g_|e|, signs
    leaves = []
    for k, e in enumerate(E):
        neg, ts = cf[pc(e)]
        for blk, sg in ((a1[k], sg1), (a2[k], sg2)):
            word = mux_tree(c, [blk[l * B:(l + 1) * B] for l in range(mw)], lane) if mw > 1 else list(blk)
            s_ = sg[e] ^ (1 if neg else 0)                          # times -1: complement (absorbed literal)
            xw = [c.XOR(bv, s_) for bv in word]                     # B sign XORs per read word
            xws.append((k, 0 if blk is a1[k] else 1, xw, ts, s_))
            for tk in ts:                                           # times 2^t: rotate left by t (wiring)
                leaves.append([xw[(j - tk) % B] for j in range(B)])
    # ---------------- cyclic carry-save reduction 2|E| -> 2 (FIFO of words)
    mark_leaf = len(c.kind)
    queue = list(leaves)
    csa = []                                          # per adder, per column: X, Y, Z, pp, S, a1, a2, C literals
    while len(queue) > 2:
        X, Y, Z = queue.pop(0), queue.pop(0), queue.pop(0)
        S = [None] * B
        C = [None] * B
        cols_ = []
        for j in range(B):
            pp = c.XOR(X[j], Y[j])
            S[j] = c.XOR(pp, Z[j])
            a1_ = c.AND(X[j], Y[j])
            a2_ = c.AND(pp, Z[j])
            C[(j + 1) % B] = c.OR(a1_, a2_)
            cols_.append((X[j], Y[j], Z[j], pp, S[j], a1_, a2_, C[(j + 1) % B]))
        csa.append(cols_)
        queue.append(S)
        queue.append(C)
    mark_csa = len(c.kind)
    P0, Q0 = queue
    rr = rot_amount(scheme)
    P = [P0[(j + rr) % B] for j in range(B)]          # multiply by 2^-rr: P + Q = 2 x(s*) (mod 2^B - 1)
    Q = [Q0[(j + rr) % B] for j in range(B)]
    # ---------------- final stage: t = (P + Q) mod 2^B, d1 = t_0 | (P_{B-1} & Q_{B-1}), Sv = t[1..B-1] + d1.
    # For g_0 < 0 the case P = Q = 1...1 is unreachable (proof.md Lemma 12), so d1 = t_0 and gtop is not built.
    tight = g[0] < 0
    tt = [c.XOR(P[0], Q[0])]
    cy = c.AND(P[0], Q[0])
    for j in range(1, B - 1):
        pp = c.XOR(P[j], Q[j])
        tt.append(c.XOR(pp, cy))
        cy = c.OR(c.AND(P[j], Q[j]), c.AND(pp, cy))
    tt.append(c.XOR(c.XOR(P[B - 1], Q[B - 1]), cy))
    d1 = tt[0] if tight else c.OR(tt[0], c.AND(P[B - 1], Q[B - 1]))
    Sv = []
    k = d1
    for j in range(1, B):
        Sv.append(c.XOR(tt[j], k))
        if j < B - 1:
            k = c.AND(tt[j], k)
    mark = len(c.kind)
    out = mux_tree(c, [[b] for b in Sv], pos)[0] if len(Sv) > 1 else Sv[0]
    return dict(c=c, scheme=scheme, m=m, d=d, B=B, mw=mw, n0=n0, L=L, idx=idx, coins=coins, a1=a1, a2=a2, q1=q1,
                q2=q2, out=out, Sv=Sv, mark=mark, dl=dl, E=E, marks=(mark_q, mark_ctl, mark_leaf, mark_csa),
                csa=csa, xws=xws, P=P, Q=Q, sg1=sg1, sg2=sg2)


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
        _CACHE[key] = count_gates(c, outs)
    return _CACHE[key]


def count_gates(c, outs):
    """Number of stored gates feeding the outputs (same as c.size(outs), with a bytearray instead of a set)."""
    mark = bytearray(len(c.kind))
    stack = [l >> 1 for l in outs]
    kind, ia, ib = c.kind, c.ia, c.ib
    while stack:
        v = stack.pop()
        if mark[v] or kind[v] != 2:
            continue
        mark[v] = 1
        stack.append(ia[v]); stack.append(ib[v])
    return sum(mark)


def core_counts(scheme, B):
    """(GQ, G_core): gate counts of the single-lane client (m_w = 1)."""
    key = ("core", scheme, B)
    if key not in _CACHE:
        _CACHE[key] = client_counts(build_client(scheme, B, 1))
    return _CACHE[key]


def phi_pairs(d):
    """Number of stage-0 pairs (2i, 2i+1) with phi(2i) = -1: sum of C(d-1, w) over w = 1, 2 (mod 4)."""
    from math import comb
    return sum(comb(d - 1, w_) for w_ in range(d) if w_ % 4 in (1, 2))


def lane_closed(m, B, server):
    d = m - 1
    g1 = 2 ** (d - 1) * (11 * B - 18) + (d - 1) * 2 ** (d - 1) * (13 * B - 8)
    return g1 if server == 1 else g1 + phi_pairs(d) * (2 * B - 3)


def core_closed(scheme, B):
    m, r, g = scheme
    nE = len(reads_of(m, r))
    d = m - 1
    Lf = n_leaves(scheme)
    return 3 * d - 2, 2 * nE * (B + 1) + 4 * d - 4 + 5 * B * (Lf - 2) + 10 * B - 15 + (2 if g[0] > 0 else 0)


def point_qp(scheme, B, w=W):
    assert w % B == 0
    mw = w // B
    check_params(scheme, B, mw)
    m, r, g = scheme
    d = m - 1
    N = 1 << d
    nE = len(reads_of(m, r))
    gq, gcore = core_counts(scheme, B)
    assert (gq, gcore) == core_closed(scheme, B)
    gr = gcore + 2 * nE * M_ref(mw, B)
    glane = {}
    for j in (1, 2):
        # m <= 11: build and count; m = 15 (46 million gates per lane): the closed form, which stream_lane(m, B, j)
        # verifies by building the lane butterfly by butterfly (runs "size" and "stream_lane2").
        glane[j] = lane_gates(m, B, j) if m <= 11 else lane_closed(m, B, j)
        assert glane[j] == lane_closed(m, B, j)
    servers = []
    for j in (1, 2):
        servers.append(dict(S=N * w, R=nE, B=nE, U=nE * w, GA=d, GP=mw * glane[j], Cq=d, Ca=nE * w))
    return dict(family="hadamard", variant=f"qp{m}-halfcube-1c-lanes", params=dict(m=m, r=r, g=list(g), B=B, m_w=mw),
                n0=N * mw * (B - 1), servers=servers, GQ=gq, GR=gr, kc="perfect", kp="perfect")


def point_sd(w=W):
    s = dict(S=w, R=1, B=1, U=w, GA=0, GP=0, Cq=0, Ca=w)
    return dict(family="download", variant="split-download-4KiB", params=dict(w=w), n0=2 * w,
                servers=[dict(s), dict(s)], GQ=0, GR=M_ref(2 * w, 1), kc="perfect", kp="perfect")


def all_native_points(w=W):
    return [(pid, point_qp(sch, B, w)) for pid, sch, B in LISTED] + [("split_download", point_sd(w))]


def native_points(grid_sizes=None, cap=None, w=W):
    return [p for _, p in all_native_points(w)]


def best_direct_sum(n, px, py, smax):
    """Largest a (then smallest b) with a n_X + b n_Y >= n and a S_X + b S_Y <= smax (S_X, S_Y multiples of w,
    S_X / n_X > S_Y / n_Y, so storage at minimal b grows with a)."""
    sx = max(s["S"] for s in px["servers"])
    sy = max(s["S"] for s in py["servers"])
    nx, ny = px["n0"], py["n0"]
    lo, hi, a = 1, smax // sx, None
    while lo <= hi:
        mid = (lo + hi) // 2
        b = max(1, -(-(n - mid * nx) // ny))
        if mid * sx + b * sy <= smax:
            a, lo = mid, mid + 1
        else:
            hi = mid - 1
    if a is None:
        return None
    return a, max(1, -(-(n - a * nx) // ny))


# nominated direct sums: (X, Y, storage budget as a fraction p/q of n)
NOMINATIONS = (("qp15_B32", "split_download", 1, 1),)


def nominated_direct_sums(k=15, w=W):
    n = 10 ** k
    pts = dict(all_native_points(w))
    out = []
    for X, Y, pn, qn in NOMINATIONS:
        ab = best_direct_sum(n, pts[X], pts[Y], n * pn // qn)
        if ab is not None:
            out.append({"n": str(n), "X": X, "a": str(ab[0]), "Y": Y, "b": str(ab[1])})
    return out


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


def run_protocol(scheme, B, mw, execs):
    """Evaluate the client circuit (with the answers read from the words stored by the preprocessing circuits) on the
    list of executions (lane databases, i, coins); returns (output column, wanted column, K, circuit dict)."""
    m, r, g = scheme
    d = m - 1
    N = 1 << d
    cl = build_client(scheme, B, mw)
    c = cl["c"]
    E = cl["E"]
    K = len(execs)
    mask = (1 << K) - 1
    stored = []                                       # stored[server][lane][y] = list of B column ints
    for server in (1, 2):                             # one preprocessing circuit alive at a time (memory)
        pc_, x, words, outs = build_pre_lane(m, B, server)
        pc_.memo = None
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
            del val
        stored.append(per_lane)
        del pc_
    cols = {}
    for j, l in enumerate(cl["idx"]):
        cols[l >> 1] = sum(((e[1] >> j) & 1) << kk for kk, e in enumerate(execs))
    for j, l in enumerate(cl["coins"]):
        cols[l >> 1] = sum(((e[2] >> j) & 1) << kk for kk, e in enumerate(execs))
    qs = [query_int(e[1] & (N - 1), e[2], d) for e in execs]
    for ri, e in enumerate(E):
        for si, blocks in ((0, cl["a1"]), (1, cl["a2"])):
            groups = {}
            for kk in range(K):
                y = addr_of(qs[kk][si], e, d)
                groups[y] = groups.get(y, 0) | (1 << kk)
            for lane in range(mw):
                for j in range(B):
                    colv = 0
                    for y, gm in groups.items():
                        colv |= stored[si][lane][y][j] & gm
                    cols[blocks[ri][lane * B + j] >> 1] = colv
    val = evaluate(c, [cols.get(nid, 0) for nid in c.inputs], mask)
    got = litval(val, cl["out"], mask)
    want = 0
    for kk, (dbs, i, coins) in enumerate(execs):
        rho = i & (N - 1)
        lane = (i >> d) & (mw - 1)
        posv = i >> (d + cl["dl"])
        want |= ((dbs[lane][rho] >> posv) & 1) << kk
    for j in range(d):                                # q2 = coins ^ rho ^ (p ? all-ones : 0)
        gq2 = litval(val, cl["q2"][j], mask)
        wq2 = sum(((qs[kk][1] >> j) & 1) << kk for kk in range(K))
        assert gq2 == wq2, ("q2", scheme, B, mw, j)
    return got, want, K, cl


def test_client_exhaustive(scheme, B, mw):
    """Every database, every index i < n0 and every coin value: output == x_i."""
    m = scheme[0]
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
        got, want, K, cl = run_protocol(scheme, B, mw, execs[st:st + CH])
        assert got == want, ("client", scheme, B, mw, st)
        checked += K
    return checked


def test_client_random(scheme, B, mw, K, seed):
    rnd = random.Random(seed)
    N = 1 << (scheme[0] - 1)
    H = 1 << (B - 1)
    n0 = N * mw * (B - 1)
    execs = []
    for kk in range(K):
        dbs = [[rnd.randrange(H) for _ in range(N)] for _ in range(mw)]
        if kk % 8 == 0:
            dbs = [[rnd.choice((0, H - 1)) for _ in range(N)] for _ in range(mw)]
        execs.append((dbs, rnd.randrange(n0), rnd.randrange(N)))
    got, want, K, cl = run_protocol(scheme, B, mw, execs)
    assert got == want, ("client-random", scheme, B, mw)
    return K


def test_client_all_idx_coins(scheme, B, mw, ndb, seed):
    """Every index i < n0 and every coin value, for ndb databases (all-zero, all-max, and seeded ones)."""
    rnd = random.Random(seed)
    N = 1 << (scheme[0] - 1)
    H = 1 << (B - 1)
    n0 = N * mw * (B - 1)
    dblist = [[[0] * N for _ in range(mw)], [[H - 1] * N for _ in range(mw)]]
    while len(dblist) < ndb:
        dblist.append([[rnd.randrange(H) for _ in range(N)] for _ in range(mw)])
    checked = 0
    for dbs in dblist:
        execs = [(dbs, i, coins) for i in range(n0) for coins in range(N)]
        got, want, K, cl = run_protocol(scheme, B, mw, execs)
        assert got == want, ("client-all-idx", scheme, B, mw)
        checked += K
    return checked


def test_client_intmodel(scheme, B, mw, K, seed, ndb=3):
    """End-to-end check of the client circuit for schemes whose preprocessing circuits are too large to evaluate here
    (m = 15): answers are the stored words of the integer model wht_int (pattern-exact, Lemma 3; equal to the
    preprocessing circuits' words in test_pre_exhaustive and run_protocol); outputs are checked against x_i, q2 against
    its formula.  ndb databases per lane, K executions (random lane databases, index, coins)."""
    m, r, g = scheme
    d = m - 1
    N = 1 << d
    H = 1 << (B - 1)
    rnd = random.Random(seed)
    cl = build_client(scheme, B, mw)
    c = cl["c"]
    c.memo = None
    E = cl["E"]
    pool = [[rnd.randrange(H) for _ in range(N)] for _ in range(ndb)]
    tabs = [(wht_int(db, B, 1, d), wht_int(db, B, 2, d)) for db in pool]
    ex = [([rnd.randrange(ndb) for _ in range(mw)], rnd.randrange(cl["n0"]), rnd.randrange(N)) for _ in range(K)]
    mask = (1 << K) - 1
    cols = {}
    for j, l in enumerate(cl["idx"]):
        cols[l >> 1] = sum(((e_[1] >> j) & 1) << kk for kk, e_ in enumerate(ex))
    for j, l in enumerate(cl["coins"]):
        cols[l >> 1] = sum(((e_[2] >> j) & 1) << kk for kk, e_ in enumerate(ex))
    qs = [query_int(e_[1] & (N - 1), e_[2], d) for e_ in ex]
    for ri, e in enumerate(E):
        for si, blocks in ((0, cl["a1"]), (1, cl["a2"])):
            for lane in range(mw):
                wl = [tabs[ex[kk][0][lane]][si][addr_of(qs[kk][si], e, d)] for kk in range(K)]
                for j, colv in enumerate(columns_of_words(wl, B)):
                    cols[blocks[ri][lane * B + j] >> 1] = colv
    val = evaluate(c, [cols.get(nid, 0) for nid in c.inputs], mask)
    got = litval(val, cl["out"], mask)
    want = 0
    for kk, (li, i, coins) in enumerate(ex):
        rho = i & (N - 1)
        lane = (i >> d) & (mw - 1)
        posv = i >> (d + cl["dl"])
        want |= ((pool[li[lane]][rho] >> posv) & 1) << kk
    assert got == want, ("client (integer-model answers)", scheme, B, mw)
    for j in range(d):
        assert litval(val, cl["q2"][j], mask) == sum(((qs[kk][1] >> j) & 1) << kk for kk in range(K))
    return K


def test_count_identity(scheme, B, mw):
    """Full client (with lane multiplexers) has GQ = core GQ = 3d - 2 and GR = G_core + 2|E| M(m_w, B)."""
    m, r, g = scheme
    gq, gr = client_counts(build_client(scheme, B, mw))
    gq0, g0 = core_counts(scheme, B)
    assert gq == gq0 == 3 * (m - 1) - 2, ("GQ", scheme, B, mw, gq, gq0)
    assert gr == g0 + 2 * len(reads_of(m, r)) * M_ref(mw, B), ("GR", scheme, B, mw, gr, g0)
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


def test_schemes():
    """Cancellation conditions f(D) = 0 (D = 0 mod 4, 0 < D <= m) and f(0) = 2^t for all schemes used, and the
    identity sum_e g_|e| (-1)^<e, v> = f(|v|): by enumeration of v in {0,1}^m for m <= 11, and for m = 15 on one v of
    every weight (the sum is invariant under permutations of the m coordinates, so it depends only on |v|)."""
    out = {}
    for sch in TEST_SCHEMES + (SCHEME_QP7, SCHEME_QP11, SCHEME_QP15):
        check_scheme(sch)
        m, r, g = sch
        E = reads_of(m, r)
        vs = range(1 << m) if m <= 11 else [(1 << wt) - 1 for wt in range(m + 1)]
        for v in vs:
            assert sum(g[pc(e)] * (-1) ** pc(e & v) for e in E) == f_of(sch, pc(v))
        out[str(sch)] = {"reads": len(E), "leaves": n_leaves(sch), "f0": f_of(sch, 0), "rotation": rot_amount(sch)}
    return out


def test_zero_patterns():
    """proof.md Lemma 12 (a), (b) on every database at small parameters: the all-zero pattern occurs in server 1's
    stored words at most once and only at an even address; in server 2's only at address N - 1."""
    from itertools import product
    cnt = 0
    for d, B in ((1, 2), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (4, 2)):
        N = 1 << d
        for db in product(range(1 << (B - 1)), repeat=N):
            z1 = [y for y, t_ in enumerate(wht_int(list(db), B, 1, d)) if t_ == 0]
            z2 = [y for y, t_ in enumerate(wht_int(list(db), B, 2, d)) if t_ == 0]
            assert len(z1) <= 1 and all(y % 2 == 0 for y in z1), (d, B, db, z1)
            assert all(y == N - 1 for y in z2), (d, B, db, z2)
            cnt += 1
    return cnt


def small_case_test():
    t0 = time.time()
    rep = {}
    rep["mux_ref"] = test_mux_ref()
    rep["schemes"] = test_schemes()
    rep["zero_patterns_dbs"] = test_zero_patterns()
    rep["lemma_R_instances"] = test_realize()
    rep["iso_fast_butterflies"] = test_iso_fast()
    # preprocessing: every database, both servers, m = 3 at B = 2, 4 (same builder as m = 11, 15)
    rep["pre_m3_B2"] = test_pre_exhaustive(3, 2)
    rep["pre_m3_B4"] = test_pre_exhaustive(3, 4)
    # full protocol: every database, index and coin value, the small schemes (single- and multi-term weights, both
    # final-stage branches)
    for sch in TEST_SCHEMES:
        tag = "_".join(str(x_) for x_ in sch[2])
        rep["proto_m3_g%s_B2_mw1" % tag] = test_client_exhaustive(sch, 2, 1)
        rep["proto_m3_g%s_B2_mw2" % tag] = test_client_exhaustive(sch, 2, 2)
        rep["proto_m3_g%s_B4_mw1" % tag] = test_client_exhaustive(sch, 4, 1)
        rep["proto_m3_g%s_B2_mw4_random" % tag] = test_client_random(sch, 2, 4, 4096, 3)
    # m = 11 end-to-end through the preprocessing circuits
    rep["proto_m11_B4_mw1_random"] = test_client_random(SCHEME_QP11, 4, 1, 1024, 5)
    rep["proto_m11_B32_mw2_random"] = test_client_random(SCHEME_QP11, 32, 2, 96, 9)
    # m = 15 client circuits with integer-model answers
    rep["proto_m15_B4_mw2_intmodel"] = test_client_intmodel(SCHEME_QP15, 4, 2, 512, 11)
    rep["proto_m15_B8_mw1_intmodel"] = test_client_intmodel(SCHEME_QP15, 8, 1, 512, 12)
    rep["proto_m15_B32_mw2_intmodel"] = test_client_intmodel(SCHEME_QP15, 32, 2, 256, 13)
    # counting identities GR(m_w) = G_core + 2|E| M(m_w, B)
    ids = 0
    for (sch, B, mws) in ((TEST_SCHEMES[0], 2, (1, 2, 4, 8)), (TEST_SCHEMES[1], 4, (1, 2, 4)),
                          (TEST_SCHEMES[2], 4, (1, 2, 4)), (SCHEME_QP11, 8, (1, 2, 4)), (SCHEME_QP15, 4, (1, 2, 4)),
                          (SCHEME_QP15, 32, (1, 2))):
        for mw in mws:
            ids += test_count_identity(sch, B, mw)
    rep["count_identities"] = ids
    # closed forms of the procedure-defined counts (B >= 4), proof.md §5.2: lanes built for m in {7, 9, 11}
    # (m = 15: stream_lane), client cores built for qp11 and qp15
    for B in (4, 8, 16, 32):
        for m_ in (7, 9, 11):
            if m_ == 11 and B > 8:
                continue
            for j in (1, 2):
                assert lane_gates(m_, B, j) == lane_closed(m_, B, j), ("lane", m_, B, j)
                _CACHE.pop(("lane", m_, B, j), None)
        for sch in (SCHEME_QP11, SCHEME_QP15):
            assert core_counts(sch, B) == core_closed(sch, B), ("core", sch, B)
    rep["closed_forms"] = "lanes m = 7, 9 (B = 4..32), m = 11 (B = 4, 8); cores qp11, qp15 (B = 4..32)"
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
# ============================================================================================ lane certificates
# proof.md §6.2.  (1) Template certificates: every lane butterfly is structurally isomorphic to one of five template
# butterflies (stage >= 1: "g"; stage 0: top-bit complement flags (pu, pv)); each template is certified on input
# pairs that are reachable at every butterfly of its type (Lemma R).  (2) A global streaming evaluation of the lane on
# explicit databases separates every pair of wires that no template covers.


def bfly_template(B, typ):
    c = Circuit()
    if typ == "g":
        u = [c.input() for _ in range(B)]
        v = [c.input() for _ in range(B)]
    else:
        u = [c.input() for _ in range(B - 1)] + [ZERO]
        v = [c.input() for _ in range(B - 1)] + [ZERO]
        if typ[0]:
            u = [l ^ 1 for l in u]
        if typ[1]:
            v = [l ^ 1 for l in v]
    w1, w2 = butterfly(c, u, v)
    return c, u, v, w1, w2


def template_domain(B, typ):
    """Reachable input patterns (Lemma R): stage 0: u = x or ~x (per flag) for records x < 2^(B-1);
    stage >= 1: both words in [1, 2^B - 2]."""
    M1 = (1 << B) - 1
    H = 1 << (B - 1)
    if typ == "g":
        return (1, M1 - 1), (1, M1 - 1)
    return ((H, M1) if typ[0] else (0, H - 1)), ((H, M1) if typ[1] else (0, H - 1))


def template_pairs(B, typ, n_rand=1024, seed=1):
    """Input pairs inside the reachable domain: random pairs, end-around increment chains of every length in both
    adders (12 each), and long ripple-carry propagate runs."""
    rnd = random.Random(seed)
    M1 = (1 << B) - 1
    ra, rb = template_domain(B, typ)
    out = [(rnd.randint(*ra), rnd.randint(*rb)) for _ in range(n_rand)]
    for L in range(B):
        T = (1 << B) + (1 << L) - 1
        for typ_ in (0, 1):
            if typ_ == 0:
                lo, hi = max(ra[0], T - rb[1]), min(ra[1], T - rb[0])
            else:
                lo, hi = max(rb[0], ra[0] - (1 << L)), min(rb[1], ra[1] - (1 << L))
            for _ in range(12 if lo <= hi else 0):
                t = rnd.randint(lo, hi)
                out.append((t, T - t) if typ_ == 0 else (t + (1 << L), t))
    for j in range(B):
        for _ in range(12):
            a = rnd.randint(*ra)
            for b in (((1 << j) - 1 - a) % (1 << B), ((1 << B) - (a & ((1 << j) - 1))) % (1 << B),
                      a ^ ((1 << j) - 1), (a ^ M1) ^ rnd.randrange(1 << max(1, j // 2))):
                out.append((a, b))
                out.append((a, M1 - b))
    return [p for p in out if ra[0] <= p[0] <= ra[1] and rb[0] <= p[1] <= rb[1]]


def template_lines(B, n_lines=16, n_rand=16, seed=2):
    """Type-g lines for Lemma S: n_lines rows (fixed u, varying v) and n_lines columns (fixed v, varying u).  Each
    line contains random values and, for every L, the partner values that give an end-around increment chain of
    length L in the sum adder or in the difference adder.  Returns (pairs, [(start, end)] rows, columns)."""
    rnd = random.Random(seed)
    M1 = (1 << B) - 1
    ok = lambda z: 1 <= z <= M1 - 1
    pairs, rows, cols = [], [], []
    for side in (0, 1):
        for _ in range(n_lines):
            a = rnd.randint(1, M1 - 1)
            others = [rnd.randint(1, M1 - 1) for _ in range(n_rand)]
            for L in range(B):
                T = (1 << B) + (1 << L) - 1
                others.append(T - a)                                  # a + b = T: chain of length L (sum adder)
                others.append(a - (1 << L) if side == 0 else a + (1 << L))   # difference adder chain
            st = len(pairs)
            for b in others:
                if ok(b):
                    pairs.append((a, b) if side == 0 else (b, a))
            (rows if side == 0 else cols).append((st, len(pairs)))
    return pairs, rows, cols


def certify_template(B, typ):
    """Certificate (a)-(c) of proof.md §6 for one template on template_pairs: functional check against ocadd,
    non-constancy, pairwise separation of its gates and input wires, own-input ODC where a flip is observable iff
    the residue of an output word changes (Lemma 9)."""
    c, u, v, w1, w2 = bfly_template(B, typ)
    pairs = template_pairs(B, typ)
    lines = None
    if typ == "g":
        lp, rows, cls = template_lines(B)
        off = len(pairs)
        pairs = pairs + lp
        lines = ([(a + off, b + off) for a, b in rows], [(a + off, b + off) for a, b in cls])
    K = len(pairs)
    mask = (1 << K) - 1
    M1 = (1 << B) - 1
    nfree = B if typ == "g" else B - 1
    cols = []
    for side in (0, 1):
        flag = 0 if typ == "g" else typ[side]
        for j in range(nfree):
            col = 0
            for kk in range(K - 1, -1, -1):
                xv = (pairs[kk][side] ^ M1) if flag else pairs[kk][side]
                col = (col << 1) | ((xv >> j) & 1)
            cols.append(col)
    val = evaluate(c, cols, mask)
    for kk, (a, b) in enumerate(pairs):
        s_ = sum(((litval(val, l, mask) >> kk) & 1) << j for j, l in enumerate(w1))
        d_ = sum(((litval(val, l, mask) >> kk) & 1) << j for j, l in enumerate(w2))
        assert s_ == oc_add_int(a, b, B) and d_ == oc_add_int(a, M1 - b, B), ("template", typ, a, b)
    outs = w1 + w2
    gates, nw, consts, coll = distinctness(c, val, mask, outs)
    fo = _fanout(c, gates)
    watch = [l >> 1 for l in outs]

    def res_mask(new, wd):
        diff = 0; o0 = mask; o1 = mask; n0_ = mask; n1 = mask
        for l in wd:
            nid = l >> 1
            ov = litval(val, l, mask)
            nv = new.get(nid, val[nid]) ^ (mask if l & 1 else 0)
            diff |= ov ^ nv; o0 &= ~ov; o1 &= ov; n0_ &= ~nv; n1 &= nv
        return diff & ~((o0 & n1) | (o1 & n0_)) & mask

    def obs(g):
        new = flip_propagate(c, val, mask, g, fo, gates, watch)
        return res_mask(new, w1) | res_mask(new, w2)

    bad = own_input_odc(c, val, mask, sorted(gates), obs)
    res = {"template": str(typ), "samples": K, "gates": len(gates), "wires": nw, "constant_gates": len(consts),
           "equal_or_complementary_pairs": len(coll), "own_input_odc_removable": len(bad)}
    ok_lines = True
    if lines is not None:
        # Lemma S needs, for every gate (and every output literal), a fixed u on which it is a non-constant function
        # of v, and a fixed v on which it is a non-constant function of u.
        nodes = sorted(set(gates) | {l >> 1 for l in outs})
        def nonconst(x, st, en):
            mk = ((1 << (en - st)) - 1) << st
            return (x & mk) not in (0, mk)
        no_row = [g for g in nodes if not any(nonconst(val[g], a, b) for a, b in lines[0])]
        no_col = [g for g in nodes if not any(nonconst(val[g], a, b) for a, b in lines[1])]
        res.update({"lines": [len(lines[0]), len(lines[1])], "gates_without_fixed_u_line": len(no_row),
                    "gates_without_fixed_v_line": len(no_col)})
        ok_lines = not no_row and not no_col
    res["passed"] = not consts and not coll and not bad and ok_lines
    return res


def check_isomorphic(c, bf, T):
    """Lane butterfly bf is the template T up to node polarities: same gate count, gate j of bf reads the images of
    the template gate's inputs, and its table equals the template's after absorbing input/output polarities; output
    literals correspond.  Then every gate of bf computes (template gate) XOR (fixed polarity) of its input words."""
    k, st, en, w1, w2, u, v, typ, i = bf
    tc, tu, tv, tw1, tw2 = T
    t0 = 1 + len(tc.inputs)
    assert en - st == len(tc.kind) - t0, ("iso count", k, i)
    nmap = {}
    for li, lt in zip(u + v, tu + tv):
        if (li >> 1) == 0 or (lt >> 1) == 0:
            assert li == lt, ("iso const", k, i)
            continue
        e_ = (lt >> 1, (li ^ lt) & 1)
        assert nmap.setdefault(li >> 1, e_) == e_, ("iso input", k, i)
    for off in range(en - st):
        g, gt = st + off, t0 + off
        a, b = c.ia[g], c.ib[g]
        assert a in nmap and b in nmap, ("iso locality", k, i)
        (ta_, pa), (tb_, pb) = nmap[a], nmap[b]
        t = c.ta[g]
        if pa:
            t = _swap_rows(t)
        if pb:
            t = _swap_cols(t)
        if (tb_, ta_) == (tc.ia[gt], tc.ib[gt]) and (ta_, tb_) != (tc.ia[gt], tc.ib[gt]):
            t = _transpose(t)
        else:
            assert (ta_, tb_) == (tc.ia[gt], tc.ib[gt]), ("iso fanin", k, i)
        assert t in (tc.ta[gt], tc.ta[gt] ^ 15), ("iso table", k, i)
        nmap[g] = (gt, int(t != tc.ta[gt]))
    for li, lt in zip(w1 + w2, tw1 + tw2):
        assert nmap[li >> 1] == (lt >> 1, (li ^ lt) & 1), ("iso output", k, i)


class _Win:
    """List with global indices of which only a window (the current butterfly) is kept."""
    def __init__(self):
        self.base, self.items = 0, []
    def append(self, v):
        self.items.append(v)
    def __len__(self):
        return self.base + len(self.items)
    def __getitem__(self, i):
        return self.items[i - self.base]
    def reset(self):
        self.base += len(self.items)
        self.items = []


def stream_lane(m, B, server):
    """Builds the lane of build_pre_lane butterfly by butterfly without storing it (same code: butterfly() on the same
    words, memo cleared after each butterfly), checks every butterfly against its template with check_isomorphic,
    checks that no final-stage output literal needs a NOT gate, and counts the gates.  Used for m = 15, whose lanes
    (46 million gates) are too large to store."""
    t0 = time.time()
    d = m - 1
    N = 1 << d
    flags = [server == 2 and phi_neg(s_) for s_ in range(N)]
    c = Circuit()
    c.kind, c.ta, c.ia, c.ib = _Win(), _Win(), _Win(), _Win()
    for arr in (c.kind, c.ta, c.ia, c.ib):
        arr.append(0)
    c.inputs = None
    words = []
    for s_ in range(N):
        wd = []
        for _ in range(B - 1):
            for arr, v in ((c.kind, 1), (c.ta, 0), (c.ia, 0), (c.ib, 0)):
                arr.append(v)
            wd.append(2 * (len(c.kind) - 1))
        wd.append(ZERO)
        if flags[s_]:
            wd = [l ^ 1 for l in wd]
        words.append(wd)
    for arr in (c.kind, c.ta, c.ia, c.ib):
        arr.reset()
    T = {}
    for typ in ["g", (0, 0), (0, 1), (1, 0), (1, 1)]:
        T[typ] = iso_prepare(bfly_template(B, typ))
    count = 0
    nbf = 0
    for k in range(d):
        bit = 1 << k
        for i in range(N):
            if not i & bit:
                start = len(c.kind)
                u, v = words[i], words[i | bit]
                typ = "g" if k else (int(flags[i]), int(flags[i | bit]))
                w1, w2 = butterfly(c, u, v)
                check_isomorphic_fast(c, start, len(c.kind), w1 + w2, u + v, T[typ])
                if k == d - 1:                 # output NOTs (count_gates): none may be needed
                    used = set()
                    for g_ in range(start, len(c.kind)):
                        used.add(c.ia[g_]); used.add(c.ib[g_])
                    pos = {l >> 1 for l in w1 + w2 if not l & 1}
                    for l in w1 + w2:
                        if l & 1:
                            assert l >> 1 >= start and l >> 1 not in used and l >> 1 not in pos, "output NOT"
                count += len(c.kind) - start
                nbf += 1
                words[i], words[i | bit] = w1, w2
                for arr in (c.kind, c.ta, c.ia, c.ib):
                    arr.reset()
                c.memo = {}
    return {"mode": "stream_lane%d" % server, "m": m, "B": B, "butterflies": nbf, "isomorphic_butterflies": nbf,
            "lane_gates": count, "closed_form": lane_closed(m, B, server), "passed": count == lane_closed(m, B, server),
            "seconds": round(time.time() - t0, 1)}


_SWR = [_swap_rows(t_) for t_ in range(16)]
_SWC = [_swap_cols(t_) for t_ in range(16)]
_TRP = [_transpose(t_) for t_ in range(16)]


def iso_prepare(T):
    tc, tu, tv, tw1, tw2 = T
    t0 = 1 + len(tc.inputs)
    n = len(tc.kind) - t0
    return (t0, n, list(tu + tv), [tc.ia[t0 + o] for o in range(n)], [tc.ib[t0 + o] for o in range(n)],
            [tc.ta[t0 + o] for o in range(n)], list(tw1 + tw2))


def check_isomorphic_fast(c, st, en, outs, ins, P):
    """Same test as check_isomorphic (asserted equal in small_case_test), with the template pre-flattened."""
    t0, n, tin, tia, tib, tta, tout = P
    assert en - st == n, "iso count"
    nmap = {}
    for li, lt in zip(ins, tin):
        if (li >> 1) == 0 or (lt >> 1) == 0:
            assert li == lt, "iso const"
            continue
        e_ = (lt >> 1, (li ^ lt) & 1)
        assert nmap.setdefault(li >> 1, e_) == e_, "iso input"
    cia, cib, cta = c.ia.items, c.ib.items, c.ta.items
    base = st - c.ia.base
    for off in range(n):
        g = base + off
        ea, eb = nmap.get(cia[g]), nmap.get(cib[g])
        assert ea is not None and eb is not None, "iso locality"
        (ta_, pa), (tb_, pb) = ea, eb
        t = cta[g]
        if pa:
            t = _SWR[t]
        if pb:
            t = _SWC[t]
        xa, xb = tia[off], tib[off]
        if ta_ != xa or tb_ != xb:
            assert ta_ == xb and tb_ == xa, "iso fanin"
            t = _TRP[t]
        tt = tta[off]
        assert t == tt or t == tt ^ 15, "iso table"
        nmap[st + off] = (t0 + off, int(t != tt))
    for li, lt in zip(outs, tout):
        assert nmap[li >> 1] == (lt >> 1, (li ^ lt) & 1), "iso output"


def test_iso_fast(m=9, B=32):
    """check_isomorphic_fast (used by stream_lane) agrees with check_isomorphic on every butterfly of the stored lanes
    of both servers, and rejects a butterfly with one corrupted gate table."""
    n = 0
    T = {t_: bfly_template(B, t_) for t_ in ["g", (0, 0), (0, 1), (1, 0), (1, 1)]}
    P = {t_: iso_prepare(T[t_]) for t_ in T}
    for server in (1, 2):
        c, x, words, outs = build_pre_lane(m, B, server)
        cw = Circuit()
        cw.ia, cw.ib, cw.ta = _Win(), _Win(), _Win()
        cw.ia.items, cw.ib.items, cw.ta.items = list(c.ia), list(c.ib), list(c.ta)
        for bf in c.bfly:
            check_isomorphic(c, bf, T[bf[7]])
            check_isomorphic_fast(cw, bf[1], bf[2], bf[3] + bf[4], bf[5] + bf[6], P[bf[7]])
            n += 1
        bf = c.bfly[len(c.bfly) // 2]
        cw.ta.items[bf[1] + 5] ^= 3
        try:
            check_isomorphic_fast(cw, bf[1], bf[2], bf[3] + bf[4], bf[5] + bf[6], P[bf[7]])
            raise AssertionError("corruption not detected")
        except AssertionError as e_:
            assert str(e_) != "corruption not detected"
    return n


def _sign(server, f, s):
    """Sign of record s in the stage word at frequency f of its sub-block: chi_f(s) times phi(s) for server 2."""
    sg = -1 if pc(f & s) & 1 else 1
    return -sg if (server == 2 and phi_neg(s)) else sg


def realize(rnd, x, server, S, f, t, B):
    """Lemma R, constructively: set one or two records of the all-zero sub-block S so that its stage word at
    frequency f has residue t (t != 0 mod M); that word's pattern is then t (a nonzero residue has one pattern).
    A record s with sign e = _sign(server, f, s) contributes e x(s).  If some s has e t mod M < 2^(B-1), use it alone
    (random such s first, for variety); otherwise every sign e0 has e0 t mod M in [2^(B-1), M - 1], and two records of
    the same sign with values 2^(B-1) - 1 and e0 t - (2^(B-1) - 1) in [1, 2^(B-1) - 1] work."""
    M1 = (1 << B) - 1
    H = 1 << (B - 1)
    order = list(S)
    rnd.shuffle(order)
    for s1 in order:
        x1 = (t * _sign(server, f, s1)) % M1
        if x1 < H:
            x[s1] = x1
            return True
    e0 = _sign(server, f, order[0])
    same = [s_ for s_ in order if _sign(server, f, s_) == e0]
    if len(same) < 2:
        return False
    x[same[0]] = H - 1
    x[same[1]] = (e0 * t) % M1 - (H - 1)
    return True


def stage_words(x, B, server, k, d):
    """Words of the integer model before stage k (after stages 0..k-1)."""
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


def test_realize():
    """Lemma R on every instance at small parameters: for d in {2, 3, 4}, B in {2, 4}, both servers, every stage
    k >= 1, every butterfly position a (both sides) and every target pattern t in [1, 2^B - 2], realize() on the
    all-zero database sets at most two records of the side's sub-block and the stage-(k-1) word at that position is
    t; and the two sides of a butterfly are set independently."""
    rnd = random.Random(7)
    cnt = 0
    for d in (2, 3, 4):
        N = 1 << d
        for B in (2, 4):
            M1 = (1 << B) - 1
            for server in (1, 2):
                for k in range(1, d):
                    bit = 1 << k
                    for a in range(N):
                        if a & bit:
                            continue
                        base = a & ~((bit << 1) - 1)
                        for tu in range(1, M1):
                            tv = rnd.randrange(1, M1)
                            x = [0] * N
                            assert realize(rnd, x, server, [base + j for j in range(bit)], a & (bit - 1), tu, B)
                            assert realize(rnd, x, server, [base + bit + j for j in range(bit)], a & (bit - 1), tv, B)
                            assert sum(1 for xv in x if xv) <= 4
                            w = stage_words(x, B, server, k, d)
                            assert (w[a], w[a | bit]) == (tu, tv), (d, B, server, k, a, tu, tv)
                            cnt += 1
    return cnt


def _event_pair(rnd, B, typ, L, ra, rb):
    """Input pair in ranges ra, rb with an end-around increment chain of length L in the sum (typ 0) or difference
    (typ 1) adder, or (typ 2) a long ripple-carry propagate run (u XOR v = 1...1 above bit L)."""
    T = (1 << B) + (1 << L) - 1
    if typ == 2:
        a = rnd.randint(*ra)
        b = (a ^ ((1 << B) - 1)) ^ rnd.randrange(1 << max(1, L))
        return (a, b) if rb[0] <= b <= rb[1] else None
    if typ == 0:
        lo, hi = max(ra[0], T - rb[1]), min(ra[1], T - rb[0])
    else:
        lo, hi = max(rb[0], ra[0] - (1 << L)), min(rb[1], ra[1] - (1 << L))
    if lo > hi:
        return None
    t = rnd.randint(lo, hi)
    return (t, T - t) if typ == 0 else (t + (1 << L), t)


def block_flags(m, server):
    """Distinct stage-0 complement patterns of the aligned 8-record blocks of a lane (server 1: one; server 2: four),
    with the block indices that have each pattern."""
    N = 1 << (m - 1)
    pats = {}
    for j in range(N // 8):
        pats.setdefault(tuple(server == 2 and phi_neg(8 * j + t) for t in range(8)), []).append(j)
    return pats


def certify_block(B, flags, n_rand=2048, reps=2, seed=7):
    """Mechanical separation certificate of an 8-record block (stages 0, 1, 2) with stage-0 complement flags, built
    by build_lane_flags: every gate is non-constant, and every pair of wires of the block (record bits and gates) that
    is neither inside one butterfly nor input-related (one wire an input word bit of the other's butterfly) is neither
    equal nor complementary on explicit databases of the 8 records.  These are the small-support pairs of Lemma S."""
    rnd = random.Random(seed)
    M1 = (1 << B) - 1
    H = 1 << (B - 1)
    c, x, words, outs = build_lane_flags(3, B, list(flags))
    sgn = lambda f, s_: (-1 if pc(f & s_) & 1 else 1) * (-1 if flags[s_] else 1)

    def realize_f(xx, S, f, t):
        order = list(S)
        rnd.shuffle(order)
        for s1 in order:
            x1 = (t * sgn(f, s1)) % M1
            if x1 < H:
                xx[s1] = x1
                return True
        e0 = sgn(f, order[0])
        same = [s_ for s_ in order if sgn(f, s_) == e0]
        if len(same) < 2:
            return False
        xx[same[0]] = H - 1
        xx[same[1]] = (e0 * t) % M1 - (H - 1)
        return True

    dbs = [[0] * 8, [H - 1] * 8] + [[rnd.randrange(H) for _ in range(8)] for _ in range(n_rand - 2)]
    for k in range(3):
        bit = 1 << k
        for i in range(8):
            if i & bit:
                continue
            base = i - (i % (2 * bit))
            f = i % bit
            for typ in (0, 1, 2):
                for L in range(B):
                    for _ in range(reps):
                        xx = [0] * 8
                        if k == 0:
                            ra = (H, M1) if flags[i] else (0, H - 1)
                            rb = (H, M1) if flags[i | bit] else (0, H - 1)
                            pr = _event_pair(rnd, B, typ, L, ra, rb)
                            if not pr:
                                continue
                            xx[i] = (M1 - pr[0]) if flags[i] else pr[0]
                            xx[i | bit] = (M1 - pr[1]) if flags[i | bit] else pr[1]
                        else:
                            pr = _event_pair(rnd, B, typ, L, (1, M1 - 1), (1, M1 - 1))
                            if not pr:
                                continue
                            Su = [base + j for j in range(bit)]
                            Sv = [base + bit + j for j in range(bit)]
                            if not (realize_f(xx, Su, f, pr[0]) and realize_f(xx, Sv, f, pr[1])):
                                continue
                        dbs.append(xx)
    K = len(dbs)
    mask = (1 << K) - 1
    cols = []
    for s_ in range(8):
        for j in range(B - 1):
            col = 0
            for kk in range(K - 1, -1, -1):
                col = (col << 1) | ((dbs[kk][s_] >> j) & 1)
            cols.append(col)
    val = evaluate(c, cols, mask)
    for kk in (0, 1, 2, K - 1):                      # stored words equal the integer model
        db = dbs[kk]
        ref = [(M1 - db[s_]) if flags[s_] else db[s_] for s_ in range(8)]
        for kb in range(3):
            bt = 1 << kb
            for i in range(8):
                if not i & bt:
                    u, v = ref[i], ref[i | bt]
                    ref[i], ref[i | bt] = oc_add_int(u, v, B), oc_add_int(u, M1 - v, B)
        for i in range(8):
            assert sum(((litval(val, l, mask) >> kk) & 1) << j for j, l in enumerate(words[i])) == ref[i]
    owner = {}
    inputs_of = {}
    for bi, bf in enumerate(c.bfly):
        for nid in range(bf[1], bf[2]):
            owner[nid] = bi
        inputs_of[bi] = {l >> 1 for l in bf[5] + bf[6]}
    gates = c.reach(outs)
    wires = sorted(set(gates) | set(c.inputs))
    consts = [g for g in gates if val[g] in (0, mask)]
    buckets = {}
    for w_ in wires:
        vv = val[w_]
        buckets.setdefault(vv ^ mask if vv & 1 else vv, []).append(w_)
    bad = []
    for grp in buckets.values():
        for a_ in range(len(grp)):
            for b_ in range(a_ + 1, len(grp)):
                p_, q_ = grp[a_], grp[b_]
                op, oq = owner.get(p_), owner.get(q_)
                if op is not None and op == oq:
                    continue
                if (op is not None and q_ in inputs_of[op]) or (oq is not None and p_ in inputs_of[oq]):
                    continue
                bad.append((p_, q_))
    return {"flags": "".join(str(int(f)) for f in flags), "samples": K, "gates": len(gates), "wires": len(wires),
            "constant_gates": len(consts), "uncovered_equal_or_complementary_pairs": len(bad),
            "passed": not consts and not bad}


def final_csa_bits(scheme, B, T1, T2, rho, coins):
    """Integer model of the reduction tree of build_client: returns the inputs (X, Y, Z) of the last carry-save adder
    and (P, Q) after the rotation, for one execution with stored-word tables T1, T2 (m_w = 1)."""
    m, r, g = scheme
    d = m - 1
    M1 = (1 << B) - 1
    cf = coef(g)
    q1, q2 = query_int(rho, coins, d)
    p = pc(rho) & 1
    kap = pc(coins & rho) & 1
    sigma = 1 if pc(rho) % 4 in (1, 2) else 0
    Sst = p | (rho << 1)
    q = []
    for e in reads_of(m, r):
        neg, ts = cf[pc(e)]
        s_ = kap ^ (pc(e & Sst) & 1) ^ neg
        for T, qq, ss in ((T1, q1, s_), (T2, q2, s_ ^ sigma)):
            w0 = T[addr_of(qq, e, d)] ^ (M1 if ss else 0)
            for t in ts:
                q.append(((w0 << t) | (w0 >> (B - t))) & M1 if t else w0)
    last = None
    while len(q) > 2:
        X, Y, Z = q.pop(0), q.pop(0), q.pop(0)
        cc = (X & Y) | (X & Z) | (Y & Z)
        q += [X ^ Y ^ Z, ((cc << 1) | (cc >> (B - 1))) & M1]
        last = (X, Y, Z)
    rr = rot_amount(scheme)
    P = ((q[0] >> rr) | (q[0] << (B - rr))) & M1
    Q = ((q[1] >> rr) | (q[1] << (B - rr))) & M1
    return last, P, Q


# ============================================================================================ client certificate v2
# proof.md §6.3.  Same certificate (a)-(c) as §6.1 on the single-lane client core, with observability decided by
# Lemma O wherever possible: every carry-save adder satisfies X + Y + Z = S + C (mod M) for arbitrary bits, so
# complementing a leaf, sign or adder gate changes the residue of P0 + Q0 by exactly the local change delta of the
# complemented gate's leaf words or adder outputs; after the rotation the change is delta' = delta 2^-rot, and the
# output Sv changes whenever delta' is not in {0, 1, -1} (mod M).  Gates for which this criterion does not decide a
# needed case are checked by exact event-driven propagation to Sv.

_BITTAB = None


def _bittabs():
    global _BITTAB
    if _BITTAB is None:
        _BITTAB = [bytes(0x31 if (v >> bb) & 1 else 0x30 for v in range(256)) for bb in range(8)]
    return _BITTAB


def columns_of_words(words, B):
    """Bit-slice transposition: words[kk] (B-bit ints, sample kk) -> B column ints (bit kk of column j = bit j of
    words[kk]), by byte planes and bytes.translate (the sample order is reversed for int(., 2))."""
    from array import array
    tabs = _bittabs()
    nby = (B + 7) // 8
    raw = b"".join(w.to_bytes(nby, "little") for w in words)[::-1]       # reversed: sample K-1 first
    cols = []
    for j in range(B):
        p_, bb = divmod(j, 8)
        plane = raw[nby - 1 - p_::nby]                                    # byte p_ of every word, reversed order
        cols.append(int(plane.translate(tabs[bb]), 2))
    return cols


def client_cert_samples(scheme, B, seed=5, n_rand_db=6, n_struct_db=6, per_db=160, extra=()):
    """Executions (db index, rho, coins) over a few databases: random records, records with long runs of trailing
    zeros or ones (for the final incrementer), the all-zero and the all-maximal database; extra = explicit rare
    executions (db_seed, rho, coins), whose databases are rebuilt from their seeds."""
    m = scheme[0]
    d = m - 1
    N = 1 << d
    H = 1 << (B - 1)
    rnd = random.Random(seed)
    dbs = []
    for _ in range(n_rand_db):
        dbs.append([rnd.randrange(H) for _ in range(N)])
    for t in range(n_struct_db):
        db = []
        for _ in range(N):
            j = rnd.randrange(B)
            v = (rnd.randrange(H) >> j) << j
            db.append((v | ((1 << j) - 1) if t % 2 else v) & (H - 1))
        dbs.append(db)
    dbs.append([0] * N)
    dbs.append([H - 1] * N)
    ex = []
    for di in range(len(dbs)):
        for _ in range(per_db):
            ex.append((di, rnd.randrange(N), rnd.randrange(N)))
    for rho in range(min(N, 16)):
        for coins in range(min(N, 8)):
            ex.append((len(dbs) - 2, rho, coins))
    for (sd, rho, coins) in extra:
        r2 = random.Random(sd)
        dbs.append([r2.randrange(H) for _ in range(N)])
        ex.append((len(dbs) - 1, rho, coins))
    return dbs, ex


def certify_client2(scheme, B, extra=None):
    t0 = time.time()
    m, r, g = scheme
    d = m - 1
    N = 1 << d
    M1 = (1 << B) - 1
    rr = rot_amount(scheme)
    cl = build_client(scheme, B, 1)
    c = cl["c"]
    c.memo = None
    E = cl["E"]
    mark = cl["mark"]
    mark_q, mark_ctl, mark_leaf, mark_csa = cl["marks"]
    if extra is None:
        extra = RARE_EXECS.get((scheme, B), ())
    dbs, ex = client_cert_samples(scheme, B, extra=extra)
    K = len(ex)
    mask = (1 << K) - 1
    from array import array
    tabs = [(array('I' if B <= 32 else 'Q', wht_int(db, B, 1, d)), array('I' if B <= 32 else 'Q', wht_int(db, B, 2, d)))
            for db in dbs]
    qs = [query_int(rho, coins, d) for (_, rho, coins) in ex]
    cols = {}
    for j, l in enumerate(cl["idx"][:d]):
        cols[l >> 1] = sum(((ex[kk][1] >> j) & 1) << kk for kk in range(K))
    for j, l in enumerate(cl["idx"][d:]):
        cols[l >> 1] = 0
    for j, l in enumerate(cl["coins"]):
        cols[l >> 1] = sum(((ex[kk][2] >> j) & 1) << kk for kk in range(K))
    words = {}                                        # (read index, server) -> list of K words
    for ri, e in enumerate(E):
        for si, blocks in ((0, cl["a1"]), (1, cl["a2"])):
            wl = array('I' if B <= 32 else 'Q', [tabs[ex[kk][0]][si][addr_of(qs[kk][si], e, d)] for kk in range(K)])
            words[(ri, si)] = wl
            for j, colv in enumerate(columns_of_words(wl, B)):
                cols[blocks[ri][j] >> 1] = colv
    val = evaluate(c, [cols.get(nid, 0) for nid in c.inputs], mask)
    del cols
    for kk, (di, rho, coins) in enumerate(ex):        # Sv is the whole selected record
        got = sum(((litval(val, l, mask) >> kk) & 1) << j for j, l in enumerate(cl["Sv"]))
        assert got == dbs[di][rho], ("client output", kk)
        for j in range(d):
            assert ((litval(val, cl["q2"][j], mask) >> kk) & 1) == ((qs[kk][1] >> j) & 1)
    outs = cl["q2"] + cl["Sv"]
    gates = c.reach(outs)
    assert all(v < mark for v in gates)
    extra_w = [l >> 1 for l in cl["idx"][:d] + cl["coins"]]
    extra_w += [l >> 1 for ri in range(len(E)) for l in cl["a1"][ri] + cl["a2"][ri]]
    gates, nw, consts, coll = distinctness(c, val, mask, outs, extra_w)
    gs = sorted(gates)
    # ---- observability masks (only gates not yet decided keep their mask)
    obs = {}
    need_exact = set()
    n_decided = [0]

    def decided(v, o):
        vg = val[v]
        va, vb = val[c.ia[v]], val[c.ib[v]]
        for vr in (0, mask, va, va ^ mask, vb, vb ^ mask):
            if not ((vg ^ vr) & o):
                return False
        n_decided[0] += 1
        return True

    inv_rot = lambda p_: (p_ - rr) % B

    def pm1(p_):                                       # is 2^p (mod M) = +-1 after rotation?
        return inv_rot(p_) == 0

    for cols_ in cl["csa"]:
        for j, (lx, ly, lz, lpp, lS, la1, la2, lC) in enumerate(cols_):
            x_, y_, z_ = litval(val, lx, mask), litval(val, ly, mask), litval(val, lz, mask)
            pp_ = x_ ^ y_
            S_ = pp_ ^ z_
            a1_ = x_ & y_
            a2_ = pp_ & z_
            C_ = a1_ | a2_
            jS, jC = j, (j + 1) % B
            for lit, kind_ in ((lpp, "pp"), (lS, "S"), (la1, "a1"), (la2, "a2"), (lC, "C")):
                nid = lit >> 1
                if kind_ == "pp":
                    dS, dC = mask, C_ ^ (a1_ | (~pp_ & z_ & mask))
                elif kind_ == "S":
                    dS, dC = mask, 0
                elif kind_ == "a1":
                    dS, dC = 0, C_ ^ ((~a1_ & mask) | a2_)
                elif kind_ == "a2":
                    dS, dC = 0, C_ ^ (a1_ | (~a2_ & mask))
                else:
                    dS, dC = 0, mask
                upS = ~S_ & mask                       # S increases where it was 0
                upC = ~C_ & mask
                bad = 0
                if pm1(jS):
                    bad |= dS & ~dC                    # only S changes, by +-2^rot
                    bad |= dS & dC & (upS ^ upC)       # opposite signs: +-(2^(j+1) - 2^j) = +-2^j
                if pm1(jC):
                    bad |= dC & ~dS & mask
                o = (dS | dC) & ~bad & mask
                if nid in gates and decided(nid, o):
                    obs[nid] = mask                    # decided: every option has a witness (shared object)
                    continue
                obs[nid] = o
                if bad:
                    need_exact.add(nid)
    for (ri, si, xw, ts, s_) in cl["xws"]:
        sfac = sum(1 << t for t in ts)
        for j, lit in enumerate(xw):
            dl = (sfac << j) % M1
            dl = ((dl >> rr) | (dl << (B - rr))) & M1 if rr % B else dl     # times 2^-rot
            dl %= M1
            nid = lit >> 1
            if dl in (0, 1, M1 - 1):
                obs[nid] = 0
                need_exact.add(nid)
            else:
                obs[nid] = mask
    # sign / control / query gates: propagate inside the region below mark_ctl, watch q2 and the sign literals
    ctl_region = set(v for v in gs if v < mark_ctl)
    fo_all = _fanout(c, gs)
    sign_nodes = {}
    for idx_, (ri, si, xw, ts, s_) in enumerate(cl["xws"]):
        sign_nodes.setdefault(s_ >> 1, []).append(idx_)
    # structural facts used by the residue criteria: an adder column's gates feed only that column and its S/C
    # outputs; sign-corrected word bits feed only adder gates; the query/control region is left only through the
    # sign literals of the sign-corrected words.
    xw_nodes = {l >> 1 for (_, _, xw, _, _) in cl["xws"] for l in xw}
    for cols_ in cl["csa"]:
        for (lx, ly, lz, lpp, lS, la1, la2, lC) in cols_:
            assert set(fo_all.get(lpp >> 1, ())) == {lS >> 1, la2 >> 1}
            assert set(fo_all.get(la1 >> 1, ())) == {lC >> 1} and set(fo_all.get(la2 >> 1, ())) == {lC >> 1}
    for v in xw_nodes:
        assert all(mark_leaf <= u_ < mark_csa for u_ in fo_all.get(v, ())), "xw fanout"
    for v in ctl_region:
        for u_ in fo_all.get(v, ()):
            assert u_ in ctl_region or (u_ in xw_nodes and v in sign_nodes), "control fanout"
    watch_ctl = list(sign_nodes) + [l >> 1 for l in cl["q2"]]
    q2n = {l >> 1 for l in cl["q2"]}
    xw_info = cl["xws"]

    def xw_residue(idx_, kk):
        ri, si, xw, ts, s_ = xw_info[idx_]
        w_ = words[(ri, si)][kk]
        sb = (litval(val, s_, mask) >> kk) & 1
        return (M1 - w_) % M1 if sb else w_ % M1

    lazy = {}
    for v in ctl_region:
        new = flip_propagate(c, val, mask, v, fo_all, ctl_region, watch_ctl)
        q2obs = 0
        for nid in q2n:
            if nid in new:
                q2obs |= new[nid] ^ val[nid]
        toggles = {nid: new[nid] ^ val[nid] for nid in sign_nodes if nid in new}
        if v in sign_nodes:
            toggles[v] = mask
        obs[v] = q2obs
        lazy[v] = toggles

    def lazy_obs(v, cand):
        """Search the samples of cand for one where the sign toggles of v change the residue by delta' not in
        {0, +-1}."""
        toggles = lazy[v]
        kk = 0
        while cand:
            if cand & 1:
                dl = 0
                for nid, tm in toggles.items():
                    if (tm >> kk) & 1:
                        for idx_ in sign_nodes[nid]:
                            ri, si, xw, ts, s_ = xw_info[idx_]
                            gk = sum(1 << t for t in ts)
                            dl = (dl - 2 * gk * xw_residue(idx_, kk)) % M1
                dl = (dl * pow(2, (B - rr) % B, M1)) % M1
                if dl not in (0, 1, M1 - 1):
                    return True
            cand >>= 1
            kk += 1
        return False

    fin_region = set(v for v in gs if v >= mark_leaf)
    watch_sv = [l >> 1 for l in cl["Sv"]]
    for v in gs:
        if v >= mark_csa:
            need_exact.add(v)
            obs.setdefault(v, 0)
    exact_done = set()
    n_exact = 0
    n_lazy = 0
    bad = []
    for v in gs:
        vg = val[v]
        va, vb = val[c.ia[v]], val[c.ib[v]]
        for name, vr in (("0", 0), ("1", mask), ("a", va), ("~a", va ^ mask), ("b", vb), ("~b", vb ^ mask)):
            cand = (vg ^ vr) & mask
            if cand & obs.get(v, 0):
                continue
            if v in lazy:
                n_lazy += 1
                if lazy_obs(v, cand):
                    continue
            if v in need_exact and v not in exact_done:
                n_exact += 1
                new = flip_propagate(c, val, mask, v, fo_all, fin_region, watch_sv)
                o = 0
                for nid in watch_sv:
                    if nid in new:
                        o |= new[nid] ^ val[nid]
                obs[v] = obs.get(v, 0) | o
                exact_done.add(v)
                if cand & obs[v]:
                    continue
            bad.append((v, name))
    gq, gcore = core_counts(scheme, B)
    ok_count = len(gates) == gq + gcore - M_ref(B - 1, 1)
    return {"mode": "certify_client", "m": m, "r": r, "g": list(g), "B": B, "samples": K, "databases": len(dbs),
            "rare_executions": len(extra), "certified_gates": len(gates), "GQ": gq, "G_core": gcore,
            "pos_mux_reference_gates": M_ref(B - 1, 1), "certified_equals_core_minus_pos_mux": ok_count, "wires": nw,
            "constant_gates": len(consts), "equal_or_complementary_pairs": len(coll), "lazy_residue_checks": n_lazy,
            "exact_propagations": n_exact, "own_input_odc_removable": len(bad), "removable_sample": bad[:12],
            "passed": not consts and not coll and not bad and ok_count, "seconds": round(time.time() - t0, 1)}


# Rare executions (database seed, rho, coins): the database is random.Random(seed)'s first N draws of randrange(2^(B-1)).
# Found offline by a deterministic search over seeds 100.. with the integer model final_csa_bits (rare_condition holds:
# bits j = (B - 1 + rot) mod B of the last adder's inputs are (0, 1, 0) or (1, 0, 1) and P_0 = 0, frequency ~1.4e-4);
# they make the carry generate of that column observable.  certify_client2 reports whether each satisfies it.
RARE_EXECS = {((15, 3, (-3, -3, 1, 1)), 32): ((100, 4639, 12231), (100, 13868, 14051), (104, 10128, 10476),
                                              (105, 13120, 11651), (110, 5379, 12446), (110, 13799, 19)),
              ((11, 2, (-2, 1, 1)), 32): ((100, 358, 946), (100, 422, 326), (101, 608, 587), (101, 889, 632))}


def rare_condition(scheme, B, sd, rho, coins):
    m = scheme[0]
    d = m - 1
    N = 1 << d
    H = 1 << (B - 1)
    r2 = random.Random(sd)
    x = [r2.randrange(H) for _ in range(N)]
    (X, Y, Z), P, Q = final_csa_bits(scheme, B, wht_int(x, B, 1, d), wht_int(x, B, 2, d), rho, coins)
    j = (B - 1 + rot_amount(scheme)) % B
    return ((X >> j) & 1, (Y >> j) & 1, (Z >> j) & 1, P & 1) in ((0, 1, 0, 0), (1, 0, 1, 0))



# ============================================================================================ entrypoint
def _pt_json(pid, p):
    s1, s2 = p["servers"]
    f = ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")
    return {"id": pid, "n0": str(p["n0"]), "s1": [str(s1[k]) for k in f], "s2": [str(s2[k]) for k in f],
            "gq": str(p["GQ"]), "gr": str(p["GR"]),
            "kc": "p" if p["kc"] == "perfect" else str(p["kc"]),
            "kp": "p" if p["kp"] == "perfect" else str(p["kp"])}


def lane_local_certificates(B=32, m=15):
    """Templates (with the lines of Lemma S) and the 8-record block certificates of both servers."""
    tm = [certify_template(B, typ) for typ in ("g", (0, 0), (0, 1), (1, 0), (1, 1))]
    bl = []
    for server in (1, 2):
        for fl, js in block_flags(m, server).items():
            r_ = certify_block(B, fl)
            r_.update({"server": server, "blocks": len(js)})
            bl.append(r_)
    return {"templates": tm, "blocks": bl, "passed": all(x_["passed"] for x_ in tm + bl)}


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
        cc = certify_client2(SCHEME_QP15, 32)
        rep = small_case_test()
        print(json.dumps({"mode": "small_case_test", "passed": cc["passed"], "report": rep, "certify_client": cc}))
    elif mode == "size":
        k = int(req.get("k", 15))
        out = [_pt_json(pid, p) for pid, p in all_native_points()]
        loc = lane_local_certificates()
        st = stream_lane(15, 32, 1)
        print(json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out,
                          "direct_sums": nominated_direct_sums(k), "lane_local": loc, "stream_lane1": st,
                          "passed": loc["passed"] and st["passed"]}))
    elif mode in ("stream_lane1", "stream_lane2"):
        print(json.dumps(stream_lane(15, 32, int(mode[-1]))))
    elif mode == "certify_client":
        print(json.dumps(certify_client2(SCHEME_QP15, 32)))
    elif mode == "lane_local":
        print(json.dumps(lane_local_certificates()))
    elif mode == "rare_check":
        print(json.dumps({"mode": "rare_check", "rare_condition": [rare_condition(SCHEME_QP15, 32, *x_)
                                                                  for x_ in RARE_EXECS[(SCHEME_QP15, 32)]]}))
    else:
        raise ValueError(f"unknown mode: {mode}")




if __name__ == "__main__":
    _yukon_entrypoint()
