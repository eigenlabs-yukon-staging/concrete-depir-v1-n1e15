"""Cost script: Krawtchouk-weighted quadratic-phase half-cube Hadamard PIR qp(m, r, g) over Z_{2^B - 1} with lanes,
plus split download.  Standard library only, exact integers, deterministic (rules.md revision 6.4, proof.md).

Scheme qp(m, r, g): d = m - 1, N = 2^d records of B - 1 bits per lane, m_w = w / B lanes per block, reads at all
|e| <= r (E = that set), nonzero integer layer coefficients g_k with f(D) = sum_k g_k K_k(D; m) = 0 for every
D = 0 (mod 4), 0 < D <= m, and f(0) = 2^rot.  |g_k| = sum_{t in T_k} 2^t: a read of weight k enters the client as
|T_k| rotated copies of one sign-corrected word (L_f = 2 sum_e |T_|e|| carry-save leaves).
Listed instance: qp19 = (19, 4, (11, -4, -4, 1, 1)) at B = 128 (m_w = 256 lanes of 127-bit records; 5036 reads,
f(0) = 4096, L_f = 10076).
    n0  = N m_w (B - 1)
    per server j:  S = N w,  R = B = |E|,  U = |E| w,  GA = d,  GP_j = m_w G_lane_j(B),  Cq = d,  Ca = |E| w
    client:        GQ = 3d - 2,  GR = G_core(B) + 2|E| M(m_w, B)
    G_lane_1 = 2^(d-1) (11B - 18) + (d - 1) 2^(d-1) (13B - 8),  G_lane_2 = G_lane_1 + c_phi(d) (2B - 3)
    G_core   = 2|E| (B + 1) + 4d - 4 + 5B (L_f - 2) + 10B - 15 + 2[not tight]   (includes M(B - 1, 1))
G_lane_j, G_core, GQ are procedure-defined counts of the circuits built below; the closed forms are asserted (the
3.89-billion-gate qp19 lanes at B = 128 are counted by lane_sig, which runs the builder's loop on word patterns,
Lemma T').
Split download (n0 = 2w): S = w, R = B = 1, U = w, GA = GP = Cq = 0, Ca = w, GQ = 0, GR = M(2w, 1) = 6w - 3.
All points: perfect correctness, perfect privacy.

Modes (stdin JSON): small_case_test (all small-case tests), size (points, nominated direct sum, template and block
certificates at B = 128, lane_sig(19, 128, j) for both servers), certify_client (qp19 client certificate at B = 128);
also lane_local, lane_sig, rare_check.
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
        if self.memo is None:                       # no hash-consing (client after the control region)
            self.kind.append(2); self.ta.append(t); self.ia.append(a); self.ib.append(b)
            return 2 * (len(self.kind) - 1) + neg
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

    def size_fast(self, outs):
        """size() with a bytearray mark instead of sets (same count)."""
        mark = bytearray(len(self.kind))
        stack = [l >> 1 for l in outs]
        kind, ia, ib = self.kind, self.ia, self.ib
        while stack:
            v = stack.pop()
            if mark[v] or kind[v] != 2:
                continue
            mark[v] = 1
            stack.append(ia[v]); stack.append(ib[v])
        pos = {l >> 1 for l in outs if not l & 1}
        negs = {l >> 1 for l in outs if l & 1 and l > 1}
        used = set()
        if negs:
            for v in range(len(kind)):
                if mark[v]:
                    if ia[v] in negs:
                        used.add(ia[v])
                    if ib[v] in negs:
                        used.add(ib[v])
        return sum(mark) + sum(1 for v in negs if kind[v] != 2 or v in used or v in pos)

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


if hasattr(int, "bit_count"):                     # same function, faster where available (Python >= 3.10)
    def pc(v):
        return v.bit_count()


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
SCHEME_QP19 = (19, 4, (11, -4, -4, 1, 1))
LISTED = (("qp19_B128", SCHEME_QP19, 128),)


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
    assert 2 <= B <= 256, "claimed and tested range: B <= 256"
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
    from array import array
    c.kind = array('b', c.kind); c.ta = array('b', c.ta); c.ia = array('i', c.ia); c.ib = array('i', c.ib)
    c.inputs = array('i', c.inputs)
    dl = mw.bit_length() - 1
    n0 = N * mw * (B - 1)
    L = max(1, (n0 - 1).bit_length())
    idx = [c.input() for _ in range(L)]
    coins = [c.input() for _ in range(d)]
    wblk = mw * B
    a1 = [array('i', (c.input() for _ in range(wblk))) for _ in range(NREAD)]
    a2 = [array('i', (c.input() for _ in range(wblk))) for _ in range(NREAD)]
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
    # From here on every gate() call with two non-constant distinct inputs creates a new node (no hash-consing): the
    # gates below are pairwise distinct as functions (certificate (b)), so hash-consing would merge nothing.
    c.memo = None
    xws = []                                          # (read index, server, xw literals, ts, sign literal)
    # ---------------- lane selection (reference M(m_w, B) per block), multiplication by g_|e|, signs
    leaves = []
    for k, e in enumerate(E):
        neg, ts = cf[pc(e)]
        for blk, sg in ((a1[k], sg1), (a2[k], sg2)):
            word = mux_tree(c, [blk[l * B:(l + 1) * B] for l in range(mw)], lane) if mw > 1 else list(blk)
            s_ = sg[e] ^ (1 if neg else 0)                          # times -1: complement (absorbed literal)
            xw = array('i', (c.XOR(bv, s_) for bv in word))         # B sign XORs per read word
            xws.append((k, 0 if blk is a1[k] else 1, xw, ts, s_))
            for tk in ts:                                           # times 2^t: rotate left by t (wiring)
                leaves.append(array('i', (xw[(j - tk) % B] for j in range(B))))
    # ---------------- cyclic carry-save reduction 2|E| -> 2 (FIFO of words)
    mark_leaf = len(c.kind)
    queue = list(leaves)
    csa = array('i')                                  # per adder, per column: X, Y, Z, pp, S, a1, a2, C literals
    while len(queue) > 2:
        X, Y, Z = queue.pop(0), queue.pop(0), queue.pop(0)
        S = [None] * B
        C = [None] * B
        for j in range(B):
            pp = c.XOR(X[j], Y[j])
            S[j] = c.XOR(pp, Z[j])
            a1_ = c.AND(X[j], Y[j])
            a2_ = c.AND(pp, Z[j])
            C[(j + 1) % B] = c.OR(a1_, a2_)
            csa.extend((X[j], Y[j], Z[j], pp, S[j], a1_, a2_, C[(j + 1) % B]))
        queue.append(S)
        queue.append(C)
    mark_csa = len(c.kind)
    P0, Q0 = queue
    rr = rot_amount(scheme)
    P = [P0[(j + rr) % B] for j in range(B)]          # multiply by 2^-rr: P + Q = 2 x(s*) (mod 2^B - 1)
    Q = [Q0[(j + rr) % B] for j in range(B)]
    # ---------------- final stage: t = (P + Q) mod 2^B, d1 = t_0 | (P_{B-1} & Q_{B-1}), Sv = t[1..B-1] + d1.
    # For g_0 < 0 the case P = Q = 1...1 is unreachable (proof.md Lemma 12), so d1 = t_0 and gtop is not built.
    tight = tight_final(scheme)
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
    gq = c.size_fast(cl["q2"])
    tot = c.size_fast(cl["q2"] + [cl["out"]])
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


def lemma12_count(scheme):
    """Sign-count criterion of Lemma 12 (iv): |E| > 2 and, for kappa in {0, 1} and every even weight w of S*, at least
    two reads e have s_e = kappa XOR [g_|e| < 0] XOR <e, S*> = 1 (the count depends only on kappa and w)."""
    from math import comb
    m, r, g = scheme
    if len(reads_of(m, r)) <= 2:
        return False
    for kap in (0, 1):
        for w_ in range(0, m + 1, 2):
            cnt = sum(comb(w_, i) * comb(m - w_, k - i) for k in range(r + 1) for i in range(k + 1)
                      if kap ^ (1 if g[k] < 0 else 0) ^ (i & 1))
            if cnt < 2:
                return False
    return True


def tight_final(scheme):
    """d1 = tt_0 (no AND/OR term) when case (d) is unreachable: g_0 < 0 (Lemma 12 of fa91e783 for qp11, and the
    exhaustively tested 4-record instances) or the sign-count criterion (qp15, qp19)."""
    return scheme[2][0] < 0 or lemma12_count(scheme)


def core_closed(scheme, B):
    m, r, g = scheme
    nE = len(reads_of(m, r))
    d = m - 1
    Lf = n_leaves(scheme)
    return 3 * d - 2, 2 * nE * (B + 1) + 4 * d - 4 + 5 * B * (Lf - 2) + 10 * B - 15 + (0 if tight_final(scheme) else 2)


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
        # m <= 11: build and count; m >= 15 (46 / 953 million gates per lane): the closed form, which lane_sig(m, B, j)
        # verifies by running the builder's loop on word patterns (Lemma T'; run "size").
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
NOMINATIONS = (("qp19_B128", "split_download", 1, 1),)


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
    (m >= 15): answers are the stored words of the integer model wht_fast = wht_int (pattern-exact, Lemma 3; equal to the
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
    tabs = [(wht_fast(db, B, 1, d), wht_fast(db, B, 2, d)) for db in pool]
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
    identity sum_e g_|e| (-1)^<e, v> = f(|v|): by enumeration of v in {0,1}^m for m <= 11, and for m >= 15 on one v of
    every weight for m >= 15 (the sum is invariant under permutations of the m coordinates, so it depends only on |v|)."""
    out = {}
    for sch in TEST_SCHEMES + (SCHEME_QP7, SCHEME_QP11, SCHEME_QP15, SCHEME_QP19):
        check_scheme(sch)
        m, r, g = sch
        E = reads_of(m, r)
        vs = range(1 << m) if m <= 11 else [(1 << wt) - 1 for wt in range(m + 1)]
        for v in vs:
            assert sum(g[pc(e)] * (-1) ** pc(e & v) for e in E) == f_of(sch, pc(v))
        out[str(sch)] = {"reads": len(E), "leaves": n_leaves(sch), "f0": f_of(sch, 0), "rotation": rot_amount(sch),
                         "tight_final_stage": tight_final(sch), "lemma12_count": lemma12_count(sch)}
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


def test_wht_fast():
    """wht_fast = wht_int on random databases (both servers, several d and B)."""
    rnd = random.Random(21)
    n_ = 0
    for d in (1, 2, 3, 6, 10):
        for B in (2, 3, 4, 8, 32, 33, 64, 65, 256):
            x = [rnd.randrange(1 << (B - 1)) for _ in range(1 << d)]
            for j in (1, 2):
                assert list(wht_fast(x, B, j, d)) == wht_int(x, B, j, d), ("wht_fast", d, B, j)
                n_ += 1
    return n_


def test_lane_sig():
    """Lemma T': lane_sig (pattern-level run of the lane builder) gives the gate count of the stored lanes of
    build_pre_lane, for both servers, m in {3, 5, 7, 9, 11}, B in {4, 32} (and B = 2 for m <= 7)."""
    n_ = 0
    for m_ in (3, 5, 7, 9, 11):
        for B in (2, 4, 32):
            if B == 2 and m_ > 7:
                continue
            for j in (1, 2):
                c, x, words, outs = build_pre_lane(m_, B, j)
                r_ = lane_sig(m_, B, j)
                assert r_["lane_gates"] == count_gates(c, outs) == len(c.kind) - 1 - len(c.inputs), ("lane_sig", m_, B, j)
                n_ += 1
    return n_


def small_case_test():
    t0 = time.time()
    rep = {}
    rep["mux_ref"] = test_mux_ref()
    rep["schemes"] = test_schemes()
    rep["zero_patterns_dbs"] = test_zero_patterns()
    rep["lemma_R_instances"] = test_realize()
    rep["wht_fast_cases"] = test_wht_fast()
    rep["lane_sig_cases"] = test_lane_sig()
    # preprocessing: every database, both servers, m = 3 at B = 2, 4 (same builder as m = 11, 19)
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
    # m = 15, 19 client circuits with integer-model answers
    rep["proto_m15_B4_mw2_intmodel"] = test_client_intmodel(SCHEME_QP15, 4, 2, 256, 11)
    rep["proto_m15_B64_mw2_intmodel"] = test_client_intmodel(SCHEME_QP15, 64, 2, 128, 16)
    rep["proto_m19_B4_mw2_intmodel"] = test_client_intmodel(SCHEME_QP19, 4, 2, 256, 14)
    rep["proto_m19_B8_mw1_intmodel"] = test_client_intmodel(SCHEME_QP19, 8, 1, 256, 15)
    # the client certificate procedure on qp11 and qp15 (cross-check with the exact certificates of fa91e783 and
    # 338d0434)
    for sch in (SCHEME_QP11, SCHEME_QP15):
        cc = certify_client(sch, 32)
        assert cc["passed"], ("certify_client", sch)
        rep["certify_client_m%d" % sch[0]] = {k_: cc[k_] for k_ in ("certified_gates", "samples", "exact_propagations")}
    # counting identities GR(m_w) = G_core + 2|E| M(m_w, B)
    ids = 0
    for (sch, B, mws) in ((TEST_SCHEMES[0], 2, (1, 2, 4, 8)), (TEST_SCHEMES[1], 4, (1, 2, 4)),
                          (TEST_SCHEMES[2], 4, (1, 2, 4)), (SCHEME_QP11, 8, (1, 2, 4)), (SCHEME_QP15, 4, (1, 2)),
                          (SCHEME_QP19, 4, (1, 2)), (SCHEME_QP15, 64, (1, 2))):
        for mw in mws:
            ids += test_count_identity(sch, B, mw)
    rep["count_identities"] = ids
    # closed forms of the procedure-defined counts (B >= 4), proof.md §5.2: lanes built for m in {7, 9, 11}
    # (m >= 15: lane_sig), client cores built for qp11, qp15, qp19
    for B in (4, 8, 16, 32):
        for m_ in (7, 9, 11):
            if m_ == 11 and B > 8:
                continue
            for j in (1, 2):
                assert lane_gates(m_, B, j) == lane_closed(m_, B, j), ("lane", m_, B, j)
                _CACHE.pop(("lane", m_, B, j), None)
        for sch in (SCHEME_QP11, SCHEME_QP15, SCHEME_QP19):
            assert core_counts(sch, B) == core_closed(sch, B), ("core", sch, B)
    assert core_counts(SCHEME_QP15, 64) == core_closed(SCHEME_QP15, 64), ("core", SCHEME_QP15, 64)
    assert core_counts(SCHEME_QP19, 64) == core_closed(SCHEME_QP19, 64), ("core", SCHEME_QP19, 64)
    for B in (64, 128):
        for m_ in (3, 5, 7):
            for j in (1, 2):
                assert lane_gates(m_, B, j) == lane_closed(m_, B, j), ("lane", m_, B, j)
                _CACHE.pop(("lane", m_, B, j), None)
    rep["closed_forms"] = ("lanes m = 7, 9 (B = 4..32), m = 11 (B = 4, 8), m = 3, 5, 7 (B = 64, 128); cores qp11, qp15, "
                           "qp19 (B = 4..32), qp15 and qp19 (B = 64); qp19 at B = 128 in certify_client")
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
# pairs that are reachable at every butterfly of its type (Lemma R).  (2) lane_sig checks every butterfly's structure
# (Lemma T'); Lemma S and the 8-record block certificates separate the pairs that no template covers.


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
        cols.extend(columns_of_words([(p_[side] ^ M1) if flag else p_[side] for p_ in pairs], B)[:nfree])
    val = evaluate(c, cols, mask)
    # functional check against ocadd on every pair, bit-sliced
    assert [litval(val, l, mask) for l in w1] == columns_of_words([oc_add_int(a, b, B) for a, b in pairs], B), \
        ("template", typ, "sum")
    assert [litval(val, l, mask) for l in w2] == columns_of_words([oc_add_int(a, M1 - b, B) for a, b in pairs], B), \
        ("template", typ, "difference")
    outs = w1 + w2
    gates, nw, consts, coll = distinctness(c, val, mask, outs)
    fo = _fanout(c, gates)
    watch = [l >> 1 for l in outs]

    def res_mask(new, wd):
        # the residue of a word changes unless its pattern is unchanged or switches between 0...0 and 1...1, which
        # needs every bit to change: if some bit of the word is not in `new`, the residue changes exactly where some
        # bit changes
        if not all((l >> 1) in new for l in wd):
            diff = 0
            for l in wd:
                nid = l >> 1
                if nid in new:
                    diff |= val[nid] ^ new[nid]
            return diff & mask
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


def word_sig(wd):
    """Pattern of a word: per bit, -1 / -2 for the constants 0 / 1, else 2 * (class of its node, numbered by first
    occurrence in the word) + polarity.  Lemma T': the butterfly built on (u, v) is determined by the pair of
    patterns, up to renaming of nodes (proof.md section 6.2)."""
    cls = {}
    out = []
    for l in wd:
        n_ = l >> 1
        if n_ == 0:
            out.append(-1 - (l & 1))
        else:
            out.append(2 * cls.setdefault(n_, len(cls)) + (l & 1))
    return tuple(out)


def sig_realize(c, sg):
    """A word with pattern sg on fresh inputs of circuit c."""
    fresh = {}
    wd = []
    for e_ in sg:
        if e_ < 0:
            wd.append(-1 - e_)
        else:
            if e_ >> 1 not in fresh:
                fresh[e_ >> 1] = c.input()
            wd.append(fresh[e_ >> 1] ^ (e_ & 1))
    return wd


def lane_sig(m, B, server):
    """Signature certificate of the lane of build_pre_lane (Lemma T'): runs the builder's loop on word patterns
    instead of literals.  For each distinct (stage type, pattern of u, pattern of v) it builds butterfly() once on fresh
    inputs realizing the patterns, checks it against the template with check_isomorphic, checks (final stage) that
    no output literal needs a NOT gate, and records its gate count and output patterns.  The lane's gate count is the
    sum over its butterflies of the count of their pattern pair."""
    t0 = time.time()
    d = m - 1
    N = 1 << d
    flags = [server == 2 and phi_neg(s_) for s_ in range(N)]
    T = {typ: bfly_template(B, typ) for typ in ["g", (0, 0), (0, 1), (1, 0), (1, 1)]}
    sid = {}
    sigs = []

    def intern(sg):
        if sg not in sid:
            sid[sg] = len(sigs)
            sigs.append(sg)
        return sid[sg]
    base = tuple(range(0, 2 * (B - 1), 2)) + (-1,)
    cur = [intern(tuple(e_ ^ 1 if e_ >= 0 else -1 - ((-1 - e_) ^ 1) for e_ in base) if flags[s_] else base)
           for s_ in range(N)]
    table = {}
    count = 0
    nbf = 0
    for k in range(d):
        bit = 1 << k
        last = (k == d - 1)
        for i in range(N):
            if not i & bit:
                typ = "g" if k else (int(flags[i]), int(flags[i | bit]))
                key = (typ, cur[i], cur[i | bit], last)
                r_ = table.get(key)
                if r_ is None:
                    c = Circuit()
                    u = sig_realize(c, sigs[key[1]])
                    v = sig_realize(c, sigs[key[2]])
                    start = len(c.kind)
                    w1, w2 = butterfly(c, u, v)
                    check_isomorphic(c, (k, start, len(c.kind), w1, w2, u, v, typ, i), T[typ])
                    if last:
                        used = set()
                        for g_ in range(start, len(c.kind)):
                            used.add(c.ia[g_]); used.add(c.ib[g_])
                        pos = {l >> 1 for l in w1 + w2 if not l & 1}
                        for l in w1 + w2:
                            if l & 1:
                                assert l >> 1 >= start and l >> 1 not in used and l >> 1 not in pos, "output NOT"
                    r_ = (intern(word_sig(w1)), intern(word_sig(w2)), len(c.kind) - start)
                    table[key] = r_
                cur[i], cur[i | bit] = r_[0], r_[1]
                count += r_[2]
                nbf += 1
    return {"mode": "lane_sig%d" % server, "m": m, "B": B, "butterflies": nbf, "isomorphic_butterflies": nbf,
            "distinct_pattern_pairs": len(table), "distinct_word_patterns": len(sigs),
            "lane_gates": count, "closed_form": lane_closed(m, B, server), "passed": count == lane_closed(m, B, server),
            "seconds": round(time.time() - t0, 1)}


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
        cols.extend(columns_of_words([db[s_] for db in dbs], B)[:B - 1])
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


_FMODEL = {}


def final_csa_bits(scheme, B, T1, T2, rho, coins):
    """Integer model of the reduction tree of build_client: returns the inputs (X, Y, Z) of the last carry-save adder
    and (P, Q) after the rotation, for one execution with stored-word tables T1, T2 (m_w = 1)."""
    from collections import deque
    m, r, g = scheme
    d = m - 1
    M1 = (1 << B) - 1
    key = (scheme, B)
    if key not in _FMODEL:
        cf = coef(g)
        _FMODEL[key] = [(e >> 1, ((1 << d) - 1) if e & 1 else 0, cf[pc(e)][0], cf[pc(e)][1], e) for e in reads_of(m, r)]
    info = _FMODEL[key]
    q1, q2 = query_int(rho, coins, d)
    kap = pc(coins & rho) & 1
    sigma = 1 if pc(rho) % 4 in (1, 2) else 0
    Sst = (pc(rho) & 1) | (rho << 1)
    q = deque()
    for (eh, cm, neg, ts, e) in info:
        s_ = kap ^ (pc(e & Sst) & 1) ^ neg
        for T, qq, ss in ((T1, q1, s_), (T2, q2, s_ ^ sigma)):
            w0 = T[qq ^ eh ^ cm] ^ (M1 if ss else 0)
            for t in ts:
                q.append(((w0 << t) | (w0 >> (B - t))) & M1 if t else w0)
    last = None
    while len(q) > 2:
        X, Y, Z = q.popleft(), q.popleft(), q.popleft()
        cc = (X & Y) | (X & Z) | (Y & Z)
        q.append(X ^ Y ^ Z)
        q.append(((cc << 1) | (cc >> (B - 1))) & M1)
        last = (X, Y, Z)
    rr = rot_amount(scheme)
    P = ((q[0] >> rr) | (q[0] << (B - rr))) & M1
    Q = ((q[1] >> rr) | (q[1] << (B - rr))) & M1
    return last, P, Q


def final_csa_batch(scheme, B, tabs, execs, all_items=False, chunk=32):
    """final_csa_bits for many executions at once (same integer model): the words of up to `chunk` executions are
    packed in B-bit fields of one integer, so each carry-save adder is a few whole-integer operations.
    tabs[di] = (T1, T2); execs = [(di, rho, coins)].  Returns [(P, Q)], or with all_items=True (one chunk) the list
    of all queue items (packed) and the chunk's field width in bytes."""
    if not all_items and len(execs) > chunk:
        out = []
        for i_ in range(0, len(execs), chunk):
            out.extend(final_csa_batch(scheme, B, tabs, execs[i_:i_ + chunk], chunk=chunk))
        return out
    m, r, g = scheme
    d = m - 1
    M1 = (1 << B) - 1
    key = (scheme, B)
    if key not in _FMODEL:
        cf = coef(g)
        _FMODEL[key] = [(e >> 1, ((1 << d) - 1) if e & 1 else 0, cf[pc(e)][0], cf[pc(e)][1], e) for e in reads_of(m, r)]
    info = _FMODEL[key]
    K = len(execs)
    if K == 0:
        return []
    nby = (B + 7) // 8
    ONE = int.from_bytes((1).to_bytes(nby, "little") * K, "little")
    FULL = ONE * M1
    hi_mask = lambda t: (ONE * (M1 ^ ((1 << t) - 1))) if t else FULL
    lo_mask = lambda t: ONE * ((1 << t) - 1)
    Z0, F0 = bytes(nby), b"\xff" * nby
    SGB = (Z0, F0)
    ecm = [eh ^ cm for (eh, cm, neg, ts, e) in info]
    eng = [(e, neg) for (eh, cm, neg, ts, e) in info]

    def raws(T, q_):
        """Raw words of table T read at q_ XOR (query part of e), for every read e (in read order)."""
        if isinstance(T, _Words) and T.w == nby:
            buf = T.buf
            return [buf[(q_ ^ x_) * nby:(q_ ^ x_) * nby + nby] for x_ in ecm]
        return [T[q_ ^ x_].to_bytes(nby, "little") for x_ in ecm]
    cols1, cols2, sg1, sg2 = [], [], [], []
    for (di, rho, coins) in execs:                    # execution-major gather, then transposed per read
        q1, q2 = query_int(rho, coins, d)
        kap = pc(coins & rho) & 1
        sigma = 1 if pc(rho) % 4 in (1, 2) else 0
        Sst = (pc(rho) & 1) | (rho << 1)
        cols1.append(raws(tabs[di][0], q1))
        cols2.append(raws(tabs[di][1], q2))
        s1 = [(kap ^ pc(e & Sst) ^ neg) & 1 for (e, neg) in eng]
        sg1.append([SGB[x_] for x_ in s1])
        sg2.append([SGB[x_ ^ sigma] for x_ in s1])
    T1r, T2r, S1r, S2r = list(zip(*cols1)), list(zip(*cols2)), list(zip(*sg1)), list(zip(*sg2))
    del cols1, cols2, sg1, sg2
    q = []
    for i_, (eh, cm, neg, ts, e) in enumerate(info):
        for (Tr, Sr) in ((T1r, S1r), (T2r, S2r)):
            W0 = int.from_bytes(b"".join(Tr[i_]), "little") ^ int.from_bytes(b"".join(Sr[i_]), "little")
            for t in ts:
                q.append((((W0 << t) & hi_mask(t)) | ((W0 >> (B - t)) & lo_mask(t))) if t else W0)
    H1 = hi_mask(1)
    L1 = lo_mask(1)
    rr = rot_amount(scheme)
    if all_items:
        a_ = 0
        while 3 * a_ + 2 < len(q):
            X, Y, Z = q[3 * a_], q[3 * a_ + 1], q[3 * a_ + 2]
            cc = (X & Y) | (X & Z) | (Y & Z)
            q.append(X ^ Y ^ Z)
            q.append(((cc << 1) & H1) | ((cc >> (B - 1)) & L1))
            a_ += 1
        return q, nby
    from collections import deque
    q = deque(q)
    while len(q) > 2:
        X, Y, Z = q.popleft(), q.popleft(), q.popleft()
        cc = (X & Y) | (X & Z) | (Y & Z)
        q.append(X ^ Y ^ Z)
        q.append(((cc << 1) & H1) | ((cc >> (B - 1)) & L1))
    Pb = q[0].to_bytes(nby * K, "little")
    Qb = q[1].to_bytes(nby * K, "little")
    out = []
    for k in range(K):
        P0 = int.from_bytes(Pb[k * nby:(k + 1) * nby], "little")
        Q0 = int.from_bytes(Qb[k * nby:(k + 1) * nby], "little")
        out.append((((P0 >> rr) | (P0 << (B - rr))) & M1, ((Q0 >> rr) | (Q0 << (B - rr))) & M1))
    return out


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


def columns_of_raw(raw, B, K):
    """columns_of_words for K words given as concatenated ceil(B/8)-byte little-endian fields."""
    tabs = _bittabs()
    nby = (B + 7) // 8
    raw = raw[::-1]
    cols = []
    for j in range(B):
        p_, bb = divmod(j, 8)
        plane = raw[nby - 1 - p_::nby]
        cols.append(int(plane.translate(tabs[bb]), 2))
    return cols


class _Words:
    """Compact list of B-bit words (B > 64): a bytearray of ceil(B/8)-byte little-endian fields."""
    __slots__ = ("w", "buf")

    def __init__(self, B, data=(), raw=None):
        self.w = (B + 7) // 8
        self.buf = bytearray(raw) if raw is not None else bytearray(b"".join(int(x).to_bytes(self.w, "little")
                                                                             for x in data))

    def append(self, x):
        self.buf += int(x).to_bytes(self.w, "little")

    def __getitem__(self, i):
        w = self.w
        if i < 0:
            i += len(self.buf) // w
        return int.from_bytes(self.buf[i * w:i * w + w], "little")

    def __len__(self):
        return len(self.buf) // self.w

    def __iter__(self):
        w, b = self.w, self.buf
        return (int.from_bytes(b[i:i + w], "little") for i in range(0, len(b), w))

    def __mul__(self, k):
        out = _Words(8 * self.w)
        out.buf = self.buf * k
        return out

    def __eq__(self, other):
        return list(self) == list(other)


def _warr(B, data=()):
    """Compact storage of B-bit words: array('I') / array('Q') for B <= 32 / 64, else _Words."""
    from array import array
    if B <= 32:
        return array('I', data)
    if B <= 64:
        return array('Q', data)
    return _Words(B, data)


def wht_fast(vals, B, server, d):
    """Pattern-exact stored words of one lane, identical to wht_int (asserted in small_case_test): the N words are
    packed in fields of FB bytes (FB * 8 >= B + 2) of one integer, so each stage is a few whole-integer operations.
    Returns _warr(B, words)."""
    from array import array
    assert B >= 2
    FB = 8 if B <= 62 else (B + 2 + 7) // 8
    N = 1 << d
    M1 = (1 << B) - 1
    X = int.from_bytes(b"".join(((M1 - vals[s_]) if (server == 2 and phi_neg(s_)) else vals[s_]).to_bytes(FB, "little")
                                for s_ in range(N)), "little")
    for k in range(d):
        bit = 1 << k
        rep_ = N // (2 * bit)
        mU = int.from_bytes((M1.to_bytes(FB, "little") * bit + bytes(FB * bit)) * rep_, "little")
        oU = int.from_bytes(((1).to_bytes(FB, "little") * bit + bytes(FB * bit)) * rep_, "little")
        sh = 8 * FB * bit
        U = X & mU
        V = (X >> sh) & mU
        S_ = U + V                                     # fields < 2^(B+1): no carry between fields
        S_ = (S_ & mU) + ((S_ >> B) & oU)              # end-around carry: s - 2^B + 1 if s >= 2^B
        D_ = U + (V ^ mU)
        D_ = (D_ & mU) + ((D_ >> B) & oU)
        X = S_ | (D_ << sh)
    raw = X.to_bytes(FB * N, "little")
    if FB == 8:
        out = array('Q')
        out.frombytes(raw)
        if sys.byteorder != "little":
            out.byteswap()
        return _warr(B, out) if B <= 32 else out
    w = (B + 7) // 8
    if B <= 64:
        out = array('Q')
        out.frombytes(b"".join(raw[FB * i_:FB * i_ + 8] for i_ in range(N)))
        if sys.byteorder != "little":
            out.byteswap()
        return out
    return _Words(B, raw=b"".join(raw[FB * i_:FB * i_ + w] for i_ in range(N)))


def _eval_gate(t, x, y, mask):
    if t == 8:
        return x & y
    if t == 6:
        return x ^ y
    if t == 14:
        return x | y
    r = 0
    if t & 2: r |= ~x & y
    if t & 4: r |= x & ~y
    if t & 8: r |= x & y
    return r & mask


def client_cert_samples(scheme, B, seed=5, n_rand_db=2, n_struct_db=2, per_db=64, per_len=2, extra=(), cache=None,
                        rand_seed0=100):
    """Executions (db index, rho, coins) for the client certificate: databases with random records, databases whose
    records have long runs of trailing zeros or ones (for the final incrementer), the all-zero and the all-maximal
    database; for every run length L in [1, B - 1] and both run types, per_len executions whose record has exactly L
    trailing zeros (resp. ones), when the structured databases contain one; extra = explicit rare executions (db_seed, rho, coins) on the random database of that seed (records:
    random.Random(seed).randrange(2^(B - 1)), N draws, as in rare_condition)."""
    from array import array
    m = scheme[0]
    d = m - 1
    N = 1 << d
    H = 1 << (B - 1)
    rnd = random.Random(seed)
    dbs = []
    seeds = {}
    for i_ in range(n_rand_db):                       # random databases are those of rare_condition (seed 100 + i)
        r2 = random.Random(rand_seed0 + i_)
        seeds[rand_seed0 + i_] = len(dbs)
        dbs.append(_warr(B, [r2.randrange(H) for _ in range(N)]))
    for t in range(n_struct_db):
        db = _warr(B)
        for _ in range(N):
            j = rnd.randrange(B)
            v = (rnd.getrandbits(B - 1) >> j) << j
            db.append((v | ((1 << j) - 1) if t % 2 else v) & (H - 1))
        dbs.append(db)
    dbs.append(_warr(B, [0]) * N)
    dbs.append(_warr(B, [H - 1]) * N)
    ex = []
    for di in range(len(dbs)):
        for _ in range(per_db):
            ex.append((di, rnd.randrange(N), rnd.randrange(N)))
    for rho in range(min(N, 16)):
        for coins in range(min(N, 8)):
            ex.append((len(dbs) - 2, rho, coins))
    k1 = len(ex)
    tabs_ = {}
    for typ in (0, 1):
        by_len = {}                                   # run length L -> up to 64 records (db, rho) with exactly L
        for di in range(n_rand_db + typ, n_rand_db + n_struct_db, 2):
            for rho, x in enumerate(dbs[di]):
                y = x ^ (H - 1) if typ else x
                if y:
                    lst = by_len.setdefault((y & -y).bit_length() - 1, [])
                    if len(lst) < 64:
                        lst.append((di, rho))
        got = {}
        for rnd_i in range(8):                        # rounds of candidates, evaluated together (final_csa_batch)
            cands = []
            for L in range(1, B - 1):
                if L in by_len and got.get(L, 0) < per_len:
                    for _ in range((per_len - got.get(L, 0)) * (1 if typ else 2)):
                        di, rho = by_len[L][rnd.randrange(len(by_len[L]))]
                        cands.append((L, (di, rho, rnd.randrange(N))))
            if not cands:
                break
            for _, (di, _, _) in cands:
                if di not in tabs_:
                    tabs_[di] = (wht_fast(dbs[di], B, 1, d), wht_fast(dbs[di], B, 2, d))
            pqs = final_csa_batch(scheme, B, tabs_, [x_ for _, x_ in cands])
            for (L, x_), (P_, Q_) in zip(cands, pqs):     # prefer d_1 = tt_0 = 1 (incrementer active)
                if got.get(L, 0) < per_len and ((P_ + Q_) & 1 or typ):
                    ex.append(x_)
                    if cache is not None:
                        cache[x_] = (P_, Q_)
                    got[L] = got.get(L, 0) + 1
    if cache is not None:
        cache["tabs"] = tabs_
    del tabs_
    for (sd, rho, coins) in extra:
        if sd not in seeds:
            seeds[sd] = len(dbs)
            r2 = random.Random(sd)
            dbs.append(_warr(B, [r2.randrange(H) for _ in range(N)]))
        ex.append((seeds[sd], rho, coins))
    return dbs, ex, k1


def certify_client(scheme, B, extra=None, K2=None, **kw):
    """Client certificate (proof.md §6.3) of the single-lane client core, in bounded memory.
    Structure: the node layout of build_client (answer inputs, control region, sign-corrected words xw, adder columns
    of five gates pp, S, a1, a2, C, final stage) and the fanout of every gate are asserted, and the queue of the
    carry-save reduction is matched literal by literal with the adder table.
    Phase 1: one streaming evaluation of the circuit on all K samples in node order (a value is dropped when its last
    consumer has been evaluated); checks the outputs Sv and q2; fingerprints (builtin integer hash of the
    complement-normalized sample vector) of all certified wires for (a)/(b); decides (c) by Lemma O where the local
    residue change decides it; control gates by exact propagation inside the control region (q2) and the residue
    change of the toggled sign literals; final-stage gates by exact propagation on all samples.
    Phase 2: the remaining gates (residue change +-2^rot) by exact propagation of the complemented gate through the
    queue of the reduction, in the integer model of the queue (matched above), to the decoded output, on up to K2
    samples (rare executions first)."""
    from array import array
    import heapq
    t0 = time.time()
    prof = []

    def _ck(label):
        try:
            import resource
            mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024
        except Exception:
            mem = -1
        prof.append((label, round(time.time() - t0, 1), mem))
    m, r, g = scheme
    d = m - 1
    N = 1 << d
    M1 = (1 << B) - 1
    rr = rot_amount(scheme)
    irot = pow(2, (B - rr) % B, M1)
    tight = tight_final(scheme)
    cl = build_client(scheme, B, 1)
    c = cl["c"]
    E = cl["E"]
    NREAD = len(E)
    mark = cl["mark"]
    mark_q, mark_ctl, mark_leaf, mark_csa = cl["marks"]
    kind, ta, ia, ib = c.kind, c.ta, c.ia, c.ib
    n = len(kind)
    _ck("build")
    if extra is None:
        extra = RARE_EXECS.get((scheme, B), ())
    scache = {}
    dbs, ex, K1 = client_cert_samples(scheme, B, extra=extra, cache=scache, **kw)
    K = len(ex)
    mask = (1 << K) - 1
    mask1 = (1 << K1) - 1
    tabs = [scache["tabs"][i_] if i_ in scache["tabs"] else tuple(wht_fast(db, B, j_, d) for j_ in (1, 2))
            for i_, db in enumerate(dbs)]
    del scache["tabs"]
    qs = [query_int(rho, coins, d) for (_, rho, coins) in ex]
    xrec = [dbs[di][rho] for (di, rho, _) in ex]
    n_dbs = len(dbs)
    del dbs
    _ck("tables")
    # ------------------------------------------------------------------ structure
    # Every stored gate of the sign-corrected words and of the adder columns is checked to be exactly the gate the
    # builder's normalisation produces for its column's literals (table, both input nodes, output polarity), adder by
    # adder on whole slices; the queue is matched literal by literal with the adder table.  Since every gate of these
    # regions has its inputs fixed this way, and the control and final-stage gates are checked gate by gate below, the
    # fanout facts used by Lemma O follow: answer bits feed only their XOR, the control region is left only through
    # the sign literals, leaf bits and queue items feed only their consuming column (or the final stage), pp feeds
    # only S and a2 of its column, a1 and a2 only C.
    A_ = array
    in_first = cl["a1"][0][0] >> 1
    ctl_lo = in_first + 2 * NREAD * B
    assert all((cl["a1"][ri][j] >> 1) == in_first + ri * B + j and
               (cl["a2"][ri][j] >> 1) == in_first + (NREAD + ri) * B + j for ri in range(NREAD) for j in range(B))
    assert kind[1:ctl_lo] == A_('b', [1]) * (ctl_lo - 1) and kind[ctl_lo:mark] == A_('b', [2]) * (mark - ctl_lo)
    xws = cl["xws"]
    NX = len(xws)
    assert mark_leaf - mark_ctl == NX * B
    sign_nodes = {}
    for idx_, (ri, si, xw, ts, s_) in enumerate(xws):
        v0 = mark_ctl + idx_ * B
        assert (ri, si) == (idx_ // 2, idx_ % 2)
        assert ctl_lo <= (s_ >> 1) < mark_ctl, "sign literal in the control region"
        assert xw == A_('i', range(2 * v0 + (s_ & 1), 2 * (v0 + B), 2)), "xw layout and polarity"
        base_in = in_first + (si * NREAD + ri) * B   # xw_j = XOR(answer bit j, sign): stored (6, answer, sign)
        assert ia[v0:v0 + B] == A_('i', range(base_in, base_in + B)), "xw inputs"
        assert ib[v0:v0 + B] == A_('i', [s_ >> 1]) * B and ta[v0:v0 + B] == A_('b', [6]) * B, "xw inputs"
        sign_nodes.setdefault(s_ >> 1, []).append(idx_)
    csa = cl["csa"]
    NC = len(csa) // 8
    assert mark_csa - mark_leaf == 5 * NC
    # queue items: leaves (xw word, rotation), then S, C of adder c at L_f + 2c, L_f + 2c + 1
    leaf_src = []
    for idx_, (ri, si, xw, ts, s_) in enumerate(xws):
        for t in ts:
            leaf_src.append((idx_, t))
    LF = len(leaf_src)
    NA = NC // B
    assert NA == LF - 2
    NI = LF + 2 * NA

    def item_arr(q_):
        """Literals of queue item q_ in columns 0..B-1."""
        if q_ < LF:
            idx_, t = leaf_src[q_]
            xw = xws[idx_][2]
            return xw[B - t:] + xw[:B - t] if t else xw          # item bit j = xw bit (j - t) mod B
        a_, w_ = divmod(q_ - LF, 2)
        sl_ = csa[8 * a_ * B:8 * (a_ + 1) * B]
        if w_ == 0:
            return sl_[4::8]
        cs_ = sl_[7::8]                                         # the carry of column j enters column j + 1
        return cs_[B - 1:] + cs_[:B - 1]

    def gnorm(t, pa, pb, swap):
        """Stored table and output polarity of gate(t, la, lb) for input polarities pa, pb (builder normalisation);
        swap: the node of la is the larger one."""
        if pa:
            t = _swap_rows(t)
        if pb:
            t = _swap_cols(t)
        if swap:
            t = _transpose(t)
        neg = t & 1
        return (t ^ 15 if neg else t), neg
    adder_pol = bytearray(NA)                         # polarity bits of (pp, S, a1, a2, C) literals per adder
    for a_ in range(NA):
        sl = csa[8 * a_ * B:8 * (a_ + 1) * B]
        Xl, Yl, Zl = sl[0::8], sl[1::8], sl[2::8]
        assert Xl == item_arr(3 * a_) and Yl == item_arr(3 * a_ + 1) and Zl == item_arr(3 * a_ + 2), "queue"
        base = mark_leaf + 5 * a_ * B
        G = [sl[3::8], sl[4::8], sl[5::8], sl[6::8], sl[7::8]]          # pp, S, a1, a2, C literals
        pol = [g_[0] & 1 for g_ in G]
        for k in range(5):
            assert G[k] == A_('i', range(2 * (base + k) + pol[k], 2 * (base + 5 * B), 10)), "adder layout"
        nX = [l >> 1 for l in Xl]
        nY = [l >> 1 for l in Yl]
        nZ = [l >> 1 for l in Zl]
        npp = range(base, base + 5 * B, 5)
        lo_xy, hi_xy = A_('i', map(min, nX, nY)), A_('i', map(max, nX, nY))
        lo_pz, hi_pz = A_('i', map(min, npp, nZ)), A_('i', map(max, npp, nZ))
        spec = ((6, Xl[0] & 1, Yl[0] & 1, nX, nY, lo_xy, hi_xy), (6, pol[0], Zl[0] & 1, npp, nZ, lo_pz, hi_pz),
                (8, Xl[0] & 1, Yl[0] & 1, nX, nY, lo_xy, hi_xy), (8, pol[0], Zl[0] & 1, npp, nZ, lo_pz, hi_pz),
                (14, pol[2], pol[3], None, None, A_('i', range(base + 2, base + 5 * B, 5)),
                 A_('i', range(base + 3, base + 5 * B, 5))))
        for k, (t_, pu, pw, nu, nw, lo_, hi_) in enumerate(spec):
            assert ia[base + k:base + 5 * B:5] == lo_ and ib[base + k:base + 5 * B:5] == hi_, "adder inputs"
            tb0, nb0 = gnorm(t_, pu, pw, False)
            tb1, nb1 = gnorm(t_, pu, pw, True)
            assert nb0 == nb1 == pol[k], "adder output polarity"
            tk = ta[base + k:base + 5 * B:5]
            if tb0 == tb1 or nu is None:
                assert tk == A_('b', [tb0]) * B, "adder table"
            else:
                assert tk == A_('b', [tb1 if x_ > y_ else tb0 for x_, y_ in zip(nu, nw)]), "adder table"
        adder_pol[a_] = sum(p_ << k for k, p_ in enumerate(pol))
    itP, itQ = item_arr(NI - 2), item_arr(NI - 1)
    assert A_('i', cl["P"]) == itP[rr:] + itP[:rr] and A_('i', cl["Q"]) == itQ[rr:] + itQ[:rr]
    # control and final-stage gates, gate by gate
    fo_ctl = {}
    fo_fin = {}
    pq_nodes = {l >> 1 for l in cl["P"] + cl["Q"]}
    for v in range(ctl_lo, mark_ctl):
        for u in (ia[v], ib[v]):
            assert 0 < u < in_first or ctl_lo <= u < v, "control inputs"
            if u >= ctl_lo:
                fo_ctl.setdefault(u, []).append(v)
    for v in range(mark_csa, mark):
        for u in (ia[v], ib[v]):
            assert u in pq_nodes or mark_csa <= u < v, "final-stage inputs"
            fo_fin.setdefault(u, []).append(v)
    # reachability (certified set): control and final stage by search; all xw and adder gates are used (every leaf
    # and every adder output is a queue item consumed by an adder or the final stage)
    cnt = bytearray(n)
    stack = [l >> 1 for l in cl["Sv"]] + [l >> 1 for l in cl["q2"]] + list(sign_nodes)
    seen_pq = set()
    while stack:
        v = stack.pop()
        if v in pq_nodes:
            seen_pq.add(v)
            continue
        if cnt[v] or kind[v] != 2:
            continue
        assert v < mark_ctl or v >= mark_csa
        cnt[v] = 1
        stack.append(ia[v]); stack.append(ib[v])
    assert seen_pq == pq_nodes and len(sign_nodes) == len({x_[4] >> 1 for x_ in xws})
    n_gates = sum(cnt) + NX * B + 5 * NC
    # procedure-defined counts (Circuit.size_fast) from the structure checked above: G_Q = size(q2) by search;
    # size(q2 + [out]) = the certified set (q2, Sv and everything feeding them: every xw and adder gate feeds Sv)
    # plus the output multiplexer gates found by a search from out that stops at certified nodes
    gq = c.size_fast(cl["q2"])
    assert not any(l & 1 for l in cl["q2"] + [cl["out"]]), "positive output literals (no NOT gates)"
    stack = [cl["out"] >> 1]
    mux_g = set()
    sv_nodes = {l >> 1 for l in cl["Sv"]}
    seen_sv = set()
    while stack:
        v = stack.pop()
        if v in sv_nodes:
            seen_sv.add(v)
            continue
        if v in mux_g or kind[v] != 2:
            continue
        assert v >= mark and not cnt[v]
        mux_g.add(v)
        stack.append(ia[v]); stack.append(ib[v])
    assert seen_sv == sv_nodes, "every output bit Sv feeds the output multiplexer"
    gcore = n_gates + len(mux_g) - gq
    assert (gq, gcore) == core_closed(scheme, B)
    _ck("structure")
    # ------------------------------------------------------------------ phase 1
    # Streaming evaluation in a depth-first order of the reduction (an adder is evaluated when its output is first
    # needed; an item's value is kept only until its consuming adder is evaluated), so only O(depth) words are live.
    names = ("0", "1", "a", "~a", "b", "~b")
    cval = {}
    rho_cols = [sum(((ex[kk][1] >> j) & 1) << kk for kk in range(K)) for j in range(d)]
    coin_cols = [sum(((ex[kk][2] >> j) & 1) << kk for kk in range(K)) for j in range(d)]
    for j, l in enumerate(cl["idx"][:d]):
        cval[l >> 1] = rho_cols[j]
    for l in cl["idx"][d:]:
        cval[l >> 1] = 0
    for j, l in enumerate(cl["coins"]):
        cval[l >> 1] = coin_cols[j]
    fps_b = [array('q') for _ in range(64)]          # fingerprints, bucketed by their low 6 bits
    norm = lambda x: x ^ mask1 if x & 1 else x              # fingerprints are taken on the first K1 samples
    assert K1 % 8 == 0
    SB = K1 // 8

    def fp_add(x):
        """Fingerprint of a K1-sample vector: hash of the bytes of its complement-normalised form."""
        h = hash(norm(x).to_bytes(SB, "little"))
        fps_b[h & 63].append(h)
    for l in cl["idx"][:d] + cl["coins"]:
        fp_add(cval[l >> 1] & mask1)
    consts = []
    pending = {}
    n_dec = 0

    def word_of(si, ri, kk):
        return tabs[ex[kk][0]][si][addr_of(qs[kk][si], E[ri], d)]
    if B > 64:
        _nb = (B + 7) // 8

        def word_of(si, ri, kk):
            a_ = addr_of(qs[kk][si], E[ri], d)
            return int.from_bytes(tabs[ex[kk][0]][si].buf[a_ * _nb:a_ * _nb + _nb], "little")

    def miss_of(vg, va, vb, o):
        return [nm for nm, vr in zip(names, (0, mask, va, va ^ mask, vb, vb ^ mask)) if not ((vg ^ vr) & o)]
    # control region
    for v in range(ctl_lo, mark_ctl):
        x_, y_, t_ = cval[ia[v]], cval[ib[v]], ta[v]
        rv = x_ & y_ if t_ == 8 else (x_ ^ y_ if t_ == 6 else _eval_gate(t_, x_, y_, mask))
        cval[v] = rv
        if cnt[v]:
            r1 = rv & mask1
            if r1 == 0 or r1 == mask1:
                consts.append(v)
            fp_add(r1)
    leaves_of = [[] for _ in range(NX)]
    for q_, (idx_, t) in enumerate(leaf_src):
        leaves_of[idx_].append((q_, t))
    xw_left = [len(x_) for x_ in leaves_of]
    xw_cache = {}
    n_xw_eval = [0]
    exq = [(ex[kk][0], qs[kk]) for kk in range(K1)]
    nby = (B + 7) // 8
    if B > 64:
        def rawf(tb, a_):
            return tb.buf[a_ * nby:a_ * nby + nby]
    else:
        def rawf(tb, a_):
            return tb[a_].to_bytes(nby, "little")
    mask_full = mask
    mask = mask1                                      # phase 1 (xw words, adder columns) runs on K1 samples
    # Word-parallel phase 1: a word of B columns is one integer of B segments of K1 bits (segment j = column j, bit
    # kk of the segment = sample kk).  Bitwise operations act on all columns at once; a segment test
    # nz(T) = (((T & LO) + LO) | T) & HI has the top bit of segment j set iff segment j of T is nonzero.
    FULLW = (1 << (B * K1)) - 1
    SEG1 = int.from_bytes((1).to_bytes(SB, "little") * B, "little")
    HI = SEG1 << (K1 - 1)
    LO = SEG1 * ((1 << (K1 - 1)) - 1)
    nzf = lambda T: (((T & LO) + LO) | T) & HI
    seg_rr = mask1 << (rr * K1)
    seg_rr1 = mask1 << (((rr - 1) % B) * K1)

    def rotseg(W, t):
        """Item with column j = column (j - t) mod B of W."""
        t %= B
        return (((W << (t * K1)) | (W >> ((B - t) * K1))) & FULLW) if t else W

    def seg_list(Z):
        """Columns j whose segment top bit is set in Z (a word of segment flags)."""
        out = []
        while Z:
            low = Z & -Z
            out.append((low.bit_length() - 1) // K1)
            Z ^= low
        return out

    def fp_word(W, v0, step):
        """(a)/(b) statistics of the B columns of W (wire ids v0 + step j): fingerprints, constant columns."""
        N_ = W ^ ((W & SEG1) * mask1)                  # complement the columns whose sample 0 is 1
        if v0 is not None:
            z = HI ^ nzf(N_)
            for j in seg_list(z):
                consts.append(v0 + step * j)
        bs = N_.to_bytes(B * SB, "little")
        fb = fps_b
        for i_ in range(0, B * SB, SB):
            h = hash(bs[i_:i_ + SB])
            fb[h & 63].append(h)
    col = lambda W, j: (W >> (j * K1)) & mask1
    spec_cache = {}

    def specials(sfac):
        if sfac not in spec_cache:
            spec_cache[sfac] = {j for j in range(B) if ((sfac << j) * irot) % M1 in (0, 1, M1 - 1)}
        return spec_cache[sfac]

    def eval_xw(idx_):
        """The B sign-corrected gates xw of read word idx_ (word-parallel); returns their literal values."""
        nonlocal n_dec
        ri, si, xw, ts, s_ = xws[idx_]
        e_ = E[ri]
        ea = (e_ >> 1) ^ (((1 << d) - 1) if e_ & 1 else 0)
        colsv = columns_of_raw(b"".join(rawf(tabs[di_][si], qv[si] ^ ea) for (di_, qv) in exq), B, K1)
        Aw = int.from_bytes(b"".join(cv.to_bytes(SB, "little") for cv in colsv), "little")
        sv = cval[s_ >> 1] & mask1
        Sw = sv * SEG1                                # the sign node's value in every column
        Xn = Aw ^ Sw                                  # xw node values (stored gate XOR(answer, sign))
        v0 = mark_ctl + idx_ * B
        n_xw_eval[0] += 1
        fp_word(Aw, None, 1)
        fp_word(Xn, v0, 1)
        sp = specials(sum(1 << t for t in ts))
        ok = nzf(Xn) & nzf(Xn ^ FULLW) & nzf(Sw) & nzf(Sw ^ FULLW) & nzf(Aw) & nzf(Aw ^ FULLW)
        bad_cols = set(seg_list(HI ^ ok))
        for j in range(B):
            v = v0 + j
            if j in sp:
                pending[v] = set(names)
            elif j in bad_cols:
                mm = miss_of(col(Xn, j), col(Aw, j), sv, mask1)
                if mm:
                    pending[v] = set(mm)
                else:
                    n_dec += 1
            else:
                n_dec += 1
        return Xn ^ (FULLW if s_ & 1 else 0)

    def leaf_val(q_):
        idx_, t = leaf_src[q_]
        xv = xw_cache.pop(idx_, None)
        if xv is None:
            xv = eval_xw(idx_)
        xw_left[idx_] -= 1
        if xw_left[idx_]:
            xw_cache[idx_] = xv
        return rotseg(xv, t)
    item_cache = {}
    n_add = [0]
    peak = [0]

    def get_item(q_):
        if q_ in item_cache:
            return item_cache.pop(q_)
        if q_ < LF:
            return leaf_val(q_)
        a_, w_ = divmod(q_ - LF, 2)
        Sw, Cw = eval_adder(a_)
        item_cache[LF + 2 * a_ + 1 - w_] = Cw if w_ == 0 else Sw
        peak[0] = max(peak[0], len(item_cache))
        return Sw if w_ == 0 else Cw

    def col_decide(a_, j, x_, y_, z_):
        """Exact per-column decision (the column-by-column form of the word-parallel test) for column j of adder
        a_: {gate: names without a witness}."""
        ci = a_ * B + j
        base = mark_leaf + 5 * ci
        lx, ly, lz = csa[8 * ci:8 * ci + 3]
        nv = {lx >> 1: x_ ^ (mask if lx & 1 else 0), ly >> 1: y_ ^ (mask if ly & 1 else 0),
              lz >> 1: z_ ^ (mask if lz & 1 else 0)}
        for v in range(base, base + 5):
            nv[v] = _eval_gate(ta[v], nv[ia[v]], nv[ib[v]], mask)
        pp_ = x_ ^ y_
        S_ = pp_ ^ z_
        a1_ = x_ & y_
        a2_ = pp_ & z_
        C_ = a1_ | a2_
        nS, nC = ~S_ & mask, ~C_ & mask
        bS, bC = (j - rr) % B == 0, (j + 1 - rr) % B == 0
        out = {}
        for o_, v in enumerate(range(base, base + 5)):
            if o_ == 0:
                dS, dC = mask, C_ ^ (a1_ | (~pp_ & z_ & mask))
            elif o_ == 1:
                dS, dC = mask, 0
            elif o_ == 2:
                dS, dC = 0, C_ ^ ((~a1_ & mask) | a2_)
            elif o_ == 3:
                dS, dC = 0, C_ ^ (a1_ | (~a2_ & mask))
            else:
                dS, dC = 0, mask
            bad = 0
            if bS:
                bad |= (dS & ~dC) | (dS & dC & (nS ^ nC))
            if bC:
                bad |= dC & ~dS & mask
            o = (dS | dC) & ~bad & mask
            mm = miss_of(nv[v], nv[ia[v]], nv[ib[v]], o)
            if mm:
                out[v] = mm
        return out

    def eval_adder(a_):
        nonlocal n_dec
        Xw, Yw, Zw = get_item(3 * a_), get_item(3 * a_ + 1), get_item(3 * a_ + 2)
        n_add[0] += 1
        pp = Xw ^ Yw                                  # literal values of the five gates of every column
        Sg = pp ^ Zw
        a1 = Xw & Yw
        a2 = pp & Zw
        Cp = a1 | a2                                  # carry of column j (enters column j + 1)
        base = mark_leaf + 5 * a_ * B
        for k, Wk in enumerate((pp, Sg, a1, a2, Cp)):
            fp_word(Wk, base + k, 5)
        # Lemma O local criterion, all columns at once (dS, dC: samples where complementing the gate changes S_j,
        # C_{j+1}; columns rot and rot - 1 exclude the samples where the residue change is +-2^rot)
        SC = Sg ^ Cp
        kinds = ((pp, Xw, Yw, FULLW, Cp ^ (a1 | (~pp & Zw & FULLW))), (Sg, pp, Zw, FULLW, 0),
                 (a1, Xw, Yw, 0, Cp ^ ((~a1 & FULLW) | a2)), (a2, pp, Zw, 0, Cp ^ (a1 | (~a2 & FULLW))),
                 (Cp, a1, a2, 0, FULLW))
        bad_cols = set()
        for (g_, u_, w_, dS, dC) in kinds:
            bad = (((dS & ~dC) | (dS & dC & SC)) & seg_rr) | (dC & ~dS & seg_rr1)
            o = (dS | dC) & ~bad & FULLW
            ok = HI
            for cnd in (g_, g_ ^ u_, g_ ^ w_):        # replacements 0/1, a/~a, b/~b (complement-closed set)
                ok &= nzf(cnd & o) & nzf(~cnd & o)
            if ok != HI:
                bad_cols.update(seg_list(HI ^ ok))
        npend = 0
        for j in bad_cols:
            for v, mm in col_decide(a_, j, col(Xw, j), col(Yw, j), col(Zw, j)).items():
                pending[v] = set(mm)
                npend += 1
        n_dec += 5 * B - npend
        return Sg, rotseg(Cp, 1)
    import sys as _sys
    _lim = _sys.getrecursionlimit()
    _sys.setrecursionlimit(max(_lim, 20000))
    Pw, Qw = eval_adder(NA - 1)
    _sys.setrecursionlimit(_lim)
    assert n_add[0] == NA and not item_cache and not xw_cache and n_xw_eval[0] == NX, "every adder evaluated once"
    # final stage, on all K samples: P, Q on samples K1.. from the integer model final_csa_bits (checked against the
    # exact queue model in phase 2)
    mask = mask_full
    Pext = [0] * B
    Qext = [0] * B
    miss = [ex[kk] for kk in range(K1, K) if ex[kk] not in scache]
    for x_, pq in zip(miss, final_csa_batch(scheme, B, tabs, miss)):
        scache[x_] = pq
    for kk in range(K1, K):
        P_, Q_ = scache[ex[kk]]
        for j in range(B):
            Pext[j] |= ((P_ >> j) & 1) << kk
            Qext[j] |= ((Q_ >> j) & 1) << kk
    Pw = [(Pw >> (i_ * K1)) & mask1 for i_ in range(B)]
    Qw = [(Qw >> (i_ * K1)) & mask1 for i_ in range(B)]
    fval = {}
    for j in range(B):
        lp, lq = cl["P"][j], cl["Q"][j]
        fval[lp >> 1] = (Pw[(j + rr) % B] | Pext[j]) ^ (mask if lp & 1 else 0)
        fval[lq >> 1] = (Qw[(j + rr) % B] | Qext[j]) ^ (mask if lq & 1 else 0)
    fin_fp = []                                       # final-stage wires: (K1 fingerprint, full vector)
    for v in range(mark_csa, mark):
        x_, y_, t_ = fval[ia[v]], fval[ib[v]], ta[v]
        rv = _eval_gate(t_, x_, y_, mask)
        fval[v] = rv
        if cnt[v]:
            if rv == 0 or rv == mask:
                consts.append(v)
            fin_fp.append((hash(norm(rv & mask1).to_bytes(SB, "little")), rv ^ mask if rv & 1 else rv))
            pending[v] = set(names)
    _ck("phase1")
    Svv = [fval[l >> 1] ^ (mask if l & 1 else 0) for l in cl["Sv"]]
    q2v = [cval[l >> 1] ^ (mask if l & 1 else 0) for l in cl["q2"]]
    PQv = [fval[l >> 1] ^ (mask if l & 1 else 0) for l in cl["P"] + cl["Q"]]
    for kk, (di, rho, coins) in enumerate(ex):
        got = sum(((Svv[j] >> kk) & 1) << j for j in range(B - 1))
        assert got == xrec[kk], ("client output", kk)
        for j in range(d):
            assert ((q2v[j] >> kk) & 1) == ((qs[kk][1] >> j) & 1)
    # (b) fingerprints
    import bisect
    n_wires = sum(len(b_) for b_ in fps_b) + len(fin_fp)
    dup = len(fin_fp) - len(set(x_[1] for x_ in fin_fp))
    fin_by = {}
    for h_, _ in fin_fp:
        fin_by.setdefault(h_ & 63, []).append(h_)
    dup_fin_other = 0
    for bi_ in range(64):
        sf = sorted(fps_b[bi_])
        fps_b[bi_] = None
        dup += sum(1 for i_ in range(1, len(sf)) if sf[i_] == sf[i_ - 1])
        for h_ in fin_by.get(bi_, ()):
            k_ = bisect.bisect_left(sf, h_)
            if k_ < len(sf) and sf[k_] == h_:
                dup_fin_other += 1
        del sf
    dup += dup_fin_other
    _ck("fingerprints")
    # final stage: exact propagation on all samples
    watch_sv = [l >> 1 for l in cl["Sv"]]
    finset = set(range(mark_csa, mark))
    n_fin = 0
    for v in [v for v in pending if v >= mark_csa]:
        n_fin += 1
        new = flip_propagate(c, fval, mask, v, fo_fin, finset, watch_sv)
        o = 0
        for nid in watch_sv:
            if nid in new:
                o |= new[nid] ^ fval[nid]
        mm = [nm for nm in miss_of(fval[v], fval[ia[v]], fval[ib[v]], o) if nm in pending[v]]
        if mm:
            pending[v] = set(mm)
        else:
            del pending[v]
    del fval
    # control region: exact inside the region (q2 watched), then the residue change of the toggled sign literals
    q2n = {l >> 1 for l in cl["q2"]}
    ctlset = set(range(ctl_lo, mark_ctl))
    watch_ctl = list(sign_nodes) + list(q2n)

    def xw_res(idx_, kk):
        ri, si, xw, ts, s_ = xws[idx_]
        w_ = word_of(si, ri, kk)
        sb = ((cval[s_ >> 1] >> kk) & 1) ^ (s_ & 1)
        return (M1 - w_) % M1 if sb else w_ % M1
    gks = [sum(1 << t for t in xws[idx_][3]) for idx_ in range(NX)]
    n_lazy = 0
    fails = []
    for v in range(ctl_lo, mark_ctl):
        if not cnt[v]:
            continue
        new = flip_propagate(c, cval, mask, v, fo_ctl, ctlset, watch_ctl)
        q2obs = 0
        for nid in q2n:
            if nid in new:
                q2obs |= new[nid] ^ cval[nid]
        toggles = {nid: new[nid] ^ cval[nid] for nid in sign_nodes if nid in new}
        if v in sign_nodes:
            toggles[v] = mask
        memo_ok = {}

        def ok_at(kk):
            if kk not in memo_ok:
                dl = 0
                for nid, tm in toggles.items():
                    if (tm >> kk) & 1:
                        for idx_ in sign_nodes[nid]:
                            dl = (dl - 2 * gks[idx_] * xw_res(idx_, kk)) % M1
                memo_ok[kk] = (dl * irot) % M1 not in (0, 1, M1 - 1)
            return memo_ok[kk]
        vg, va, vb = cval[v], cval[ia[v]], cval[ib[v]]
        for nm, vr in zip(names, (0, mask, va, va ^ mask, vb, vb ^ mask)):
            cand = (vg ^ vr) & mask
            if cand & q2obs:
                continue
            n_lazy += 1
            found = False
            kk = 0
            while cand and not found:
                if cand & 1 and ok_at(kk):
                    found = True
                cand >>= 1
                kk += 1
            if not found:
                fails.append((v, nm))
        if v in pending:
            del pending[v]
    _ck("control")
    # ------------------------------------------------------------------ phase 2: exact propagation in the queue model
    n_pend1 = len(pending)
    order = list(range(K - len(extra)))
    random.Random(11).shuffle(order)
    if K2 is not None:
        order = order[:max(0, K2 - len(extra))]
    subs = list(range(K - len(extra), K)) + order                     # rare executions first
    rot = lambda w_, t: ((w_ << t) | (w_ >> (B - t))) & M1 if t % B else w_
    H1 = (1 << (B - 1)) - 1

    def decode(P0, Q0):
        P_ = rot(P0, (B - rr) % B)
        Q_ = rot(Q0, (B - rr) % B)
        tt = (P_ + Q_) & M1
        d1 = tt & 1
        if not tight:
            d1 |= (P_ >> (B - 1)) & (Q_ >> (B - 1))
        return ((tt >> 1) + d1) & H1
    n_exact = 0
    n_memo = 0
    n_used = 0
    pend_by = {}
    for v in pending:
        pend_by.setdefault(v, None)
    todo = sorted(pending)
    # the integer model of the queue, computed for chunks of 64 samples at once (final_csa_batch, all items), then
    # unpacked per sample; its signs are the integer-model signs, matched below against the circuit's P, Q
    CH = 32
    chunk_i = -1
    bss = None
    for pos_, kk in enumerate(subs):
        if not todo:
            break
        if pos_ // CH != chunk_i:
            chunk_i = pos_ // CH
            chunk = subs[chunk_i * CH:(chunk_i + 1) * CH]
            bss = None
            bss, nb_ = final_csa_batch(scheme, B, tabs, [ex[k_] for k_ in chunk], all_items=True)
            assert len(bss) == NI
            for i_ in range(NI):                      # packed items -> bytes, in place
                bss[i_] = bss[i_].to_bytes(len(chunk) * nb_, "little")
        o_ = (pos_ % CH) * nb_
        n_used += 1
        memo = {}
        if len(todo) > 2000:
            W_ = [int.from_bytes(b_[o_:o_ + nb_], "little") for b_ in bss]
        else:
            W_ = _LazyItems(bss, o_, nb_)
        P0, Q0 = W_[NI - 2], W_[NI - 1]
        for j in range(B):
            jj = (j + rr) % B
            assert ((PQv[j] >> kk) & 1) == ((P0 >> jj) & 1) and ((PQv[B + j] >> kk) & 1) == ((Q0 >> jj) & 1), "model"
        x0 = decode(P0, Q0)
        assert x0 == xrec[kk]
        sbit = {}
        nxt = []
        for v in todo:
            need = pending[v]
            if v >= mark_csa:                         # final stage: decided on all samples above
                nxt.append(v)
                continue
            # local values of v and its inputs on sample kk, and the initial changed queue items
            if v < mark_leaf:
                idx_, j = divmod(v - mark_ctl, B)
                ri, si, xw, ts, s_ = xws[idx_]
                ab = (word_of(si, ri, kk) >> j) & 1
                sg = (cval[s_ >> 1] >> kk) & 1
                vv = ab ^ sg if ta[v] == 6 else None
                assert ta[v] == 6
                va_ = ab if ia[v] < ctl_lo else sg
                vb_ = sg if ia[v] < ctl_lo else ab
                ch = {q_: W_[q_] ^ (1 << ((j + t) % B)) for (q_, t) in leaves_of[idx_]}
            else:
                ci, o_ = divmod(v - mark_leaf, 5)
                a_, j = divmod(ci, B)
                X, Y, Z = W_[3 * a_], W_[3 * a_ + 1], W_[3 * a_ + 2]
                lx, ly, lz = csa[8 * ci:8 * ci + 3]
                xb, yb, zb = (X >> j) & 1, (Y >> j) & 1, (Z >> j) & 1
                ppb = xb ^ yb
                a1b, a2b = xb & yb, ppb & zb
                Sb, Cb = ppb ^ zb, a1b | a2b
                litv = {}
                for l_, bv in ((lx, xb), (ly, yb), (lz, zb)):
                    litv[l_ >> 1] = bv ^ (l_ & 1)
                for off, bv in enumerate((ppb, Sb, a1b, a2b, Cb)):
                    l_ = csa[8 * ci + 3 + off]
                    litv[l_ >> 1] = bv ^ (l_ & 1)
                vv = litv[v]
                va_, vb_ = litv[ia[v]], litv[ib[v]]
                if o_ == 0:
                    S2, C2 = ppb ^ 1 ^ zb, a1b | ((ppb ^ 1) & zb)
                elif o_ == 1:
                    S2, C2 = Sb ^ 1, Cb
                elif o_ == 2:
                    S2, C2 = Sb, (a1b ^ 1) | a2b
                elif o_ == 3:
                    S2, C2 = Sb, a1b | (a2b ^ 1)
                else:
                    S2, C2 = Sb, Cb ^ 1
                ch = {}
                if S2 != Sb:
                    ch[LF + 2 * a_] = W_[LF + 2 * a_] ^ (1 << j)
                if C2 != Cb:
                    ch[LF + 2 * a_ + 1] = W_[LF + 2 * a_ + 1] ^ (1 << ((j + 1) % B))
            rvals = {"0": 0, "1": 1, "a": va_, "~a": va_ ^ 1, "b": vb_, "~b": vb_ ^ 1}
            useful = [nm for nm in need if rvals[nm] != vv]
            if not useful:
                nxt.append(v)
                continue
            mkey = tuple(sorted(ch.items()))
            if mkey in memo:
                n_memo += 1
                if memo[mkey]:
                    for nm in useful:
                        need.discard(nm)
                if need:
                    nxt.append(v)
                continue
            n_exact += 1
            heap = sorted(set(q_ // 3 for q_ in ch if q_ < 3 * NA))
            heapq.heapify(heap)
            seen = set(heap)
            while heap:
                a_ = heapq.heappop(heap)
                X = ch.get(3 * a_, W_[3 * a_]); Y = ch.get(3 * a_ + 1, W_[3 * a_ + 1]); Z = ch.get(3 * a_ + 2, W_[3 * a_ + 2])
                S3 = X ^ Y ^ Z
                C3 = rot((X & Y) | (X & Z) | (Y & Z), 1)
                for q_, w3 in ((LF + 2 * a_, S3), (LF + 2 * a_ + 1, C3)):
                    if w3 != W_[q_]:
                        ch[q_] = w3
                        if q_ < 3 * NA and q_ // 3 not in seen:
                            seen.add(q_ // 3)
                            heapq.heappush(heap, q_ // 3)
                    elif q_ in ch:
                        del ch[q_]
            memo[mkey] = decode(ch.get(NI - 2, P0), ch.get(NI - 1, Q0)) != x0
            if memo[mkey]:
                for nm in useful:
                    need.discard(nm)
            if need:
                nxt.append(v)
        todo = nxt
        if _TRACE is not None:
            _TRACE.append((len(todo), n_exact, round(time.time() - t0, 2), [(v, sorted(pending[v])) for v in todo[:3]] if len(todo) < 4 else None))
        del W_
    for v in todo:
        if not pending[v]:
            continue
    bad = fails + [(v, nm) for v in todo for nm in sorted(pending[v])]
    _ck("phase2")
    ok_count = n_gates == gq + gcore - M_ref(B - 1, 1)
    return {"mode": "certify_client", "m": m, "r": r, "g": list(g), "B": B, "tight_final_stage": tight,
            "samples": K, "databases": n_dbs, "rare_executions": len(extra), "certified_gates": n_gates, "GQ": gq,
            "G_core": gcore, "pos_mux_reference_gates": M_ref(B - 1, 1), "certified_equals_core_minus_pos_mux": ok_count,
            "wires": n_wires, "constant_gates": len(consts), "equal_fingerprints": dup, "decided_in_phase1": n_dec,
            "final_stage_exact": n_fin, "lazy_residue_checks": n_lazy, "pending_after_phase1": n_pend1,
            "phase2_samples": len(subs), "live_items_peak": peak[0], "exact_propagations": n_exact, "memo_hits": n_memo, "phase2_samples_used": n_used, "own_input_odc_removable": len(bad),
            "removable_sample": bad[:12], "passed": not consts and not dup and not bad and ok_count,
            "profile": prof, "seconds": round(time.time() - t0, 1)}


# Rare executions (database seed, rho, coins): the database is random.Random(seed)'s first N draws of randrange(2^(B-1)).
# Found offline by a deterministic search over seeds 100.. with the integer model final_csa_bits (rare_condition holds:
# bits j = (B - 1 + rot) mod B of the last adder's inputs are (0, 1, 0) or (1, 0, 1) and P_0 = 0, frequency ~1.4e-4);
# they make the carry generate of that column observable.  certify_client2 reports whether each satisfies it.
class _LazyItems:
    """Queue items of one sample, unpacked on first access from the packed chunk model."""
    __slots__ = ("bss", "o", "nb", "c")

    def __init__(self, bss, o, nb):
        self.bss, self.o, self.nb, self.c = bss, o, nb, {}

    def __getitem__(self, q):
        c = self.c
        if q not in c:
            c[q] = int.from_bytes(self.bss[q][self.o:self.o + self.nb], "little")
        return c[q]


_TRACE = None
RARE_EXECS = {((15, 3, (-3, -3, 1, 1)), 32): ((100, 4639, 12231), (100, 13868, 14051), (104, 10128, 10476),
                                              (105, 13120, 11651), (110, 5379, 12446), (110, 13799, 19)),
              ((11, 2, (-2, 1, 1)), 32): ((100, 358, 946), (100, 422, 326), (101, 608, 587), (101, 889, 632)),
              ((15, 3, (-3, -3, 1, 1)), 256): ((107, 1163, 8567), (107, 8444, 732), (109, 1223, 12400),
                                                (109, 5174, 8962), (100, 9689, 5312), (104, 5028, 4124)),
              ((19, 4, (11, -4, -4, 1, 1)), 64): ((100, 193737, 122744), (100, 78610, 110812), (100, 237178, 162348),
                                                  (101, 255341, 10950), (101, 109533, 114753), (101, 9447, 165550)),
              ((19, 4, (11, -4, -4, 1, 1)), 128): ((100, 83377, 14220), (100, 146346, 89774), (101, 189362, 92050),
                                                   (101, 111556, 252831), (101, 225648, 97167), (101, 197939, 49240)),
              ((19, 4, (11, -4, -4, 1, 1)), 32): ((113, 163716, 152808), (113, 102887, 70622), (116, 14726, 135759),
                                                  (116, 252656, 211283), (129, 116049, 105819), (129, 174362, 93924))}


def rare_condition_tabs(scheme, B, T1, T2, rho, coins):
    (X, Y, Z), P, Q = final_csa_bits(scheme, B, T1, T2, rho, coins)
    j = (B - 1 + rot_amount(scheme)) % B
    return ((X >> j) & 1, (Y >> j) & 1, (Z >> j) & 1, P & 1) in ((0, 1, 0, 0), (1, 0, 1, 0))


def rare_condition(scheme, B, sd, rho, coins):
    m = scheme[0]
    d = m - 1
    N = 1 << d
    H = 1 << (B - 1)
    r2 = random.Random(sd)
    x = [r2.randrange(H) for _ in range(N)]
    return rare_condition_tabs(scheme, B, wht_fast(x, B, 1, d), wht_fast(x, B, 2, d), rho, coins)



# ============================================================================================ entrypoint
def _pt_json(pid, p):
    s1, s2 = p["servers"]
    f = ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")
    return {"id": pid, "n0": str(p["n0"]), "s1": [str(s1[k]) for k in f], "s2": [str(s2[k]) for k in f],
            "gq": str(p["GQ"]), "gr": str(p["GR"]),
            "kc": "p" if p["kc"] == "perfect" else str(p["kc"]),
            "kp": "p" if p["kp"] == "perfect" else str(p["kp"])}


def lane_local_certificates(B=128, m=19):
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
        rep = small_case_test()
        print(json.dumps({"mode": "small_case_test", "passed": True, "report": rep}))
    elif mode == "size":
        k = int(req.get("k", 15))
        out = [_pt_json(pid, p) for pid, p in all_native_points()]
        loc = lane_local_certificates()
        ls = [lane_sig(19, 128, j) for j in (1, 2)]
        print(json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out,
                          "direct_sums": nominated_direct_sums(k), "lane_local": loc, "lane_sig": ls,
                          "passed": loc["passed"] and all(x_["passed"] for x_ in ls)}))
    elif mode == "certify_client":
        print(json.dumps(certify_client(SCHEME_QP19, 128, per_len=1)))
    elif mode == "lane_local":
        print(json.dumps(lane_local_certificates()))
    elif mode == "lane_sig":
        print(json.dumps([lane_sig(m_, B_, j) for (m_, B_) in ((19, 128), (19, 64), (15, 256), (19, 32)) for j in (1, 2)]))
    elif mode == "rare_check":
        print(json.dumps({"mode": "rare_check", "rare_condition": [rare_condition(SCHEME_QP19, 128, *x_)
                                                                  for x_ in RARE_EXECS[(SCHEME_QP19, 128)]]}))
    else:
        raise ValueError(f"unknown mode: {mode}")




if __name__ == "__main__":
    _yukon_entrypoint()
