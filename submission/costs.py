"""Cost script for 2D-Factored Block-Simplex Degree-3 Two-Server PIR over F2 (rules.md revision 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§0, §5) for
every integer B >= 8 and k >= 4 (L = 2^k, k1 = k // 2 >= 2, k2 = k - k1 >= 2, L1 = 2^k1, L2 = 2^k2, m = B * L,
n0 = C(B, 3) * L^3). Replaces flat per-block enabled decoders (2L - 2 gates) with 2D-factored enabled decoders
(L + 2*L1 + 2*L2 - 6 gates per block), breaking the 1-million-gate barrier on client work L at n = 10^15.

Parameters: integer B >= 8, integer k >= 4, L = 2^k, L1 = 2^(k//2), L2 = 2^(k - k//2), m = B * L, w = 32768.
    n0 = C(B, 3) * L^3
    per server (both identical):
      S  = n0
      R  = B_read = ceil(n0 / w)
      U  = n0
      GA = C(B, 3) * (4 L^3 + 4 L^2 - 3 L) + m * (C(B - 1, 2) - 1)
      GP = 0
      Cq = m
      Ca = m
    client:
      GQ = U3(B) + 3 k + (4 B - 12) k + B (L + 2 L1 + 2 L2 - 6) + m
      GR = 3 m - 1
    errors: perfect correctness, perfect privacy.
"""
from itertools import combinations
from math import comb

W = 32768
ZERO, ONE = -1, -2
IV_CAP = 8
BLOCK_CAP = 4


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

    def size(self, outputs):
        seen, stack = set(), [o for o in outputs if o >= 0]
        while stack:
            v = stack.pop()
            if v in seen or v < 0:
                continue
            seen.add(v)
            node = self.nodes[v]
            if node[0] == "g":
                stack.extend((node[2], node[3]))
            elif node[0] == "not":
                stack.append(node[1])
        return sum(1 for v in seen if self.nodes[v][0] in ("g", "not"))

    def evaluate(self, values, outputs):
        val = {ZERO: 0, ONE: 1}
        for w, v in zip(self.inputs, values):
            val[w] = v & 1
        for idx, node in enumerate(self.nodes):
            if node[0] == "g":
                val[idx] = (node[1] >> (2 * val[node[2]] + val[node[3]])) & 1
            elif node[0] == "not":
                val[idx] = 1 - val[node[1]]
        return [val[o] for o in outputs]


def _max_masked_on_interval(a, b, clear_mask):
    if clear_mask == 0:
        return b
    best = max(a & ~clear_mask, b & ~clear_mask)
    m_bits = max(a, b).bit_length()
    for i in range(m_bits - 1, -1, -1):
        if (b >> i) & 1:
            cand = ((b >> (i + 1)) << (i + 1)) | ((1 << i) - 1)
            if cand >= a:
                v = cand & ~clear_mask
                if v > best:
                    best = v
    return best


def _check_multistep_r4b(p, t, j, const, cap_t):
    low = const & ((1 << j) - 1)
    if low == 0:
        return False
    s_min = (const & ~((1 << j) - 1)) + (1 << j)
    if s_min + (1 << j) < cap_t:
        return False
    lo = s_min - const
    hi = min(cap_t - 1, s_min + low - 1) - const
    if hi >= (1 << j):
        return False
    pp, tt = p - 1, t - 1
    while tt >= 1 and pp >= 0:
        c_next = comb(pp, tt)
        if lo < c_next or hi >= (1 << j):
            return False
        if tt == 1:
            return True
        rc_next = comb(pp, tt - 1)
        rw_next = max(1, (rc_next - 1).bit_length()) if rc_next > 1 else 0
        if rw_next <= j:
            return True
        lo -= c_next
        hi -= c_next
        pp -= 1
        tt -= 1
    return False


def build_unrank3(c, s_wires, B, _trace_out=None, _branch_counts=None):
    """Uniform structural circuit for colex-unranking a 3-subset {b1 < b2 < b3} of [B] (B >= 8, so B - 3 >= 5 > 4
    and Rule 5b never fires). Returns signed literals u_lits[0..B-1] (= [p in {b1, b2, b3}]), h2[1..B-2] (= [b2 == p]),
    h3[2..B-1] (= [b3 == p]), and the signed-literal gate helper lgate."""
    assert B >= 8
    ZERO_L, ONE_L = (ZERO, 0), (ZERO, 1)

    def _hit(name):
        if _branch_counts is not None:
            _branch_counts[name] = _branch_counts.get(name, 0) + 1

    def merge_iv_c(iv):
        if not iv:
            return []
        iv = sorted(iv)
        out = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= out[-1][1] + 1:
                if b > out[-1][1]:
                    out[-1][1] = b
            else:
                out.append([a, b])
        res = [(a, b) for a, b in out]
        if len(res) > IV_CAP:
            _hit("iv_hull_collapse")
            return [(res[0][0], res[-1][1])]
        return res

    def mod_iv_c(iv, mod):
        out = []
        for a, b in iv:
            if b - a + 1 >= mod:
                return [(0, mod - 1)]
            ra, rb = a % mod, b % mod
            if ra <= rb:
                out.append((ra, rb))
            else:
                out.append((ra, mod - 1))
                out.append((0, rb))
        return merge_iv_c(out)

    def split_blocks_c(iv, width, fn):
        out = []
        step = 1 << width
        for a, b in iv:
            k, ke = a >> width, b >> width
            if ke - k > BLOCK_CAP:
                _hit("block_hull_collapse")
                out.append((k << width, ((ke + 1) << width) - 1))
                continue
            while k <= ke:
                off = k << width
                out.extend(fn(off, max(a - off, 0), min(b - off, step - 1)))
                k += 1
        return merge_iv_c(out)

    def lgate(table, a, b, allow_neg_out=True):
        wa, na = a
        wb, nb = b
        if na:
            table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if nb:
            table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if wa == ZERO and wb == ZERO:
            return ONE_L if (table & 1) else ZERO_L
        if wa == ZERO:
            g0, g1 = table & 1, (table >> 1) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wb, 0) if (g0, g1) == (0, 1) else (wb, 1))
        if wb == ZERO:
            g0, g1 = table & 1, (table >> 2) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa == wb:
            g0, g1 = table & 1, (table >> 3) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa > wb:
            wa, wb = wb, wa
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table == 0:
            return ZERO_L
        if table == 15:
            return ONE_L
        if table == 0b1100:
            return (wa, 0)
        if table == 0b0011:
            return (wa, 1)
        if table == 0b1010:
            return (wb, 0)
        if table == 0b0101:
            return (wb, 1)
        if allow_neg_out and (table & 1):
            return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)

    T = {3: ONE_L}
    bus_iv = {3: [(0, comb(B, 3) - 1)]}
    pending_shifts = {3: frozenset()}
    s = [(w, 0) for w in s_wires]
    u_lits, h2, h3 = [ZERO_L] * B, {}, {}

    for p in range(B - 1, -1, -1):
        max_cap = max(comb(p + 1, t) for t in T)
        w_s = max(1, (max_cap - 1).bit_length()) if max_cap > 1 else 0
        s = s[:w_s]
        bus_iv = (
            {t: mod_iv_c(iv, 1 << w_s) for t, iv in bus_iv.items() if t == 0 or t in T}
            if w_s > 0
            else {t: [(0, 0)] for t in bus_iv if t == 0 or t in T}
        )
        if _trace_out is not None:
            _trace_out.append((p, dict(T), list(s), {k: list(v) for k, v in bus_iv.items()},
                               dict(pending_shifts), w_s))

        incs, new_s_terms = {}, []
        for t, Tt in T.items():
            if Tt == ZERO_L:
                continue
            const = comb(p, t)
            if const == 0:
                _hit("const_zero")
                incs[t] = Tt
                continue
            cap_t = comb(p + 1, t)
            if const >= cap_t:
                continue
            w_t = min(len(s), max(1, (cap_t - 1).bit_length()))
            rem_cap = comb(p, t - 1)
            rem_w = max(1, (rem_cap - 1).bit_length()) if rem_cap > 1 else 0
            neg = (1 << (w_t + 1)) - const
            has_pend_t = bool(pending_shifts.get(t))
            carry, carries, skipped_mask = ZERO_L, [], 0
            for j in range(w_t):
                kb = (neg >> j) & 1
                carries.append((carry, kb))
                if not has_pend_t and kb == 1 and ((const >> j) & 1) == 0 and j >= rem_w:
                    hi_prefix = const & ~((1 << (j + 1)) - 1)
                    if (hi_prefix | (1 << j)) >= cap_t:
                        skipped_mask |= 1 << j
                        _hit("rule3_cap_prefix_skip")
                        continue
                _hit("carry_kb1" if kb else "carry_kb0")
                carry = lgate(0b1110, s[j], carry) if kb else lgate(0b1000, s[j], carry)

            can_omit = True
            mod_wt = 1 << w_t
            for t2, iv_raw in bus_iv.items():
                if t2 == t:
                    continue
                iv2 = mod_iv_c(iv_raw, mod_wt)
                if max((_max_masked_on_interval(a, b_v, skipped_mask) for a, b_v in iv2), default=-1) < const:
                    continue
                if t == 1 and t2 > 0:
                    const2 = comb(p, t2)
                    if const2 == 0 or (const2 <= const and min(len(s), max(1, (comb(p + 1, t2) - 1).bit_length())) >= w_t):
                        _hit("rule5_t1_dom")
                        continue
                can_omit = False
                break
            _hit("rule5_unguarded" if can_omit else "rule5_guarded")
            inc = carry if can_omit else lgate(0b1000, Tt, carry)
            incs[t] = inc
            if t == 1:
                _hit("rule1_skip_t1")
            else:
                _hit("rule2_trim_rem_w")
                new_s_terms.append((t, const, cap_t, inc, carries, w_t, rem_w))
        if not incs:
            continue
        if 2 in incs:
            h2[p] = incs[2]
        if 3 in incs:
            h3[p] = incs[3]
        inc_any = ZERO_L
        for inc in incs.values():
            inc_any = lgate(0b1110, inc_any, inc)
        u_lits[p] = inc_any

        r4_fold = set()
        for t, const, cap_t, inc, carries, w_t, rem_w in new_s_terms:
            pend_cur = pending_shifts.get(t, frozenset())
            for j in range(min(w_t, rem_w)):
                if any(not ((j1 >= rem_w and j < j1) or (j1 == j and carries[j][1] == 1)) for j1 in pend_cur):
                    _hit("rule4b_pend_skip")
                    continue
                if carries[j][0] != ZERO_L and _check_multistep_r4b(p, t, j, const, cap_t):
                    r4_fold.add((t, j))
                    rc1 = comb(p - 1, t - 2)
                    rw1 = max(1, (rc1 - 1).bit_length()) if rc1 > 1 else 0
                    _hit(f"rule4b_{'1step' if (t - 1 == 1 or rw1 <= j) else 'multistep'}_kb{carries[j][1]}")

        newT, new_bus_iv, new_pend = {}, {}, {}
        if 0 in bus_iv or 1 in incs:
            iv0 = list(bus_iv.get(0, []))
            if 1 in incs and 1 in bus_iv:
                w_1 = max(1, (comb(p + 1, 1) - 1).bit_length()) if comb(p + 1, 1) > 1 else 0
                iv0.extend(split_blocks_c(
                    bus_iv[1], w_1,
                    lambda off, lo, hi, pv=p: [(off + pv, off + pv)] if lo <= pv <= hi else [],
                ))
            if iv0:
                new_bus_iv[0] = merge_iv_c(iv0)
                new_pend[0] = frozenset()

        for t in (set(T) | {t - 1 for t in incs}) - {0}:
            stay = T.get(t, ZERO_L)
            inc_above = incs.get(t + 1, ZERO_L)
            if t in incs:
                stay = lgate(0b0100, stay, incs[t])
            newT[t] = lgate(0b1110, stay, inc_above)
            if newT[t] != ZERO_L:
                iv_list, pend_t = [], set()
                if t in bus_iv and comb(p, t) > 0:
                    const_s, cap_s = comb(p, t), comb(p + 1, t)
                    w_s_t = max(1, (cap_s - 1).bit_length()) if cap_s > 1 else 0
                    iv_list.extend(split_blocks_c(
                        bus_iv[t], w_s_t,
                        lambda off, lo, hi, cs=const_s: [(off + lo, off + min(hi, cs - 1))] if lo <= cs - 1 else [],
                    ))
                if (t + 1) in bus_iv and (t + 1) in incs:
                    const_ab, cap_ab, rem_ab = comb(p, t + 1), comb(p + 1, t + 1), comb(p, t)
                    rem_w_ab = max(1, (rem_ab - 1).bit_length()) if rem_ab > 1 else 0
                    w_ab = max(1, (cap_ab - 1).bit_length()) if cap_ab > 1 else 0
                    shifts_in = {j for tt, j in r4_fold if tt == t + 1 and j < rem_w_ab}
                    shifts_in |= {j for j in pending_shifts.get(t + 1, ()) if j < rem_w_ab}
                    pend_t |= shifts_in
                    hi_cap = ((1 << w_ab) - 1) if pending_shifts.get(t + 1) else (cap_ab - 1)
                    step_r = 1 << rem_w_ab

                    def _shift_blk(off_r, rlo, rhi, cab=const_ab, sr=step_r, sh=shifts_in):
                        ylo, yhi = (rlo - cab) & (sr - 1), (rhi - cab) & (sr - 1)
                        if (rhi - rlo) >= sr or ylo > yhi:
                            return [(off_r, off_r + sr - 1)]
                        res_r = [(off_r + ylo, off_r + yhi)]
                        for sj in sh:
                            res_r.append((off_r + min(sr - 1, ylo + (1 << sj)),
                                          off_r + min(sr - 1, yhi + (1 << sj))))
                        return res_r

                    def _sub_top(off, lo, hi, cab=const_ab, hcap=hi_cap, rw=rem_w_ab, sfn=_shift_blk):
                        slo, shi = max(lo, cab), min(hi, hcap)
                        if slo > shi:
                            return []
                        return [(off + a_r, off + b_r) for a_r, b_r in split_blocks_c([(slo, shi)], rw, sfn)]

                    iv_list.extend(split_blocks_c(bus_iv[t + 1], w_ab, _sub_top))
                new_bus_iv[t] = merge_iv_c(iv_list)
                new_pend[t] = frozenset(pend_t)

        T = {t: v for t, v in newT.items() if v != ZERO_L}
        bus_iv, pending_shifts = new_bus_iv, new_pend
        if not T or p == 0:
            continue
        next_cap = max(comb(p, t) for t in T)
        next_w = max(1, (next_cap - 1).bit_length()) if next_cap > 1 else 0
        s = s[:next_w]
        for t, const, cap_t, inc, carries, w_t, rem_w in new_s_terms:
            ns = list(s)
            for j in range(min(next_w, w_t, rem_w)):
                cy, kb = carries[j]
                if (t, j) in r4_fold:
                    if kb == 0:
                        ns[j] = lgate(0b0110, ns[j], inc)
                    continue
                _hit("rule4_normal_kb1" if kb else "rule4_normal_kb0")
                delta = lgate(0b0100, inc, cy) if kb else lgate(0b1000, inc, cy)
                ns[j] = lgate(0b0110, ns[j], delta)
            s = ns

    return u_lits, h2, h3, lgate


def U3(B):
    """Exact procedure-defined gate count of build_unrank3(B) outputting signed literals (u, h2, h3)."""
    c = Circuit()
    sw = [c.input() for _ in range((comb(B, 3) - 1).bit_length())]
    u_lits, h2, h3, _ = build_unrank3(c, sw, B)
    roots = [w for w, _ in u_lits + list(h2.values()) + list(h3.values()) if w >= 0]
    return c.size(roots)


def build_full_dec_lits(lgate, bits):
    d = len(bits)
    assert d >= 2
    b0, b1 = bits[0], bits[1]
    cur = [
        lgate(0b0001, b1, b0),
        lgate(0b0010, b1, b0),
        lgate(0b0100, b1, b0),
        lgate(0b1000, b1, b0),
    ]
    for lv in range(2, d):
        bl = bits[lv]
        cur = [lgate(0b0100, w, bl) for w in cur] + [lgate(0b1000, w, bl) for w in cur]
    return cur


def build_enabled_dec_lits(lgate, en, bits):
    cur = [en]
    for b in bits:
        cur = [lgate(0b0100, w, b) for w in cur] + [lgate(0b1000, w, b) for w in cur]
    return cur


def build_bs_query(B, k, k1=None):
    """2D-factored enabled-decoder Query circuit for Block-Simplex (B >= 8, k >= 3; default k1 = k // 2 for k >= 4)."""
    if k1 is None:
        k1 = 2 if k == 3 else k // 2
    k2 = k - k1
    assert B >= 8 and k1 >= 2 and k2 >= 1
    L = 1 << k
    m = B * L
    c = Circuit()
    bw = (comb(B, 3) - 1).bit_length()
    x1 = [c.input() for _ in range(k)]
    x2 = [c.input() for _ in range(k)]
    x3 = [c.input() for _ in range(k)]
    sw = [c.input() for _ in range(bw)]
    zw = [c.input() for _ in range(m)]
    u_lits, h2, h3, lgate = build_unrank3(c, sw, B)
    x1l = [(w, 0) for w in x1]
    x2l = [(w, 0) for w in x2]
    x3l = [(w, 0) for w in x3]
    d12 = [lgate(0b0110, x1l[j], x2l[j]) for j in range(k)]
    d13 = [lgate(0b0110, x1l[j], x3l[j]) for j in range(k)]
    d23 = [lgate(0b0110, x2l[j], x3l[j]) for j in range(k)]

    v_lits = []
    for t in range(B):
        en = u_lits[t]
        if t == 0:
            yt = x1l
        elif t == 1:
            yt = [lgate(0b0110, x1l[j], lgate(0b1000, h2[1], d12[j])) for j in range(k)]
        elif t == B - 2:
            yt = [lgate(0b0110, x2l[j], lgate(0b1000, h3[B - 2], d23[j])) for j in range(k)]
        elif t == B - 1:
            yt = x3l
        else:
            yt = [lgate(0b0110, lgate(0b0110, x1l[j], lgate(0b1000, h2[t], d12[j])),
                        lgate(0b1000, h3[t], d13[j])) for j in range(k)]
        lo = build_full_dec_lits(lgate, yt[:k1])
        hi = build_enabled_dec_lits(lgate, en, yt[k1:])
        for hb in hi:
            for la in lo:
                v_lits.append(lgate(0b1000, hb, la, allow_neg_out=False))

    v_outs = [w for w, ng in v_lits]
    assert all(ng == 0 for _, ng in v_lits)
    q2_outs = [c.XOR(zw[p], v_outs[p]) for p in range(m)]
    return c, v_outs, q2_outs


def build_bs_answer(B, k):
    """Exact Answer circuit computing all m = B * L partial derivatives of f(q)."""
    L = 1 << k
    c = Circuit()
    q = [[c.input() for _ in range(L)] for _ in range(B)]
    contribs = [[[] for _ in range(L)] for _ in range(B)]
    for b1, b2, b3 in combinations(range(B), 3):
        X = [[[c.input() for _ in range(L)] for _ in range(L)] for _ in range(L)]
        A = [[None] * L for _ in range(L)]
        for u in range(L):
            for v in range(L):
                acc = c.AND(X[u][v][0], q[b3][0])
                for w in range(1, L):
                    acc = c.XOR(acc, c.AND(X[u][v][w], q[b3][w]))
                A[u][v] = acc
        Bv = [[None] * L for _ in range(L)]
        for v in range(L):
            for w in range(L):
                acc = c.AND(X[0][v][w], q[b1][0])
                for u in range(1, L):
                    acc = c.XOR(acc, c.AND(X[u][v][w], q[b1][u]))
                Bv[v][w] = acc
        for u in range(L):
            acc = c.AND(A[u][0], q[b2][0])
            for v in range(1, L):
                acc = c.XOR(acc, c.AND(A[u][v], q[b2][v]))
            contribs[b1][u].append(acc)
        for v in range(L):
            acc = c.AND(A[0][v], q[b1][0])
            for u in range(1, L):
                acc = c.XOR(acc, c.AND(A[u][v], q[b1][u]))
            contribs[b2][v].append(acc)
        for w in range(L):
            acc = c.AND(Bv[0][w], q[b2][0])
            for v in range(1, L):
                acc = c.XOR(acc, c.AND(Bv[v][w], q[b2][v]))
            contribs[b3][w].append(acc)
    outs = []
    for b in range(B):
        for u in range(L):
            acc = contribs[b][u][0]
            for x in contribs[b][u][1:]:
                acc = c.XOR(acc, x)
            outs.append(acc)
    return c, outs


def build_bs_reconstruct(m):
    """Exact Reconstruct circuit: XOR_{p=0..m-1} (v_p & (A1[p] ^ A2[p])), 3m - 1 gates."""
    c = Circuit()
    v = [c.input() for _ in range(m)]
    a1 = [c.input() for _ in range(m)]
    a2 = [c.input() for _ in range(m)]
    acc = c.AND(v[0], c.XOR(a1[0], a2[0]))
    for p in range(1, m):
        acc = c.XOR(acc, c.AND(v[p], c.XOR(a1[p], a2[p])))
    return c, acc


def ceil_div(a, b):
    return (a + b - 1) // b


def point(B, k, w=W):
    if B < 8 or k < 4:
        raise ValueError("requires integer B >= 8 and k >= 4")
    k1 = k // 2
    k2 = k - k1
    L1, L2 = 1 << k1, 1 << k2
    L = 1 << k
    m = B * L
    c3 = comb(B, 3)
    n0 = c3 * (L ** 3)
    r_blocks = ceil_div(n0, w)
    ga = c3 * (4 * (L ** 3) + 4 * (L ** 2) - 3 * L) + m * (comb(B - 1, 2) - 1)
    gq = U3(B) + 3 * k + (4 * B - 12) * k + B * (L + 2 * L1 + 2 * L2 - 6) + m
    gr = 3 * m - 1
    server = dict(S=n0, R=r_blocks, B=r_blocks, U=n0, GA=ga, GP=0, Cq=m, Ca=m)
    return dict(
        family="block-simplex",
        variant="block-simplex3-factored",
        params=dict(B=B, k=k, k1=k1, k2=k2, L=L, m=m),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=gq,
        GR=gr,
        kc="perfect",
        kp="perfect",
    )


# Native points covering n = 10^15 with varying (B, L = 2^k) trade-offs
PARAMS = [(13, 14), (24, 13), (46, 12), (90, 11), (179, 10), (356, 9)]
SMALL_B = [8, 9, 10, 15]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(B, k, w) for B, k in PARAMS]


def _slice(table, x, y, mask):
    out = 0
    if table & 1: out |= ~x & ~y
    if table & 2: out |= ~x & y
    if table & 4: out |= x & ~y
    if table & 8: out |= x & y
    return out & mask


def check_unrank3_invariant(B):
    cap = comb(B, 3)
    c = Circuit()
    width = (cap - 1).bit_length()
    sw = [c.input() for _ in range(width)]
    snaps = []
    u_lits, h2, h3, _ = build_unrank3(c, sw, B, _trace_out=snaps)
    mk = (1 << cap) - 1
    val = {ZERO: 0, ONE: mk}
    for bi, w in enumerate(sw):
        val[w] = int("".join("1" if (rk >> bi) & 1 else "0" for rk in range(cap - 1, -1, -1)), 2)
    for idx_n, nd in enumerate(c.nodes):
        if nd[0] == "g":
            val[idx_n] = _slice(nd[1], val[nd[2]], val[nd[3]], mk)
        elif nd[0] == "not":
            val[idx_n] = (~val[nd[1]]) & mk
    cur_t = [3] * cap
    cur_r = list(range(cap))
    for p, T_snap, s_snap, iv_snap, pend_snap, w_s in snaps:
        t_cols = {tf: (val[w] ^ (mk if ng else 0)) for tf, (w, ng) in T_snap.items()}
        s_cols = [(val[w] ^ (mk if ng else 0)) for w, ng in s_snap]
        for rk in range(cap):
            ts, rs = cur_t[rk], cur_r[rk]
            for tf, col in t_cols.items():
                assert ((col >> rk) & 1) == (1 if ts == tf else 0), ("I1", B, rk, p, tf, ts)
            s_bus = sum(((s_cols[bi] >> rk) & 1) << bi for bi in range(w_s))
            assert ts in iv_snap and any(a <= s_bus <= bv for a, bv in iv_snap[ts]), ("I3", B, rk, p, ts, s_bus)
            if ts >= 1:
                w_ts = min(w_s, max(1, (comb(p + 1, ts) - 1).bit_length()))
                s_lo = s_bus & ((1 << w_ts) - 1)
                if s_lo != rs:
                    diff = s_lo - rs
                    assert diff > 0 and (diff & (diff - 1)) == 0
                    j_sh = diff.bit_length() - 1
                    assert j_sh in pend_snap.get(ts, ()) and rs >= comb(p, ts) and rs < diff
                c_pt = comb(p, ts)
                if rs >= c_pt:
                    cur_r[rk] = rs - c_pt
                    cur_t[rk] = ts - 1
    # Verify exact outputs u_lits, h2, h3 on every rank rk in [0, C(B, 3))
    subsets = sorted(combinations(range(B), 3), key=lambda S: tuple(reversed(S)))
    u_cols = [(val[w] ^ (mk if ng else 0)) for w, ng in u_lits]
    h2_cols = {p: (val[w] ^ (mk if ng else 0)) for p, (w, ng) in h2.items()}
    h3_cols = {p: (val[w] ^ (mk if ng else 0)) for p, (w, ng) in h3.items()}
    for rk, (b1, b2, b3) in enumerate(subsets):
        for p in range(B):
            assert ((u_cols[p] >> rk) & 1) == (1 if p in (b1, b2, b3) else 0)
        for p, col in h2_cols.items():
            assert ((col >> rk) & 1) == (1 if p == b2 else 0)
        for p, col in h3_cols.items():
            assert ((col >> rk) & 1) == (1 if p == b3 else 0)
    return cap * len(snaps)


def branch_coverage_report(small_bs=SMALL_B, params=PARAMS):
    per_exh, per_cases = {}, {}
    for B in small_bs:
        bc = {}
        c = Circuit()
        sw = [c.input() for _ in range((comb(B, 3) - 1).bit_length())]
        build_unrank3(c, sw, B, _branch_counts=bc)
        for nm, cnt in bc.items():
            per_exh[nm] = per_exh.get(nm, 0) + cnt
            per_cases.setdefault(nm, []).append((B, cnt))
    per_par = {}
    for B, _ in params:
        bc = {}
        c = Circuit()
        sw = [c.input() for _ in range((comb(B, 3) - 1).bit_length())]
        build_unrank3(c, sw, B, _branch_counts=bc)
        for nm, cnt in bc.items():
            per_par[nm] = per_par.get(nm, 0) + cnt
    rows = []
    for nm in sorted(set(per_exh) | set(per_par)):
        rows.append({
            "branch": nm,
            "exhaustive_firings": per_exh.get(nm, 0),
            "params_firings": per_par.get(nm, 0),
            "exhaustive_cases": per_cases.get(nm, []),
        })
    return rows


def small_case_test():
    """Exhaustively verifies build_unrank3 invariants, branch coverage, exact Query/Answer/Reconstruct gate counts,
    and end-to-end Block-Simplex PIR correctness at small parameters."""
    checked = 0
    # 1. Branch coverage assertion (§8.5)
    rows = branch_coverage_report()
    assert all(r["exhaustive_firings"] > 0 for r in rows if r["params_firings"] > 0)

    # 2. Exhaustive invariant & exact output checks for SMALL_B = [8, 9, 10, 15]
    for B in SMALL_B:
        checked += check_unrank3_invariant(B)

    # 3. Exact Query gate-count formula at small (B, k)
    for B, k in [(8, 3), (8, 4), (9, 3), (9, 4), (10, 4), (12, 4), (15, 4)]:
        k1 = 2 if k == 3 else k // 2
        k2 = k - k1
        L1, L2 = 1 << k1, 1 << k2
        L = 1 << k
        m = B * L
        cq, vo, q2o = build_bs_query(B, k, k1)
        assert cq.size(vo + q2o) == U3(B) + 3 * k + (4 * B - 12) * k + B * (L + 2 * L1 + 2 * L2 - 6) + m
        checked += 1

    # 4. Exact Answer & Reconstruct gate counts + end-to-end PIR correctness at B=8, k=3 (L=8, m=64)
    ca4, oa4 = build_bs_answer(4, 2)
    assert ca4.size(oa4) == comb(4, 3) * (4 * 64 + 4 * 16 - 3 * 4) + 16 * (comb(3, 2) - 1)
    for m_chk in (16, 64):
        cr, ro = build_bs_reconstruct(m_chk)
        assert cr.size([ro]) == 3 * m_chk - 1
    checked += 3

    # Full end-to-end 2D-Factored Block-Simplex PIR check at B=8, k=3 (k1=2, k2=1, L=8, m=64)
    B, k = 8, 3
    L, m = 8, 64
    subsets = sorted(combinations(range(B), 3), key=lambda S: tuple(reversed(S)))
    h = 0xD1B54A32D192ED03
    db = {}
    for triple in subsets:
        cube = [[[0] * L for _ in range(L)] for _ in range(L)]
        for u in range(L):
            for v in range(L):
                for w in range(L):
                    h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                    cube[u][v][w] = (h >> 33) & 1
        db[triple] = cube

    def eval_answer(q_vec):
        ans = [0] * m
        for b1, b2, b3 in subsets:
            cube = db[(b1, b2, b3)]
            q1s = q_vec[b1 * L:(b1 + 1) * L]
            q2s = q_vec[b2 * L:(b2 + 1) * L]
            q3s = q_vec[b3 * L:(b3 + 1) * L]
            for u in range(L):
                for v in range(L):
                    for w in range(L):
                        if cube[u][v][w]:
                            if q2s[v] & q3s[w]: ans[b1 * L + u] ^= 1
                            if q1s[u] & q3s[w]: ans[b2 * L + v] ^= 1
                            if q1s[u] & q2s[v]: ans[b3 * L + w] ^= 1
        return ans

    cq, vo, q2o = build_bs_query(B, k)
    cr, ro = build_bs_reconstruct(m)
    bw = (comb(B, 3) - 1).bit_length()
    z_masks = [0, (1 << m) - 1, 0xAAAAAAAAAAAAAAAA, 0x0123456789ABCDEF]
    for rk in (0, 1, 7, 19, 37, 55):
        b1, b2, b3 = subsets[rk]
        rb = [(rk >> j) & 1 for j in range(bw)]
        for x1v, x2v, x3v in [(0, 0, 0), (1, 5, 7), (7, 2, 4), (4, 7, 0)]:
            x1b = [(x1v >> j) & 1 for j in range(k)]
            x2b = [(x2v >> j) & 1 for j in range(k)]
            x3b = [(x3v >> j) & 1 for j in range(k)]
            for zm in z_masks:
                zb = [(zm >> j) & 1 for j in range(m)]
                q_res = cq.evaluate(x1b + x2b + x3b + rb + zb, vo + q2o)
                v_vec, q2_vec = q_res[:m], q_res[m:]
                a1 = eval_answer(zb)
                a2 = eval_answer(q2_vec)
                got = cr.evaluate(v_vec + a1 + a2, [ro])[0]
                want = db[(b1, b2, b3)][x1v][x2v][x3v]
                assert got == want, (rk, x1v, x2v, x3v, zm, got, want)
                checked += 1
    return checked


def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for p in native_points():
            s = p["servers"][0]
            Wv = W * s["R"] + s["GA"]
            print(p["params"], "n0=%.4g" % p["n0"], "W=%.4g" % Wv, "S=%.4g" % s["S"],
                  "C=%d" % (s["Cq"] + s["Ca"]), "L=%d" % (p["GQ"] + p["GR"]),
                  "P=%.4g" % (s["S"] + s["GP"]))
        return
    req = _json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test()
        rows = branch_coverage_report()
        print(_json.dumps({
            "mode": "small_case_test",
            "passed": True,
            "checked": checked,
            "branches_covered": all(r["exhaustive_firings"] > 0 for r in rows if r["params_firings"] > 0),
            "branch_coverage": rows,
        }))
    elif mode == "size":
        k = int(req["k"])
        pts = native_points()
        out = []
        for p in pts:
            s1, s2 = p["servers"][0], p["servers"][1]
            out.append({
                "id": f"bs_f_B{p['params']['B']}_k{p['params']['k']}",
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
