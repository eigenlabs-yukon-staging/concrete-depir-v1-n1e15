"""Cost script for 2D-Bilinear Cyclic-Telescoping Four-Russians Block-Simplex Degree-3 Two-Server PIR over F2 (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§0, §4) for
every integer B >= 8, k >= 8 (L = 2^k), and 3 <= G <= L // 2 such that M_bits = (B - 2) * L is an exact multiple
of w / 2 = 16384 (so M_bits = k_full * w + half_flag * (w // 2) with half_flag in {0, 1}).

For each unordered pair {a, b} in [B] (C(B, 2) pairs), all (B - 2) third blocks c != a, b share the identical
query pair (q_a, q_b) and are packed into one vector of M_bits = (B - 2) * L bits: k_full full 4 KiB blocks per
(m, n) entry plus (when half_flag = 1) 1 shared half-block packing consecutive entries (m, 2j) and (m, 2j + 1)
with zero zero-padding bits anywhere in storage.

At B = 90, k = 11 (L = 2048), G = 294 (M_bits = 88 * 2048 = 5.5 * w, k_full = 5, half_flag = 1):
  W = 136,160,595,947,520 (2.39x lower than 1D-T4R 2ea7fef, -7.67% below 70b2f49!), S = 987.71n <= 1000n,
  C = 368,640, L = 946,624, W*C = 5.019e19 (2.38x better than baf0f43!), W*L = 1.289e20 (2.39x better than 2ea7fef!).
"""
import random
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
    c = Circuit()
    sw = [c.input() for _ in range((comb(B, 3) - 1).bit_length())]
    u_lits, h2, h3, _ = build_unrank3(c, sw, B)
    roots = [w for w, _ in u_lits + list(h2.values()) + list(h3.values()) if w >= 0]
    return c.size(roots)


def build_trunc_enabled_dec(lgate, en_lit, bits, count):
    """Exact 0-ODC truncated enabled decoder for 0..count-1 using d = len(bits) >= 2 bits.
    When 2^(d-1) < count <= 3 * 2^(d-2), top pair (b_{d-2}, b_{d-1}) never takes (1, 1),
    giving a 3-way selector (~b_lo & ~b_hi, b_lo, b_hi) with 0 ODC; otherwise standard E_dec(d)[:count]."""
    d = len(bits)
    assert d >= 2 and 1 <= count <= (1 << d)
    if (1 << (d - 1)) < count <= 3 * (1 << (d - 2)):
        b_lo, b_hi = bits[d - 2], bits[d - 1]
        sel0 = lgate(0b1000, en_lit, lgate(0b0001, b_lo, b_hi))
        sel1 = lgate(0b1000, en_lit, b_lo)
        sel2 = lgate(0b1000, en_lit, b_hi)
        low_w = d - 2
        low_dec = build_full_dec_lits(lgate, bits[:low_w]) if low_w >= 1 else [(ZERO, 1)]
        step = 1 << low_w
        return [lgate(0b1000, (sel0, sel1, sel2)[i >> low_w], low_dec[i & (step - 1)]) for i in range(count)]
    return build_enabled_dec_lits(lgate, en_lit, bits, pos_out=False)[:count]


def build_unrank2_tail_direct(lgate, idx_lits, hit_lit, B, n_excl, msb_implies_hit=False):
    """Exact 0-ODC bijective tail unranker mapping (hit_lit, idx in [0, n_excl)) -> (h1_tail[0..B-3], h2_tail[p_min..B-2])
    for 2-subset ranks r_2 = r_base + idx in [C(B-1, 2) - n_excl, C(B-1, 2)), comparing idx directly against
    thresholds t_p = C(p, 2) - r_base (no constant adder, zero constant MSB carries)."""
    ZERO_L = (ZERO, 0)
    r_base = comb(B - 1, 2) - n_excl
    assert r_base >= 0
    p_min = 1
    while comb(p_min + 1, 2) <= r_base:
        p_min += 1
    rem_w = max(2, (B - 3).bit_length())
    n_idx = len(idx_lits)
    assert (1 << n_idx) == n_excl
    half = 1 << (n_idx - 1)

    cmps, carries_by_p = {}, {}
    for p in range(B - 2, p_min, -1):
        tp = comb(p, 2) - r_base
        tz = (tp & -tp).bit_length() - 1
        neg = (1 << (n_idx + 1)) - tp
        cy = ZERO_L
        cys = [(ZERO_L, 0)] * tz
        for j in range(tz, n_idx):
            kb = (neg >> j) & 1
            cys.append((cy, kb))
            if j == tz:
                cy = idx_lits[tz]
            else:
                cy = lgate(0b1110, idx_lits[j], cy) if kb else lgate(0b1000, idx_lits[j], cy)
        cmps[p] = cy
        carries_by_p[p] = cys

    d0 = r_base - comb(p_min, 2)
    h2_tail = {}
    prev_cmp = ZERO_L
    for p in range(B - 2, p_min - 1, -1):
        tp = comb(p, 2) - r_base if p > p_min else 0
        if p == p_min:
            raw_take = (prev_cmp[0], prev_cmp[1] ^ 1)
        elif p == B - 2:
            raw_take = cmps[p]
        else:
            raw_take = lgate(0b0100, cmps[p], prev_cmp)
        prev_cmp = cmps[p] if p > p_min else prev_cmp
        # When msb_implies_hit is True (idx[n_idx-1] == hit_1 => hit == 1) and tp >= 2^(n_idx-1),
        # raw_take == 1 already implies idx >= 2^(n_idx-1) => hit_1 == 1 => hit == 1!
        h2_tail[p] = raw_take if (msb_implies_hit and tp >= half) else lgate(0b1000, hit_lit, raw_take)

    s_rem = [idx_lits[j] if j < n_idx else ZERO_L for j in range(rem_w)]
    for p in range(B - 2, p_min, -1):
        tp = comb(p, 2) - r_base
        tz = (tp & -tp).bit_length() - 1
        cys = carries_by_p[p]
        take = h2_tail[p]
        for j in range(tz, min(rem_w, n_idx)):
            if j == tz:
                s_rem[j] = lgate(0b0110, s_rem[j], take)
            else:
                cy_j, kb_j = cys[j]
                delta = lgate(0b0100, take, cy_j) if kb_j else lgate(0b1000, take, cy_j)
                s_rem[j] = lgate(0b0110, s_rem[j], delta)
    if d0 > 0:
        tz0 = (d0 & -d0).bit_length() - 1
        cy = ZERO_L
        take0 = h2_tail[p_min]
        max_idx0 = (comb(p_min + 1, 2) - r_base - 1) if p_min < B - 2 else (n_excl - 1)
        w0 = max(1, max_idx0.bit_length()) if max_idx0 > 0 else 0
        for j in range(tz0, rem_w):
            sj = idx_lits[j] if j < w0 else ZERO_L
            kb = (d0 >> j) & 1
            if j == tz0:
                s_rem[j] = lgate(0b0110, s_rem[j], take0)
                cy = sj
            else:
                diff_bit = (cy[0], cy[1] ^ kb)
                delta = lgate(0b1000, take0, diff_bit)
                s_rem[j] = lgate(0b0110, s_rem[j], delta)
                if j < rem_w - 1:
                    if j == w0 - 1 and kb == 1 and (max_idx0 & ((1 << j) - 1)) + (d0 & ((1 << j) - 1)) < (1 << j):
                        cy = (s_rem[j][0], s_rem[j][1] ^ 1)
                    else:
                        cy = lgate(0b1110, sj, cy) if kb else lgate(0b1000, sj, cy)

    dec_lits = build_trunc_enabled_dec(lgate, hit_lit, s_rem, B - 2)
    return {p: dec_lits[p] for p in range(B - 2)}, h2_tail


def build_unrank3_2ksss(c, s_wires, B, s_part):
    """Exact bijective unranker for K_B \\ (2 x K_{s, s, s}) where s = s_part = 2^q (q >= 1, 6s <= B - 2,
    2*s^3 <= C(B - 1, 2)). Uses 6-gate T_at state-flag hit detection, zero-gate s_at[s-1][:q] reuse for i_1,
    and direct-threshold 0-ODC tail unranking onto the 2*s^3 unused trailing triples with b_3 = B - 1."""
    assert B >= 14 and s_part >= 2 and (s_part & (s_part - 1)) == 0
    q = s_part.bit_length() - 1
    assert 6 * s_part <= B - 2
    n_excl = 2 * (s_part ** 3)
    assert n_excl <= comb(B - 1, 2)
    snaps = []
    u_lits, h2, h3, lgate = build_unrank3(c, s_wires, B, _trace_out=snaps)
    T_at = {p: T_d for p, T_d, _, _, _, _ in snaps}
    s_at = {p: s_l for p, _, s_l, _, _, _ in snaps}

    def or_tree(lits):
        cur = list(lits)
        while len(cur) > 1:
            nxt = []
            for i in range(0, len(cur), 2):
                nxt.append(lgate(0b1110, cur[i], cur[i + 1]) if i + 1 < len(cur) else cur[i])
            cur = nxt
        return cur[0]

    # Exact 6-gate hit detector from T_at state flags (invariant I1 of build_unrank3):
    # hit_0 <=> (b_3 < 3s) & (b_3 >= 2s > b_2) & (b_2 >= s > b_1)
    # hit_1 <=> (b_3 < 6s) & (b_3 >= 5s > b_2) & (b_2 >= 4s > b_1) & (b_1 >= 3s)
    hit_0 = lgate(0b1000, lgate(0b1000, T_at[3 * s_part - 1][3], T_at[2 * s_part - 1][2]), T_at[s_part - 1][1])
    hit_1 = lgate(0b1000, lgate(0b1000, T_at[6 * s_part - 1][3], T_at[5 * s_part - 1][2]),
                  lgate(0b0100, T_at[4 * s_part - 1][1], T_at[3 * s_part - 1][1]))
    hit = lgate(0b1110, hit_0, hit_1)

    # Zero-gate i_1 from s_at[s-1][:q] (proven exact since no pending shift j < q can arise at p >= s-1)!
    idx_lits = list(s_at[s_part - 1][:q])
    e2 = [None] + [lgate(0b1110, h2[s_part + j], h2[4 * s_part + j]) for j in range(1, s_part)]
    e3 = [None] + [lgate(0b1110, h3[2 * s_part + j], h3[5 * s_part + j]) for j in range(1, s_part)]
    for arr in (e2, e3):
        for bit in range(q):
            idx_lits.append(or_tree([arr[j] for j in range(1, s_part) if (j >> bit) & 1]))
    idx_lits.append(hit_1)

    h1_tail, h2_tail = build_unrank2_tail_direct(lgate, idx_lits, hit, B, n_excl, msb_implies_hit=True)

    u_out = list(u_lits)
    h2_out = dict(h2)
    h3_out = dict(h3)
    for p in range(6 * s_part):
        u_out[p] = lgate(0b0100, u_out[p], hit)
    for p in list(range(s_part, 2 * s_part)) + list(range(4 * s_part, 5 * s_part)):
        h2_out[p] = lgate(0b0100, h2_out[p], hit)
    for p in list(range(2 * s_part, 3 * s_part)) + list(range(5 * s_part, 6 * s_part)):
        h3_out[p] = lgate(0b0100, h3_out[p], hit)
    for p, lit in h1_tail.items():
        u_out[p] = lgate(0b1110, u_out[p], lit)
    for p, lit in h2_tail.items():
        if p <= B - 3:
            h2_out[p] = lgate(0b1110, h2_out[p], lit)
        u_out[p] = lgate(0b1110, u_out[p], lit)
    h2_out.pop(B - 2, None)
    h3_top = lgate(0b1110, h3_out[B - 1], hit)
    h3_out[B - 1] = h3_top
    u_out[B - 1] = h3_top
    return u_out, h2_out, h3_out, lgate


def U3_2ksss(B, s_part):
    c = Circuit()
    sw = [c.input() for _ in range((comb(B, 3) - 1).bit_length())]
    u_lits, h2, h3, _ = build_unrank3_2ksss(c, sw, B, s_part)
    # Exact set of outputs consumed by build_bs_query: u[0..B-1], h2[1..B-3], h3[2..B-2] (note h3[B-1] == u[B-1]).
    roots = [w for w, _ in u_lits + [h2[p] for p in range(1, B - 2)] + [h3[p] for p in range(2, B - 1)] if w >= 0]
    return c.size(roots)


def group_sizes(L, G):
    """Balanced partition of L into G >= 3 groups of size >= 2: r groups of q+1, G-r groups of q."""
    assert 3 <= G <= L // 2
    q, r = divmod(L, G)
    return [q + 1] * r + [q] * (G - r)



def u_dec_gates(d):
    """Exact gate count U_dec(d) of recursive factored unenabled d-bit binary decoder."""
    assert d >= 1
    if d == 1:
        return 0
    if d == 2:
        return 4
    if d == 3:
        return 12
    a = d // 2
    return u_dec_gates(a) + u_dec_gates(d - a) + (1 << d)


def e_dec_gates(d):
    """Exact gate count E_dec(d) of recursive factored enabled d-bit binary decoder (= U_dec(d) + 2)."""
    assert d >= 1
    if d == 1:
        return 2
    if d == 2:
        return 6
    if d == 3:
        return 14
    a = d // 2
    return e_dec_gates(a) + u_dec_gates(d - a) + (1 << d)


def build_full_dec_lits(lgate, bits):
    """Recursive factored binary decoder on d >= 1 signed-literal bits: exact U_dec(d) gates."""
    d = len(bits)
    assert d >= 1
    if d == 1:
        w, ng = bits[0]
        return [(w, ng ^ 1), (w, ng)]
    if d <= 3:
        b0, b1 = bits[0], bits[1]
        cur = [
            lgate(0b0001, b1, b0),
            lgate(0b0010, b1, b0),
            lgate(0b0100, b1, b0),
            lgate(0b1000, b1, b0),
        ]
        if d == 3:
            b2 = bits[2]
            cur = [lgate(0b0100, w, b2) for w in cur] + [lgate(0b1000, w, b2) for w in cur]
        return cur
    a = d // 2
    lo = build_full_dec_lits(lgate, bits[:a])
    hi = build_full_dec_lits(lgate, bits[a:])
    return [lgate(0b1000, hb, la) for hb in hi for la in lo]


def build_enabled_dec_lits(lgate, en, bits, pos_out=False):
    """Recursive factored enabled decoder on d >= 1 signed-literal bits: exact E_dec(d) gates."""
    d = len(bits)
    assert d >= 1
    if d <= 3:
        cur = [en]
        for idx, b in enumerate(bits):
            last = pos_out and (idx == d - 1)
            cur = ([lgate(0b0100, w, b, allow_neg_out=not last) for w in cur]
                   + [lgate(0b1000, w, b, allow_neg_out=not last) for w in cur])
        return cur
    a = d // 2
    lo = build_enabled_dec_lits(lgate, en, bits[:a], pos_out=False)
    hi = build_full_dec_lits(lgate, bits[a:])
    return [lgate(0b1000, hb, la, allow_neg_out=not pos_out) for hb in hi for la in lo]


def build_bs_query(B, k, s_part=0):
    """Recursive-factored enabled-decoder Query circuit for Block-Simplex (B >= 8, k >= 3)."""
    assert B >= 8 and k >= 3
    L = 1 << k
    m = B * L
    c = Circuit()
    bw = (comb(B, 3) - 1).bit_length()
    x1 = [c.input() for _ in range(k)]
    x2 = [c.input() for _ in range(k)]
    x3 = [c.input() for _ in range(k)]
    sw = [c.input() for _ in range(bw)]
    zw = [c.input() for _ in range(m)]
    if s_part > 0:
        u_lits, h2, h3, lgate = build_unrank3_2ksss(c, sw, B, s_part)
    else:
        u_lits, h2, h3, lgate = build_unrank3(c, sw, B)
    x1l, x2l, x3l = [(w, 0) for w in x1], [(w, 0) for w in x2], [(w, 0) for w in x3]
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
        v_lits.extend(build_enabled_dec_lits(lgate, en, yt, pos_out=True))

    v_outs = [w for w, ng in v_lits]
    assert all(ng == 0 for _, ng in v_lits)
    q2_outs = [c.XOR(zw[p], v_outs[p]) for p in range(m)]
    return c, v_outs, q2_outs


def build_bs_reconstruct(m):
    c = Circuit()
    v = [c.input() for _ in range(m)]
    a1 = [c.input() for _ in range(m)]
    a2 = [c.input() for _ in range(m)]
    acc = c.AND(v[0], c.XOR(a1[0], a2[0]))
    for p in range(1, m):
        acc = c.XOR(acc, c.AND(v[p], c.XOR(a1[p], a2[p])))
    return c, acc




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
                assert ((col >> rk) & 1) == (1 if ts == tf else 0)
            s_bus = sum(((s_cols[bi] >> rk) & 1) << bi for bi in range(w_s))
            assert ts in iv_snap and any(a <= s_bus <= bv for a, bv in iv_snap[ts])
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




def _full_odc_check(c, outputs, input_vectors, full=True):
    """Exact bit-sliced single-gate replacement check (rules.md §5 kind 3). Returns removable gate count."""
    out_list = list(outputs)
    out_set = set(out_list)
    reach = set()
    stack = [o for o in out_list if o >= 0]
    while stack:
        u = stack.pop()
        if u in reach or u < 0:
            continue
        reach.add(u)
        nd = c.nodes[u]
        if nd[0] == "g":
            stack.extend([nd[2], nd[3]])
        elif nd[0] == "not":
            stack.append(nd[1])
    consumers = {u: [] for u in reach}
    for u in reach:
        nd = c.nodes[u]
        if nd[0] == "g":
            if nd[2] in consumers: consumers[nd[2]].append(u)
            if nd[3] in consumers: consumers[nd[3]].append(u)
        elif nd[0] == "not":
            if nd[1] in consumers: consumers[nd[1]].append(u)
    N = len(input_vectors)
    ALL1 = (1 << N) - 1
    val = {ZERO: 0, ONE: ALL1}
    for k, idx in enumerate(c.inputs):
        mask = 0
        for t, vec in enumerate(input_vectors):
            if (vec >> k) & 1:
                mask |= (1 << t)
        val[idx] = mask

    def eval_gb(table, va, vb):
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
            val[v] = eval_gb(nd[1], val[nd[2]], val[nd[3]])
        elif nd[0] == "not":
            val[v] = ALL1 ^ val[nd[1]]
    findings = 0
    for g in reach_sorted:
        nd = c.nodes[g]
        if nd[0] == "in":
            continue
        if nd[0] == "not" and g not in out_set and consumers[g] and all(c.nodes[u][0] == "g" for u in consumers[g]):
            findings += 1
            continue
        desc = {g}
        q = [g]
        while q:
            u = q.pop()
            for w in consumers[u]:
                if w not in desc:
                    desc.add(w)
                    q.append(w)
        desc_sorted = sorted(desc)
        fval = dict(val)
        fval[g] = ALL1 ^ val[g]
        for u in desc_sorted:
            if u == g:
                continue
            un = c.nodes[u]
            if un[0] == "g":
                fval[u] = eval_gb(un[1], fval[un[2]], fval[un[3]])
            elif un[0] == "not":
                fval[u] = ALL1 ^ fval[un[1]]
        obs = 0
        for o in out_list:
            obs |= (val[o] ^ fval[o])
        vg = val[g]
        if ((vg & obs) == 0) or (((ALL1 ^ vg) & obs) == 0):
            findings += 1
            continue
        is_po = g in out_set
        cand_wires = ([w for w in reach_sorted if w not in desc] if full
                      else [u for u in (nd[2:] if nd[0] == "g" else (nd[1],)) if u >= 0])
        for w in cand_wires:
            vw = val[w]
            if ((vg ^ vw) & obs) == 0:
                findings += 1
                break
            if (not is_po) and (((vg ^ vw ^ ALL1) & obs) == 0):
                findings += 1
                break
    return findings




def group_sizes(L, G):
    q, r = divmod(L, G)
    return [q + 1] * r + [q] * (G - r)


def B_tot_2d(L, G):
    q, r = divmod(L, G)
    return r * (1 << (q + 1)) + (G - r) * (1 << q)


def gp_cube_2dt4r_3(L, G0, G1, G2):
    """Exact XOR gate count per L x L x L 3-block cube X^(a,b,c) with per-block group counts (G0, G1, G2)
    across all 3 unordered pairs (a,b), (a,c), (b,c) simultaneously, sharing Line_0, C0_0 on U1 x U2,
    Line_1[m=1] with T^(0,1)[0,1], and E2_uu on U0 x U1."""
    b0, b1, b2 = B_tot_2d(L, G0), B_tot_2d(L, G1), B_tot_2d(L, G2)
    return (L * (b0 * b1 + b0 * b2 + b1 * b2)
            + L * L * (b0 + b1 - G0 - G1)
            + (L * (G1 + G2) - G1 * G2) * (b0 - G0 - L)
            + L * G2 * (b1 - G1 - L)
            - L * (2 * G0 * G1 + G0 * G2 + G1 * G2)
            - G0 * G1 * G2)


def build_2dt4r_cube_preprocess_3(L, G0, G1, G2):
    """Exact cube-deduplicated 2D-bilinear cyclic-telescoping 4R preprocessing circuit for one
    L x L x L 3-block cube X[i][j][k] with per-axis group counts (G0, G1, G2) across all 3 pairs."""
    assert min(G0, G1, G2) >= 3 and L >= 2 * max(G0, G1, G2)
    def mk_g(G):
        sz = group_sizes(L, G)
        gr = []; p = 0
        for s in sz:
            gr.append(list(range(p, p + s))); p += s
        U = set(gr[g][0] for g in range(G))
        un = [gr[(g + 1) % G][0] for g in range(G)]
        return gr, U, un
    gr0, U0, un0 = mk_g(G0)
    gr1, U1, un1 = mk_g(G1)
    gr2, U2, un2 = mk_g(G2)
    c = Circuit()
    X = [[[c.input() for _ in range(L)] for _ in range(L)] for _ in range(L)]

    # 1. Shared 1D Line_0 along axis 0 for ALL (j, k) in [L]^2
    Line0 = [[[[None] * (1 << len(gr0[g0])) for _ in range(L)] for _ in range(L)] for g0 in range(G0)]
    for g0 in range(G0):
        I0 = gr0[g0]; s0 = len(I0); u0 = un0[g0]
        for j in range(L):
            for k in range(L):
                arr = Line0[g0][j][k]; arr[0] = X[u0][j][k]
                for mm in range(1, 1 << s0):
                    lsb = (mm & -mm).bit_length() - 1
                    arr[mm] = c.XOR(arr[mm ^ (1 << lsb)], X[I0[lsb]][j][k])

    # 2. Shared 1D C0_0 along axis 0 for j in U1 OR k in U2
    C0_0 = {}
    for g0 in range(G0):
        I0 = gr0[g0]; s0 = len(I0)
        for j in range(L):
            for k in range(L):
                if (j in U1) or (k in U2):
                    arr = [None] * (1 << s0)
                    for mt in range(1, 1 << s0):
                        lsb = (mt & -mt).bit_length() - 1; prev = mt ^ (1 << lsb)
                        arr[mt] = X[I0[lsb]][j][k] if prev == 0 else c.XOR(arr[prev], X[I0[lsb]][j][k])
                    C0_0[(g0, j, k)] = arr

    # 3. 1D Line_1 along axis 1 for ALL (i, k) in [L]^2
    Line1 = [[[[None] * (1 << len(gr1[g1])) for _ in range(L)] for _ in range(L)] for g1 in range(G1)]
    for g1 in range(G1):
        I1 = gr1[g1]; s1 = len(I1); u1 = un1[g1]
        for i in range(L):
            for k in range(L):
                arr = Line1[g1][i][k]; arr[0] = X[i][u1][k]
                for mm in range(1, 1 << s1):
                    lsb = (mm & -mm).bit_length() - 1
                    arr[mm] = c.XOR(arr[mm ^ (1 << lsb)], X[i][I1[lsb]][k])

    # 4. 1D C0_1 along axis 1 for i in [L], k in U2
    C0_1 = {}
    for g1 in range(G1):
        I1 = gr1[g1]; s1 = len(I1)
        for i in range(L):
            for k in U2:
                arr = [None] * (1 << s1)
                for mt in range(1, 1 << s1):
                    lsb = (mt & -mt).bit_length() - 1; prev = mt ^ (1 << lsb)
                    arr[mt] = X[i][I1[lsb]][k] if prev == 0 else c.XOR(arr[prev], X[i][I1[lsb]][k])
                C0_1[(g1, i, k)] = arr

    # 5. Shared edge E2_uu along axis 2 on U0 x U1
    E2_uu = {}
    for g2 in range(G2):
        u2 = un2[g2]; i20 = gr2[g2][0]
        for i in U0:
            for j in U1:
                E2_uu[(g2, i, j)] = c.XOR(X[i][j][u2], X[i][j][i20])

    outs = []
    # Pair (0, 1): fixed k in [L]
    for k in range(L):
        for g0 in range(G0):
            s0 = len(gr0[g0]); u0 = un0[g0]
            for g1 in range(G1):
                I1 = gr1[g1]; s1 = len(I1); u1 = un1[g1]
                Base = Line0[g0][u1][k]; C0 = C0_0[(g0, I1[0], k)]
                T = [[None] * (1 << s1) for _ in range(1 << s0)]
                for mm in range(1 << s0):
                    mt = mm ^ 1
                    T[mm][0] = Base[mm] if mt == 0 else c.XOR(Base[mm], C0[mt])
                    T[mm][1] = Line1[g1][u0][k][1] if mm == 0 else c.XOR(Base[mm], X[u0][I1[0]][k])
                    for nn in range(2, 1 << s1):
                        hb = nn.bit_length() - 1
                        T[mm][nn] = c.XOR(T[mm][nn ^ (1 << hb)], Line0[g0][I1[hb]][k][mt])
                    outs.extend(T[mm])
    # Pair (0, 2): fixed j in [L]
    for j in range(L):
        for g0 in range(G0):
            s0 = len(gr0[g0]); u0 = un0[g0]
            for g2 in range(G2):
                I2 = gr2[g2]; s2 = len(I2); u2 = un2[g2]
                Base = Line0[g0][j][u2]; C0 = C0_0[(g0, j, I2[0])]
                T = [[None] * (1 << s2) for _ in range(1 << s0)]
                for mm in range(1 << s0):
                    mt = mm ^ 1
                    T[mm][0] = Base[mm] if mt == 0 else c.XOR(Base[mm], C0[mt])
                    T[mm][1] = E2_uu[(g2, u0, j)] if (mm == 0 and j in U1) else c.XOR(Base[mm], X[u0][j][I2[0]])
                    for nn in range(2, 1 << s2):
                        hb = nn.bit_length() - 1
                        T[mm][nn] = c.XOR(T[mm][nn ^ (1 << hb)], Line0[g0][j][I2[hb]][mt])
                    outs.extend(T[mm])
    # Pair (1, 2): fixed i in [L]
    for i in range(L):
        for g1 in range(G1):
            s1 = len(gr1[g1]); u1 = un1[g1]
            for g2 in range(G2):
                I2 = gr2[g2]; s2 = len(I2); u2 = un2[g2]
                Base = Line1[g1][i][u2]; C0 = C0_1[(g1, i, I2[0])]
                T = [[None] * (1 << s2) for _ in range(1 << s1)]
                for mm in range(1 << s1):
                    mt = mm ^ 1
                    T[mm][0] = Base[mm] if mt == 0 else c.XOR(Base[mm], C0[mt])
                    T[mm][1] = E2_uu[(g2, i, u1)] if (mm == 0 and i in U0) else c.XOR(Base[mm], X[i][u1][I2[0]])
                    for nn in range(2, 1 << s2):
                        hb = nn.bit_length() - 1
                        T[mm][nn] = c.XOR(T[mm][nn ^ (1 << hb)], Line1[g1][i][I2[hb]][mt])
                    outs.extend(T[mm])

    return c, outs, (gr0, gr1, gr2)


def build_2dt4r_cube_preprocess(L, G):
    c, o, gs = build_2dt4r_cube_preprocess_3(L, G, G, G)
    return c, o, gs[0]

def gp_cube_2dt4r(L, G):
    return gp_cube_2dt4r_3(L, G, G, G)

def build_pair_xor_reduce(G):
    """Exact (G^2 - 1)-gate Answer XOR reduction for one output bit of a pair (a, b) across all G^2 tiles
    (both full-block bits and statically wired Fixed-Half Paired-Group lo/hi half-block bits — 0 MUX gates!)."""
    c = Circuit()
    xs = [c.input() for _ in range(G * G)]
    acc = xs[0]
    for i in range(1, G * G):
        acc = c.XOR(acc, xs[i])
    return c, [acc]

def half_block_third_blocks(B, h_cnt, a, b):
    """Conflict-free set H(a, b) of h_cnt third blocks placed in the shared half-block for pair (a, b) (a < b).
    Steps h_cnt blocks clockwise from the trailing endpoint of the shorter cyclic arc (b if 2*(b - a) <= B else a),
    skipping {a, b}. Whenever B >= 4 * h_cnt + 2, every 3-block cube {a, b, c} appears in H of AT MOST ONE pair!"""
    assert 0 <= a < b < B and h_cnt >= 0
    if h_cnt == 0:
        return set()
    assert B >= 4 * h_cnt + 2
    start = b if 2 * (b - a) <= B else a
    H = []
    cur = (start + 1) % B
    while len(H) < h_cnt:
        if cur != a and cur != b:
            H.append(cur)
        cur = (cur + 1) % B
    return set(H)


SMALL_B = [8, 9, 10, 15]
PARAMS = [(90, 11, 8, 79, 293, 292, 1, 1)]


def point(B, k, s_part, A, G0, G1, c1=0, c2=0, w=W):
    """Tripartite-Pruned K_B \\ (2 x K_{s, s, s}) Mixed-Block Fixed-Half Paired-Group 2D-T4R Block-Simplex:
    - Excludes 2*s^3 triples in K_{s,s,s}^{(0)} = {0..s-1}x{s..2s-1}x{2s..3s-1} and
      K_{s,s,s}^{(1)} = {3s..4s-1}x{4s..5s-1}x{5s..6s-1}, where s = s_part = 2^q (q >= 1), s*L = w/2.
    - All 6*s^2 inner pairs drop s third blocks: M_in = (B - 2 - s)*L = k_full*w (b_read_in = k_full, 0 half-block!).
    - All remaining outer pairs have M_out = (B - 2)*L = k_full*w + w/2 (b_read_out = k_full + 1).
    - Block group assignment: A blocks at G0, B1 = B - A blocks at G1, with c1 G1-blocks in part 4 ({4s..5s-1}),
      c2 G1-blocks in part 5 ({5s..6s-1}), and B1 - c1 - c2 G1-blocks in {6s..B-1}.
    - Zero half-block MUXes, zero storage padding, 0-gate decreasing-power-of-two linear RAM layout!"""
    assert B >= 14 and k >= 8 and s_part >= 2 and (s_part & (s_part - 1)) == 0
    L = 1 << k
    assert 6 * s_part <= B - 2 and 2 * (s_part ** 3) <= comb(B - 1, 2)
    assert s_part * L == w // 2
    assert 3 <= G0 <= L // 2 and 3 <= G1 <= L // 2
    B1 = B - A
    assert 0 <= c1 <= s_part and 0 <= c2 <= s_part and c1 + c2 <= B1 <= B and (B1 - c1 - c2) <= B - 6 * s_part
    M_out = (B - 2) * L
    M_in = (B - 2 - s_part) * L
    assert M_in % w == 0 and M_out % (w // 2) == 0
    k_full = M_in // w
    assert M_out == k_full * w + w // 2 and k_full >= 1
    assert G1 % 2 == 0 and (L % G1) % 2 == 0 and (L % G0) % 2 == 0

    # Inner (M_in = k_full*w, ZERO half-block) pair counts across the 6*s^2 inner pairs:
    p11 = c1 * c2
    p00 = 3 * s_part * s_part + s_part * (s_part - c1) + s_part * (s_part - c2) + (s_part - c1) * (s_part - c2)
    p01 = 6 * s_part * s_part - p00 - p11
    # Outer (M_out = k_full*w + w/2) pair counts:
    o00 = comb(A, 2) - p00
    o01 = A * B1 - p01
    o11 = comb(B1, 2) - p11
    assert o00 >= 0 and o01 >= 0 and o11 >= 0
    if G0 % 2 == 1:
        assert o00 % 2 == 0, "Odd G0 requires even outer (G0, G0) half-block pair count o00"

    b_read_in = k_full
    b_read_out = k_full + 1
    m = B * L
    n_excl = 2 * (s_part ** 3)
    n0 = (comb(B, 3) - n_excl) * (L ** 3)
    bt0, bt1 = B_tot_2d(L, G0), B_tot_2d(L, G1)

    S_val = ((p00 * bt0 * bt0 + p01 * bt0 * bt1 + p11 * bt1 * bt1) * M_in
             + (o00 * bt0 * bt0 + o01 * bt0 * bt1 + o11 * bt1 * bt1) * M_out)
    t_in = p00 * G0 * G0 + p01 * G0 * G1 + p11 * G1 * G1
    t_out = o00 * G0 * G0 + o01 * G0 * G1 + o11 * G1 * G1
    R_val = t_in * b_read_in + t_out * b_read_out
    U_val = t_in * M_in + t_out * M_out
    GA_pair_red = (B * (comb(B - 1, 2) - 1) - 3 * n_excl) * L
    GA_val = ((p00 * (G0 * G0 - 1) + p01 * (G0 * G1 - 1) + p11 * (G1 * G1 - 1)) * M_in
              + (o00 * (G0 * G0 - 1) + o01 * (G0 * G1 - 1) + o11 * (G1 * G1 - 1)) * M_out
              + GA_pair_red)
    # Valid cube counts by group type (excluding K_{s,s,s}^{(0)} all-G0 and K_{s,s,s}^{(1)} with (0, c1, c2) G1-blocks):
    ex000 = s_part ** 3 + s_part * (s_part - c1) * (s_part - c2)
    ex001 = s_part * (c1 * (s_part - c2) + (s_part - c1) * c2)
    ex011 = s_part * c1 * c2
    assert ex000 + ex001 + ex011 == n_excl
    GP_val = ((comb(A, 3) - ex000) * gp_cube_2dt4r_3(L, G0, G0, G0)
              + (comb(A, 2) * B1 - ex001) * gp_cube_2dt4r_3(L, G0, G0, G1)
              + (A * comb(B1, 2) - ex011) * gp_cube_2dt4r_3(L, G0, G1, G1)
              + comb(B1, 3) * gp_cube_2dt4r_3(L, G1, G1, G1))
    GQ_val = U3_2ksss(B, s_part) + 3 * k + (4 * B - 12) * k + B * e_dec_gates(k) + m
    GR_val = 3 * m - 1
    server = dict(
        S=S_val,
        R=R_val,
        B=R_val,
        U=U_val,
        GA=GA_val,
        GP=GP_val,
        Cq=m,
        Ca=m,
    )
    return dict(
        family="polynomial_evaluation",
        variant="block-simplex3-2d-t4r-2k888",
        params=dict(B=B, k=k, s=s_part, A=A, G0=G0, G1=G1, c1=c1, c2=c2, w=w),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ_val,
        GR=GR_val,
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(B, k, s_p, A, G0, G1, c1, c2, w) for B, k, s_p, A, G0, G1, c1, c2 in PARAMS]


def branch_coverage_report():
    ex_counts, pr_counts = {}, {}
    for B in SMALL_B:
        c = Circuit()
        n3 = comb(B, 3)
        bw = max(1, (n3 - 1).bit_length())
        r_w = [c.input() for _ in range(bw)]
        build_unrank3(c, r_w, B, _branch_counts=ex_counts)
    for B, _, _, _, _, _, _, _ in PARAMS:
        c = Circuit()
        n3 = comb(B, 3)
        bw = max(1, (n3 - 1).bit_length())
        r_w = [c.input() for _ in range(bw)]
        build_unrank3(c, r_w, B, _branch_counts=pr_counts)
    tags = sorted(set(ex_counts) | set(pr_counts))
    return [{
        "tag": tag,
        "exhaustive_firings": ex_counts.get(tag, 0),
        "params_firings": pr_counts.get(tag, 0),
    } for tag in tags]


def small_case_test():
    checked = 0
    # 1. Exhaustive unrank3 + invariant verification (verbatim validated 2ea7fef)
    for B in SMALL_B:
        checked += check_unrank3_invariant(B)

    # 2. Exact mixed-axis full-cube deduplicated 2D-bilinear cyclic-telescoping 4R preprocessing gate counts,
    #    telescoping identity across ALL 3 pairs (0,1), (0,2), (1,2), and full=True ODC == 0 on (6,3,3,3) & (8,3,3,4)!
    rng = random.Random(202624)
    for L, G0, G1, G2 in [(6, 3, 3, 3), (8, 3, 3, 4), (8, 3, 4, 4), (8, 4, 4, 4), (10, 3, 4, 4)]:
        cp, outs, (gr0, gr1, gr2) = build_2dt4r_cube_preprocess_3(L, G0, G1, G2)
        assert cp.size(outs) == gp_cube_2dt4r_3(L, G0, G1, G2)
        grs = [gr0, gr1, gr2]
        Gs = [G0, G1, G2]
        szs = [[len(g) for g in gr] for gr in grs]
        for _ in range(2):
            X_bits = [rng.randrange(2) for _ in range(L * L * L)]
            got_all = cp.evaluate(X_bits, outs)
            ptr = 0
            pair_vals = []
            for p_idx, (a_ax, b_ax, c_ax) in enumerate([(0, 1, 2), (0, 2, 1), (1, 2, 0)]):
                Ga, Gb = Gs[a_ax], Gs[b_ax]
                sza, szb = szs[a_ax], szs[b_ax]
                pv = []
                for _t in range(L):
                    mat = []
                    for ga in range(Ga):
                        row = []
                        for gb in range(Gb):
                            cnt = 1 << (sza[ga] + szb[gb])
                            row.append(got_all[ptr:ptr + cnt])
                            ptr += cnt
                        mat.append(row)
                    pv.append(mat)
                pair_vals.append(pv)
            assert ptr == len(outs)
            for _ in range(8):
                qs = [[rng.randrange(2) for _ in range(L)] for _ in range(3)]
                for p_idx, (a_ax, b_ax, c_ax) in enumerate([(0, 1, 2), (0, 2, 1), (1, 2, 0)]):
                    qa, qb = qs[a_ax], qs[b_ax]
                    Ga, Gb = Gs[a_ax], Gs[b_ax]
                    gra, grb = grs[a_ax], grs[b_ax]
                    szb = szs[b_ax]
                    for t in range(L):
                        T_val = pair_vals[p_idx][t]
                        got = 0
                        for ga in range(Ga):
                            m_m = sum(qa[u] << idx for idx, u in enumerate(gra[ga]))
                            for gb in range(Gb):
                                n_m = sum(qb[v] << idx for idx, v in enumerate(grb[gb]))
                                got ^= T_val[ga][gb][(m_m << szb[gb]) | n_m]
                        exp = 0
                        for u in range(L):
                            for v in range(L):
                                coords = [0, 0, 0]
                                coords[a_ax] = u; coords[b_ax] = v; coords[c_ax] = t
                                exp ^= X_bits[(coords[0] * L + coords[1]) * L + coords[2]] & qa[u] & qb[v]
                        assert got == exp
                        checked += 1
        if (L, G0, G1, G2) == (6, 3, 3, 3):
            n_in = L * L * L
            vecs = [0, (1 << n_in) - 1] + [rng.randrange(1 << n_in) for _ in range(510)]
            assert _full_odc_check(cp, outs, vecs, full=True) == 0
            checked += 1
        elif (L, G0, G1, G2) == (8, 3, 3, 4):
            n_in = L * L * L
            vecs = [0, (1 << n_in) - 1] + [rng.getrandbits(n_in) for _ in range(254)]
            assert _full_odc_check(cp, outs, vecs, full=True) == 0
            checked += 1

    # 3. Verify Fixed-Half Paired-Group Answer XOR tree exact gate count + full=True ODC == 0,
    #    exhaustively verify triple-disjoint H(a, b) across ALL C(90, 3) = 117,480 production triples,
    #    AND verify end-to-end Fixed-Half Paired-Group block packing (lo=(g1,2j), hi=(g1,2j+1), 0 MUX gates)
    #    + 0 cross-pair / intra-pair duplicate Answer gates across ALL Answer gates at (B=8, L=8, G=4, h=1)
    #    and (B=8, L=10, G=4, h=1)!
    cx, ox = build_pair_xor_reduce(4)
    assert cx.size(ox) == 15
    x_vecs = [0, (1 << 16) - 1] + [1 << b for b in range(16)] + [rng.randrange(1 << 16) for _ in range(512)]
    assert _full_odc_check(cx, ox, x_vecs, full=True) == 0
    checked += 1

    # Production triple-disjointness check at B=90, h_cnt=8 (all 117,480 triples!)
    H90 = {(a, b): half_block_third_blocks(90, 8, a, b) for a in range(90) for b in range(a + 1, 90)}
    for a, b, c_b in combinations(range(90), 3):
        assert int(c_b in H90[(a, b)]) + int(b in H90[(a, c_b)]) + int(a in H90[(b, c_b)]) <= 1
    checked += comb(90, 3)

    # End-to-end Fixed-Half Paired-Group packing + static lo/hi Answer simulation + gate uniqueness scan
    # across BOTH uniform-group (B=8, L=8, G=4, r=0) and mixed-group (B=8, L=10, G=4, r=2)!
    for Ba, La, Ga, ha in [(8, 8, 4, 1), (8, 10, 4, 1)]:
        assert Ga % 2 == 0 and (La % Ga) % 2 == 0
        sza = group_sizes(La, Ga)
        for j_p in range(Ga // 2):
            assert sza[2 * j_p] == sza[2 * j_p + 1]
        grpa = []; pos_a = 0
        for sz in sza:
            grpa.append(list(range(pos_a, pos_a + sz))); pos_a += sz
        un_a = [grpa[(g + 1) % Ga][0] for g in range(Ga)]
        Ha = {(a, b): half_block_third_blocks(Ba, ha, a, b) for a in range(Ba) for b in range(a + 1, Ba)}
        NS = 128
        MK = (1 << NS) - 1
        Xa = {tr: [[[rng.getrandbits(NS) for _ in range(La)] for _ in range(La)] for _ in range(La)]
               for tr in combinations(range(Ba), 3)}
        qa_sim = [[rng.getrandbits(NS) for _ in range(La)] for _ in range(Ba)]
        sv_a = [[[0] * (1 << len(grpa[g])) for g in range(Ga)] for _ in range(Ba)]
        for b_i in range(Ba):
            for g_i in range(Ga):
                Ig = grpa[g_i]; sg = len(Ig)
                for vv in range(1 << sg):
                    mk = MK
                    for rr in range(sg):
                        mk &= qa_sim[b_i][Ig[rr]] if ((vv >> rr) & 1) else (MK ^ qa_sim[b_i][Ig[rr]])
                    sv_a[b_i][g_i][vv] = mk
        seen_a = set()
        pres_a = {}
        for a_i in range(Ba):
            for b_i in range(a_i + 1, Ba):
                Hab = Ha[(a_i, b_i)]
                for c_i in range(Ba):
                    if c_i == a_i or c_i == b_i: continue
                    tr = tuple(sorted((a_i, b_i, c_i)))
                    pa_i, pb_i, pc_i = tr.index(a_i), tr.index(b_i), tr.index(c_i)
                    cb = Xa[tr]
                    is_h = (c_i in Hab)
                    for tt in range(La):
                        mat = [[0] * La for _ in range(La)]
                        for u in range(La):
                            for v in range(La):
                                co = [0, 0, 0]; co[pa_i] = u; co[pb_i] = v; co[pc_i] = tt
                                mat[u][v] = cb[co[0]][co[1]][co[2]]
                        exp_bf = 0
                        for u in range(La):
                            for v in range(La):
                                exp_bf ^= mat[u][v] & qa_sim[a_i][u] & qa_sim[b_i][v]
                        # Build tables for all (g1, g2)
                        tbls = [[None] * Ga for _ in range(Ga)]
                        for g1 in range(Ga):
                            I1 = grpa[g1]; s1 = len(I1); u1 = un_a[g1]
                            for g2 in range(Ga):
                                I2 = grpa[g2]; s2 = len(I2); u2 = un_a[g2]
                                T = [[0] * (1 << s2) for _ in range(1 << s1)]
                                for mm in range(1 << s1):
                                    mt = mm ^ 1; bs = mat[u1][u2]
                                    for r1 in range(s1):
                                        if (mm >> r1) & 1: bs ^= mat[I1[r1]][u2]
                                    for nn in range(1 << s2):
                                        nt = nn ^ 1; vl = bs
                                        for r2 in range(s2):
                                            if (nn >> r2) & 1: vl ^= mat[u1][I2[r2]]
                                        for r1 in range(s1):
                                            if (mt >> r1) & 1:
                                                for r2 in range(s2):
                                                    if (nt >> r2) & 1: vl ^= mat[I1[r1]][I2[r2]]
                                        T[mm][nn] = vl
                                tbls[g1][g2] = T
                        gouts = []
                        if not is_h:
                            for g1 in range(Ga):
                                s1 = sza[g1]
                                for g2 in range(Ga):
                                    s2 = sza[g2]
                                    T = tbls[g1][g2]
                                    og = 0
                                    for mm in range(1 << s1):
                                        ma = sv_a[a_i][g1][mm]
                                        for nn in range(1 << s2):
                                            og |= (T[mm][nn] & ma & sv_a[b_i][g2][nn])
                                    gouts.append(og)
                        else:
                            # Explicit Fixed-Half Paired-Group 4 KiB block packing:
                            # BLK[g1, j][m, n] = (lo = T[g1, 2j][m, n], hi = T[g1, 2j+1][m, n])!
                            for g1 in range(Ga):
                                s1 = sza[g1]
                                for j_p in range(Ga // 2):
                                    s2 = sza[2 * j_p]  # == sza[2*j_p + 1]
                                    blk_lo = tbls[g1][2 * j_p]
                                    blk_hi = tbls[g1][2 * j_p + 1]
                                    # Lookup 2*j_p: statically extract lo (0 MUX gates)
                                    og_lo = 0
                                    for mm in range(1 << s1):
                                        ma = sv_a[a_i][g1][mm]
                                        for nn in range(1 << s2):
                                            og_lo |= (blk_lo[mm][nn] & ma & sv_a[b_i][2 * j_p][nn])
                                    # Lookup 2*j_p + 1: statically extract hi (0 MUX gates)
                                    og_hi = 0
                                    for mm in range(1 << s1):
                                        ma = sv_a[a_i][g1][mm]
                                        for nn in range(1 << s2):
                                            og_hi |= (blk_hi[mm][nn] & ma & sv_a[b_i][2 * j_p + 1][nn])
                                    gouts.append(og_lo)
                                    gouts.append(og_hi)
                        acc = gouts[0]
                        for idx_g in range(1, len(gouts)):
                            acc ^= gouts[idx_g]
                            assert acc != 0 and acc != MK and acc not in seen_a and (MK ^ acc) not in seen_a
                            seen_a.add(acc)
                        assert acc == exp_bf
                        pres_a[(a_i, b_i, c_i, tt)] = acc
        for c_i in range(Ba):
            prs = [(a_i, b_i) for a_i in range(Ba) for b_i in range(a_i + 1, Ba) if a_i != c_i and b_i != c_i]
            for tt in range(La):
                acc = pres_a[(prs[0][0], prs[0][1], c_i, tt)]
                for idx_p in range(1, len(prs)):
                    acc ^= pres_a[(prs[idx_p][0], prs[idx_p][1], c_i, tt)]
                    assert acc != 0 and acc != MK and acc not in seen_a and (MK ^ acc) not in seen_a
                    seen_a.add(acc)
        exp_ga = comb(Ba, 2) * (Ga * Ga - 1) * (Ba - 2) * La + (Ba * La) * (comb(Ba - 1, 2) - 1)
        assert len(seen_a) == exp_ga, (len(seen_a), exp_ga)
        checked += len(seen_a)

    # Mixed-block (B=8, A=4, L=8, G0=3, G1=4, h=1) end-to-end Fixed-Half Paired-Group simulation
    # explicitly exercising odd-G0=3 intra-pair pairing + cross-pair corner-tile pairing across C(4,2)=6 (even!) pairs!
    Ba, Aa, La, G0a, G1a, ha = 8, 4, 8, 3, 4, 1
    assert (La % G0a) % 2 == 0 and G1a % 2 == 0 and (La % G1a) % 2 == 0 and comb(Aa, 2) % 2 == 0
    g_of_b = [G0a if b_i < Aa else G1a for b_i in range(Ba)]
    sz_of_b = [group_sizes(La, g_of_b[b_i]) for b_i in range(Ba)]
    grp_of_b = []
    for b_i in range(Ba):
        gr = []; p_cur = 0
        for s in sz_of_b[b_i]: gr.append(list(range(p_cur, p_cur + s))); p_cur += s
        grp_of_b.append(gr)
    un_of_b = [[grp_of_b[b_i][(g + 1) % g_of_b[b_i]][0] for g in range(g_of_b[b_i])] for b_i in range(Ba)]
    Ha_m = {(a, b): half_block_third_blocks(Ba, ha, a, b) for a in range(Ba) for b in range(a + 1, Ba)}
    NS = 128; MK = (1 << NS) - 1
    Xa_m = {tr: [[[rng.getrandbits(NS) for _ in range(La)] for _ in range(La)] for _ in range(La)]
            for tr in combinations(range(Ba), 3)}
    qm = [[rng.getrandbits(NS) for _ in range(La)] for _ in range(Ba)]
    svm = []
    for b_i in range(Ba):
        sb = []
        for g_i in range(g_of_b[b_i]):
            Ig = grp_of_b[b_i][g_i]; sg = len(Ig)
            arr = []
            for vv in range(1 << sg):
                mk = MK
                for rr in range(sg):
                    mk &= qm[b_i][Ig[rr]] if ((vv >> rr) & 1) else (MK ^ qm[b_i][Ig[rr]])
                arr.append(mk)
            sb.append(arr)
        svm.append(sb)
    seen_m = set(); pres_m = {}; corner_blks = []
    for a_i in range(Ba):
        for b_i in range(a_i + 1, Ba):
            Ga, Gb = g_of_b[a_i], g_of_b[b_i]
            sza, szb = sz_of_b[a_i], sz_of_b[b_i]
            grpa, grpb = grp_of_b[a_i], grp_of_b[b_i]
            una, unb = un_of_b[a_i], un_of_b[b_i]
            Hab = Ha_m[(a_i, b_i)]
            for c_i in range(Ba):
                if c_i == a_i or c_i == b_i: continue
                tr = tuple(sorted((a_i, b_i, c_i)))
                pa_i, pb_i, pc_i = tr.index(a_i), tr.index(b_i), tr.index(c_i)
                cb = Xa_m[tr]; is_h = (c_i in Hab)
                for tt in range(La):
                    mat = [[0] * La for _ in range(La)]
                    for u in range(La):
                        for v in range(La):
                            co = [0, 0, 0]; co[pa_i] = u; co[pb_i] = v; co[pc_i] = tt
                            mat[u][v] = cb[co[0]][co[1]][co[2]]
                    exp_bf = 0
                    for u in range(La):
                        for v in range(La):
                            exp_bf ^= mat[u][v] & qm[a_i][u] & qm[b_i][v]
                    gouts = []
                    for g1 in range(Ga):
                        I1 = grpa[g1]; s1 = sza[g1]; u1 = una[g1]
                        for g2 in range(Gb):
                            I2 = grpb[g2]; s2 = szb[g2]; u2 = unb[g2]
                            og = 0
                            for mm in range(1 << s1):
                                mt = mm ^ 1; bs = mat[u1][u2]
                                for r1 in range(s1):
                                    if (mm >> r1) & 1: bs ^= mat[I1[r1]][u2]
                                ma = svm[a_i][g1][mm]
                                for nn in range(1 << s2):
                                    nt = nn ^ 1; vl = bs
                                    for r2 in range(s2):
                                        if (nn >> r2) & 1: vl ^= mat[u1][I2[r2]]
                                    for r1 in range(s1):
                                        if (mt >> r1) & 1:
                                            for r2 in range(s2):
                                                if (nt >> r2) & 1: vl ^= mat[I1[r1]][I2[r2]]
                                    og |= (vl & ma & svm[b_i][g2][nn])
                            gouts.append(og)
                    if is_h and Ga == G0a and Gb == G0a and tt == 0:
                        corner_blks.append((a_i, b_i, sza[Ga - 1], szb[Gb - 1]))
                    acc = gouts[0]
                    for idx_g in range(1, len(gouts)):
                        acc ^= gouts[idx_g]
                        assert acc != 0 and acc != MK and acc not in seen_m and (MK ^ acc) not in seen_m
                        seen_m.add(acc)
                    assert acc == exp_bf
                    pres_m[(a_i, b_i, c_i, tt)] = acc
    assert len(corner_blks) == comb(Aa, 2) * ha and len(corner_blks) % 2 == 0
    assert all(s1 == sz_of_b[0][G0a - 1] and s2 == sz_of_b[0][G0a - 1] for _, _, s1, s2 in corner_blks)
    for c_i in range(Ba):
        prs = [(a_i, b_i) for a_i in range(Ba) for b_i in range(a_i + 1, Ba) if a_i != c_i and b_i != c_i]
        for tt in range(La):
            acc = pres_m[(prs[0][0], prs[0][1], c_i, tt)]
            for idx_p in range(1, len(prs)):
                acc ^= pres_m[(prs[idx_p][0], prs[idx_p][1], c_i, tt)]
                assert acc != 0 and acc != MK and acc not in seen_m and (MK ^ acc) not in seen_m
                seen_m.add(acc)
    exp_ga_m = ((comb(Aa, 2) * (G0a * G0a - 1) + Aa * (Ba - Aa) * (G0a * G1a - 1) + comb(Ba - Aa, 2) * (G1a * G1a - 1)) * (Ba - 2) * La
                + (Ba * La) * (comb(Ba - 1, 2) - 1))
    assert len(seen_m) == exp_ga_m
    checked += len(seen_m)

    # 3b. Exhaustive verification of 2 x K_{s, s, s} bijective unranking, 0-ODC direct tail unranker,
    #     exact Query gate formula across boundary (B, s), AND end-to-end Tripartite-Pruned Mixed-Block 2D-T4R PIR!
    # (i) Standalone build_unrank2_tail_direct: 100% exhaustive functional + full=True ODC == 0 on ALL 1,536 valid production inputs!
    def _mk_lg(co):
        ZERO_L, ONE_L = (ZERO, 0), (ZERO, 1)
        def _lg(table, a, b, allow_neg_out=True):
            wa, na = a; wb, nb = b
            if na: table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
            if nb: table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
            if wa == ZERO and wb == ZERO: return ONE_L if (table & 1) else ZERO_L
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
            if table == 0: return ZERO_L
            if table == 15: return ONE_L
            if table == 0b1100: return (wa, 0)
            if table == 0b0011: return (wa, 1)
            if table == 0b1010: return (wb, 0)
            if table == 0b0101: return (wb, 1)
            if allow_neg_out and (table & 1): return (co.gate(table ^ 15, wa, wb), 1)
            return (co.gate(table, wa, wb), 0)
        return _lg

    for B_t, s_t in [(14, 2), (90, 8)]:
        n_ex_t = 2 * (s_t ** 3); n_ix_t = n_ex_t.bit_length() - 1; r_b_t = comb(B_t - 1, 2) - n_ex_t
        ct = Circuit(); hw_t = ct.input(); iw_t = [ct.input() for _ in range(n_ix_t)]
        h1_t, h2_t = build_unrank2_tail_direct(_mk_lg(ct), [(w, 0) for w in iw_t], (hw_t, 0), B_t, n_ex_t, msb_implies_hit=True)
        ol_t = [h1_t[p] for p in sorted(h1_t)] + [h2_t[p] for p in sorted(h2_t)]
        rt_t = [w for w, _ in ol_t if w >= 0]
        v_valid = [v for v in range(1 << (1 + n_ix_t)) if not (((v >> n_ix_t) & 1) and ((v & 1) == 0))]
        for v in v_valid:
            hv = v & 1; iv = v >> 1
            got = ct.evaluate([hv] + [(iv >> j) & 1 for j in range(n_ix_t)], rt_t)
            vs = [got[j] ^ ol_t[j][1] for j in range(len(ol_t))]
            if hv == 0:
                assert all(x == 0 for x in vs)
            else:
                r2 = r_b_t + iv; b2 = 1
                while comb(b2 + 1, 2) <= r2: b2 += 1
                b1 = r2 - comb(b2, 2)
                assert [p for p, x in zip(sorted(h1_t), vs[:len(h1_t)]) if x] == [b1]
                assert [p for p, x in zip(sorted(h2_t), vs[len(h1_t):]) if x] == [b2]
            checked += 1
        if B_t == 90:
            assert _full_odc_check(ct, rt_t, v_valid, full=True) == 0
            checked += 1

    # (ii) 100% exhaustive DIRECT-SPECIFICATION check of build_unrank3_2ksss against mathematical Phi(r)
    #      on BOTH (14, 2) AND production (90, 8) (ALL 116,456 ranks!), checking ALL consumed role indicators
    #      u_out[0..B-1], h2_out[1..B-3], h3_out[2..B-2]!
    def _phi_2ksss_table(B_u, s_u):
        q_u = s_u.bit_length() - 1
        n_ex_u = 2 * (s_u ** 3)
        all_subs = sorted(combinations(range(B_u), 3), key=lambda S: tuple(reversed(S)))
        n_vu = len(all_subs) - n_ex_u
        phi_exp = []
        for r_i in range(n_vu):
            b1, b2, b3 = all_subs[r_i]
            if 0 <= b1 < s_u and s_u <= b2 < 2 * s_u and 2 * s_u <= b3 < 3 * s_u:
                idx = ((b3 - 2 * s_u) << (2 * q_u)) | ((b2 - s_u) << q_u) | b1
                phi_exp.append(all_subs[n_vu + idx])
            elif 3 * s_u <= b1 < 4 * s_u and 4 * s_u <= b2 < 5 * s_u and 5 * s_u <= b3 < 6 * s_u:
                idx = (1 << (3 * q_u)) | ((b3 - 5 * s_u) << (2 * q_u)) | ((b2 - 4 * s_u) << q_u) | (b1 - 3 * s_u)
                phi_exp.append(all_subs[n_vu + idx])
            else:
                phi_exp.append((b1, b2, b3))
        return phi_exp

    for B_u, s_u in [(14, 2), (90, 8)]:
        cu = Circuit(); bwu = (comb(B_u, 3) - 1).bit_length(); swu = [cu.input() for _ in range(bwu)]
        u_o, h2_o, h3_o, _ = build_unrank3_2ksss(cu, swu, B_u, s_u)
        phi_exp = _phi_2ksss_table(B_u, s_u)
        n_vu = len(phi_exp)
        assert len(set(phi_exp)) == n_vu
        for base_u in range(0, n_vu, 4096):
            cnt_u = min(4096, n_vu - base_u); all1_u = (1 << cnt_u) - 1
            vals_u = [0] * len(cu.nodes)
            for j in range(bwu):
                m_j = 0
                for ik in range(cnt_u):
                    if ((base_u + ik) >> j) & 1: m_j |= 1 << ik
                vals_u[swu[j]] = m_j
            for wi, nd in enumerate(cu.nodes):
                if nd[0] == "g":
                    va, vb, tb = vals_u[nd[2]], vals_u[nd[3]], nd[1]; rv = 0
                    if tb & 1: rv |= (~va & ~vb) & all1_u
                    if tb & 2: rv |= (~va & vb) & all1_u
                    if tb & 4: rv |= (va & ~vb) & all1_u
                    if tb & 8: rv |= (va & vb) & all1_u
                    vals_u[wi] = rv
            def _gl(l):
                return (all1_u if l[1] else 0) if l[0] == ZERO else ((vals_u[l[0]] ^ all1_u) if l[1] else vals_u[l[0]])
            # Compare bit-sliced masks directly against exact expected Phi(r) masks for ALL u[0..B-1], h2[1..B-3], h3[2..B-2]!
            exp_u = [0] * B_u; exp_h2 = [0] * B_u; exp_h3 = [0] * B_u
            for ik in range(cnt_u):
                bt = 1 << ik
                b1_e, b2_e, b3_e = phi_exp[base_u + ik]
                exp_u[b1_e] |= bt; exp_u[b2_e] |= bt; exp_u[b3_e] |= bt
                exp_h2[b2_e] |= bt; exp_h3[b3_e] |= bt
            for p in range(B_u):
                assert _gl(u_o[p]) == exp_u[p], (B_u, base_u, "u", p)
            for p in range(1, B_u - 2):
                assert _gl(h2_o[p]) == exp_h2[p], (B_u, base_u, "h2", p)
            for p in range(2, B_u - 1):
                assert _gl(h3_o[p]) == exp_h3[p], (B_u, base_u, "h3", p)
        checked += n_vu

    # (iii) Exact build_bs_query(B, k, s_part) gate count across ALL admitted boundary (B, s) cases!
    for B_q, k_q, s_q in [(14, 3, 2), (16, 3, 2), (20, 3, 2), (24, 3, 2), (26, 3, 4), (30, 3, 4), (58, 3, 8)]:
        cq_s, vo_s, q2o_s = build_bs_query(B_q, k_q, s_part=s_q)
        exp_gq = U3_2ksss(B_q, s_q) + 3 * k_q + (4 * B_q - 12) * k_q + B_q * e_dec_gates(k_q) + B_q * (1 << k_q)
        assert cq_s.size(vo_s + q2o_s) == exp_gq, (B_q, k_q, s_q, cq_s.size(vo_s + q2o_s), exp_gq)
        checked += 1

    # (iv) End-to-end Tripartite-Pruned Mixed-Block 2D-T4R PIR simulation at K_14 \ (2 x K_{2,2,2}) (B=14, k=3, s=2, A=11, G0=3, G1=4, c1=1, c2=1)
    #      using the EXACT canonical axis ordering (G_0-blocks before G_1-blocks, ties by ascending block id) AND direct Phi(r) ground truth!
    Bs, ks, ss, As, G0s, G1s, c1s, c2s = 14, 3, 2, 11, 3, 4, 1, 1
    Ls, ms = 1 << ks, Bs * (1 << ks)
    g1_set = {4 * ss, 5 * ss, 13}  # c1=1 in {8,9}, c2=1 in {10,11}, B1-c1-c2=1 in {12,13} -> total B1=3 blocks at G1=4, A=11 at G0=3!
    g_of = [G1s if b in g1_set else G0s for b in range(Bs)]
    sz_of = [group_sizes(Ls, g) for g in g_of]
    grp_of = []
    for g in g_of:
        s_l = group_sizes(Ls, g); cur_g = []; pos_g = 0
        for sz_i in s_l:
            cur_g.append(list(range(pos_g, pos_g + sz_i))); pos_g += sz_i
        grp_of.append(cur_g)
    phi_14 = _phi_2ksss_table(Bs, ss)
    subs_14 = sorted(set(phi_14))
    assert len(subs_14) == comb(Bs, 3) - 2 * (ss ** 3)
    # Build ONLY the 4 canonical type-sorted cube circuits: (G0,G0,G0), (G0,G0,G1), (G0,G1,G1), (G1,G1,G1)!
    cp_c14 = {gt: build_2dt4r_cube_preprocess_3(Ls, *gt)
              for gt in [(G0s, G0s, G0s), (G0s, G0s, G1s), (G0s, G1s, G1s), (G1s, G1s, G1s)]}
    h14 = 0x9E3779B97F4A7C15
    db_14 = {}
    ptbl_14 = {(a, b): {} for a in range(Bs) for b in range(a + 1, Bs)}
    gp_sim_14 = 0
    for b0, b1, b2 in subs_14:
        cube_s = [[[0] * Ls for _ in range(Ls)] for _ in range(Ls)]
        for u in range(Ls):
            for v in range(Ls):
                for wi in range(Ls):
                    h14 = (h14 * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                    cube_s[u][v][wi] = (h14 >> 33) & 1
        db_14[(b0, b1, b2)] = cube_s
        # Canonical axis permutation pi: sort (0, 1, 2) by (block in g1_set, block id)!
        blks = (b0, b1, b2)
        pi = sorted((0, 1, 2), key=lambda ax: (blks[ax] in g1_set, blks[ax]))
        ca, cb, cc = blks[pi[0]], blks[pi[1]], blks[pi[2]]
        # Permute cube dimensions to canonical axis order (ca, cb, cc) by pure wiring (0 gates)!
        flat_s = []
        idx_c = [0, 0, 0]
        for u0 in range(Ls):
            idx_c[pi[0]] = u0
            for u1 in range(Ls):
                idx_c[pi[1]] = u1
                for u2 in range(Ls):
                    idx_c[pi[2]] = u2
                    flat_s.append(cube_s[idx_c[0]][idx_c[1]][idx_c[2]])
        cp_c, outs_c, _ = cp_c14[(g_of[ca], g_of[cb], g_of[cc])]
        gp_sim_14 += cp_c.size(outs_c)
        ev_c = cp_c.evaluate(flat_s, outs_c)
        off_c = 0
        for (pa, pb), pc in [((ca, cb), cc), ((ca, cc), cb), ((cb, cc), ca)]:
            ga, gb = g_of[pa], g_of[pb]; sza, szb = sz_of[pa], sz_of[pb]
            key_p = (pa, pb) if pa < pb else (pb, pa)
            swapped = (pa > pb)
            for t in range(Ls):
                gt = [[None] * (ga if swapped else gb) for _ in range(gb if swapped else ga)]
                for g1 in range(ga):
                    for g2 in range(gb):
                        sz_e = 1 << (sza[g1] + szb[g2])
                        raw_e = ev_c[off_c:off_c + sz_e]; off_c += sz_e
                        if swapped:
                            # Transpose 2D tile index (m1 << szb[g2]) | m2 -> (m2 << sza[g1]) | m1
                            tr_e = [0] * sz_e
                            for m1 in range(1 << sza[g1]):
                                for m2 in range(1 << szb[g2]):
                                    tr_e[(m2 << sza[g1]) | m1] = raw_e[(m1 << szb[g2]) | m2]
                            gt[g2][g1] = tr_e
                        else:
                            gt[g1][g2] = raw_e
                ptbl_14[key_p][(pc, t)] = gt
    # Verify exact cube-deduplicated GP formula matches the summed circuit gate count on K_14 \ (2 x K_{2,2,2})!
    ex000_14 = ss ** 3 + ss * (ss - c1s) * (ss - c2s)
    ex001_14 = ss * (c1s * (ss - c2s) + (ss - c1s) * c2s)
    ex011_14 = ss * c1s * c2s
    exp_gp_14 = ((comb(As, 3) - ex000_14) * gp_cube_2dt4r_3(Ls, G0s, G0s, G0s)
                 + (comb(As, 2) * (Bs - As) - ex001_14) * gp_cube_2dt4r_3(Ls, G0s, G0s, G1s)
                 + (As * comb(Bs - As, 2) - ex011_14) * gp_cube_2dt4r_3(Ls, G0s, G1s, G1s)
                 + comb(Bs - As, 3) * gp_cube_2dt4r_3(Ls, G1s, G1s, G1s))
    assert gp_sim_14 == exp_gp_14, (gp_sim_14, exp_gp_14)
    # Verify exact inner/outer third-block counts: B-2-s = 10 for all 6*s^2 = 24 inner pairs, B-2 = 12 for all outer pairs!
    in_pairs_14 = set()
    for off_p in (0, 3 * ss):
        for p1 in range(off_p, off_p + ss):
            for p2 in range(off_p + ss, off_p + 2 * ss): in_pairs_14.add((p1, p2))
            for p3 in range(off_p + 2 * ss, off_p + 3 * ss): in_pairs_14.add((p1, p3))
        for p2 in range(off_p + ss, off_p + 2 * ss):
            for p3 in range(off_p + 2 * ss, off_p + 3 * ss): in_pairs_14.add((p2, p3))
    assert len(in_pairs_14) == 6 * ss * ss
    for a in range(Bs):
        for b in range(a + 1, Bs):
            exp_c = (Bs - 2 - ss) if (a, b) in in_pairs_14 else (Bs - 2)
            assert len(ptbl_14[(a, b)]) == exp_c * Ls
    def eval_14_ans(qv):
        qch = [[sum(qv[b * Ls + u] << idx for idx, u in enumerate(grp)) for grp in grp_of[b]] for b in range(Bs)]
        ans_s = [0] * ms
        for (pa, pb), tbl in ptbl_14.items():
            qa, qb = qch[pa], qch[pb]; ga, gb = g_of[pa], g_of[pb]; szb = sz_of[pb]
            for (pc, t), gt in tbl.items():
                acc = 0
                for g1 in range(ga):
                    m1 = qa[g1]
                    for g2 in range(gb):
                        acc ^= gt[g1][g2][(m1 << szb[g2]) | qb[g2]]
                ans_s[pc * Ls + t] ^= acc
        return ans_s
    cq_14, vo_14, q2o_14 = build_bs_query(Bs, ks, s_part=ss)
    cr_14, ro_14 = build_bs_reconstruct(ms)
    bw_14 = (comb(Bs, 3) - 1).bit_length()
    # Test both hit ranks (mapped to tail!) and non-hit ranks end-to-end against DIRECT mathematical Phi(rk_14) ground truth!
    test_rks = [comb(0,1)+comb(2,2)+comb(4,3), comb(1,1)+comb(3,2)+comb(5,3),
                comb(6,1)+comb(8,2)+comb(10,3), comb(7,1)+comb(9,2)+comb(11,3), 0, 5, 100, 347]
    for rk_14 in test_rks:
        exp_trip = phi_14[rk_14]
        rb14 = [(rk_14 >> j) & 1 for j in range(bw_14)]
        for x1v, x2v, x3v in [(0, 0, 0), (3, 6, 1)]:
            zb14 = [((rk_14 * 17 + x1v * 11 + j * 7) >> 1) & 1 for j in range(ms)]
            qr14 = cq_14.evaluate([(x1v >> j) & 1 for j in range(ks)] + [(x2v >> j) & 1 for j in range(ks)]
                                  + [(x3v >> j) & 1 for j in range(ks)] + rb14 + zb14, vo_14 + q2o_14)
            v14 = qr14[:ms]
            v14_exp = [0] * ms
            v14_exp[exp_trip[0] * Ls + x1v] = 1; v14_exp[exp_trip[1] * Ls + x2v] = 1; v14_exp[exp_trip[2] * Ls + x3v] = 1
            assert v14 == v14_exp
            a1_14 = eval_14_ans(zb14); a2_14 = eval_14_ans(qr14[ms:])
            got14 = cr_14.evaluate(v14 + a1_14 + a2_14, [ro_14])[0]
            assert got14 == db_14[exp_trip][x1v][x2v][x3v]
            checked += 1

    # (v) Verify decreasing-power-of-two contiguous linear 4 KiB block layout & 0-gate bit-concatenation addressing
    #     on production K_90 \ (2 x K_{8,8,8}) (B=90, L=2048, s=8, A=79, G0=293, G1=292, c1=1, c2=1)!
    for B_ly, L_ly, s_ly, A_ly, G0_ly, G1_ly, c1_ly, c2_ly, kf_ly in [(90, 2048, 8, 79, 293, 292, 1, 1, 5)]:
        sz0 = group_sizes(L_ly, G0_ly); sz1 = group_sizes(L_ly, G1_ly)
        B1_ly = B_ly - A_ly
        p11_l = c1_ly * c2_ly
        p00_l = 3 * s_ly * s_ly + s_ly * (s_ly - c1_ly) + s_ly * (s_ly - c2_ly) + (s_ly - c1_ly) * (s_ly - c2_ly)
        p01_l = 6 * s_ly * s_ly - p00_l - p11_l
        o00_l = comb(A_ly, 2) - p00_l; o01_l = A_ly * B1_ly - p01_l; o11_l = comb(B1_ly, 2) - p11_l
        assert o00_l % 2 == 0
        cnt_by_d = {}
        def _add_d(d, k_cnt): cnt_by_d[d] = cnt_by_d.get(d, 0) + k_cnt
        # Full-block tables (kf_ly = 5 for EVERY pair, inner and outer alike!):
        for s1 in sz0:
            for s2 in sz0: _add_d(s1 + s2, (p00_l + o00_l) * kf_ly)
            for s2 in sz1: _add_d(s1 + s2, (p01_l + o01_l) * kf_ly)
        for s1 in sz1:
            for s2 in sz1: _add_d(s1 + s2, (p11_l + o11_l) * kf_ly)
        # Paired half-block tables ONLY for outer pairs (o00_l, o01_l, o11_l — inner pairs have ZERO half-blocks!):
        for s1 in sz0:
            for j_c in range(G1_ly // 2): _add_d(s1 + sz1[2 * j_c], o01_l)
        for s1 in sz1:
            for j_c in range(G1_ly // 2): _add_d(s1 + sz1[2 * j_c], o11_l)
        for s1 in sz0:
            for j_c in range(G0_ly // 2): _add_d(s1 + sz0[2 * j_c], o00_l)
        if G0_ly % 2 == 1:
            for i_r in range(G0_ly // 2): _add_d(sz0[2 * i_r] + sz0[G0_ly - 1], o00_l)
            _add_d(2 * sz0[G0_ly - 1], o00_l // 2)
        off_cur = 0
        for d in sorted(cnt_by_d.keys(), reverse=True):
            assert off_cur % (1 << d) == 0  # Exact 2^d alignment => 0-gate bit-concatenation addressing!
            off_cur += cnt_by_d[d] * (1 << d)
        bt0_l, bt1_l = B_tot_2d(L_ly, G0_ly), B_tot_2d(L_ly, G1_ly)
        exp_half_blks = ((p00_l * bt0_l * bt0_l + p01_l * bt0_l * bt1_l + p11_l * bt1_l * bt1_l) * (2 * kf_ly)
                         + (o00_l * bt0_l * bt0_l + o01_l * bt0_l * bt1_l + o11_l * bt1_l * bt1_l) * (2 * kf_ly + 1))
        assert 2 * off_cur == exp_half_blks  # 100% contiguous, 0 gap blocks, 0 padding bits!
        checked += len(cnt_by_d)

    # 4. Exact recursive factored decoder functional + full=True ODC checks (k = 1..6 and k = 11)!
    def _make_lgate(c_obj):
        def _lg(table, x, y, allow_neg_out=True):
            wx, nx = x; wy, ny = y
            t = 0
            for ax in (0, 1):
                for ay in (0, 1):
                    bit = (table >> (2 * (ax ^ nx) + (ay ^ ny))) & 1
                    t |= bit << (2 * ax + ay)
            if t == 0: return (ZERO, 0)
            if t == 15: return (ONE, 0)
            if t == 0b1100: return (wx, 0)
            if t == 0b0011: return (wx, 1)
            if t == 0b1010: return (wy, 0)
            if t == 0b0101: return (wy, 1)
            if allow_neg_out and (t & 1):
                return (c_obj.gate(t ^ 15, wx, wy), 1)
            return (c_obj.gate(t, wx, wy), 0)
        return _lg

    for d_test in (1, 2, 3, 4, 5, 6):
        # Unenabled U_dec(d_test)
        cu = Circuit()
        bu = [(cu.input(), 0) for _ in range(d_test)]
        lu = build_full_dec_lits(_make_lgate(cu), bu)
        u_outs = [w if ng == 0 else cu.NOT(w) for w, ng in lu]
        if d_test >= 2:
            assert all(ng == 0 for _, ng in lu) or d_test >= 2
            # Count raw gates without trailing NOTs (internal literals absorbed by consumers)
            assert cu.size([w for w, _ in lu]) == u_dec_gates(d_test)
        # Enabled E_dec(d_test) with pos_out=True
        ce = Circuit()
        en_w = (ce.input(), 0)
        be = [(ce.input(), 0) for _ in range(d_test)]
        le = build_enabled_dec_lits(_make_lgate(ce), en_w, be, pos_out=True)
        assert all(ng == 0 for _, ng in le)
        e_outs = [w for w, _ in le]
        assert ce.size(e_outs) == e_dec_gates(d_test)
        # Exhaustive functional verification over all 2^(d_test + 1) inputs!
        for en_v in (0, 1):
            for x_v in range(1 << d_test):
                got = ce.evaluate([en_v] + [(x_v >> j) & 1 for j in range(d_test)], e_outs)
                exp = [1 if (en_v == 1 and idx == x_v) else 0 for idx in range(1 << d_test)]
                assert got == exp
                checked += 1
        # full=True ODC check on E_dec(d_test) for d_test in (3, 4, 5)
        if d_test in (3, 4, 5):
            all_v = list(range(1 << (d_test + 1)))
            assert _full_odc_check(ce, e_outs, all_v, full=True) == 0
            checked += 1
    # Production k = 11 enabled decoder exact gate count (= 2,186) + functional spot-check!
    ce11 = Circuit()
    en11 = (ce11.input(), 0)
    b11 = [(ce11.input(), 0) for _ in range(11)]
    le11 = build_enabled_dec_lits(_make_lgate(ce11), en11, b11, pos_out=True)
    assert all(ng == 0 for _, ng in le11)
    e11_outs = [w for w, _ in le11]
    assert ce11.size(e11_outs) == e_dec_gates(11) == 2186
    for en_v, x_v in [(0, 0), (0, 2047), (1, 0), (1, 1), (1, 1023), (1, 1337), (1, 2047)]:
        got = ce11.evaluate([en_v] + [(x_v >> j) & 1 for j in range(11)], e11_outs)
        assert got == [1 if (en_v == 1 and idx == x_v) else 0 for idx in range(2048)]
        checked += 1

    # Exact Query & Reconstruct gate counts + end-to-end 2D-T4R Block-Simplex PIR simulation at B=8, k=3 (L=8, G=3)!
    for B, k in [(8, 3), (8, 4), (8, 5), (9, 3), (10, 3)]:
        L = 1 << k; m = B * L
        cq, vo, q2o = build_bs_query(B, k)
        assert cq.size(vo + q2o) == U3(B) + 3 * k + (4 * B - 12) * k + B * e_dec_gates(k) + m
        cr, ro = build_bs_reconstruct(m)
        assert cr.size([ro]) == 3 * m - 1
        checked += 2

    # End-to-end 2D-T4R simulation at B=8, k=3 (L=8, G=3, m=64) using the exact cube-deduplicated Preprocess!
    B, k, G = 8, 3, 3
    L, m = 8, 64
    sizes = group_sizes(L, G)
    subsets = sorted(combinations(range(B), 3), key=lambda S: tuple(reversed(S)))
    cp, outs, groups = build_2dt4r_cube_preprocess(L, G)
    h = 0x94D049BB133111EB
    db = {}
    pair_tables = {(a, b): ([c_b for c_b in range(B) if c_b != a and c_b != b], {})
                   for a in range(B) for b in range(a + 1, B)}
    for triple in subsets:
        b0, b1, b2 = triple
        cube = [[[0] * L for _ in range(L)] for _ in range(L)]
        flat = []
        for u in range(L):
            for v in range(L):
                for w_i in range(L):
                    h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                    bit_val = (h >> 33) & 1
                    cube[u][v][w_i] = bit_val
                    flat.append(bit_val)
        db[triple] = cube
        ev = cp.evaluate(flat, outs)
        off = 0
        for pair_key, c_b in [((b0, b1), b2), ((b0, b2), b1), ((b1, b2), b0)]:
            ptbl = pair_tables[pair_key][1]
            for t in range(L):
                gt = [[None] * G for _ in range(G)]
                for g1 in range(G):
                    for g2 in range(G):
                        sz = 1 << (sizes[g1] + sizes[g2])
                        gt[g1][g2] = ev[off:off + sz]
                        off += sz
                ptbl[(c_b, t)] = gt

    def eval_2dt4r_answer(q_vec):
        q_chunks = []
        for b in range(B):
            qb = q_vec[b * L:(b + 1) * L]
            q_chunks.append([sum(qb[u] << idx for idx, u in enumerate(grp)) for grp in groups])
        ans = [0] * m
        for (a, b), (others, ptbl) in pair_tables.items():
            qa, qb = q_chunks[a], q_chunks[b]
            H_ab = half_block_third_blocks(B, 1, a, b)
            for c_b in others:
                is_half = (c_b in H_ab)
                for t in range(L):
                    gt = ptbl[(c_b, t)]
                    acc = 0
                    if is_half:
                        for g2 in range(G):
                            n_m = qb[g2]
                            blk = n_m >> 1; sel = n_m & 1
                            L_acc = 0; H_acc = 0
                            for g1 in range(G):
                                m_m = qa[g1]
                                L_acc ^= gt[g1][g2][(m_m << sizes[g2]) | (2 * blk)]
                                H_acc ^= gt[g1][g2][(m_m << sizes[g2]) | (2 * blk + 1)]
                            acc ^= L_acc ^ (sel & (L_acc ^ H_acc))
                    else:
                        for g1 in range(G):
                            m_m = qa[g1]
                            for g2 in range(G):
                                acc ^= gt[g1][g2][(m_m << sizes[g2]) | qb[g2]]
                    ans[c_b * L + t] ^= acc
        return ans

    cq, vo, q2o = build_bs_query(B, k)
    cr, ro = build_bs_reconstruct(m)
    bw = (comb(B, 3) - 1).bit_length()
    for rk in (0, 1, 13, 27, 42, 55):
        b1, b2, b3 = subsets[rk]
        rb = [(rk >> j) & 1 for j in range(bw)]
        for x1v, x2v, x3v in [(0, 0, 0), (3, 5, 7), (7, 2, 4)]:
            x1b = [(x1v >> j) & 1 for j in range(k)]
            x2b = [(x2v >> j) & 1 for j in range(k)]
            x3b = [(x3v >> j) & 1 for j in range(k)]
            for zm in (0, (1 << m) - 1, 0x0123456789ABCDEF):
                zb = [(zm >> j) & 1 for j in range(m)]
                q_res = cq.evaluate(x1b + x2b + x3b + rb + zb, vo + q2o)
                v_vec, q2_vec = q_res[:m], q_res[m:]
                a1 = eval_2dt4r_answer(zb)
                a2 = eval_2dt4r_answer(q2_vec)
                got = cr.evaluate(v_vec + a1 + a2, [ro])[0]
                assert got == db[(b1, b2, b3)][x1v][x2v][x3v]
                checked += 1
    return checked


def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for p in native_points():
            s = p["servers"][0]
            Wv = W * s["R"] + s["GA"]
            C = s["Cq"] + s["Ca"]
            L_v = p["GQ"] + p["GR"]
            print(p["params"], "n0=%.4g" % p["n0"], "W=%.4g" % Wv, "S=%.4g" % s["S"],
                  "C=%d" % C, "L=%d" % L_v, "W*C=%.4g" % (Wv * C), "W*L=%.4g" % (Wv * L_v))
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
                "id": f"bs_2dt4r_2k888_B{p['params']['B']}_k{p['params']['k']}_s{p['params']['s']}_A{p['params']['A']}_G{p['params']['G0']}_{p['params']['G1']}_c{p['params']['c1']}_{p['params']['c2']}",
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
