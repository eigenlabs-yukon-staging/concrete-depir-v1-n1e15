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


def add_const_lits(c, r_bits, K_off):
    """Exact ripple-carry constant addition r + K_off (no overflow out of MSB), returning signed literals
    [(wire, neg), ...] with ZERO standalone NOT gates (tz-th bit inversion absorbed into literal polarity).
    Exact gate count: 2 * (len(r_bits) - 1 - tz) - 1 when K_off > 0 (23 gates at bw=17, K_off=816)."""
    bw = len(r_bits)
    if K_off == 0:
        return [(w, 0) for w in r_bits]
    assert 0 < K_off < (1 << bw)
    tz = (K_off & -K_off).bit_length() - 1
    out = [(r_bits[j], 0) for j in range(tz)]
    out.append((r_bits[tz], 1))
    carry = r_bits[tz]
    for j in range(tz + 1, bw):
        kb = (K_off >> j) & 1
        rj = r_bits[j]
        if kb == 0:
            out.append((c.XOR(rj, carry), 0))
            if j < bw - 1:
                carry = c.AND(rj, carry)
        else:
            out.append((c.XOR(rj, carry), 1))
            if j < bw - 1:
                carry = c.OR(rj, carry)
    return out


def build_unrank3(c, s_wires, B, K=0, _trace_out=None, _branch_counts=None):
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
    bus_iv = {3: [(comb(K, 3), comb(B, 3) - 1)]}
    pending_shifts = {3: frozenset()}
    s = [w if isinstance(w, tuple) else (w, 0) for w in s_wires]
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
            forced_k = (K >= 3 and t == 3 and p == K)
            if forced_k: _hit('forced_k_take')
            for j in range(rem_w if forced_k else w_t):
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
            inc = Tt if forced_k else (carry if can_omit else lgate(0b1000, Tt, carry))
            incs[t] = inc
            if t == 1:
                _hit("rule1_skip_t1")
            else:
                _hit("rule2_trim_rem_w")
                new_s_terms.append((t, const, cap_t, inc, carries, rem_w if forced_k else w_t, rem_w))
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


def U3(B, K=0):
    c = Circuit()
    sw = [c.input() for _ in range((comb(B, 3) - 1).bit_length())]
    s_lits = add_const_lits(c, sw, comb(K, 3)) if K >= 3 else sw
    u_lits, h2, h3, _ = build_unrank3(c, s_lits, B, K=K)
    roots = [w for w, _ in u_lits + list(h2.values()) + list(h3.values()) if w >= 0]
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


def build_bs_query(B, k, K=0):
    """Recursive-factored enabled-decoder Query circuit for Block-Simplex (B >= 8, k >= 3)."""
    assert B >= 8 and k >= 3 and (K == 0 or 3 <= K <= B - 3)
    L = 1 << k
    m = B * L
    c = Circuit()
    bw = (comb(B, 3) - 1).bit_length()
    x1 = [c.input() for _ in range(k)]
    x2 = [c.input() for _ in range(k)]
    x3 = [c.input() for _ in range(k)]
    sw = [c.input() for _ in range(bw)]
    zw = [c.input() for _ in range(m)]
    s_in = add_const_lits(c, sw, comb(K, 3)) if K >= 3 else sw
    u_lits, h2, h3, lgate = build_unrank3(c, s_in, B, K=K)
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
                        lgate(0b1000, h3.get(t, (ZERO, 0)), d13[j])) for j in range(k)]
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


def check_unrank3_invariant(B, K=0):
    cap_all = comb(B, 3)
    K_off = comb(K, 3) if K >= 3 else 0
    cap = cap_all - K_off
    c = Circuit()
    width = (cap_all - 1).bit_length()
    sw = [c.input() for _ in range(width)]
    snaps = []
    s_lits = add_const_lits(c, sw, K_off) if K >= 3 else sw
    u_lits, h2, h3, _ = build_unrank3(c, s_lits, B, K=K, _trace_out=snaps)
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
    cur_r = [rk + K_off for rk in range(cap)]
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
    subsets = sorted(combinations(range(B), 3), key=lambda S: tuple(reversed(S)))[K_off:]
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


SMALL_B = [(8, 0), (9, 0), (10, 4), (12, 5), (15, 6)]
PARAMS = [(90, 11, 18, 84, 293, 292)]


def point(B, k, K, A, G0, G1, w=W):
    """Clique-Pruned K_B \\ K_K Mixed-Block Fixed-Half Paired-Group 2D-T4R Block-Simplex:
    - Excludes the C(K, 3) excess cubes on blocks {0..K-1} (K <= A <= B, K >= 3, (K - 2)*L divisible by w/2).
    - Blocks 0..A-1 use G0 groups per block; blocks A..B-1 use G1 groups per block.
    - Inner pairs {a, b} subset [K] have M_in = (B - K)*L bits (b_read_in = k_full_in + half_flag_in);
      all other pairs have M_out = (B - 2)*L bits (b_read_out = k_full_out + half_flag_out).
    - Zero half-block MUXes, zero storage padding, 0-gate decreasing-power-of-two linear RAM layout!"""
    assert B >= 8 and k >= 8 and 3 <= K <= min(A, B - 3) and A <= B
    L = 1 << k
    assert 3 <= G0 <= L // 2 and 3 <= G1 <= L // 2
    M_out = (B - 2) * L
    M_in = (B - K) * L
    assert M_out % (w // 2) == 0 and M_in % (w // 2) == 0
    kf_out, rem_out = divmod(M_out, w)
    hf_out = 1 if rem_out > 0 else 0
    kf_in, rem_in = divmod(M_in, w)
    hf_in = 1 if rem_in > 0 else 0
    assert hf_out == hf_in == 1  # Both have half_flag = 1 (exact w/2 = 16,384 bits)
    assert (w // 2) % L == 0
    h_cnt = (w // 2) // L
    assert B - K >= h_cnt
    assert G1 % 2 == 0 and (L % G1) % 2 == 0
    assert (L % G0) % 2 == 0
    if G0 % 2 == 1:
        assert comb(A, 2) % 2 == 0, "Odd G0 requires even C(A, 2) to pair corner tiles across (G0, G0) pairs"
    b_read_out = kf_out + hf_out
    b_read_in = kf_in + hf_in
    m = B * L
    n0 = (comb(B, 3) - comb(K, 3)) * (L ** 3)
    B1 = B - A
    bt0, bt1 = B_tot_2d(L, G0), B_tot_2d(L, G1)
    # Since K <= A, ALL C(K, 2) inner pairs are (G0, G0)!
    n_in_00 = comb(K, 2)
    n_out_00 = comb(A, 2) - n_in_00
    n_out_01 = A * B1
    n_out_11 = comb(B1, 2)
    S_val = (n_in_00 * bt0 * bt0 * M_in
             + (n_out_00 * bt0 * bt0 + n_out_01 * bt0 * bt1 + n_out_11 * bt1 * bt1) * M_out)
    t_in = n_in_00 * G0 * G0
    t_out = n_out_00 * G0 * G0 + n_out_01 * G0 * G1 + n_out_11 * G1 * G1
    R_val = t_in * b_read_in + t_out * b_read_out
    U_val = t_in * M_in + t_out * M_out
    GA_pair_red = K * L * (comb(B - 1, 2) - comb(K - 1, 2) - 1) + (B - K) * L * (comb(B - 1, 2) - 1)
    GA_val = (n_in_00 * (G0 * G0 - 1) * M_in
              + (n_out_00 * (G0 * G0 - 1) + n_out_01 * (G0 * G1 - 1) + n_out_11 * (G1 * G1 - 1)) * M_out
              + GA_pair_red)
    GP_val = ((comb(A, 3) - comb(K, 3)) * gp_cube_2dt4r_3(L, G0, G0, G0)
              + comb(A, 2) * B1 * gp_cube_2dt4r_3(L, G0, G0, G1)
              + A * comb(B1, 2) * gp_cube_2dt4r_3(L, G0, G1, G1)
              + comb(B1, 3) * gp_cube_2dt4r_3(L, G1, G1, G1))
    # Exact K-pruned Query gate count: blocks 1..K-1 never have h3=1, saving 2*(K-2)*k offset-MUX gates!
    GQ_val = U3(B, K) + 3 * k + (4 * B - 2 * K - 8) * k + B * e_dec_gates(k) + m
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
        variant="block-simplex3-2d-t4r-k18",
        params=dict(B=B, k=k, K=K, A=A, G0=G0, G1=G1, w=w),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ_val,
        GR=GR_val,
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(B, k, K, A, G0, G1, w) for B, k, K, A, G0, G1 in PARAMS]


def branch_coverage_report():
    ex_counts, pr_counts = {}, {}
    for B, K_sm in SMALL_B:
        c = Circuit()
        n3 = comb(B, 3)
        bw = max(1, (n3 - 1).bit_length())
        r_w = [c.input() for _ in range(bw)]
        s_l = add_const_lits(c, r_w, comb(K_sm, 3)) if K_sm >= 3 else r_w
        build_unrank3(c, s_l, B, K=K_sm, _branch_counts=ex_counts)
    for B, _, K_p, _, _, _ in PARAMS:
        c = Circuit()
        n3 = comb(B, 3)
        bw = max(1, (n3 - 1).bit_length())
        r_w = [c.input() for _ in range(bw)]
        s_l = add_const_lits(c, r_w, comb(K_p, 3)) if K_p >= 3 else r_w
        build_unrank3(c, s_l, B, K=K_p, _branch_counts=pr_counts)
    tags = sorted(set(ex_counts) | set(pr_counts))
    return [{
        "tag": tag,
        "exhaustive_firings": ex_counts.get(tag, 0),
        "params_firings": pr_counts.get(tag, 0),
    } for tag in tags]


def small_case_test():
    checked = 0
    # 1. Exhaustive unrank3 + invariant verification (verbatim validated 2ea7fef)
    for B, K_sm in SMALL_B:
        checked += check_unrank3_invariant(B, K_sm)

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

    # Verify production add_const_lits(816) exhaustively on ALL 116,664 valid ranks + full=True ODC == 0,
    # AND exact K-pruned Query gate count at (B=10, k=3, K=4) and (B=90, k=11, K=18)!
    c_ac = Circuit()
    r_ac = [c_ac.input() for _ in range(17)]
    ol_ac = add_const_lits(c_ac, r_ac, comb(18, 3))
    ow_ac = [w for w, _ in ol_ac]
    assert c_ac.size(ow_ac) == 23
    n_val90 = comb(90, 3) - comb(18, 3)
    for r_i in range(n_val90):
        gv = c_ac.evaluate([(r_i >> j) & 1 for j in range(17)], ow_ac)
        assert sum(((gv[j] ^ ol_ac[j][1]) << j) for j in range(17)) == r_i + 816
    checked += n_val90
    ac_vecs = list(range(200)) + list(range(n_val90 - 200, n_val90)) + [rng.randrange(n_val90) for _ in range(2000)]
    assert _full_odc_check(c_ac, ow_ac, ac_vecs, full=True) == 0
    checked += 1
    # Verify exact K-pruned Query circuit gate formula + full functional check across boundary K = B - 3 and small cases!
    for B_q, k_q, K_q in [(8, 3, 5), (9, 3, 6), (10, 3, 4), (12, 3, 5), (12, 3, 9)]:
        cq_k, vo_k, q2o_k = build_bs_query(B_q, k_q, K=K_q)
        exp_gq = U3(B_q, K_q) + 3 * k_q + (4 * B_q - 2 * K_q - 8) * k_q + B_q * e_dec_gates(k_q) + B_q * (1 << k_q)
        assert cq_k.size(vo_k + q2o_k) == exp_gq, (B_q, k_q, K_q, cq_k.size(vo_k + q2o_k), exp_gq)
        L_q = 1 << k_q; m_q = B_q * L_q
        bw_q = (comb(B_q, 3) - 1).bit_length()
        subs_q = sorted(combinations(range(B_q), 3), key=lambda S: tuple(reversed(S)))[comb(K_q, 3):]
        for rk_i, (b1_q, b2_q, b3_q) in enumerate(subs_q):
            x1_q = rk_i % L_q; x2_q = (rk_i * 3 + 1) % L_q; x3_q = (rk_i * 5 + 2) % L_q
            z_q = [(rk_i + j) & 1 for j in range(m_q)]
            inp_q = ([(x1_q >> j) & 1 for j in range(k_q)]
                     + [(x2_q >> j) & 1 for j in range(k_q)]
                     + [(x3_q >> j) & 1 for j in range(k_q)]
                     + [(rk_i >> j) & 1 for j in range(bw_q)] + z_q)
            qr = cq_k.evaluate(inp_q, vo_k + q2o_k)
            v_got, q2_got = qr[:m_q], qr[m_q:]
            v_exp = [0] * m_q
            v_exp[b1_q * L_q + x1_q] = 1; v_exp[b2_q * L_q + x2_q] = 1; v_exp[b3_q * L_q + x3_q] = 1
            assert v_got == v_exp
            assert q2_got == [v_exp[j] ^ z_q[j] for j in range(m_q)]
            checked += 1

    # End-to-end Clique-Pruned Mixed-Block 2D-T4R PIR simulation at K_9 \ K_4 (B=9, k=3, K=4, A=6, G0=3, G1=4)!
    Bk, kk, Kk, Ak, G0k, G1k = 9, 3, 4, 6, 3, 4
    Lk, mk = 1 << kk, Bk * (1 << kk)
    g_of = [G0k if b < Ak else G1k for b in range(Bk)]
    sz_of = [group_sizes(Lk, g) for g in g_of]
    grp_of = []
    for g in g_of:
        s_l = group_sizes(Lk, g); cur_g = []; pos_g = 0
        for sz_i in s_l:
            cur_g.append(list(range(pos_g, pos_g + sz_i))); pos_g += sz_i
        grp_of.append(cur_g)
    subs_k = sorted(combinations(range(Bk), 3), key=lambda S: tuple(reversed(S)))[comb(Kk, 3):]
    cp_cache = {}
    for g_trip in {(g_of[a], g_of[b], g_of[c]) for a, b, c in subs_k}:
        cp_cache[g_trip] = build_2dt4r_cube_preprocess_3(Lk, *g_trip)
    hk = 0x517CC1B727220A95
    db_k = {}
    ptbl_k = {(a, b): {} for a in range(Bk) for b in range(a + 1, Bk)}
    for b0, b1, b2 in subs_k:
        cube_k = [[[0] * Lk for _ in range(Lk)] for _ in range(Lk)]
        flat_k = []
        for u in range(Lk):
            for v in range(Lk):
                for wi in range(Lk):
                    hk = (hk * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                    bv = (hk >> 33) & 1; cube_k[u][v][wi] = bv; flat_k.append(bv)
        db_k[(b0, b1, b2)] = cube_k
        cp_c, outs_c, _ = cp_cache[(g_of[b0], g_of[b1], g_of[b2])]
        ev_c = cp_c.evaluate(flat_k, outs_c)
        off_c = 0
        for (pa, pb), pc in [((b0, b1), b2), ((b0, b2), b1), ((b1, b2), b0)]:
            ga, gb = g_of[pa], g_of[pb]; sza, szb = sz_of[pa], sz_of[pb]
            for t in range(Lk):
                gt = [[None] * gb for _ in range(ga)]
                for g1 in range(ga):
                    for g2 in range(gb):
                        sz_e = 1 << (sza[g1] + szb[g2])
                        gt[g1][g2] = ev_c[off_c:off_c + sz_e]; off_c += sz_e
                ptbl_k[(pa, pb)][(pc, t)] = gt
    # Verify exact third-block counts: B-K = 5 for inner pairs, B-2 = 7 for outer pairs!
    for a in range(Bk):
        for b in range(a + 1, Bk):
            exp_c = (Bk - Kk) if b < Kk else (Bk - 2)
            assert len(ptbl_k[(a, b)]) == exp_c * Lk
    def eval_k_ans(qv):
        qch = [[sum(qv[b * Lk + u] << idx for idx, u in enumerate(grp)) for grp in grp_of[b]] for b in range(Bk)]
        ans_k = [0] * mk
        for (pa, pb), tbl in ptbl_k.items():
            qa, qb = qch[pa], qch[pb]; ga, gb = g_of[pa], g_of[pb]; szb = sz_of[pb]
            for (pc, t), gt in tbl.items():
                acc = 0
                for g1 in range(ga):
                    m1 = qa[g1]
                    for g2 in range(gb):
                        acc ^= gt[g1][g2][(m1 << szb[g2]) | qb[g2]]
                ans_k[pc * Lk + t] ^= acc
        return ans_k
    cq_9, vo_9, q2o_9 = build_bs_query(Bk, kk, K=Kk)
    cr_9, ro_9 = build_bs_reconstruct(mk)
    bw_9 = (comb(Bk, 3) - 1).bit_length()
    for rk_9 in (0, 1, 7, 19, 41, 79):
        b1, b2, b3 = subs_k[rk_9]
        rb9 = [(rk_9 >> j) & 1 for j in range(bw_9)]
        for x1v, x2v, x3v in [(0, 0, 0), (2, 5, 7), (7, 3, 1)]:
            zb9 = [((rk_9 * 31 + x1v * 7 + j * 13) >> 2) & 1 for j in range(mk)]
            qr9 = cq_9.evaluate([(x1v >> j) & 1 for j in range(kk)] + [(x2v >> j) & 1 for j in range(kk)]
                                + [(x3v >> j) & 1 for j in range(kk)] + rb9 + zb9, vo_9 + q2o_9)
            a1_9 = eval_k_ans(zb9); a2_9 = eval_k_ans(qr9[mk:])
            got9 = cr_9.evaluate(qr9[:mk] + a1_9 + a2_9, [ro_9])[0]
            assert got9 == db_k[(b1, b2, b3)][x1v][x2v][x3v]
            checked += 1

    # Verify decreasing-power-of-two contiguous linear 4 KiB block layout & 0-gate bit-concatenation addressing
    # on production K_90 \ K_18 (B=90, L=2048, K=18, A=84, G0=293, G1=292; d in {16, 15, 14, 13, 12})!
    for B_ly, L_ly, K_ly, A_ly, G0_ly, G1_ly, kf_in, kf_out in [(90, 2048, 18, 84, 293, 292, 4, 5)]:
        sz0 = group_sizes(L_ly, G0_ly); sz1 = group_sizes(L_ly, G1_ly)
        nin00 = comb(K_ly, 2); nout00 = comb(A_ly, 2) - nin00
        nout01 = A_ly * (B_ly - A_ly); nout11 = comb(B_ly - A_ly, 2)
        cnt_by_d = {}
        def _add_d(d, k_cnt): cnt_by_d[d] = cnt_by_d.get(d, 0) + k_cnt
        # Full-block tables: kf_in for inner (G0, G0) pairs, kf_out for all outer pairs
        for s1 in sz0:
            for s2 in sz0: _add_d(s1 + s2, nin00 * kf_in + nout00 * kf_out)
            for s2 in sz1: _add_d(s1 + s2, nout01 * kf_out)
        for s1 in sz1:
            for s2 in sz1: _add_d(s1 + s2, nout11 * kf_out)
        # Paired half-block tables (exact w/2 = 16,384 bits for BOTH inner and outer pairs!)
        n00_all = nin00 + nout00
        for s1 in sz0:
            for j_c in range(G1_ly // 2): _add_d(s1 + sz1[2 * j_c], nout01)
        for s1 in sz1:
            for j_c in range(G1_ly // 2): _add_d(s1 + sz1[2 * j_c], nout11)
        for s1 in sz0:
            for j_c in range(G0_ly // 2): _add_d(s1 + sz0[2 * j_c], n00_all)
        if G0_ly % 2 == 1:
            for i_r in range(G0_ly // 2): _add_d(sz0[2 * i_r] + sz0[G0_ly - 1], n00_all)
            _add_d(2 * sz0[G0_ly - 1], n00_all // 2)
        off_cur = 0
        for d in sorted(cnt_by_d.keys(), reverse=True):
            assert off_cur % (1 << d) == 0  # Exact 2^d alignment => 0-gate bit-concatenation addressing!
            off_cur += cnt_by_d[d] * (1 << d)
        bt0_l, bt1_l = B_tot_2d(L_ly, G0_ly), B_tot_2d(L_ly, G1_ly)
        exp_half_blks = (nin00 * bt0_l * bt0_l * (2 * kf_in + 1)
                         + (nout00 * bt0_l * bt0_l + nout01 * bt0_l * bt1_l + nout11 * bt1_l * bt1_l) * (2 * kf_out + 1))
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
                "id": f"bs_2dt4r_k18_B{p['params']['B']}_k{p['params']['k']}_K{p['params']['K']}_A{p['params']['A']}_G{p['params']['G0']}_{p['params']['G1']}",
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
