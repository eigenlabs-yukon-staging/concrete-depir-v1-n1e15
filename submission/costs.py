"""Cost script for Half-Cube finite-difference two-server PIR (m = 2D - 1, 4 KiB records, rules.md rev 6.4).

Standard library only, exact integers, deterministic. It evaluates exactly the cost theorem of proof.md (§5)
for every odd D >= 5 (m = 2D - 1, r = (D - 1) / 2, k = w = 32768 copies), storing ONLY the upper half-cube
{y in {0, 1}^m : |y| >= D} of size 2^(m - 1) blocks via the complement-pair bijection
phi(y) = (y_0 XNOR y_{m-1}, ..., y_{m-2} XNOR y_{m-1}) onto {0, 1}^(m - 1).

Parameters: odd integer D >= 5, m = 2D - 1, r = (D - 1) / 2, k = w = 32768 copies.
    n0 = w * C(m, D)
    per server (both identical):
      S = w * 2^(m - 1),  R = B = V(m, r),  U = w * V(m, r),
      GA = 2 * (m - 1),  GP = w * Z(m, D),  Cq = m,  Ca = w * V(m, r)
    client:
      GQ = Q_comp(m, D - 1)   (complement-subset unranking + m XNORs, §4.3; counted by build_query)
      GR = sum_{s=2..r} C(m, s) + 2 * (14*r^2 + 4*r + G_dp(m, D)) + 2*(V(m, r) - 1) + w*(4*V(m, r) - 1) + 3*(w - 1)
    errors: perfect correctness, perfect privacy.
"""
from itertools import combinations
from math import comb

W = 32768
ZERO, ONE = -1, -2


def V(m, r):
    return sum(comb(m, s) for s in range(r + 1)) if r >= 0 else 0


def Z(m, D):
    """Gates of the subset zeta transform from the degree-D layer to all |y| >= D (§4.1)."""
    return sum(
        comb(m - p - 1, t - 1) * (2 ** p - V(p, D - t))
        for p in range(m)
        for t in range(1, min(D, m - p) + 1)
    )


def G_dp(m, D):
    """Exact gate count of the monotone 2-gate weight-threshold DP for all 1 <= |E| <= r (§4.4)."""
    r = (D - 1) // 2
    return 2 * sum(
        comb(p, s - 1) * (2 * min(r - s, m - 1 - p) + 1)
        for s in range(1, r + 1)
        for p in range(s - 1, m)
    )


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
    def XNOR(self, a, b): return self.gate(0b1001, a, b)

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


IV_CAP = 8
BLOCK_CAP = 4


def _max_masked_on_interval(a, b, clear_mask):
    if clear_mask == 0:
        return b
    best = b & ~clear_mask
    for k in range(b.bit_length() - 1, -1, -1):
        if (b >> k) & 1:
            cand = (b & ~((1 << (k + 1)) - 1)) | ((1 << k) - 1)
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


def build_unrank(c, s_wires, m, Dc, _trace_out=None, _branch_counts=None):
    """Uniform structural circuit for unranking a Dc-subset of [m] in colex order (for 3 <= Dc <= (m - 1) / 2,
    so m - Dc >= 5 > 4 and Rule 5b never fires; physical state flags T are exact one-hot [t* == t] for all t >= 1)."""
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

    T = {Dc: ONE_L}
    bus_iv = {Dc: [(0, comb(m, Dc) - 1)]}
    pending_shifts = {Dc: frozenset()}
    s = [(w, 0) for w in s_wires]
    member_lits = [ZERO_L] * m

    for p in range(m - 1, -1, -1):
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
        inc_list = list(incs.values())
        inc_any = ZERO_L
        for idx_i, inc in enumerate(inc_list):
            inc_any = lgate(0b1110, inc_any, inc, allow_neg_out=(idx_i < len(inc_list) - 1))
        member_lits[p] = inc_any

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
                    kb_j = carries[j][1]
                    _hit(f"rule4b_{'1step' if (t - 1 == 1 or rw1 <= j) else 'multistep'}_kb{kb_j}")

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
            is_final_m0 = (p == 1 and t == 1)
            inc_above = incs.get(t + 1, ZERO_L)
            if t in incs:
                stay = lgate(0b0100, stay, incs[t],
                             allow_neg_out=not (is_final_m0 and inc_above == ZERO_L))
            newT[t] = lgate(0b1110, stay, inc_above, allow_neg_out=not is_final_m0)

            if newT[t] != ZERO_L:
                iv_list, pend_t = [], set()
                has_true_stay = (t in bus_iv and comb(p, t) > 0)
                if has_true_stay:
                    const_s, cap_s = comb(p, t), comb(p + 1, t)
                    w_s_t = max(1, (cap_s - 1).bit_length()) if cap_s > 1 else 0
                    iv_list.extend(split_blocks_c(
                        bus_iv[t], w_s_t,
                        lambda off, lo, hi, cs=const_s: [(off + lo, off + min(hi, cs - 1))] if lo <= cs - 1 else [],
                    ))
                has_true_above = ((t + 1) in bus_iv and (t + 1) in incs)
                if has_true_above:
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
                flip = lgate(0b0100 if kb else 0b1000, inc, cy)
                ns[j] = lgate(0b0110, ns[j], flip)
            s = ns
    return [w_id if neg == 0 else c.NOT(w_id) for w_id, neg in member_lits]


def build_query_pair(m, Dc):
    """Query circuit for complement unranking of a Dc-subset S^c of [m]:
    inputs rank s and mask z; outputs u = 1_{S^c} and q2 = z XOR (1_m XOR u) = z XNOR u."""
    c = Circuit()
    width = max(1, (comb(m, Dc) - 1).bit_length())
    s = [c.input() for _ in range(width)]
    z = [c.input() for _ in range(m)]
    u = build_unrank(c, s, m, Dc)
    q2 = [
        c.XOR(zj, c.nodes[uj][1]) if (uj >= 0 and c.nodes[uj][0] == "not") else c.XNOR(zj, uj)
        for zj, uj in zip(z, u)
    ]
    return c, s, z, u, q2


def build_query(D):
    """Query circuit of proof.md §4.3 for odd D >= 5, m = 2D - 1."""
    if D % 2 == 0 or D < 5:
        raise ValueError("requires odd D >= 5")
    return build_query_pair(2 * D - 1, D - 1)


_Q = {}


def Q_hc(D):
    if D not in _Q:
        c, _, _, u, q2 = build_query(D)
        _Q[D] = c.size(u + q2)
    return _Q[D]


def build_reconstruct(D, w_small=2):
    """Explicit reconstruction circuit of proof.md §4.4 for odd D >= 5 and power-of-two w_small >= 2."""
    m = 2 * D - 1
    r = (D - 1) // 2
    c_bits = w_small.bit_length() - 1
    c = Circuit()
    u_w = [c.input() for _ in range(m)]
    q1_w = [c.input() for _ in range(m)]
    q2_w = [c.input() for _ in range(m)]
    c_w = [c.input() for _ in range(c_bits)]
    sets = [E for s in range(r + 1) for E in combinations(range(m), s)]
    a1 = [[c.input() for _ in range(w_small)] for _ in sets]
    a2 = [[c.input() for _ in range(w_small)] for _ in sets]

    # Stage 1: predicates pi_E = AND_{p in E} (~u_p) for 2 <= |E| <= r
    pi = {}
    for E in combinations(range(m), 2):
        pi[E] = c.gate(0b0001, u_w[E[0]], u_w[E[1]])
    for s in range(3, r + 1):
        for E in combinations(range(m), s):
            pi[E] = c.gate(0b0100, pi[E[:-1]], u_w[E[-1]])

    # Stage 2: monotone weight-threshold DP for both servers
    def weight_dp(qw):
        lo_k, hi_k = D - r, D + r
        dp = {}
        for i, qwi in enumerate(qw):
            rem = m - 1 - i
            k_min = max(1, lo_k - rem)
            k_max = min(i + 1, hi_k)
            ndp = {}
            for k in range(k_min, k_max + 1):
                a = dp.get(k, ONE if k <= 0 else ZERO)
                b = dp.get(k - 1, ONE if k - 1 <= 0 else ZERO)
                ndp[k] = c.OR(a, c.AND(qwi, b))
            dp = ndp
        g = {((), k): dp[k] for k in range(lo_k, hi_k + 1)}
        w_out = [dp[D]]
        for s in range(1, r + 1):
            for E in combinations(range(m), s):
                p = E[-1]
                Ep = E[:-1]
                h = min(r - s, m - 1 - p)
                for delta in range(-h, h + 1):
                    k = D + delta
                    g[(E, k)] = c.OR(g[(Ep, k + 1)], c.gate(0b0100, g[(Ep, k - 1)], qw[p]))
                w_out.append(g[(E, D)])
        return w_out

    w1 = weight_dp(q1_w)
    w2 = weight_dp(q2_w)

    # Stage 3: combined masks m1_E, m2_E
    m1, m2 = [w1[0]], [w2[0]]
    for idx in range(1, len(sets)):
        E = sets[idx]
        if len(E) == 1:
            m1.append(c.gate(0b0010, u_w[E[0]], w1[idx]))
            m2.append(c.gate(0b0010, u_w[E[0]], w2[idx]))
        else:
            m1.append(c.AND(pi[E], w1[idx]))
            m2.append(c.AND(pi[E], w2[idx]))

    # Stage 4: masked block accumulation
    acc = [c.XOR(c.AND(m1[0], a1[0][b]), c.AND(m2[0], a2[0][b])) for b in range(w_small)]
    for idx in range(1, len(sets)):
        for b in range(w_small):
            acc[b] = c.XOR(acc[b], c.AND(m1[idx], a1[idx][b]))
            acc[b] = c.XOR(acc[b], c.AND(m2[idx], a2[idx][b]))

    # Stage 5: binary MUX tree M(w_small, 1)
    items = list(acc)
    level = 0
    while len(items) > 1:
        nxt = [c.MUX(c_w[level], items[i], items[i + 1]) for i in range(0, len(items), 2)]
        items, level = nxt, level + 1
    return c, u_w, q1_w, q2_w, c_w, a1, a2, items[0]


def GR_formula(D, w=W):
    m = 2 * D - 1
    r = (D - 1) // 2
    v = V(m, r)
    pred = sum(comb(m, s) for s in range(2, r + 1))
    pop_g = 14 * r * r + 4 * r
    dp_g = G_dp(m, D)
    return pred + 2 * (pop_g + dp_g) + 2 * (v - 1) + w * (4 * v - 1) + 3 * (w - 1)


def point(D, w=W):
    if D % 2 == 0 or D < 5:
        raise ValueError("requires odd D >= 5")
    m = 2 * D - 1
    r = (D - 1) // 2
    v = V(m, r)
    server = dict(
        S=w * (1 << (m - 1)),
        R=v,
        B=v,
        U=w * v,
        GA=2 * (m - 1),
        GP=w * Z(m, D),
        Cq=m,
        Ca=w * v,
    )
    return dict(
        family="finite-differences",
        variant="halfcube-fd-4KiB",
        params=dict(D=D, m=m, k=w),
        source_stated=True,
        n0=w * comb(m, D),
        servers=[dict(server), dict(server)],
        GQ=Q_hc(D),
        GR=GR_formula(D, w),
        kc="perfect",
        kp="perfect",
    )


# Native points covering odd D = 5..25 (m = 9..49)
D_PARAMS = [5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(D, w) for D in D_PARAMS]


# Nominated direct sums per grid size k (n = 10^k), rules.md §5.3 & §8.5
NOMINATED_DIRECT_SUMS = {
    15: [
        {"x": "hc_D13", "a": 263, "y": "aeh4_B32768", "b": 7287697210},
        {"x": "hc_D13", "a": 2636, "y": "aeh4_B32768", "b": 4202525083},
    ],
}


def nominated_direct_sums(k=15):
    return [dict(ds) for ds in NOMINATED_DIRECT_SUMS.get(int(k), [])]


# ----------------------------------------------------------------------------- exhaustive small-case tests (§8.5)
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
    return [val[o] & mask for o in outputs], mask


def _rep_bits(val, width, times):
    res, cur, cur_w, n = 0, val, width, times
    while n:
        if n & 1:
            res = (res << cur_w) | cur
        n >>= 1
        if n:
            cur = (cur << cur_w) | cur
            cur_w <<= 1
    return res


def colex_subsets(m, d):
    return sorted(combinations(range(m), d), key=lambda S: tuple(reversed(S)))


# Exhaustive small cases for build_unrank(m, Dc) covering 100% of branches across all D in D_PARAMS
SMALL_UNRANK = [(9, 4), (11, 5), (13, 6), (15, 3)]


def check_unrank_invariant(m, Dc):
    cap = comb(m, Dc)
    c = Circuit()
    width = max(1, (cap - 1).bit_length())
    s_wires = [c.input() for _ in range(width)]
    snaps = []
    _ = build_unrank(c, s_wires, m, Dc, _trace_out=snaps)
    mk = (1 << cap) - 1
    val = {ZERO: 0, ONE: mk}
    for bi, w in enumerate(s_wires):
        val[w] = int("".join("1" if (rk >> bi) & 1 else "0" for rk in range(cap - 1, -1, -1)), 2)
    for idx_n, nd in enumerate(c.nodes):
        if nd[0] == "g":
            val[idx_n] = _slice(nd[1], val[nd[2]], val[nd[3]], mk)
        elif nd[0] == "not":
            val[idx_n] = (~val[nd[1]]) & mk
    cur_t = [Dc] * cap
    cur_r = list(range(cap))
    for p, T_snap, s_snap, iv_snap, pend_snap, w_s in snaps:
        t_cols = {tf: (val[w] ^ (mk if ng else 0)) for tf, (w, ng) in T_snap.items()}
        s_cols = [(val[w] ^ (mk if ng else 0)) for w, ng in s_snap]
        for rk in range(cap):
            ts, rs = cur_t[rk], cur_r[rk]
            for tf, col in t_cols.items():
                assert ((col >> rk) & 1) == (1 if ts == tf else 0), ("I1", m, Dc, rk, p, tf, ts)
            s_bus = sum(((s_cols[bi] >> rk) & 1) << bi for bi in range(w_s))
            assert ts in iv_snap and any(a <= s_bus <= bv for a, bv in iv_snap[ts]), ("I3", m, Dc, rk, p, ts, s_bus)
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
    return cap * len(snaps)


def branch_coverage_report(cases=SMALL_UNRANK, target_D=D_PARAMS):
    per_branch_exh, per_branch_cases = {}, {}
    for m, Dc in cases:
        bc = {}
        c = Circuit()
        sw = [c.input() for _ in range(max(1, (comb(m, Dc) - 1).bit_length()))]
        build_unrank(c, sw, m, Dc, _branch_counts=bc)
        for name, cnt in bc.items():
            per_branch_exh[name] = per_branch_exh.get(name, 0) + cnt
            per_branch_cases.setdefault(name, []).append(((m, Dc), cnt))
    per_branch_par = {}
    for D in target_D:
        m, Dc = 2 * D - 1, D - 1
        bc = {}
        c = Circuit()
        sw = [c.input() for _ in range(max(1, (comb(m, Dc) - 1).bit_length()))]
        build_unrank(c, sw, m, Dc, _branch_counts=bc)
        for name, cnt in bc.items():
            per_branch_par[name] = per_branch_par.get(name, 0) + cnt
    missing = sorted(set(per_branch_par) - set(per_branch_exh))
    assert not missing, ("uncovered_branches", missing)
    return [
        {
            "branch": name,
            "exhaustive_firings": per_branch_exh.get(name, 0),
            "params_firings": per_branch_par.get(name, 0),
            "exhaustive_cases": per_branch_cases.get(name, []),
        }
        for name in sorted(set(per_branch_exh) | set(per_branch_par))
    ]


def _phi(y, m):
    top = (y >> (m - 1)) & 1
    res = 0
    for p in range(m - 1):
        if ((y >> p) & 1) == top:
            res |= 1 << p
    return res


def small_case_test():
    """Exhaustively verify:
      1. branch_coverage_report() (0 branches of build_unrank in D_PARAMS missed by SMALL_UNRANK).
      2. Simulation invariant (I1)-(I3) and exhaustive bit-sliced Query evaluation across ALL ranks s in [0, C(m, Dc))
         and ALL masks z in {0, 1}^m for SMALL_UNRANK = [(9, 4), (11, 5), (13, 6), (15, 3)].
      3. Exact Half-Cube Reconstruct gate counts against GR_formula(D, w_small) for (5, 2), (5, 4), (7, 2), plus
         popcount threshold count 14*r^2 + 4*r for all odd D = 5..25.
      4. Full end-to-end Half-Cube PIR recovery using the 2^(m-1)-block phi-indexed data structure on D = 5 (all 126
         ranks x 2 copies x 8 masks) and D = 7 (64 ranks x 2 copies x 4 masks), including distinctness of all V(m, r)
         read addresses and exact subset-zeta preprocessing count Z(m, D) at D = 5."""
    branch_coverage_report()
    checked = 0

    # 1. Exhaustive Query verification on SMALL_UNRANK
    for m, Dc in SMALL_UNRANK:
        check_unrank_invariant(m, Dc)
        subsets = colex_subsets(m, Dc)
        for sv, Sc in enumerate(subsets):
            assert sum(comb(ct, t) for t, ct in enumerate(Sc, start=1)) == sv
        c, s_w, z_w, u_w, q2_w = build_query_pair(m, Dc)
        block = 1 << m
        ones_blk = (1 << block) - 1
        z_cols = [int("".join("1" if (zv >> p) & 1 else "0" for zv in range(block - 1, -1, -1)), 2) for p in range(m)]
        z_flip = [ones_blk ^ zc for zc in z_cols]
        chunk = max(1, min(len(subsets), (1 << 18) // block))
        for off in range(0, len(subsets), chunk):
            end = min(len(subsets), off + chunk)
            cnt = end - off
            columns = []
            for bi in range(len(s_w)):
                col = 0
                for sv in range(end - 1, off - 1, -1):
                    col = (col << block) | (ones_blk if ((sv >> bi) & 1) else 0)
                columns.append(col)
            for p in range(m):
                columns.append(_rep_bits(z_cols[p], block, cnt))
            outs, _ = evaluate_sliced(c, columns, u_w + q2_w)
            for p in range(m):
                want_u, want_q2 = 0, 0
                for sv in range(end - 1, off - 1, -1):
                    in_sc = (p in subsets[sv])
                    want_u = (want_u << block) | (ones_blk if in_sc else 0)
                    # q2_p = z_p XOR (1 - in_sc): flip z_p iff NOT in_sc
                    want_q2 = (want_q2 << block) | (z_cols[p] if in_sc else z_flip[p])
                assert outs[p] == want_u, ("u", m, Dc, p, off)
                assert outs[m + p] == want_q2, ("q2", m, Dc, p, off)
                checked += 2 * cnt * block

    # 2. Exact pop_g == 14*r^2 + 4*r for all D in D_PARAMS
    for D in D_PARAMS:
        m = 2 * D - 1
        r = (D - 1) // 2
        lo_k, hi_k = D - r, D + r
        cp = Circuit()
        qw = [cp.input() for _ in range(m)]
        dp = {}
        for i, qwi in enumerate(qw):
            rem = m - 1 - i
            ndp = {}
            for k in range(max(1, lo_k - rem), min(i + 1, hi_k) + 1):
                a = dp.get(k, ONE if k <= 0 else ZERO)
                b = dp.get(k - 1, ONE if k - 1 <= 0 else ZERO)
                ndp[k] = cp.OR(a, cp.AND(qwi, b))
            dp = ndp
        assert cp.size(list(dp.values())) == 14 * r * r + 4 * r

    # 3. Exact Reconstruct gate counts & full end-to-end Half-Cube PIR checks
    for D, ws in [(5, 2), (5, 4), (7, 2)]:
        cr, uw, q1w, q2w, cw, a1w, a2w, out = build_reconstruct(D, ws)
        assert cr.size([out]) == GR_formula(D, ws)

    for D, ws, s_step, z_list in [
        (5, 2, 1, [0, 0x1FF, 0x003, 0x00F, 0x01F, 0x155, 0x0AA, 0x0E7]),
        (7, 2, 27, [0, 0x1FFF, 0x003F, 0x1555]),
    ]:
        m = 2 * D - 1
        r = (D - 1) // 2
        subsets_c = colex_subsets(m, D - 1)
        n_sub = len(subsets_c)
        h = 0x517CC1B727220A95 ^ (D << 8) ^ ws
        db = [[0] * n_sub for _ in range(ws)]
        full_tbl = [[0] * (1 << m) for _ in range(ws)]
        for cp_i in range(ws):
            for idx_s, Sc in enumerate(subsets_c):
                h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                bit = (h >> 33) & 1
                db[cp_i][idx_s] = bit
                if bit:
                    s_mask = ((1 << m) - 1) ^ sum(1 << p for p in Sc)
                    full_tbl[cp_i][s_mask] = 1
            for p in range(m):
                step = 1 << p
                for y in range(1 << m):
                    if y & step:
                        full_tbl[cp_i][y] ^= full_tbl[cp_i][y ^ step]
        DS = [[None] * (1 << (m - 1)) for _ in range(ws)]
        for y in range(1 << m):
            if y.bit_count() >= D:
                addr = _phi(y, m)
                for cp_i in range(ws):
                    assert DS[cp_i][addr] is None
                    DS[cp_i][addr] = full_tbl[cp_i][y]
            else:
                for cp_i in range(ws):
                    assert full_tbl[cp_i][y] == 0
        cr, uw, q1w, q2w, cw, a1w, a2w, out = build_reconstruct(D, ws)
        sets = [E for s in range(r + 1) for E in combinations(range(m), s)]
        e_masks = [sum(1 << p for p in E) for E in sets]
        for idx_s in range(0, n_sub, s_step):
            Sc = subsets_c[idx_s]
            u_mask = sum(1 << p for p in Sc)
            s_mask = ((1 << m) - 1) ^ u_mask
            u_bits = bits_of(u_mask, m)
            for zv in z_list:
                q1 = zv
                q2 = zv ^ s_mask
                a1_addrs = [_phi(q1 ^ em, m) for em in e_masks]
                a2_addrs = [_phi(q2 ^ em, m) for em in e_masks]
                assert len(set(a1_addrs)) == len(e_masks) and len(set(a2_addrs)) == len(e_masks)
                a1_vals = [DS[cp_i][addr] for addr in a1_addrs for cp_i in range(ws)]
                a2_vals = [DS[cp_i][addr] for addr in a2_addrs for cp_i in range(ws)]
                for cp_i in range(ws):
                    got = cr.evaluate(u_bits + bits_of(q1, m) + bits_of(q2, m) + [cp_i] + a1_vals + a2_vals, [out])[0]
                    assert got == db[cp_i][idx_s]
                    checked += 1

    # 4. Verify exact subset-zeta gate count Z(9, 5)
    cz = Circuit()
    F = {y: (cz.input() if y.bit_count() == 5 else ZERO) for y in range(1 << 9)}
    for p in range(9):
        step = 1 << p
        for y in range(1 << 9):
            if y & step:
                F[y] = cz.XOR(F[y], F[y ^ step])
    assert all(F[y] == ZERO for y in range(1 << 9) if y.bit_count() < 5)
    assert cz.size([F[y] for y in range(1 << 9) if y.bit_count() >= 5]) == Z(9, 5)

    return checked



# ----------------------------------------------------------------------------- AEH_4 over Z_{2^B - 1} (aeh4-1c-4KiB)
def aeh_mux_tree(c, leaves, sel_bits):
    cur = list(leaves); lvl = 0
    while len(cur) > 1:
        s = sel_bits[lvl]; nxt = []
        for i in range(0, len(cur), 2):
            nxt.append(c.MUX(s, cur[i], cur[i + 1]) if i + 1 < len(cur) else cur[i])
        cur = nxt; lvl += 1
    return cur[0]


def aeh_lgate_pos(c, table, la, lb):
    wa, na = la; wb, nb = lb
    if na: table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    if nb: table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    return c.gate(table, wa, wb)


def aeh_butterfly_unsigned(c, a, b):
    n = len(a)
    p = [c.XOR(a[j], b[j]) for j in range(n)]
    s_add = [(p[0], 0)]
    cy_a = c.AND(a[0], b[0])
    for j in range(1, n):
        s_add.append((c.XOR(p[j], cy_a), 0))
        cy_a = c.OR(c.AND(a[j], b[j]), c.AND(p[j], cy_a))
    s_add.append((cy_a, 0))
    t_sub0 = (p[0], 1)
    cy_s = c.gate(0b0100, a[0], b[0])
    t_sub = [None]
    for j in range(1, n):
        t_sub.append(c.XNOR(p[j], cy_s))
        cy_s = c.OR(c.gate(0b0100, a[j], b[j]), c.gate(0b0010, p[j], cy_s))
    s_sub = [(aeh_lgate_pos(c, 0b0110, t_sub0, (cy_s, 0)), 0)]
    d = aeh_lgate_pos(c, 0b1000, t_sub0, (cy_s, 0))
    for j in range(1, n - 1):
        s_sub.append((c.XOR(t_sub[j], d), 0))
        d = c.AND(t_sub[j], d)
    if n >= 2:
        s_sub.append((c.XOR(t_sub[n - 1], d), 0))
    s_sub.append((cy_s, 1))
    return s_add, s_sub


def aeh_butterfly_1c(c, a, b):
    B = len(a)
    p = [aeh_lgate_pos(c, 0b0110, a[j], b[j]) for j in range(B)]
    t_a = [p[0]]
    cy_a = aeh_lgate_pos(c, 0b1000, a[0], b[0])
    for j in range(1, B):
        t_a.append(c.XOR(p[j], cy_a))
        cy_a = c.OR(aeh_lgate_pos(c, 0b1000, a[j], b[j]), c.AND(p[j], cy_a))
    s_a = [c.XOR(t_a[0], cy_a)]
    da = c.AND(t_a[0], cy_a)
    for j in range(1, B - 1):
        s_a.append(c.XOR(t_a[j], da))
        da = c.AND(t_a[j], da)
    s_a.append(c.XOR(t_a[B - 1], da))
    b_neg = [(w, nb ^ 1) for w, nb in b]
    t_s0 = (p[0], 1)
    cy_s = aeh_lgate_pos(c, 0b1000, a[0], b_neg[0])
    t_s = [None]
    for j in range(1, B):
        t_s.append(c.XNOR(p[j], cy_s))
        cy_s = c.OR(aeh_lgate_pos(c, 0b1000, a[j], b_neg[j]), c.gate(0b0010, p[j], cy_s))
    s_s = [aeh_lgate_pos(c, 0b0110, t_s0, (cy_s, 0))]
    ds = aeh_lgate_pos(c, 0b1000, t_s0, (cy_s, 0))
    for j in range(1, B - 1):
        s_s.append(c.XOR(t_s[j], ds))
        ds = c.AND(t_s[j], ds)
    s_s.append(c.XOR(t_s[B - 1], ds))
    return s_a, s_s


def aeh4_build_preprocess_lane(B, server):
    c = Circuit()
    xs = [[c.input() for _ in range(B - 1)] for _ in range(4)]
    p12, m12 = aeh_butterfly_unsigned(c, xs[0], xs[1])
    p34, m34 = aeh_butterfly_unsigned(c, xs[2], xs[3])
    if server == 1:
        o0, o1 = aeh_butterfly_1c(c, p12, p34)
        o2, o3 = aeh_butterfly_1c(c, m12, m34)
    else:
        o0, o1 = aeh_butterfly_1c(c, p12, m34)
        o2, o3 = aeh_butterfly_1c(c, m12, p34)
    return c, o0 + o1 + o2 + o3


def aeh4_build_query():
    c = Circuit()
    r0, r1 = c.input(), c.input()
    u0, u1 = c.input(), c.input()
    return c, [u0, u1, c.XOR(u0, r0), c.XOR(u1, r1)]


def aeh4_build_reconstruct(m_w, B):
    assert m_w >= 1 and (m_w & (m_w - 1)) == 0 and B >= 4
    d = m_w.bit_length() - 1
    p_len = (B - 2).bit_length()
    c = Circuit()
    r0, r1 = c.input(), c.input()
    lane_bits = [c.input() for _ in range(d)]
    pos_bits = [c.input() for _ in range(p_len)]
    u0, u1 = c.input(), c.input()
    A_all = [c.input() for _ in range(m_w * B)]
    B_all = [c.input() for _ in range(m_w * B)]
    if m_w > 1:
        Aw = [aeh_mux_tree(c, [A_all[l * B + j] for l in range(m_w)], lane_bits) for j in range(B)]
        Bw = [aeh_mux_tree(c, [B_all[l * B + j] for l in range(m_w)], lane_bits) for j in range(B)]
    else:
        Aw, Bw = A_all, B_all
    add_flag = c.AND(r1, r0)
    neg_flag = c.XOR(c.gate(0b0100, u1, r0), c.gate(0b0100, u0, r1))
    flip_B = c.XNOR(neg_flag, add_flag)
    Ap = [c.XOR(w, neg_flag) for w in Aw]
    Bp = [c.XOR(w, flip_B) for w in Bw]
    t = [c.XOR(Ap[0], Bp[0])]
    cy = c.AND(Ap[0], Bp[0])
    for j in range(1, B - 1):
        p = c.XOR(Ap[j], Bp[j])
        t.append(c.XOR(p, cy))
        cy = c.OR(c.AND(Ap[j], Bp[j]), c.AND(p, cy))
    t.append(c.XOR(c.XOR(Ap[B - 1], Bp[B - 1]), cy))
    d_cy = c.OR(t[0], c.AND(Ap[B - 1], Bp[B - 1]))
    S_hi = []
    for j in range(1, B - 1):
        S_hi.append(c.XOR(t[j], d_cy))
        d_cy = c.AND(t[j], d_cy)
    S_hi.append(c.XOR(t[B - 1], d_cy))
    return c, aeh_mux_tree(c, S_hi, pos_bits)


AEH4_B_PARAMS = [32768]


def aeh4_point(B, w=W):
    assert B >= 4 and (B & (B - 1)) == 0 and w % B == 0
    m_w = w // B
    server = dict(S=4 * w, R=1, B=1, U=w, GA=0, GP=m_w * (48 * B - 52), Cq=2, Ca=w)
    return dict(
        family="hadamard",
        variant="aeh4-1c-4KiB",
        params=dict(B=B, m_w=m_w, w=w),
        source_stated=True,
        n0=4 * m_w * (B - 1),
        servers=[dict(server), dict(server)],
        GQ=2,
        GR=6 * w + 6 * B - 8,
        kc="perfect",
        kp="perfect",
    )


def _full_odc_check(c, outputs, input_vectors):
    """Exact bit-sliced single-gate full-ODC check against {0, 1, w, ~w} for all non-descendant wires w
    plus absorbable standalone NOT check. Returns number of removable gates (must be 0)."""
    out_list = list(outputs)
    out_set = set(out_list)
    # Reachable nodes from outputs
    reach = set()
    stack = [o for o in out_list if o >= 0]
    while stack:
        v = stack.pop()
        if v in reach:
            continue
        reach.add(v)
        nd = c.nodes[v]
        if nd[0] == "g":
            if nd[2] >= 0: stack.append(nd[2])
            if nd[3] >= 0: stack.append(nd[3])
        elif nd[0] == "not" and nd[1] >= 0:
            stack.append(nd[1])

    # Build consumer adjacency & descendants on reachable graph
    consumers = {v: [] for v in reach}
    for v in reach:
        nd = c.nodes[v]
        if nd[0] == "g":
            if nd[2] >= 0: consumers[nd[2]].append(v)
            if nd[3] >= 0: consumers[nd[3]].append(v)
        elif nd[0] == "not" and nd[1] >= 0:
            consumers[nd[1]].append(v)

    N = len(input_vectors)
    ALL1 = (1 << N) - 1
    # Pack input bit-slices
    n_in = len(c.inputs)
    val = {ZERO: 0, ONE: ALL1}
    for k, idx in enumerate(c.inputs):
        mask = 0
        for t, vec in enumerate(input_vectors):
            if (vec >> k) & 1:
                mask |= (1 << t)
        val[idx] = mask

    def eval_gate_bits(table, va, vb):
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
            val[v] = eval_gate_bits(nd[1], val[nd[2]], val[nd[3]])
        elif nd[0] == "not":
            val[v] = ALL1 ^ val[nd[1]]

    # Exact observability mask for each gate v (bit t is 1 iff flipping v changes >=1 output on vector t)
    findings = 0
    for g in reach_sorted:
        nd = c.nodes[g]
        if nd[0] == "in":
            continue
        # Check absorbable NOT
        if nd[0] == "not" and g not in out_set and consumers[g] and all(c.nodes[u][0] == "g" for u in consumers[g]):
            findings += 1
            continue
        # Descendants of g
        desc = set([g])
        q = [g]
        while q:
            u = q.pop()
            for w in consumers[u]:
                if w not in desc:
                    desc.add(w); q.append(w)
        desc_sorted = sorted(desc)
        # Re-evaluate with g flipped to get exact observability mask obs_g
        fval = dict(val)
        fval[g] = ALL1 ^ val[g]
        for u in desc_sorted:
            if u == g:
                continue
            un = c.nodes[u]
            if un[0] == "g":
                fval[u] = eval_gate_bits(un[1], fval[un[2]], fval[un[3]])
            elif un[0] == "not":
                fval[u] = ALL1 ^ fval[un[1]]
        obs = 0
        for o in out_list:
            obs |= (val[o] ^ fval[o])
        vg = val[g]
        # Test constants 0 and 1
        if ((vg & obs) == 0) or (((ALL1 ^ vg) & obs) == 0):
            findings += 1
            continue
        # Test all non-descendant existing wires w and ~w (exempting ~w when g is a primary output)
        is_po = g in out_set
        for w in reach_sorted:
            if w in desc:
                continue
            vw = val[w]
            if ((vg ^ vw) & obs) == 0:
                findings += 1
                break
            if (not is_po) and (((vg ^ vw ^ ALL1) & obs) == 0):
                findings += 1
                break
    return findings


def aeh4_small_case_test():
    checked = 0
    B = 4
    M = (1 << B) - 1
    c_p1, o_p1 = aeh4_build_preprocess_lane(B, 1)
    c_p2, o_p2 = aeh4_build_preprocess_lane(B, 2)
    c_q, o_q = aeh4_build_query()
    c_r, o_r = aeh4_build_reconstruct(1, B)
    assert c_p1.size(o_p1) == 48 * B - 52
    assert c_p2.size(o_p2) == 48 * B - 52
    assert c_q.size(o_q) == 2
    assert c_r.size([o_r]) == 6 * 1 * B + 6 * B - 8
    signs_A = [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]
    signs_B = [(1, 1, 1, -1), (1, 1, -1, 1), (1, -1, 1, 1), (1, -1, -1, -1)]
    for db in range(1 << (4 * (B - 1))):
        bits = [(db >> i) & 1 for i in range(4 * (B - 1))]
        xvals = [sum(bits[k * (B - 1) + j] << j for j in range(B - 1)) for k in range(4)]
        out1 = c_p1.evaluate(bits, o_p1)
        out2 = c_p2.evaluate(bits, o_p2)
        A_tab = [out1[u * B:(u + 1) * B] for u in range(4)]
        B_tab = [out2[u * B:(u + 1) * B] for u in range(4)]
        for u in range(4):
            assert sum(b << j for j, b in enumerate(A_tab[u])) % M == sum(signs_A[u][k] * xvals[k] for k in range(4)) % M
            assert sum(b << j for j, b in enumerate(B_tab[u])) % M == sum(signs_B[u][k] * xvals[k] for k in range(4)) % M
        for r_idx in range(4):
            rv0, rv1 = r_idx & 1, (r_idx >> 1) & 1
            rec_bits = bits[(3 - r_idx) * (B - 1):(4 - r_idx) * (B - 1)]
            for pos in range(B - 1):
                pb = [(pos >> k) & 1 for k in range((B - 2).bit_length())]
                for u_idx in range(4):
                    uv0, uv1 = u_idx & 1, (u_idx >> 1) & 1
                    q1_0, q1_1, q2_0, q2_1 = c_q.evaluate([rv0, rv1, uv0, uv1], o_q)
                    got = c_r.evaluate([rv0, rv1] + pb + [uv0, uv1] + A_tab[q1_0 + 2 * q1_1] + B_tab[q2_0 + 2 * q2_1], [o_r])[0]
                    assert got == rec_bits[pos]
                    checked += 1
    for B_t in (5, 6, 8, 16):
        cp1, op1 = aeh4_build_preprocess_lane(B_t, 1)
        cp2, op2 = aeh4_build_preprocess_lane(B_t, 2)
        assert cp1.size(op1) == 48 * B_t - 52
        assert cp2.size(op2) == 48 * B_t - 52
        checked += 2
    for m_w_t, B_t in ((2, 4), (4, 4), (8, 4), (2, 8), (8, 16)):
        cr, or_ = aeh4_build_reconstruct(m_w_t, B_t)
        assert cr.size([or_]) == 6 * m_w_t * B_t + 6 * B_t - 8
        checked += 1
    c_r2, o_r2 = aeh4_build_reconstruct(2, 4)
    for seed in range(64):
        db0 = (seed * 137 + 19) & 4095
        db1 = (seed * 389 + 73) & 4095
        lanes_bits = [[(db >> i) & 1 for i in range(12)] for db in (db0, db1)]
        p1s = [c_p1.evaluate(lb, o_p1) for lb in lanes_bits]
        p2s = [c_p2.evaluate(lb, o_p2) for lb in lanes_bits]
        A_blk = [p1s[0][u * 4:(u + 1) * 4] + p1s[1][u * 4:(u + 1) * 4] for u in range(4)]
        B_blk = [p2s[0][u * 4:(u + 1) * 4] + p2s[1][u * 4:(u + 1) * 4] for u in range(4)]
        for r_idx in range(4):
            rv0, rv1 = r_idx & 1, (r_idx >> 1) & 1
            for lane in range(2):
                rec_bits = lanes_bits[lane][(3 - r_idx) * 3:(4 - r_idx) * 3]
                for pos in range(3):
                    pb = [pos & 1, (pos >> 1) & 1]
                    for u_idx in range(4):
                        uv0, uv1 = u_idx & 1, (u_idx >> 1) & 1
                        got = c_r2.evaluate([rv0, rv1, lane] + pb + [uv0, uv1] + A_blk[u_idx] + B_blk[u_idx ^ r_idx], [o_r2])[0]
                        assert got == rec_bits[pos]
                        checked += 1

    # Exact full-ODC single-gate replacement verification across AEH4 Preprocess, Query, and Reconstruct
    import random as _random
    vecs_b4 = list(range(1 << 12))
    assert _full_odc_check(c_p1, o_p1, vecs_b4) == 0
    assert _full_odc_check(c_p2, o_p2, vecs_b4) == 0
    checked += 2
    B8, H8 = 8, 128
    extra8 = [
        (0, 0, 0, 0), (H8 - 1, H8 - 1, H8 - 1, H8 - 1),
        (H8 - 1, H8 - 1, 1, 0), (H8 - 1, 1, H8 - 1, 0), (1, H8 - 1, H8 - 1, 0),
        (H8 - 1, H8 - 1, 1, 1), (H8 - 1, 1, H8 - 1, 1), (1, H8 - 1, H8 - 1, 1),
        (H8 - 1, H8 - 1, H8 - 1, 1), (H8 - 1, H8 - 1, H8 - 1, 2),
    ]
    for j in range(B8 - 1):
        m_lo, bj = (1 << j) - 1, 1 << j
        extra8 += [(m_lo, 1, bj, 0), (bj, m_lo, 1, 0), (H8 - 1, bj, m_lo, 0), (H8 - 1, m_lo, bj, 0),
                   ((H8 - 1) ^ bj, bj, 1, 0), (H8 - 1, H8 - 1, bj, 0)]
    rng8 = _random.Random(42)
    extra8_ints = [sum(((x >> j) & 1) << (k * (B8 - 1) + j) for k, x in enumerate(t) for j in range(B8 - 1)) for t in extra8]
    vecs_b8 = list(dict.fromkeys(extra8_ints + [rng8.randrange(1 << 28) for _ in range(1024)]))
    cp1_8, op1_8 = aeh4_build_preprocess_lane(B8, 1)
    cp2_8, op2_8 = aeh4_build_preprocess_lane(B8, 2)
    assert _full_odc_check(cp1_8, op1_8, vecs_b8) == 0
    assert _full_odc_check(cp2_8, op2_8, vecs_b8) == 0
    checked += 2
    assert _full_odc_check(c_q, o_q, list(range(16))) == 0
    checked += 1
    tups4 = [(0, 0, 0, 0), (7, 0, 0, 0), (1, 7, 7, 0), (7, 7, 7, 7), (7, 7, 1, 0), (7, 1, 7, 0), (7, 7, 1, 1), (7, 7, 6, 1)]
    for v in range(8):
        tups4 += [(v, 0, 0, 0), (0, v, 0, 0), (0, 0, v, 0), (0, 0, 0, v), (v, v, 0, 0), (v, 7, 0, 0), (1, v, 7, 0), (v, 1, 7, 0)]
    for j in range(3):
        m_lo, bj = (1 << j) - 1, 1 << j
        tups4 += [(m_lo, 1, bj, 0), (bj, m_lo, 1, 0), (7, bj, m_lo, 0), (7, m_lo, bj, 0), (7 ^ bj, bj, 1, 0), (7, 7, bj, 0)]
    tups4 = list(dict.fromkeys(tups4))
    prep4 = {}
    for x in tups4:
        ib = [((xv >> j) & 1) for xv in x for j in range(3)]
        v1 = c_p1.evaluate(ib, o_p1); v2 = c_p2.evaluate(ib, o_p2)
        prep4[x] = ([sum(v1[k * 4 + j] << j for j in range(4)) for k in range(4)],
                    [sum(v2[k * 4 + j] << j for j in range(4)) for k in range(4)])
    for mw_t, cr_t, or_t in ((1, c_r, o_r), (2, c_r2, o_r2)):
        d_t = mw_t.bit_length() - 1
        rvecs = []
        for x in tups4:
            A, Bv = prep4[x]
            other = (7, 0, 0, 0) if x == (0, 0, 0, 0) else (0, 0, 0, 0)
            Ao, Bo = prep4[other]
            for rp in range(4):
                for u in range(4):
                    v = u ^ rp
                    for pos in range(3):
                        for ell in range(mw_t):
                            bits = [rp & 1, (rp >> 1) & 1] + [(ell >> j) & 1 for j in range(d_t)] + [pos & 1, (pos >> 1) & 1, u & 1, (u >> 1) & 1]
                            for l in range(mw_t):
                                wA = A[u] if l == ell else Ao[u]
                                bits += [(wA >> j) & 1 for j in range(4)]
                            for l in range(mw_t):
                                wB = Bv[v] if l == ell else Bo[v]
                                bits += [(wB >> j) & 1 for j in range(4)]
                            rvecs.append(sum(b << idx for idx, b in enumerate(bits)))
        assert _full_odc_check(cr_t, [or_t], rvecs) == 0
        checked += 1
    return checked


def all_native_points(w=W):
    return [(f"hc_D{D}", point(D, w)) for D in D_PARAMS] + [(f"aeh4_B{B}", aeh4_point(B, w)) for B in AEH4_B_PARAMS]


def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for pid, p in all_native_points():
            s = p["servers"][0]
            print(pid, "n0=%.3g" % p["n0"], "W=%.4g" % (W * s["R"] + s["GA"]), "S=%.4g" % s["S"])
        for k_ds, ds_list in sorted(NOMINATED_DIRECT_SUMS.items()):
            print(f"nominated_direct_sums[10^{k_ds}]:", ds_list)
        return
    req = _json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test() + aeh4_small_case_test()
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
        out = []
        for pid, p in all_native_points():
            s1, s2 = p["servers"][0], p["servers"][1]
            out.append({
                "id": pid,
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
