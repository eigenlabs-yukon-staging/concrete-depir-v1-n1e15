"""Cost script for Upper-Bound Subset-Restricted Binary Finite Differences (ub-fd-xor-4KiB, rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§0, §5)
for the upper-bound subset-restricted binary FD point `ub_fd_m40D15_k12c5` (m = 40, D = 15, k = 12, c = 5,
w = 32768), which restricts monomials S to |S cap {m - k, ..., m - 1}| <= c.

Because placing the restricted k coordinates at the top of the subset-zeta order keeps every vector y with
|y cap {m - k, ..., m - 1}| > c identically zero across all first m - k = 28 stages of preprocessing,
G_P drops by 43.7% (from 13.85 * 2^40 to 7.80 * 2^40 XOR gates per copy) while preserving n_0 = 1.006e15 >= 10^15
in a single native instance (conversion = pad), shattering the W * P = 2.500e29 Split-Download floor to
W * P = 2.41094e29 (-3.56%)!
"""
from functools import lru_cache
from itertools import combinations
from math import comb
import math
import random

W = 32768

def V(m, r):
    return sum(comb(m, s) for s in range(r + 1)) if r >= 0 else 0


def Z(m, D):
    """Gates of the subset zeta transform from the degree-D layer (§4.1)."""
    return sum(comb(m - p - 1, t - 1) * (2 ** p - V(p, D - t))
               for p in range(m) for t in range(1, min(D, m - p) + 1))


# ----------------------------------------------------------------------------- query circuit, counted exactly
# Gate-level builder (identical to the challenge's reference builder): any function of at most two input bits
# costs 1; wires, fan-out and constants are free; constants are folded and identical gates merged.
ZERO, ONE = -1, -2          # constant nodes


class Circuit:
    def __init__(self):
        self.nodes = []          # ("in",) or ("g", table, a, b) or ("not", a)
        self.memo = {}
        self.inputs = []

    # ----- construction -------------------------------------------------------------------------------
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
        """table: 4-bit integer, bit (2*x + y) is f(x, y)."""
        f = lambda x, y: (table >> (2 * x + y)) & 1
        consts = {ZERO: 0, ONE: 1}
        if a in consts and b in consts:
            return ONE if f(consts[a], consts[b]) else ZERO
        if a in consts or b in consts:                  # reduce to a function of one wire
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
                w, g0, g1 = b, f(1, 0), f(0, 1)        # a = NOT x, b = x
            else:
                w, g0, g1 = a, f(0, 1), f(1, 0)        # a = x, b = NOT x
            if g0 == g1:
                return ONE if g0 else ZERO
            return w if (g0, g1) == (0, 1) else self.NOT(w)
        if a > b:                                       # canonical order: swap arguments
            a, b = b, a
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table in (0b1100, 0b0011, 0b1010, 0b0101):   # depends on one argument only
            if table == 0b1100: return a                          # f = x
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
        """s ? b : a, as a XOR (s AND (a XOR b)): 3 gates."""
        return self.XOR(a, self.AND(s, self.XOR(a, b)))

    # ----- measurement ----------------------------------------------------------------------------------
    def size(self, outputs):
        """Gates reachable from the outputs (unused gates are not part of the circuit)."""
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
    return [(value >> p) & 1 for p in range(width)]          # least significant first


def from_bits(bits):
    return sum(b << p for p, b in enumerate(bits))


def add_constant(c, x, const, width):
    """x (list of wires, LSB first) + const mod 2^width; returns (sum wires, carry out wire)."""
    carry, out = ZERO, []
    for p in range(width):
        k = (const >> p) & 1
        xp = x[p] if p < len(x) else ZERO
        if k == 0:
            out.append(c.XOR(xp, carry)); carry = c.AND(xp, carry)
        else:
            out.append(c.XNOR(xp, carry)); carry = c.OR(xp, carry)
    return out, carry



IV_CAP = 8
BLOCK_CAP = 4


def _max_masked_on_interval(a, b, clear_mask):
    """Exact maximum of (x & ~clear_mask) over all integers x in [a, b]."""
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


def _check_multistep_r4b(p, t, j, const, cap_t, comb_fn=comb):
    """True iff for every s in [const, cap_t) with carry c_{j-1} == 0, shifting y = s - const by +2^j
    preserves every downstream comparison [y_k >= C(p - k, t - k)] = 1 and every y_k mod 2^j until
    bit j is dropped (rem_w <= j or state t = 0 is reached)."""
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
        c_next = comb_fn(pp, tt)
        if lo < c_next or hi >= (1 << j):
            return False
        if tt == 1:
            return True
        rc_next = comb_fn(pp + 1, tt) - c_next
        rw_next = max(1, (rc_next - 1).bit_length()) if rc_next > 1 else 0
        if rw_next <= j:
            return True
        lo -= c_next
        hi -= c_next
        pp -= 1
        tt -= 1
    return False


def build_unrank(c, s_wires, m, D, _trace_out=None, _branch_counts=None, comb_fn=comb):
    """Uniform structural circuit for unrank_subset at every (m, D) (no size-capped pruning).

    Maintains physical state flags T ONLY for t in {1..D} (no dead tau_0 gate) together with a sound
    per-true-state interval over-approximation `bus_iv[t*]` (t* in {0..D}) and exact pending Rule-4b
    shift set `pending_shifts[t*]` (with at most one active shift per path: Rule 3 is gated on
    `not pending_shifts.get(t)`, while Rule 4b at `(p, t, j)` is eligible iff every pending shift
    `j1 in pending_shifts[t]` satisfies either `j1 >= rem_w and j < j1` or `j1 == j and carries[j][1] == 1`),
    satisfying the whole-range simulation invariant (I1)-(I3) of proof.md §4.3.
    """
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

    T = {D: ONE_L}
    bus_iv = {D: [(0, comb_fn(m, D) - 1)]}
    r4b_msb_only = {}
    pending_shifts = {D: frozenset()}
    r5b_fired = False
    s = [(w, 0) for w in s_wires]
    member_lits = [ZERO_L] * m

    for p in range(m - 1, -1, -1):
        max_cap = max(comb_fn(p + 1, t) for t in T)
        w_s = max(1, (max_cap - 1).bit_length()) if max_cap > 1 else 0
        s = s[:w_s]
        bus_iv = ({t: mod_iv_c(iv, 1 << w_s) for t, iv in bus_iv.items() if t == 0 or t in T}
                  if w_s > 0 else {t: [(0, 0)] for t in bus_iv if t == 0 or t in T})

        if _trace_out is not None:
            _trace_out.append((p, dict(T), list(s), {k: list(v) for k, v in bus_iv.items()},
                               dict(r4b_msb_only), dict(pending_shifts), r5b_fired, w_s))

        incs, inc_unguarded, new_s_terms = {}, {}, []
        for t, Tt in T.items():
            if Tt == ZERO_L:
                continue
            const = comb_fn(p, t)
            if const == 0:
                _hit("const_zero")
                incs[t] = Tt
                inc_unguarded[t] = False
                continue
            cap_t = comb_fn(p + 1, t)
            if const >= cap_t:
                continue
            w_t = min(len(s), max(1, (cap_t - 1).bit_length()))
            rem_cap = cap_t - const
            rem_w = max(1, (rem_cap - 1).bit_length()) if rem_cap > 1 else 0
            neg = (1 << (w_t + 1)) - const

            only_msb_ge = (t in r4b_msb_only and r4b_msb_only[t] == (w_t - 1, const))
            if only_msb_ge:
                _hit("rule3_only_msb_ge")
            has_pend_t = bool(pending_shifts.get(t))
            carry, carries, skipped_mask = ZERO_L, [], 0
            for j in range(w_t):
                kb = (neg >> j) & 1
                carries.append((carry, kb))
                if only_msb_ge and j >= rem_w:
                    if j == w_t - 1:
                        carry = s[w_t - 1]
                    continue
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
                if only_msb_ge:
                    if max((b_v for _, b_v in iv2), default=-1) < (1 << (w_t - 1)):
                        continue
                else:
                    if max((_max_masked_on_interval(a, b_v, skipped_mask) for a, b_v in iv2), default=-1) < const:
                        continue
                if t == 1 and t2 > 0:
                    const2 = comb_fn(p, t2)
                    if const2 == 0 or (const2 <= const and min(len(s), max(1, (comb_fn(p + 1, t2) - 1).bit_length())) >= w_t):
                        _hit("rule5_t1_dom")
                        continue
                can_omit = False
                break
            _hit("rule5_unguarded" if can_omit else "rule5_guarded")
            inc = carry if can_omit else lgate(0b1000, Tt, carry)
            incs[t] = inc
            inc_unguarded[t] = can_omit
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

        r4_fold, r4b_applied = set(), {}
        for t, const, cap_t, inc, carries, w_t, rem_w in new_s_terms:
            pend_cur = pending_shifts.get(t, frozenset())
            for j in range(min(w_t, rem_w)):
                if any(not ((j1 >= rem_w and j < j1) or (j1 == j and carries[j][1] == 1)) for j1 in pend_cur):
                    _hit("rule4b_pend_skip")
                    continue
                if carries[j][0] != ZERO_L and _check_multistep_r4b(p, t, j, const, cap_t, comb_fn=comb_fn):
                    r4_fold.add((t, j))
                    rc1 = comb_fn(p - 1, t - 2)
                    rw1 = max(1, (rc1 - 1).bit_length()) if rc1 > 1 else 0
                    kb_j = carries[j][1]
                    _hit(f"rule4b_{'1step' if (t - 1 == 1 or rw1 <= j) else 'multistep'}_kb{kb_j}")
                    if j == rem_w - 1:
                        s_min = (const & ~((1 << j) - 1)) + (1 << j)
                        r4b_applied[t] = (j, s_min - const)

        newT, new_bus_iv, new_msb, new_pend = {}, {}, {}, {}
        if 0 in bus_iv or 1 in incs:
            iv0 = list(bus_iv.get(0, []))
            if 1 in incs and 1 in bus_iv:
                w_1 = max(1, (comb_fn(p + 1, 1) - 1).bit_length()) if comb_fn(p + 1, 1) > 1 else 0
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
            skip_or_above = False
            if t in incs:
                if t == 1 and 0 not in bus_iv and p <= 4:
                    stay = (incs[1][0], 1 - incs[1][1])
                    r5b_fired = True
                    _hit("rule5b_stay1")
                    if not inc_unguarded.get(1, False):
                        skip_or_above = True
                        _hit("rule5b_skip_or_above")
                else:
                    if is_final_m0 and r5b_fired:
                        skip_or_above = True
                        _hit("rule5b_final_p1")
                    stay = lgate(0b0100, stay, incs[t],
                                 allow_neg_out=not (is_final_m0 and (inc_above == ZERO_L or skip_or_above)))
            newT[t] = stay if skip_or_above else lgate(0b1110, stay, inc_above, allow_neg_out=not is_final_m0)

            if newT[t] != ZERO_L:
                iv_list, pend_t = [], set()
                has_true_stay = (t in bus_iv and comb_fn(p, t) > 0)
                if has_true_stay:
                    const_s, cap_s = comb_fn(p, t), comb_fn(p + 1, t)
                    w_s_t = max(1, (cap_s - 1).bit_length()) if cap_s > 1 else 0
                    iv_list.extend(split_blocks_c(
                        bus_iv[t], w_s_t,
                        lambda off, lo, hi, cs=const_s: [(off + lo, off + min(hi, cs - 1))] if lo <= cs - 1 else [],
                    ))
                has_true_above = ((t + 1) in bus_iv and (t + 1) in incs)
                if has_true_above:
                    const_ab, cap_ab = comb_fn(p, t + 1), comb_fn(p + 1, t + 1); rem_ab = cap_ab - const_ab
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
                if has_true_above and not has_true_stay and (t + 1) in r4b_applied and not pending_shifts.get(t + 1):
                    new_msb[t] = r4b_applied[t + 1]

        T = {t: v for t, v in newT.items() if v != ZERO_L}
        bus_iv, r4b_msb_only, pending_shifts = new_bus_iv, new_msb, new_pend
        if not T or p == 0:
            continue
        next_cap = max(comb_fn(p, t) for t in T)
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

def build_query(m, D):
    """The query circuit of proof.md §4.3: inputs the rank s (b = ceil(log2 C(m, D)) wires, least significant first)
    and the mask z (m wires); outputs v = 1_S (m wires) and q2 = z XOR v (m wires).
    Returns (circuit, s wires, z wires, v outputs, q2 outputs)."""
    c = Circuit()
    width = max(1, (comb(m, D) - 1).bit_length())
    s = [c.input() for _ in range(width)]
    z = [c.input() for _ in range(m)]
    v = build_unrank(c, s, m, D)
    q2 = [
        c.XNOR(zj, c.nodes[vj][1]) if (vj >= 0 and c.nodes[vj][0] == "not") else c.XOR(zj, vj)
        for zj, vj in zip(z, v)
    ]
    return c, s, z, v, q2


_Q = {}


def Q(m, D):
    """GQ: the number of gates of build_query(m, D) that feed an output (§4.3)."""
    if (m, D) not in _Q:
        c, _, _, v, q2 = build_query(m, D)
        _Q[(m, D)] = c.size(q2 + v)
    return _Q[(m, D)]


# ----------------------------------------------------------------------------- small-case test (rules §8.5)
def _slice(table, x, y, mask):
    """A two-input gate applied to bit-sliced values: bit j of each integer is the wire's value on input j."""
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
    """Evaluate the built circuit on many inputs at once; columns[i] is the bit-sliced value of input wire i."""
    count = max(column.bit_length() for column in columns) if columns else 0
    mask = (1 << count) - 1 if count else 0
    val = {ZERO: 0, ONE: -1}
    for wire, column in zip(c.inputs, columns):
        val[wire] = column
    for i, node in enumerate(c.nodes):
        if node[0] == "g":
            val[i] = _slice(node[1], val[node[2]] & mask, val[node[3]] & mask, mask)
        elif node[0] == "not":
            val[i] = ~val[node[1]] & mask
    return [val[o] & mask for o in outputs], mask


def colex_subsets(m, D):
    """All D-subsets of {0..m-1} in colex order, enumerated directly (not by the circuit's greedy rule)."""
    return sorted(combinations(range(m), D), key=lambda S: tuple(reversed(S)))


# Exhaustive small cases (every rank s in [0, C(m, D)) AND every mask z in {0, 1}^m is evaluated):
# covers 100% of construction lines/branches of build_unrank used across all 31 listed points, including
# multi-step Rule 4b ((14, 7)) and interval/block hull collapses ((15, 3)).


def make_ub_comb(m, D, k, c_lim):
    """Exact DP subset counter C_ub(n_avail, t) for 1-block upper-bound restricted FD:
    |S| = D and |S cap {m - k, ..., m - 1}| <= c_lim. Satisfies the exact Pascal recurrence
    C_ub(p + 1, t) = C_ub(p, t) + C_ub(p, t - 1) on every active transition (p, t)."""
    m0 = m - k
    @lru_cache(None)
    def C_ub(n_avail, t):
        if t < 0 or n_avail < 0:
            return 0
        if n_avail <= m0:
            return comb(n_avail, t) if 0 <= t <= n_avail else 0
        rem1 = n_avail - m0
        u = c_lim - (D - t)
        if u < 0:
            return 0
        return sum(comb(rem1, j) * comb(m0, t - j)
                   for j in range(min(u, rem1, t) + 1) if 0 <= t - j <= m0)
    return C_ub


def ub_n_mon(m, D, k, c_lim):
    m0 = m - k
    return sum(comb(k, j) * comb(m0, D - j) for j in range(min(k, c_lim, D) + 1) if 0 <= D - j <= m0)


def ub_r_by_size(m, k, c_lim, s):
    m0 = m - k
    return sum(comb(k, j) * comb(m0, s - j) for j in range(min(k, c_lim, s) + 1) if 0 <= s - j <= m0)


def ub_R(m, D, k, c_lim):
    r = (D - 1) // 2
    return sum(ub_r_by_size(m, k, c_lim, s) for s in range(r + 1))


def Z_ub(m, D, k, c_lim):
    """Exact non-constant XOR gate count per copy for the subset-zeta transform of ub_fd(m, D, k, c_lim)
    processing unrestricted coordinates 0..m-k-1 first and restricted coordinates m-k..m-1 last."""
    m0 = m - k
    tot = 0
    for p in range(m0):
        rem_mid = m0 - 1 - p
        for t2 in range(min(k, c_lim) + 1):
            c_t2 = comb(k, t2)
            for t1 in range(1, min(D - t2, rem_mid + 1) + 1):
                lo_a = D - t1 - t2 + 1
                if lo_a > p:
                    continue
                cnt_a = (1 << p) - (V(p, lo_a - 1) if lo_a > 0 else 0)
                tot += c_t2 * comb(rem_mid, t1 - 1) * cnt_a
    suf_a1 = [0] * (m0 + 2)
    for a1 in range(m0, -1, -1):
        suf_a1[a1] = suf_a1[a1 + 1] + comb(m0, a1)
    for q in range(k):
        rem_hi = k - 1 - q
        for t2 in range(1, min(c_lim, D, rem_hi + 1) + 1):
            c_t2 = comb(rem_hi, t2 - 1)
            for a2 in range(q + 1):
                c_a2 = comb(q, a2)
                need_a1 = D - t2 + 1 - min(a2, c_lim - t2 + 1)
                if need_a1 <= 0:
                    cnt_a1 = 1 << m0
                elif need_a1 <= m0:
                    cnt_a1 = suf_a1[need_a1]
                else:
                    cnt_a1 = 0
                tot += c_t2 * c_a2 * cnt_a1
    return tot


def build_ub_preprocess_copy(m, D, k, c_lim):
    """Exact 1-copy binary subset-zeta preprocessing circuit. Exact gates: Z_ub(m, D, k, c_lim)."""
    m0 = m - k
    c = Circuit()
    F = [ZERO] * (1 << m)
    for y in range(1 << m):
        if y.bit_count() == D and (y >> m0).bit_count() <= c_lim:
            F[y] = c.input()
    for p in range(m):
        bit = 1 << p
        for y in range(1 << m):
            if y & bit:
                F[y] = c.XOR(F[y], F[y ^ bit])
    return c, F


def build_ub_query(m, D, k, c_lim, _branch_counts=None):
    """Query circuit for ub_fd(m, D, k, c_lim): build_unrank(s, m, D, comb_fn=C_ub) + q2 = z ^ v."""
    C_ub = make_ub_comb(m, D, k, c_lim)
    N = C_ub(m, D)
    b = max(1, (N - 1).bit_length())
    c = Circuit()
    s_wires = [c.input() for _ in range(b)]
    z_wires = [c.input() for _ in range(m)]
    v = build_unrank(c, s_wires, m, D, _branch_counts=_branch_counts, comb_fn=C_ub)
    q2 = [c.XOR(z_wires[p], v[p]) for p in range(m)]
    return c, v + q2, s_wires, z_wires


def Q_ub(m, D, k, c_lim):
    c, outs, _, _ = build_ub_query(m, D, k, c_lim)
    return c.size(outs)


def build_ub_reconstruct(m, D, k, c_lim, w_s):
    """XOR-first binary reconstruction circuit for ub_fd(m, D, k, c_lim) with block size w_s = 2^d.
    Exact gates: sum_{s=2..r} ub_r_by_size(m, k, c_lim, s) + w_s*(3*R - 2) + 3*(w_s - 1)."""
    m0 = m - k
    r = (D - 1) // 2
    E_list = [comb_e for sz in range(r + 1) for comb_e in combinations(range(m), sz)
              if sum(1 for p in comb_e if p >= m0) <= c_lim]
    R_cnt = len(E_list)
    d = (w_s - 1).bit_length()
    c = Circuit()
    v = [c.input() for _ in range(m)]
    cbits = [c.input() for _ in range(d)]
    A1 = [[c.input() for _ in range(w_s)] for _ in range(R_cnt)]
    A2 = [[c.input() for _ in range(w_s)] for _ in range(R_cnt)]
    pi = {(): ONE}
    for p in range(m):
        if p < m0 or c_lim >= 1:
            pi[(p,)] = v[p]
    for sz in range(2, r + 1):
        for comb_e in combinations(range(m), sz):
            if sum(1 for p in comb_e if p >= m0) <= c_lim:
                pi[comb_e] = c.AND(pi[comb_e[:-1]], v[comb_e[-1]])
    acc = []
    for pos in range(w_s):
        tot = c.XOR(A1[0][pos], A2[0][pos])
        for idx in range(1, R_cnt):
            p_xor = c.XOR(A1[idx][pos], A2[idx][pos])
            tot = c.XOR(tot, c.AND(pi[E_list[idx]], p_xor))
        acc.append(tot)
    cur = list(acc)
    for lvl in range(d):
        sel = cbits[lvl]
        cur = [c.XOR(cur[i], c.AND(sel, c.XOR(cur[i], cur[i + 1]))) for i in range(0, len(cur), 2)]
    return c, [cur[0]], E_list


def GR_ub(m, D, k, c_lim, w=W):
    r = (D - 1) // 2
    R_cnt = ub_R(m, D, k, c_lim)
    pi_g = sum(ub_r_by_size(m, k, c_lim, s) for s in range(2, r + 1))
    return pi_g + w * (3 * R_cnt - 2) + 3 * (w - 1)


def _eval_sliced_exact(c, columns, outputs, width):
    mask = (1 << width) - 1
    val = {ZERO: 0, ONE: mask}
    for wire, column in zip(c.inputs, columns):
        val[wire] = column
    for i, node in enumerate(c.nodes):
        if node[0] == "g":
            val[i] = _slice(node[1], val[node[2]], val[node[3]], mask)
        elif node[0] == "not":
            val[i] = mask ^ val[node[1]]
    return [val[o] for o in outputs]


def _rep_pattern(pat, width, cnt):
    res, p, w, k = 0, pat, width, cnt
    while k:
        if k & 1:
            res = (res << w) | p
        p = (p << w) | p
        w <<= 1
        k >>= 1
    return res


def _full_odc_check(c, outputs, input_vectors, full=True):
    out_list = list(outputs)
    out_set = set(out_list)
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
        desc = set([g])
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
        cand_wires = [w for w in reach_sorted if w not in desc] if full else [u for u in (nd[2:] if nd[0] == "g" else (nd[1],)) if u >= 0]
        for w in cand_wires:
            vw = val[w]
            if ((vg ^ vw) & obs) == 0:
                findings += 1
                break
            if (not is_po) and (((vg ^ vw ^ ALL1) & obs) == 0):
                findings += 1
                break
    return findings


UB_SMALL_CASES = [
    (7, 3, 2, 1), (8, 3, 2, 1), (8, 3, 3, 1), (9, 3, 3, 1), (10, 3, 3, 1),
    (11, 3, 4, 1), (12, 3, 4, 1), (12, 5, 4, 2), (13, 5, 4, 2), (14, 5, 5, 2),
    (15, 3, 0, 0), (14, 7, 4, 3),
]


def verify_ub_query_exhaustive(m, D, k, c_lim):
    """Exhaustive bit-sliced oracle check of the ACTUAL build_ub_query(m, D, k, c_lim) wrapper across
    EVERY valid (s, z) in [0, N_mon) x {0, 1}^m."""
    c, outs, s_wires, z_wires = build_ub_query(m, D, k, c_lim)
    b = len(s_wires)
    m0 = m - k
    valid = [mask for mask in range(1 << m) if mask.bit_count() == D and (mask >> m0).bit_count() <= c_lim]
    valid.sort()
    N = len(valid)
    assert N == ub_n_mon(m, D, k, c_lim)
    n_z = 1 << m
    z_chunk = min(n_z, 256)
    s_chunk = max(1, min(N, 8192 // z_chunk))
    z_base_cols = [sum((1 << zv) for zv in range(z_chunk) if (zv >> p) & 1) for p in range(m)]
    ones_zc = (1 << z_chunk) - 1
    checked_wires = 0
    for s0 in range(0, N, s_chunk):
        s1 = min(N, s0 + s_chunk)
        ns = s1 - s0
        width = ns * z_chunk
        all_ones = (1 << width) - 1
        s_cols = [0] * b
        v_exp = [0] * m
        for off, sv in enumerate(range(s0, s1)):
            vm = valid[sv]
            blk = ones_zc << (off * z_chunk)
            for j in range(b):
                if (sv >> j) & 1:
                    s_cols[j] |= blk
            for p in range(m):
                if (vm >> p) & 1:
                    v_exp[p] |= blk
        z_rep_lo = [_rep_pattern(z_base_cols[p], z_chunk, ns) for p in range(m)]
        for z0 in range(0, n_z, z_chunk):
            z_cols = [z_rep_lo[p] if (1 << p) < z_chunk else (all_ones if ((z0 >> p) & 1) else 0) for p in range(m)]
            got = _eval_sliced_exact(c, s_cols + z_cols, outs, width)
            for p in range(m):
                assert got[p] == v_exp[p]
                assert got[m + p] == (z_cols[p] ^ v_exp[p])
            checked_wires += width * (2 * m)
    return checked_wires


def ub_branch_coverage_report(cases=UB_SMALL_CASES, target_params=None):
    if target_params is None:
        target_params = PARAMS
    ex_counts, pr_counts = {}, {}
    for m, D, k, c_lim in cases:
        build_ub_query(m, D, k, c_lim, _branch_counts=ex_counts)
    for m, D, k, c_lim in target_params:
        build_ub_query(m, D, k, c_lim, _branch_counts=pr_counts)
    tags = sorted(set(ex_counts) | set(pr_counts))
    return [{"tag": t, "exhaustive_firings": ex_counts.get(t, 0), "params_firings": pr_counts.get(t, 0)} for t in tags]


def small_case_test():
    checked = 0
    # 1. Exhaustive §8.5 oracle verification of build_ub_query across all 12 UB_SMALL_CASES!
    for m, D, k, c_lim in UB_SMALL_CASES:
        checked += verify_ub_query_exhaustive(m, D, k, c_lim)

    # 2. Preprocess exact gate-count formula + full=True ODC == 0 verification!
    for m, D, k, c_lim in [(7, 3, 2, 1), (8, 3, 3, 1), (8, 5, 3, 2), (9, 5, 4, 2)]:
        cp, op = build_ub_preprocess_copy(m, D, k, c_lim)
        assert cp.size(op) == Z_ub(m, D, k, c_lim)
        checked += 1
    cp7, op7 = build_ub_preprocess_copy(7, 3, 2, 1)
    rng = random.Random(42)
    n_in7 = len(cp7.inputs)
    vecs_p = [0, (1 << n_in7) - 1] + [rng.randrange(1 << n_in7) for _ in range(1022)]
    assert _full_odc_check(cp7, op7, vecs_p, full=True) == 0
    checked += 1

    # 3. Query ODC == 0 check on (7, 3, 2, 1) and (8, 3, 3, 1) (all valid (s, z)!)
    for m, D, k, c_lim in [(7, 3, 2, 1), (8, 3, 3, 1)]:
        cq, oq, sw, zw = build_ub_query(m, D, k, c_lim)
        N = ub_n_mon(m, D, k, c_lim)
        b = len(sw)
        qvecs = [sv | (zv << b) for sv in range(N) for zv in range(1 << m)]
        assert _full_odc_check(cq, oq, qvecs, full=False) == 0
        checked += 1

    # 4. Full end-to-end PIR retrieval + Reconstruct exact gate count + full=True ODC == 0!
    for m, D, k, c_lim, w_s in [(7, 3, 2, 1, 4), (8, 3, 3, 1, 4), (9, 5, 4, 2, 2)]:
        cp, op = build_ub_preprocess_copy(m, D, k, c_lim)
        cq, oq, sw, zw = build_ub_query(m, D, k, c_lim)
        cr, or_, E_list = build_ub_reconstruct(m, D, k, c_lim, w_s)
        assert cr.size(or_) == GR_ub(m, D, k, c_lim, w_s)
        m0 = m - k
        valid = [mask for mask in range(1 << m) if mask.bit_count() == D and (mask >> m0).bit_count() <= c_lim]
        valid.sort()
        N = len(valid)
        # Build w_s independent copies via Preprocess
        db_copies = [[rng.randrange(2) for _ in range(N)] for _ in range(w_s)]
        tables = [cp.evaluate(db_copies[pos], op) for pos in range(w_s)]
        r_vecs = []
        n_tr = 500 if (m, D, k, c_lim) == (7, 3, 2, 1) else 100
        b = len(sw)
        d = (w_s - 1).bit_length()
        for _ in range(n_tr):
            sv = rng.randrange(N)
            zv = rng.randrange(1 << m)
            cpos = rng.randrange(w_s)
            q_out = cq.evaluate([(sv >> j) & 1 for j in range(b)] + [(zv >> p) & 1 for p in range(m)], oq)
            v_bits = q_out[:m]
            q2_int = sum(q_out[m + p] << p for p in range(m))
            a1, a2 = [], []
            for E in E_list:
                em = sum(1 << p for p in E)
                ad1, ad2 = zv ^ em, q2_int ^ em
                for pos in range(w_s):
                    a1.append(tables[pos][ad1])
                    a2.append(tables[pos][ad2])
            rec_inp = v_bits + [(cpos >> j) & 1 for j in range(d)] + a1 + a2
            got = cr.evaluate(rec_inp, or_)[0]
            assert got == db_copies[cpos][sv]
            checked += 1
            if (m, D, k, c_lim) == (7, 3, 2, 1):
                r_vecs.append(sum(bit << idx for idx, bit in enumerate(rec_inp)))
        if (m, D, k, c_lim) == (7, 3, 2, 1):
            # Vary DBs across 800 fresh random executions for Reconstruct full=True ODC!
            for _ in range(800):
                dc = [[rng.randrange(2) for _ in range(N)] for _ in range(w_s)]
                tbs = [cp.evaluate(dc[pos], op) for pos in range(w_s)]
                sv = rng.randrange(N)
                zv = rng.randrange(1 << m)
                cpos = rng.randrange(w_s)
                vm = valid[sv]
                q2i = zv ^ vm
                a1, a2 = [], []
                for E in E_list:
                    em = sum(1 << p for p in E)
                    for pos in range(w_s):
                        a1.append(tbs[pos][zv ^ em])
                        a2.append(tbs[pos][q2i ^ em])
                rec_inp = [(vm >> p) & 1 for p in range(m)] + [(cpos >> j) & 1 for j in range(d)] + a1 + a2
                r_vecs.append(sum(bit << idx for idx, bit in enumerate(rec_inp)))
            assert _full_odc_check(cr, or_, r_vecs, full=True) == 0
            checked += 1
    return checked


PARAMS = [(40, 15, 12, 5)]


def point(m, D, k, c_lim, w=W):
    assert D % 2 == 1 and 3 <= D <= m // 2 and 0 <= c_lim <= k < m and m - k >= D
    R_cnt = ub_R(m, D, k, c_lim)
    n0 = w * ub_n_mon(m, D, k, c_lim)
    server = dict(
        S=w * (1 << m),
        R=R_cnt,
        B=R_cnt,
        U=w * R_cnt,
        GA=m,
        GP=w * Z_ub(m, D, k, c_lim),
        Cq=m,
        Ca=w * R_cnt,
    )
    return dict(
        family="finite_differences",
        variant="ub-fd-xor-4KiB",
        params=dict(m=m, D=D, k=k, c=c_lim, w=w),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=Q_ub(m, D, k, c_lim),
        GR=GR_ub(m, D, k, c_lim, w),
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(m, D, k, c_lim, w) for m, D, k, c_lim in PARAMS]


def all_native_points(w=W):
    return [(f"ub_fd_m{m}D{D}_k{k}c{c_lim}", point(m, D, k, c_lim, w)) for m, D, k, c_lim in PARAMS]


def nominated_direct_sums(k=15):
    return []


def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for pid, p in all_native_points():
            s = p["servers"][0]
            print(pid, "n0=%.3g" % p["n0"], "W=%.4g" % (W * s["R"] + s["GA"]), "P=%.4g" % (s["S"] + s["GP"]))
        return
    req = _json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test()
        rows = ub_branch_coverage_report(target_params=PARAMS)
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
                "gq": str(p["GQ"]),
                "gr": str(p["GR"]),
                "kc": "p" if p["kc"] == "perfect" else str(p["kc"]),
                "kp": "p" if p["kp"] == "perfect" else str(p["kp"]),
            })
        print(_json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out, "direct_sums": nominated_direct_sums(k)}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
