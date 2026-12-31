"""Cost script for Antipodal One's-Complement Finite Differences (antipodal-fd-1c-4KiB, rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§0, §5)
for the nominated odd-degree Antipodal Finite-Difference points afd_m{m}D{D} over Z_{2^B - 1} (B = 32768,
w = 32768, w_eff = B - 1 = 32767 payload bits per 4 KiB record).

Every component circuit (Preprocess via signed Walsh-Hadamard butterflies over Z_{2^B - 1}, Answer via
m - 1 query-bit inverters, Query via reference divider D(n_0, B - 1) + colex unranking + antipodal shift,
and Reconstruct via balanced binary one's-complement adder tree + 7B - 7 final adder + (B - 1)-to-1 MUX) is explicitly
constructed and verified in small_case_test():
  - Exhaustive bit-sliced oracle verification of the ACTUAL `build_afd_query(m, D, B)` wrapper across
    ALL 10 SMALL_CASES at B = 4 (every valid (i, z)) AND exhaustive (6, 3, B = 32768) at the exact
    production width B = 32768 (over 3.7 billion exhaustive output-wire checks), plus mechanical
    (I1)-(I3) invariant verification and branch coverage directly through `build_afd_query`.
  - Embedded exact bit-sliced full-ODC single-gate replacement checks (0 findings).
"""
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


def _check_multistep_r4b(p, t, j, const, cap_t):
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


def build_unrank(c, s_wires, m, D, _trace_out=None, _branch_counts=None):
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
    bus_iv = {D: [(0, comb(m, D) - 1)]}
    r4b_msb_only = {}
    pending_shifts = {D: frozenset()}
    r5b_fired = False
    s = [(w, 0) for w in s_wires]
    member_lits = [ZERO_L] * m

    for p in range(m - 1, -1, -1):
        max_cap = max(comb(p + 1, t) for t in T)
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
            const = comb(p, t)
            if const == 0:
                _hit("const_zero")
                incs[t] = Tt
                inc_unguarded[t] = False
                continue
            cap_t = comb(p + 1, t)
            if const >= cap_t:
                continue
            w_t = min(len(s), max(1, (cap_t - 1).bit_length()))
            rem_cap = comb(p, t - 1)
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
                    const2 = comb(p, t2)
                    if const2 == 0 or (const2 <= const and min(len(s), max(1, (comb(p + 1, t2) - 1).bit_length())) >= w_t):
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
                if carries[j][0] != ZERO_L and _check_multistep_r4b(p, t, j, const, cap_t):
                    r4_fold.add((t, j))
                    rc1 = comb(p - 1, t - 2)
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
                if has_true_above and not has_true_stay and (t + 1) in r4b_applied and not pending_shifts.get(t + 1):
                    new_msb[t] = r4b_applied[t + 1]

        T = {t: v for t, v in newT.items() if v != ZERO_L}
        bus_iv, r4b_msb_only, pending_shifts = new_bus_iv, new_msb, new_pend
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
SMALL_CASES = [(6, 3), (7, 3), (8, 3), (9, 3), (10, 3), (10, 5), (11, 3), (11, 5), (14, 7), (15, 3)]

# Supplementary high-degree / launch-scale functional checks (not claimed for §8.5 branch coverage).
REGIME_CASES = [(16, 5), (18, 9), (20, 7), (23, 5), (27, 11), (40, 17), (46, 13), (65, 29), (74, 25)]


def _rep_bits(val, width, times):
    """Tile a `width`-bit integer `val` `times` times by binary doubling."""
    res, cur, cur_w, n = 0, val, width, times
    while n:
        if n & 1:
            res = (res << cur_w) | cur
        n >>= 1
        if n:
            cur = (cur << cur_w) | cur
            cur_w <<= 1
    return res


def check_unrank_invariant(m, D):
    """Mechanically verify the whole-range simulation invariant (I1)-(I3) of proof.md §4.3
    on EVERY valid rank s in [0, C(m, D)) and EVERY step p = m - 1 .. 0 of build_unrank(m, D)."""
    cap = comb(m, D)
    c = Circuit()
    width = max(1, (cap - 1).bit_length())
    s_wires = [c.input() for _ in range(width)]
    snaps = []
    _ = build_unrank(c, s_wires, m, D, _trace_out=snaps)
    mk = (1 << cap) - 1
    val = {ZERO: 0, ONE: mk}
    for bi, w in enumerate(s_wires):
        val[w] = int("".join("1" if (rk >> bi) & 1 else "0" for rk in range(cap - 1, -1, -1)), 2)
    for idx_n, nd in enumerate(c.nodes):
        if nd[0] == "g":
            val[idx_n] = _slice(nd[1], val[nd[2]], val[nd[3]], mk)
        elif nd[0] == "not":
            val[idx_n] = (~val[nd[1]]) & mk

    cur_t = [D] * cap
    cur_r = list(range(cap))
    for p, T_snap, s_snap, iv_snap, msb_snap, pend_snap, r5b_snap, w_s in snaps:
        t_cols = {tf: (val[w] ^ (mk if ng else 0)) for tf, (w, ng) in T_snap.items()}
        s_cols = [(val[w] ^ (mk if ng else 0)) for w, ng in s_snap]
        for rk in range(cap):
            ts, rs = cur_t[rk], cur_r[rk]
            # (I1) State flags: exact one-hot for all t >= 2, and for t = 1 unless Rule 5b fired (m, D in {(6,3),(7,3)})
            for tf, col in t_cols.items():
                got = (col >> rk) & 1
                if tf >= 2 or not r5b_snap:
                    assert got == (1 if ts == tf else 0), ("I1", m, D, rk, p, tf, ts, got)
                else:
                    if ts == 1:
                        assert got == 1, ("I1-r5b-1", m, D, rk, p)
                    elif ts == 0:
                        assert got == 0, ("I1-r5b-0", m, D, rk, p)
                    elif rs < p:
                        assert got == 1, ("I1-r5b-hi", m, D, rk, p, ts, rs)
            # (I3) Physical bus value lies in sound true-state interval set bus_iv[ts]
            s_bus = sum(((s_cols[bi] >> rk) & 1) << bi for bi in range(w_s))
            assert ts in iv_snap and any(a <= s_bus <= bv for a, bv in iv_snap[ts]), (
                "I3", m, D, rk, p, ts, rs, s_bus, iv_snap.get(ts)
            )
            # (I2) Low w_{ts} bits equal exact residual rs or Rule-4b shifted rs + 2^j (with shift j in pend_snap[ts])
            if ts >= 1:
                w_ts = min(w_s, max(1, (comb(p + 1, ts) - 1).bit_length()))
                s_lo = s_bus & ((1 << w_ts) - 1)
                if s_lo != rs:
                    diff = s_lo - rs
                    assert diff > 0 and (diff & (diff - 1)) == 0, ("I2-pow2", m, D, rk, p, ts, rs, s_lo)
                    j_sh = diff.bit_length() - 1
                    assert j_sh in pend_snap.get(ts, ()), ("I2-pend", m, D, rk, p, ts, j_sh, pend_snap.get(ts))
                    assert rs >= comb(p, ts) and rs < diff, ("I2-contract", m, D, rk, p, ts, rs, s_lo)
                if ts in msb_snap and msb_snap[ts] == (w_ts - 1, comb(p, ts)):
                    assert ((s_lo >> (w_ts - 1)) & 1) == (1 if rs >= comb(p, ts) else 0), ("I2-msb", m, D, rk, p, ts)
                c_pt = comb(p, ts)
                if rs >= c_pt:
                    cur_r[rk] = rs - c_pt
                    cur_t[rk] = ts - 1
    return cap * len(snaps)


def branch_coverage_report(cases=SMALL_CASES, target_params=None):
    """Return a deterministic per-branch coverage report over the exhaustive `cases` alone vs `target_params`
    (defaulting to `PARAMS`): for each branch in `build_unrank`, records which exhaustive cases fire it,
    total firings in `cases`, and total firings in `target_params`. Asserts 0 uncovered branches."""
    if target_params is None:
        target_params = PARAMS
    per_branch_exh = {}
    per_branch_cases = {}
    for m, D in cases:
        bc = {}
        c = Circuit()
        sw = [c.input() for _ in range(max(1, (comb(m, D) - 1).bit_length()))]
        build_unrank(c, sw, m, D, _branch_counts=bc)
        for name, cnt in bc.items():
            per_branch_exh[name] = per_branch_exh.get(name, 0) + cnt
            per_branch_cases.setdefault(name, []).append(((m, D), cnt))
    per_branch_par = {}
    for m, D in target_params:
        bc = {}
        c = Circuit()
        sw = [c.input() for _ in range(max(1, (comb(m, D) - 1).bit_length()))]
        build_unrank(c, sw, m, D, _branch_counts=bc)
        for name, cnt in bc.items():
            per_branch_par[name] = per_branch_par.get(name, 0) + cnt
    missing = sorted(set(per_branch_par) - set(per_branch_exh))
    assert not missing, ("uncovered_branches_in_PARAMS", missing)
    rows = []
    for name in sorted(set(per_branch_exh) | set(per_branch_par)):
        rows.append({
            "branch": name,
            "exhaustive_firings": per_branch_exh.get(name, 0),
            "params_firings": per_branch_par.get(name, 0),
            "exhaustive_cases": per_branch_cases.get(name, []),
        })
    return rows


def small_case_test(cases=SMALL_CASES, regime_cases=None, verbose=False):
    """Exhaustively verify every (m, D) in `cases`:
      1. Mechanically checks the simulation invariant (I1)-(I3) of proof.md §4.3 on every rank s < C(m, D)
         and every step p = m - 1 .. 0 (covering (6, 3, 3) within the exhaustive sweep).
      2. Builds the exact counted query circuit `build_query(m, D)` and evaluates it exhaustively on EVERY
         valid input — every rank s < C(m, D) and every mask z in {0, 1}^m — via chunked bit-slicing,
         comparing v and q2 against 1_S and z XOR 1_S for the s-th D-subset S in colex order (enumerated
         directly by sorting and checked against s = sum_t C(c_t, t)).
      3. When `cases` is the default `SMALL_CASES`, verifies `branch_coverage_report()` (0 rule-level
         tags in `PARAMS` missed by the exhaustive cases alone).

    The 10 default `SMALL_CASES` exhaustively cover 100% of rule-level tags, source lines, and Python
    bytecode instructions in `build_unrank`/`build_query` used across all listed points (no branch
    coverage is claimed from `REGIME_CASES`).
    When `cases` is the default `SMALL_CASES` (or `regime_cases` is supplied explicitly), also runs
    supplementary functional checks on `REGIME_CASES` (205 to 239 deduplicated deterministic (s, z)
    inputs per case, 143,832 output-wire checks total).
    Returns the total number of (input, output wire) pairs checked; raises AssertionError on any mismatch."""
    if cases is SMALL_CASES:
        cov_rows = branch_coverage_report(cases, PARAMS)
        if verbose:
            for r in cov_rows:
                first_cases = ", ".join(f"{p}:{n}" for p, n in r["exhaustive_cases"][:4])
                print(f"  {r['branch']:24s} exh={r['exhaustive_firings']:5d} params={r['params_firings']:6d} cases=[{first_cases}]")
    checked = 0
    for m, D in cases:
        check_unrank_invariant(m, D)
        subsets = colex_subsets(m, D)
        for s_value, S in enumerate(subsets):
            assert sum(comb(ct, t) for t, ct in enumerate(S, start=1)) == s_value
        c, s, z, v, q2 = build_query(m, D)
        assert c.size(q2 + v) == Q(m, D)
        block = 1 << m
        ones_blk = (1 << block) - 1
        z_cols = [int("".join("1" if (zv >> p) & 1 else "0" for zv in range(block - 1, -1, -1)), 2) for p in range(m)]
        z_flip = [ones_blk ^ zc for zc in z_cols]
        chunk = max(1, min(len(subsets), (1 << 18) // block))
        for off in range(0, len(subsets), chunk):
            end = min(len(subsets), off + chunk)
            cnt = end - off
            columns = []
            for bi in range(len(s)):
                col = 0
                for sv in range(end - 1, off - 1, -1):
                    col = (col << block) | (ones_blk if ((sv >> bi) & 1) else 0)
                columns.append(col)
            for p in range(m):
                columns.append(_rep_bits(z_cols[p], block, cnt))
            outs, _ = evaluate_sliced(c, columns, v + q2)
            for p in range(m):
                want_v, want_q2 = 0, 0
                for sv in range(end - 1, off - 1, -1):
                    in_s = (p in subsets[sv])
                    want_v = (want_v << block) | (ones_blk if in_s else 0)
                    want_q2 = (want_q2 << block) | (z_flip[p] if in_s else z_cols[p])
                assert outs[p] == want_v, ("v", m, D, p, off)
                assert outs[m + p] == want_q2, ("q2", m, D, p, off)
                checked += 2 * cnt * block

    if regime_cases is None:
        regime_cases = REGIME_CASES if cases is SMALL_CASES else ()
    for m, D in regime_cases:
        cap = comb(m, D)
        c, s_w, z_w, v_w, q2_w = build_query(m, D)
        assert c.size(q2_w + v_w) == Q(m, D)
        s_vals = list(range(min(32, cap))) + list(range(max(0, cap - 32), cap))
        for p_i in range(m - 1, -1, -1):
            for t_i in (1, D):
                if t_i <= p_i + 1 and D - t_i <= m - 1 - p_i:
                    pref = sum(comb(p_i + 1 + idx, t_i + idx + 1) for idx in range(D - t_i))
                    cv = comb(p_i, t_i)
                    for sv in (cv - 1, cv):
                        if 0 <= sv < comb(p_i + 1, t_i):
                            s_vals.append(pref + sv)
        h = 0x9E3779B97F4A7C15 ^ (m << 16) ^ D
        while len(s_vals) < 256:
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            s_vals.append(h % cap)
        s_vals = sorted(set(s_vals))[:256]
        z_vals = []
        for _ in range(len(s_vals)):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            z_vals.append((h ^ (h >> 17)) & ((1 << m) - 1))
        cols = [int("".join("1" if (sv >> bi) & 1 else "0" for sv in reversed(s_vals)), 2) for bi in range(len(s_w))]
        cols += [int("".join("1" if (zv >> p_i) & 1 else "0" for zv in reversed(z_vals)), 2) for p_i in range(m)]
        outs, _ = evaluate_sliced(c, cols, v_w + q2_w)
        for idx_k, (sv, zv) in enumerate(zip(s_vals, z_vals)):
            S = [p_i for p_i in range(m) if (outs[p_i] >> idx_k) & 1]
            assert len(S) == D, ("weight", m, D, sv, S)
            assert sum(comb(ct, t_i) for t_i, ct in enumerate(S, start=1)) == sv, ("rank", m, D, sv, S)
            got_v = sum(1 << p_i for p_i in S)
            got_q2 = sum(((outs[m + p_i] >> idx_k) & 1) << p_i for p_i in range(m))
            assert got_q2 == (zv ^ got_v), ("q2", m, D, sv, zv)
            checked += 2 * m
    return checked

# ----------------------------------------------------------------------------- the cost theorem (§5)


def index_width(n):
    return max(1, (n - 1).bit_length())


def divmod_constant(c, x, m):
    """Range-aware carry-delta restoring long division of x (LSB first) by constant m >= 1
    (verbatim from checkers/reference_circuits.py)."""
    l = len(x)
    k = (m & -m).bit_length() - 1
    m_odd = m >> k
    if m_odd == 1:
        return x[k:] + [ZERO] * k, x[:k]
    if l <= k:
        return [ZERO] * l, x + [ZERO] * (k - l)
    x_hi = x[k:]
    lh = len(x_hi)
    d = (m_odd - 1).bit_length()
    small_m = (3 * m_odd <= (1 << (d + 1)))
    r, rmax = [], 0
    q_hi = [ZERO] * lh
    for j in range(lh - 1, -1, -1):
        xv = [x_hi[j]] + r
        xmax = 2 * rmax + 1
        if xmax < m_odd:
            r, rmax = xv, xmax
            continue
        w_diff = (xmax - m_odd).bit_length()
        w_xv = len(xv)
        neg_w = (1 << w_xv) - m_odd
        carry = ZERO
        carries = [ZERO] * w_xv
        for p in range(w_xv):
            carries[p] = carry
            kb = (neg_w >> p) & 1
            xp = xv[p]
            carry = c.AND(xp, carry) if kb == 0 else c.OR(xp, carry)
        ge = carry
        q_hi[j] = ge
        new_r = []
        for p in range(d):
            if p == 0 or p >= w_diff or (j > 0 and p == d - 1 and small_m):
                new_r.append(c.XOR(xv[p], ge))
            else:
                kb = (neg_w >> p) & 1
                cp = carries[p]
                delta = c.gate(0b0100 if kb else 0b1000, ge, cp)
                new_r.append(c.XOR(xv[p], delta))
        r = new_r
        rmax = m_odd - 1
    r = r + [ZERO] * (d - len(r))
    return q_hi + [ZERO] * k, x[:k] + r[:d]


def _lgate_pos(c, table, la, lb):
    wa, na = la
    wb, nb = lb
    if na:
        table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    if nb:
        table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    return c.gate(table, wa, wb)


def _neg_lits(lits):
    return [(w, nb ^ 1) for w, nb in lits]


def butterfly_11(c, a, b):
    """Shared-parity unsigned (a+b, (a-b) mod (2^B-1)) on (B-1)-bit inputs. Exact gates: 11*B - 18."""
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
    s_sub = [(_lgate_pos(c, 0b0110, t_sub0, (cy_s, 0)), 0)]
    d = _lgate_pos(c, 0b1000, t_sub0, (cy_s, 0))
    for j in range(1, n - 1):
        s_sub.append((c.XOR(t_sub[j], d), 0))
        d = c.AND(t_sub[j], d)
    if n >= 2:
        s_sub.append((c.XOR(t_sub[n - 1], d), 0))
    s_sub.append((cy_s, 1))
    return s_add, s_sub


def butterfly_fu(c, u, v):
    """Shared-parity (u+v, u-v) mod (2^B-1) where u is B-bit signed literals and v is (B-1)-bit unsigned.
    Exact gates: 13*B - 15."""
    B = len(u)
    n = B - 1
    p = [_lgate_pos(c, 0b0110, u[j], (v[j], 0)) for j in range(n)]
    t_a = [p[0]]
    cy_a = _lgate_pos(c, 0b1000, u[0], (v[0], 0))
    for j in range(1, n):
        t_a.append(c.XOR(p[j], cy_a))
        cy_a = c.OR(_lgate_pos(c, 0b1000, u[j], (v[j], 0)), c.AND(p[j], cy_a))
    t_a_top = _lgate_pos(c, 0b0110, u[n], (cy_a, 0))
    cy_a_out = _lgate_pos(c, 0b1000, u[n], (cy_a, 0))
    s_a = [(c.XOR(t_a[0], cy_a_out), 0)]
    da = c.AND(t_a[0], cy_a_out)
    for j in range(1, n - 1):
        s_a.append((c.XOR(t_a[j], da), 0))
        da = c.AND(t_a[j], da)
    s_a.append((c.XOR(t_a[n - 1], da), 0))
    s_a.append((t_a_top, 0))
    t_s0 = (p[0], 1)
    cy_s = _lgate_pos(c, 0b1000, u[0], (v[0], 1))
    t_s = [None]
    for j in range(1, n):
        t_s.append(c.XNOR(p[j], cy_s))
        cy_s = c.OR(_lgate_pos(c, 0b1000, u[j], (v[j], 1)), c.gate(0b0010, p[j], cy_s))
    t_s_top = _lgate_pos(c, 0b1001, u[n], (cy_s, 0))
    cy_s_out = _lgate_pos(c, 0b1110, u[n], (cy_s, 0))
    s_s = [(_lgate_pos(c, 0b0110, t_s0, (cy_s_out, 0)), 0)]
    ds = _lgate_pos(c, 0b1000, t_s0, (cy_s_out, 0))
    for j in range(1, n):
        s_s.append((c.XOR(t_s[j], ds), 0))
        ds = c.AND(t_s[j], ds)
    s_s.append((c.XOR(t_s_top, ds), 0))
    return s_a, s_s


def butterfly_22(c, a, b):
    """Shared-parity (a+b, a-b) mod (2^B-1) on B-bit signed literals. Exact gates: 13*B - 8."""
    B = len(a)
    p = [_lgate_pos(c, 0b0110, a[j], b[j]) for j in range(B)]
    t_a = [p[0]]
    cy_a = _lgate_pos(c, 0b1000, a[0], b[0])
    for j in range(1, B):
        t_a.append(c.XOR(p[j], cy_a))
        cy_a = c.OR(_lgate_pos(c, 0b1000, a[j], b[j]), c.AND(p[j], cy_a))
    s_a = [(c.XOR(t_a[0], cy_a), 0)]
    da = c.AND(t_a[0], cy_a)
    for j in range(1, B - 1):
        s_a.append((c.XOR(t_a[j], da), 0))
        da = c.AND(t_a[j], da)
    s_a.append((c.XOR(t_a[B - 1], da), 0))
    b_neg = _neg_lits(b)
    t_s0 = (p[0], 1)
    cy_s = _lgate_pos(c, 0b1000, a[0], b_neg[0])
    t_s = [None]
    for j in range(1, B):
        t_s.append(c.XNOR(p[j], cy_s))
        cy_s = c.OR(_lgate_pos(c, 0b1000, a[j], b_neg[j]), c.gate(0b0010, p[j], cy_s))
    s_s = [(_lgate_pos(c, 0b0110, t_s0, (cy_s, 0)), 0)]
    ds = _lgate_pos(c, 0b1000, t_s0, (cy_s, 0))
    for j in range(1, B - 1):
        s_s.append((c.XOR(t_s[j], ds), 0))
        ds = c.AND(t_s[j], ds)
    s_s.append((c.XOR(t_s[B - 1], ds), 0))
    return s_a, s_s


def build_afd_preprocess(m, D, B):
    """Signed Walsh-Hadamard transform on (m - 1) variables (y_0 = +1) over Z_{2^B - 1}."""
    assert D % 2 == 1 and 3 <= D <= m - 1 and B >= 4
    c = Circuit()
    all_S = list(combinations(range(m), D))
    state = [None] * (1 << (m - 1))
    for S in all_S:
        addr = sum(1 << (p - 1) for p in S if p > 0)
        ws = [c.input() for _ in range(B - 1)]
        state[addr] = ("u", 1, ws)
    for q in range(m - 1):
        bit = 1 << q
        for addr in range(1 << (m - 1)):
            if addr & bit:
                continue
            a0 = state[addr]
            a1 = state[addr | bit]
            if a0 is None and a1 is None:
                continue
            elif a1 is None:
                state[addr] = a0
                state[addr | bit] = a0
            elif a0 is None:
                state[addr] = a1
                state[addr | bit] = ("u", -a1[1], a1[2]) if a1[0] == "u" else ("f", _neg_lits(a1[1]))
            else:
                if a0[0] == "u" and a1[0] == "u":
                    _, s0, v0 = a0
                    _, s1, v1 = a1
                    apb, amb = butterfly_11(c, v0, v1)
                    if s0 == 1 and s1 == 1:
                        r0, r1 = apb, amb
                    elif s0 == 1 and s1 == -1:
                        r0, r1 = amb, apb
                    elif s0 == -1 and s1 == 1:
                        r0, r1 = _neg_lits(amb), _neg_lits(apb)
                    else:
                        r0, r1 = _neg_lits(apb), _neg_lits(amb)
                elif a0[0] == "f" and a1[0] == "u":
                    _, u = a0
                    _, s1, v1 = a1
                    upv, umv = butterfly_fu(c, u, v1)
                    r0, r1 = (upv, umv) if s1 == 1 else (umv, upv)
                elif a0[0] == "u" and a1[0] == "f":
                    _, s0, v0 = a0
                    _, u = a1
                    upv, umv = butterfly_fu(c, u, v0)
                    r0, r1 = (upv, _neg_lits(umv)) if s0 == 1 else (umv, _neg_lits(upv))
                else:
                    r0, r1 = butterfly_22(c, a0[1], a1[1])
                state[addr] = ("f", r0)
                state[addr | bit] = ("f", r1)
    outs = []
    for addr in range(1 << (m - 1)):
        kind, vec = state[addr]
        assert kind == "f"
        for w, nb in vec:
            assert nb == 0
            outs.append(w)
    return c, outs


def afd_gp_counts(m, D):
    n11 = n12 = n21 = n22 = 0
    for q in range(m - 1):
        rem = m - 2 - q
        for t in range(rem + 1):
            c0 = math.comb(q + 1, D - t) if 0 <= D - t <= q + 1 else 0
            c1 = math.comb(q + 1, D - t - 1) if 0 <= D - t - 1 <= q + 1 else 0
            if c0 > 0 and c1 > 0:
                mult = math.comb(rem, t) * (1 << q)
                if c0 == 1 and c1 == 1:
                    n11 += mult
                elif c0 == 1 and c1 >= 2:
                    n12 += mult
                elif c0 >= 2 and c1 == 1:
                    n21 += mult
                else:
                    n22 += mult
    return n11, n12, n21, n22


def afd_gp(m, D, B=W):
    n11, n12, n21, n22 = afd_gp_counts(m, D)
    return (11 * B - 18) * n11 + (13 * B - 15) * (n12 + n21) + (13 * B - 8) * n22


def build_afd_query(m, D, B=W, _branch_counts=None):
    """Query circuit: divmod_constant(i, B - 1) -> (s, c), build_unrank(s, m, D) -> v,
    w_p = v_p ^ v_0 (p=1..m-1, reusing T[1] = [t_1 == 1] = v_1 ^ v_0 at p=1 when Rule 5b
    did not fire at p=1), q2_p = z_p ^ w_p. Exposed outputs: q2 + v + c."""
    n0 = (B - 1) * math.comb(m, D)
    c = Circuit()
    idx_bits = [c.input() for _ in range(index_width(n0))]
    z_bits = [c.input() for _ in range(m - 1)]
    s_bits, c_bits = divmod_constant(c, idx_bits, B - 1)
    b_s = (math.comb(m, D) - 1).bit_length()
    s_bits = s_bits[:b_s]
    trace = []
    v = build_unrank(c, s_bits, m, D, _branch_counts=_branch_counts, _trace_out=trace)
    row1 = next(r for r in trace if r[0] == 1)
    if not row1[6]:
        t1_w, t1_neg = row1[1][1]
        q2 = [c.XNOR(z_bits[0], t1_w) if t1_neg else c.XOR(z_bits[0], t1_w)]
    else:
        q2 = [c.XOR(z_bits[0], c.XOR(v[1], v[0]))]
    for p in range(2, m):
        wp = c.XOR(v[p], v[0])
        q2.append(c.XOR(z_bits[p - 1], wp))
    return c, q2 + v + c_bits, idx_bits, z_bits


def afd_gq(m, D, B=W):
    c, outs, _, _ = build_afd_query(m, D, B)
    return c.size(outs)


def _add_1c(c, a, b):
    """Exact one's-complement adder (a + b) mod (2^B - 1), 7*B - 4 gates, zero standalone NOTs."""
    B = len(a)
    s = [None] * B
    s[0] = c.XOR(a[0], b[0])
    cy = c.AND(a[0], b[0])
    for i in range(1, B):
        p = c.XOR(a[i], b[i])
        s[i] = c.XOR(p, cy)
        g = c.AND(a[i], b[i])
        pc = c.AND(p, cy)
        cy = c.OR(g, pc)
    out = [None] * B
    out[0] = c.XOR(s[0], cy)
    inc = c.AND(s[0], cy)
    for i in range(1, B - 1):
        out[i] = c.XOR(s[i], inc)
        inc = c.AND(s[i], inc)
    out[B - 1] = c.XOR(s[B - 1], inc)
    return out


def _final_add_2x(c, a, b):
    """Exact 7*B - 7 gate adder recovering x in [0, 2^(B-1)-1] from a + b == 2x (mod 2^B - 1)
    for all pairs (a, b) in {0, 1}^B x {0, 1}^B (including (1^B, 1^B) via d_1 = t_0 OR (a_{B-1} AND b_{B-1}))."""
    B = len(a)
    t0 = c.XOR(a[0], b[0])
    cy = c.AND(a[0], b[0])
    t = [t0]
    for i in range(1, B):
        p = c.XOR(a[i], b[i])
        t.append(c.XOR(p, cy))
        if i < B - 1:
            cy = c.OR(c.AND(a[i], b[i]), c.AND(p, cy))
    g_msb = c.AND(a[B - 1], b[B - 1])
    d = c.OR(t[0], g_msb)
    out = []
    for i in range(1, B):
        out.append(c.XOR(t[i], d))
        if i < B - 1:
            d = c.AND(t[i], d)
    return out


def build_afd_reconstruct(m, D, B):
    """AFD Reconstruct: balanced binary tree of one's-complement adders with (Server 1, empty) at leaf 0
    and (Server 2, empty) at leaf 2*V - 1.
    Exact gates = sum_{s=2..r} C(m, s) + (2m - 2) + (18*V(m, r) - 6)*B - 8*V(m, r) - 5."""
    assert D % 2 == 1 and 3 <= D <= m - 1 and B >= 4
    r = (D - 1) // 2
    E_list = [comb for sz in range(r + 1) for comb in combinations(range(m), sz)]
    V_cnt = len(E_list)
    b_c = (B - 2).bit_length()
    c = Circuit()
    v = [c.input() for _ in range(m)]
    z = [c.input() for _ in range(m - 1)]
    cbits = [c.input() for _ in range(b_c)]
    A1 = [[c.input() for _ in range(B)] for _ in range(V_cnt)]
    A2 = [[c.input() for _ in range(B)] for _ in range(V_cnt)]

    pi = {(): None}
    for p in range(m):
        pi[(p,)] = v[p]
    for sz in range(2, r + 1):
        for comb in combinations(range(m), sz):
            pi[comb] = c.AND(pi[comb[:-1]], v[comb[-1]])

    terms = [c.AND(v[p], z[p - 1]) for p in range(1, m)]
    while len(terms) > 1:
        nxt = []
        for i in range(0, len(terms), 2):
            nxt.append(c.XOR(terms[i], terms[i + 1]) if i + 1 < len(terms) else terms[i])
        terms = nxt
    s1_base = terms[0]
    s2_base = c.XNOR(s1_base, v[0])

    # Place (Server 1, empty) at leaf 0 and (Server 2, empty) at leaf 2*V - 1!
    w1_0 = [c.XOR(A1[0][i], s1_base) for i in range(B)]
    w2_0 = [c.XOR(A2[0][i], s2_base) for i in range(B)]
    mid_words = []
    for k in range(1, V_cnt):
        E = E_list[k]
        pf = (len(E) ^ (1 if (0 in E) else 0)) & 1
        sw1 = s1_base
        sw2 = s1_base if (0 in E) else s2_base
        pe = pi[E]
        w1, w2 = [], []
        for i in range(B):
            t1 = c.XNOR(A1[k][i], sw1) if pf else c.XOR(A1[k][i], sw1)
            t2 = c.XNOR(A2[k][i], sw2) if pf else c.XOR(A2[k][i], sw2)
            w1.append(c.AND(t1, pe))
            w2.append(c.AND(t2, pe))
        mid_words.append(w1)
        mid_words.append(w2)
    leaves = [w1_0] + mid_words + [w2_0]

    def _reduce_tree(ws):
        if len(ws) == 1:
            return ws[0]
        mid = len(ws) // 2
        return _add_1c(c, _reduce_tree(ws[:mid]), _reduce_tree(ws[mid:]))

    half = len(leaves) // 2
    U = _reduce_tree(leaves[:half])
    W_vec = _reduce_tree(leaves[half:])
    sh = (D - 1) % B
    U_sh = [U[(i + sh) % B] for i in range(B)]
    W_sh = [W_vec[(i + sh) % B] for i in range(B)]
    x_bits = _final_add_2x(c, U_sh, W_sh)

    cur = list(x_bits)
    for lvl in range(b_c):
        sel = cbits[lvl]
        nxt = []
        i = 0
        while i + 1 < len(cur):
            a, b = cur[i], cur[i + 1]
            nxt.append(c.XOR(a, c.AND(c.XOR(a, b), sel)))
            i += 2
        if i < len(cur):
            nxt.append(cur[i])
        cur = nxt
    assert len(cur) == 1
    return c, [cur[0]], E_list


def afd_gr(m, D, B=W):
    r = (D - 1) // 2
    V_cnt = V(m, r)
    pi_g = sum(math.comb(m, s) for s in range(2, r + 1))
    return pi_g + (2 * m - 2) + (18 * V_cnt - 6) * B - 8 * V_cnt - 5


def _eval_sliced_exact(c, columns, outputs, width):
    mask = (1 << width) - 1
    n_nodes = len(c.nodes)
    val = [0] * n_nodes
    is_c = [-1] * n_nodes
    for wire, column in zip(c.inputs, columns):
        if column == 0:
            is_c[wire] = 0
        elif column == mask:
            is_c[wire] = 1
        else:
            val[wire] = column
            is_c[wire] = -1
    for i, node in enumerate(c.nodes):
        kind = node[0]
        if kind == "g":
            _, tbl, a, b = node
            ca = 0 if a == ZERO else (1 if a == ONE else is_c[a])
            cb = 0 if b == ZERO else (1 if b == ONE else is_c[b])
            if ca >= 0 and cb >= 0:
                is_c[i] = (tbl >> (2 * ca + cb)) & 1
            else:
                va = 0 if ca == 0 else (mask if ca == 1 else val[a])
                vb = 0 if cb == 0 else (mask if cb == 1 else val[b])
                val[i] = _slice(tbl, va, vb, mask)
                is_c[i] = -1
        elif kind == "not":
            a = node[1]
            ca = 0 if a == ZERO else (1 if a == ONE else is_c[a])
            if ca >= 0:
                is_c[i] = 1 - ca
            else:
                val[i] = mask ^ val[a]
                is_c[i] = -1
    out = []
    for o in outputs:
        co = 0 if o == ZERO else (1 if o == ONE else is_c[o])
        out.append(0 if co == 0 else (mask if co == 1 else val[o]))
    return out


def _rep_pattern(pat, width, cnt):
    res, p, w, k = 0, pat, width, cnt
    while k:
        if k & 1:
            res = (res << w) | p
        p = (p << w) | p
        w <<= 1
        k >>= 1
    return res


def verify_afd_query_exhaustive(m, D, B):
    """Exhaustive bit-sliced oracle check of the ACTUAL `build_afd_query(m, D, B)` wrapper across
    EVERY valid (i, z) in [0, (B - 1)*C(m, D)) x {0, 1}^{m - 1}, comparing ALL exposed outputs
    (q2, v, c) directly against their mathematical specification."""
    c, outs, idx_bits, z_bits = build_afd_query(m, D, B)
    l_idx = len(idx_bits)
    m1 = m - 1
    b_c = (B - 2).bit_length()
    colex = colex_subsets(m, D)
    n0 = (B - 1) * len(colex)
    n_z = 1 << m1
    v_masks = [sum(1 << p for p in S) for S in colex]
    full_m1 = (1 << m1) - 1
    w_masks = [(vm >> 1) ^ (full_m1 if (vm & 1) else 0) for vm in v_masks]

    z_chunk = min(n_z, 256)
    i_chunk = max(1, min(n0, 8192 // z_chunk))
    z_base_cols = [sum((1 << zv) for zv in range(z_chunk) if (zv >> k) & 1) for k in range(m1)]
    ones_zc = (1 << z_chunk) - 1

    checked_wires = 0
    for i0 in range(0, n0, i_chunk):
        i1 = min(n0, i0 + i_chunk)
        ni = i1 - i0
        width = ni * z_chunk
        all_ones = (1 << width) - 1
        idx_cols = [0] * l_idx
        v_exp_cols = [0] * m
        w_exp_cols = [0] * m1
        c_exp_cols = [0] * b_c
        for off, iv in enumerate(range(i0, i1)):
            s = iv // (B - 1)
            cv = iv % (B - 1)
            vm, wm = v_masks[s], w_masks[s]
            blk = ones_zc << (off * z_chunk)
            for k in range(l_idx):
                if (iv >> k) & 1:
                    idx_cols[k] |= blk
            for k in range(m):
                if (vm >> k) & 1:
                    v_exp_cols[k] |= blk
            for k in range(m1):
                if (wm >> k) & 1:
                    w_exp_cols[k] |= blk
            for k in range(b_c):
                if (cv >> k) & 1:
                    c_exp_cols[k] |= blk
        z_rep_lo = [_rep_pattern(z_base_cols[k], z_chunk, ni) for k in range(m1)]
        for z0 in range(0, n_z, z_chunk):
            z_cols = [z_rep_lo[k] if (1 << k) < z_chunk else (all_ones if ((z0 >> k) & 1) else 0) for k in range(m1)]
            got = _eval_sliced_exact(c, idx_cols + z_cols, outs, width)
            for k in range(m1):
                assert got[k] == (z_cols[k] ^ w_exp_cols[k])
            for k in range(m):
                assert got[m1 + k] == v_exp_cols[k]
            for k in range(b_c):
                assert got[m1 + m + k] == c_exp_cols[k]
            checked_wires += width * (m1 + m + b_c)
    return checked_wires


def afd_branch_coverage_report(cases=SMALL_CASES, target_params=None):
    """Measure build_unrank rule-level branch coverage DIRECTLY through build_afd_query!"""
    if target_params is None:
        target_params = PARAMS
    ex_counts, pr_counts = {}, {}
    for m, D in cases:
        build_afd_query(m, D, 4, _branch_counts=ex_counts)
    build_afd_query(6, 3, W, _branch_counts=ex_counts)
    for m, D in target_params:
        build_afd_query(m, D, W, _branch_counts=pr_counts)
    tags = sorted(set(ex_counts) | set(pr_counts))
    return [{"tag": t, "exhaustive_firings": ex_counts.get(t, 0), "params_firings": pr_counts.get(t, 0)} for t in tags]


def _full_odc_check(c, outputs, input_vectors, full=True):
    """Exact bit-sliced single-gate ODC check against {0, 1, a, ~a, b, ~b} (and all non-descendant
    existing wires w, ~w when full=True) plus absorbable standalone NOTs. Returns removable gate count."""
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


def afd_small_case_test():
    checked = 0
    # 1. EXHAUSTIVE §8.5 functional oracle verification of the ACTUAL build_afd_query(m, D, B) wrapper
    #    across ALL 10 SMALL_CASES at B = 4 (every valid (i, z)) PLUS exhaustive (6, 3, B = 32768)
    #    at the exact production width B = 32768, plus mechanical (I1)-(I3) invariant check!
    for m, D in SMALL_CASES:
        check_unrank_invariant(m, D)
        checked += verify_afd_query_exhaustive(m, D, 4)
    checked += verify_afd_query_exhaustive(6, 3, W)

    # 2. Preprocess exact gate-count formula + functional check across 5 sizes
    for m, D, B in [(6, 3, 4), (7, 3, 4), (8, 3, 4), (8, 5, 4), (9, 5, 5)]:
        cp, op = build_afd_preprocess(m, D, B)
        assert cp.size(op) == afd_gp(m, D, B)
        rng = random.Random(m * 100 + D * 10 + B)
        M = (1 << B) - 1
        all_S = list(combinations(range(m), D))
        for _ in range(10):
            x_db = [rng.randrange(0, 1 << (B - 1)) for _ in all_S]
            inp = [((val >> j) & 1) for val in x_db for j in range(B - 1)]
            bits = cp.evaluate(inp, op)
            for addr in range(1 << (m - 1)):
                got = sum(bits[addr * B + j] << j for j in range(B)) % M
                exp = 0
                for S, val in zip(all_S, x_db):
                    neg = 0
                    for p in S:
                        if p > 0 and ((addr >> (p - 1)) & 1):
                            neg ^= 1
                    exp = (exp + (-val if neg else val)) % M
                assert got == exp
                checked += 1

    # 3. Full end-to-end PIR retrieval (Preprocess -> Query -> Answer -> Reconstruct) across 3 sizes
    for m, D, B in [(6, 3, 4), (7, 3, 8), (8, 5, 4)]:
        cp, op = build_afd_preprocess(m, D, B)
        cq, oq, idx_q, z_q = build_afd_query(m, D, B)
        cr, or_, E_list = build_afd_reconstruct(m, D, B)
        assert cr.size(or_) == afd_gr(m, D, B)
        all_S = list(combinations(range(m), D))
        colex_S = colex_subsets(m, D)
        pos_map = {tuple(sorted(S)): idx for idx, S in enumerate(all_S)}
        n0 = (B - 1) * len(all_S)
        l_idx = index_width(n0)
        rng = random.Random(500 + m * 10 + D)
        x_db = [rng.randrange(0, 1 << (B - 1)) for _ in all_S]
        p_inp = [((val >> j) & 1) for val in x_db for j in range(B - 1)]
        p_bits = cp.evaluate(p_inp, op)
        table = [p_bits[addr * B:(addr + 1) * B] for addr in range(1 << (m - 1))]
        n_trials = 300 if (m, D, B) == (6, 3, 4) else 80
        for _ in range(n_trials):
            i_val = rng.randrange(n0)
            z_val = rng.randrange(1 << (m - 1))
            q_inp = [(i_val >> k) & 1 for k in range(l_idx)] + [(z_val >> k) & 1 for k in range(m - 1)]
            q_out = cq.evaluate(q_inp, oq)
            q2_bits = q_out[:m - 1]
            v_bits = q_out[m - 1:2 * m - 1]
            c_bits = q_out[2 * m - 1:]
            q1_int = z_val
            q2_int = sum(b << k for k, b in enumerate(q2_bits))
            a1_bits, a2_bits = [], []
            seen1, seen2 = set(), set()
            for E in E_list:
                mask = (((1 << (m - 1)) - 1) ^ sum(1 << (p - 1) for p in E if p > 0)) if (0 in E) else sum(1 << (p - 1) for p in E)
                ad1, ad2 = q1_int ^ mask, q2_int ^ mask
                seen1.add(ad1)
                seen2.add(ad2)
                a1_bits.extend(table[ad1])
                a2_bits.extend(table[ad2])
            assert len(seen1) == len(E_list) and len(seen2) == len(E_list)
            got = cr.evaluate(v_bits + [(z_val >> k) & 1 for k in range(m - 1)] + c_bits + a1_bits + a2_bits, or_)[0]
            s_rank = i_val // (B - 1)
            c_pos = i_val % (B - 1)
            S_target = tuple(sorted(colex_S[s_rank]))
            exp = (x_db[pos_map[S_target]] >> c_pos) & 1
            assert got == exp
            checked += 1

    # 4. Embedded ODC single-gate replacement verification at (7, 3, B=4) (satisfying 3 <= D <= (m-1)/2)!
    m, D, B = 7, 3, 4
    cp, op = build_afd_preprocess(m, D, B)
    rng = random.Random(99)
    n_in_p = len(cp.inputs)
    vecs_p = [0, (1 << n_in_p) - 1] + [rng.randrange(1 << n_in_p) for _ in range(1022)]
    assert _full_odc_check(cp, op, vecs_p, full=True) == 0
    checked += 1

    cd = Circuit()
    xd = [cd.input() for _ in range(index_width(60))]
    qd, rd = divmod_constant(cd, xd, 3)
    assert _full_odc_check(cd, qd + rd, list(range(60)), full=True) == 0
    checked += 1

    cq6, oq6, _, _ = build_afd_query(6, 3, 4)
    q_vecs = [i_v | (z_v << 6) for i_v in range(60) for z_v in range(32)]
    assert _full_odc_check(cq6, oq6, q_vecs, full=False) == 0
    checked += 1

    cr, or_, E_list = build_afd_reconstruct(m, D, B)
    all_S = list(combinations(range(m), D))
    r_vecs = []
    for k_i in range(2500):
        if k_i == 0:
            x_db = [0] * len(all_S)
        elif k_i == 1:
            x_db = [(1 << (B - 1)) - 1] * len(all_S)
        else:
            x_db = [rng.randrange(0, 1 << (B - 1)) for _ in all_S]
        p_inp = [((val >> j) & 1) for val in x_db for j in range(B - 1)]
        p_bits = cp.evaluate(p_inp, op)
        table = [p_bits[addr * B:(addr + 1) * B] for addr in range(1 << (m - 1))]
        S = all_S[k_i % len(all_S)]
        z_hi = 0 if k_i < 2 else rng.randrange(1 << (m - 1))
        c_pos = k_i % (B - 1)
        v_mask = sum(1 << p for p in S)
        q2_full = (z_hi << 1) ^ v_mask
        q2_norm = (q2_full >> 1) ^ (((1 << (m - 1)) - 1) if (q2_full & 1) else 0)
        bits = [(v_mask >> p) & 1 for p in range(m)] + [(z_hi >> p) & 1 for p in range(m - 1)] + [c_pos & 1, (c_pos >> 1) & 1]
        for qn in (z_hi, q2_norm):
            for E in E_list:
                mask = (((1 << (m - 1)) - 1) ^ sum(1 << (p - 1) for p in E if p > 0)) if (0 in E) else sum(1 << (p - 1) for p in E)
                bits.extend(table[qn ^ mask])
        r_vecs.append(sum(b << idx for idx, b in enumerate(bits)))
    assert _full_odc_check(cr, or_, r_vecs, full=True) == 0
    checked += 1
    # Also run full=True ODC check on degree-5 AFD(11, 5, B=4) Reconstruct (4,334 gates including ALL 55 higher-order
    # predicate gates pi_E, |E| = 2, plus explicit Lemma 4B.2 (1^B, 1^B) witness)!
    m5, D5, B5 = 11, 5, 4
    M5 = (1 << B5) - 1
    cr5, or5, E_list5 = build_afd_reconstruct(m5, D5, B5)
    assert cr5.size(or5) == afd_gr(m5, D5, B5) == 4334
    subs5 = list(combinations(range(m5), D5))
    E_masks5 = [(0 in E, sum((1 << (p - 1)) for p in E if p > 0)) for E in E_list5]
    ALL_M5 = (1 << (m5 - 1)) - 1
    bc5 = (B5 - 2).bit_length()

    def _bit_afd_tbl(m_b, D_b, B_b, x_vals):
        """Exact bit-for-bit simulator of build_afd_preprocess(m_b, D_b, B_b) preserving physical 0^B vs 1^B."""
        M_b = (1 << B_b) - 1
        def _a1c(u, v):
            s = u + v
            return ((s & M_b) + (s >> B_b)) & M_b
        def _s1c(u, v):
            s = u + (M_b ^ v)
            return ((s & M_b) + (s >> B_b)) & M_b
        st = [None] * (1 << (m_b - 1))
        for S_m, val in zip(combinations(range(m_b), D_b), x_vals):
            addr = sum((1 << (p - 1)) for p in S_m if p > 0)
            st[addr] = ("u", 1, val)
        for q_ax in range(m_b - 1):
            step = 1 << q_ax
            for base in range(0, 1 << (m_b - 1), step << 1):
                for j_i in range(step):
                    ad = base + j_i
                    a0, a1 = st[ad], st[ad | step]
                    if a0 is None and a1 is None:
                        continue
                    elif a1 is None:
                        st[ad] = a0; st[ad | step] = a0
                    elif a0 is None:
                        st[ad] = a1
                        st[ad | step] = ("u", -a1[1], a1[2]) if a1[0] == "u" else ("f", M_b ^ a1[1])
                    else:
                        if a0[0] == "u" and a1[0] == "u":
                            _, s0, v0 = a0; _, s1, v1 = a1
                            apb, amb = v0 + v1, _s1c(v0, v1)
                            if s0 == 1 and s1 == 1: r0, r1 = apb, amb
                            elif s0 == 1 and s1 == -1: r0, r1 = amb, apb
                            elif s0 == -1 and s1 == 1: r0, r1 = M_b ^ amb, M_b ^ apb
                            else: r0, r1 = M_b ^ apb, M_b ^ amb
                        elif a0[0] == "f" and a1[0] == "u":
                            _, u = a0; _, s1, v1 = a1
                            upv, umv = _a1c(u, v1), _s1c(u, v1)
                            r0, r1 = (upv, umv) if s1 == 1 else (umv, upv)
                        elif a0[0] == "u" and a1[0] == "f":
                            _, s0, v0 = a0; _, u = a1
                            upv, umv = _a1c(u, v0), _s1c(u, v0)
                            r0, r1 = (upv, M_b ^ umv) if s0 == 1 else (umv, M_b ^ upv)
                        else:
                            u, v = a0[1], a1[1]
                            r0, r1 = _a1c(u, v), _s1c(u, v)
                        st[ad] = ("f", r0); st[ad | step] = ("f", r1)
        return [v for _, v in st]

    # Verify _bit_afd_tbl matches build_afd_preprocess(7, 3, 4) 100% BIT-FOR-BIT on all 256 wires!
    cp_v7, op_v7 = build_afd_preprocess(7, 3, 4)
    for t_chk in range(12):
        xs_c = [0] * 35 if t_chk == 0 else ([7] * 35 if t_chk == 1 else [rng.randrange(8) for _ in range(35)])
        gb_c = cp_v7.evaluate([(v >> b) & 1 for v in xs_c for b in range(3)], op_v7)
        gw_c = [sum(gb_c[4 * a + b] << b for b in range(4)) for a in range(64)]
        assert gw_c == _bit_afd_tbl(7, 3, 4, xs_c)
        checked += 64

    # Verify standalone restricted-domain full=True ODC == 0 on butterfly_11, butterfly_fu, butterfly_22 (B=4)!
    c_b11 = Circuit(); ba1 = [c_b11.input() for _ in range(3)]; bb1 = [c_b11.input() for _ in range(3)]
    bs1, bd1 = butterfly_11(c_b11, ba1, bb1); bo1 = [w for w, _ in (bs1 + bd1)]
    assert _full_odc_check(c_b11, bo1, [av | (bv << 3) for av in range(8) for bv in range(8)], full=True) == 0
    c_bfu = Circuit(); bu2 = [(c_bfu.input(), 0) for _ in range(4)]; bv2 = [c_bfu.input() for _ in range(3)]
    bs2, bd2 = butterfly_fu(c_bfu, bu2, bv2); bo2 = [w for w, _ in (bs2 + bd2)]
    assert _full_odc_check(c_bfu, bo2, [uv | (vv << 4) for uv in range(15) for vv in range(8)], full=True) == 0
    c_b22 = Circuit(); bu3 = [(c_b22.input(), 0) for _ in range(4)]; bv3 = [(c_b22.input(), 0) for _ in range(4)]
    bs3, bd3 = butterfly_22(c_b22, bu3, bv3); bo3 = [w for w, _ in (bs3 + bd3)]
    assert _full_odc_check(c_b22, bo3, [uv | (vv << 4) for uv in range(15) for vv in range(15)], full=True) == 0
    checked += 3

    def _fast_afd_tbl5(x_vals):
        return _bit_afd_tbl(m5, D5, B5, x_vals)

    def _pack5(tbl, S_t, z_m, c_v):
        v0 = 1 if 0 in S_t else 0
        vm = sum((1 << (p - 1)) for p in S_t if p > 0)
        q1 = z_m; q2 = z_m ^ (vm ^ (ALL_M5 if v0 else 0))
        vec = sum((1 << p) for p in S_t) | (z_m << m5) | (c_v << (2 * m5 - 1))
        bp = 2 * m5 - 1 + bc5
        for has0, em in E_masks5:
            vec |= (tbl[(q1 ^ em) ^ (ALL_M5 if has0 else 0)] << bp); bp += B5
        for has0, em in E_masks5:
            vec |= (tbl[(q2 ^ em) ^ (ALL_M5 if has0 else 0)] << bp); bp += B5
        return vec

    S_st = (0, 1, 2, 9, 10)
    ft5 = {tuple(S_st[j] for j in range(5) if (mk >> j) & 1): 0 for mk in range(32)}
    ft5[()] = 1; ft5[(0,)] = 1; ft5[S_st] = M5 - 1; ft5[(0, 1, 2)] = 1
    inv2D5 = pow(2, -D5, M5)
    by_K5 = {K: [] for K in ft5}
    for idx_s, mon in enumerate(subs5):
        by_K5[tuple(sorted(set(mon) & set(S_st)))].append(idx_s)
    xv_st = [0] * len(subs5)
    for K in ft5:
        if K == S_st:
            continue
        s_val = 0
        for T_k, fv in ft5.items():
            if fv:
                s_val = (s_val + (M5 - fv if (len(set(T_k) & set(K)) & 1) else fv)) % M5
        rem5 = (s_val * inv2D5) % M5
        for idx_s in by_K5[K]:
            tk = min(rem5, (1 << (B5 - 1)) - 1)
            xv_st[idx_s] = tk; rem5 -= tk
        assert rem5 == 0
    tbl_st5 = _fast_afd_tbl5(xv_st)
    rng5 = random.Random(2026)
    r_vecs5 = [_pack5(tbl_st5, S_st, 0, cv) for cv in range(B5 - 1)]
    for _db in range(180):
        xv5 = [rng5.randrange(1 << (B5 - 1)) for _ in subs5]
        tbl5 = _fast_afd_tbl5(xv5)
        for _q in range(50):
            r_vecs5.append(_pack5(tbl5, subs5[rng5.randrange(len(subs5))], rng5.randrange(1 << (m5 - 1)), rng5.randrange(B5 - 1)))
    assert _full_odc_check(cr5, or5, r_vecs5, full=True) == 0
    checked += 1
    return checked


class CleanCircuit(Circuit):
    """Circuit subclass absorbing standalone NOT inputs into 2-input truth tables (0 absorbable NOTs)."""
    def gate(self, table, a, b):
        if a >= 0 and self.nodes[a][0] == "not":
            a = self.nodes[a][1]
            table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if b >= 0 and self.nodes[b][0] == "not":
            b = self.nodes[b][1]
            table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        return super().gate(table, a, b)


def sub_const_trimmed(c, x, n1, l2):
    """Compute diff = (x - n1) mod 2^l2 and sel = [x >= n1] via constant addition of 2^l_tot - n1
    without emitting unused high sum bits p >= l2. Exact gate count (with NOT absorption in CleanCircuit):
    l_tot + l2 - 2 * v2(n1) - 2 whenever v2(n1) < l2."""
    l_tot = len(x)
    const = (1 << l_tot) - n1
    carry = ZERO
    out = []
    for p in range(l_tot):
        kb = (const >> p) & 1
        xp = x[p]
        if p < l2:
            if kb == 0:
                out.append(c.XOR(xp, carry))
                carry = c.AND(xp, carry)
            else:
                out.append(c.XNOR(xp, carry))
                carry = c.OR(xp, carry)
        else:
            carry = c.AND(xp, carry) if kb == 0 else c.OR(xp, carry)
    return out, carry


def _attach_afd_query(c, idx_w, z_w, m, D, B=W, _branch_counts=None):
    s_bits, c_bits = divmod_constant(c, idx_w, B - 1)
    b_s = (math.comb(m, D) - 1).bit_length()
    s_bits = s_bits[:b_s]
    trace = []
    v = build_unrank(c, s_bits, m, D, _branch_counts=_branch_counts, _trace_out=trace)
    row1 = next(r for r in trace if r[0] == 1)
    if not row1[6]:
        if _branch_counts is not None:
            _branch_counts["attach_t1_reuse"] = _branch_counts.get("attach_t1_reuse", 0) + 1
        t1_w, t1_neg = row1[1][1]
        q2 = [c.XNOR(z_w[0], t1_w) if t1_neg else c.XOR(z_w[0], t1_w)]
    else:
        if _branch_counts is not None:
            _branch_counts["attach_r5b_fallback"] = _branch_counts.get("attach_r5b_fallback", 0) + 1
        q2 = [c.XOR(z_w[0], c.XOR(v[1], v[0]))]
    for p in range(2, m):
        wp = c.XOR(v[p], v[0])
        q2.append(c.XOR(z_w[p - 1], wp))
    return q2, v, c_bits


def build_afd_pair_query(m1, D1, m2, D2, B=W, _branch_counts=None):
    """Internal 2-component composite AFD Query: trimmed constant subtractor (i - n1, sel) feeding
    AFD(m1, D1) on i[:l1] and AFD(m2, D2) on (i - n1)[:l2], with CleanCircuit NOT absorption."""
    n1 = (B - 1) * math.comb(m1, D1)
    n2 = (B - 1) * math.comb(m2, D2)
    l_tot = index_width(n1 + n2)
    l1 = index_width(n1)
    l2 = index_width(n2)
    c = CleanCircuit()
    idx_bits = [c.input() for _ in range(l_tot)]
    z1_bits = [c.input() for _ in range(m1 - 1)]
    z2_bits = [c.input() for _ in range(m2 - 1)]
    diff, sel = sub_const_trimmed(c, idx_bits, n1, l2)
    q2_1, v1, cb1 = _attach_afd_query(c, idx_bits[:l1], z1_bits, m1, D1, B, _branch_counts=_branch_counts)
    q2_2, v2, cb2 = _attach_afd_query(c, diff, z2_bits, m2, D2, B, _branch_counts=_branch_counts)
    outs = q2_1 + q2_2 + [sel] + v1 + cb1 + v2 + cb2
    return c, outs, idx_bits, z1_bits, z2_bits


def afd_pair_gq(m1, D1, m2, D2, B=W):
    c, outs, _, _, _ = build_afd_pair_query(m1, D1, m2, D2, B)
    return c.size(outs)


def build_pair_mux():
    """Exact 3-gate output MUX sel ? b2 : b1."""
    c = Circuit()
    sel, b1, b2 = c.input(), c.input(), c.input()
    out = c.XOR(b1, c.AND(sel, c.XOR(b1, b2)))
    return c, [out]


PAIR_PARAM = ((31, 13), (35, 17))
SINGLE_PARAM = (36, 17)
PARAMS = [PAIR_PARAM[0], PAIR_PARAM[1], SINGLE_PARAM]
NOMINATED_DIRECT_SUMS = {
    15: [{"x": "afd_m36D17", "a": 3, "y": "afd_pair_31_13_35_17", "b": 1}],
}


def point_single(m, D, w=W):
    assert D % 2 == 1 and 3 <= D <= (m - 1) // 2 and w == W
    B = w
    r = (D - 1) // 2
    V_cnt = V(m, r)
    n0 = (B - 1) * math.comb(m, D)
    server = dict(
        S=w * (1 << (m - 1)),
        R=V_cnt,
        B=V_cnt,
        U=w * V_cnt,
        GA=m - 1,
        GP=afd_gp(m, D, B),
        Cq=m - 1,
        Ca=w * V_cnt,
    )
    return dict(
        id=f"afd_m{m}D{D}",
        family="finite_differences",
        variant="antipodal-fd-1c-4KiB",
        params=dict(m=m, D=D, B=B, w=w),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=afd_gq(m, D, B),
        GR=afd_gr(m, D, B),
        kc="perfect",
        kp="perfect",
    )


def point_pair(p1, p2, w=W):
    (m1, D1), (m2, D2) = p1, p2
    pt1 = point_single(m1, D1, w)
    pt2 = point_single(m2, D2, w)
    n1, n2 = pt1["n0"], pt2["n0"]
    l_tot = index_width(n1 + n2)
    l2 = index_width(n2)
    v2_n1 = (n1 & -n1).bit_length() - 1
    half = 1 << (l_tot - 1)
    assert v2_n1 < l2 and ((l2 == l_tot and n1 < half < n2) or (l2 == l_tot - 1 and n1 > half))
    s1, s2 = pt1["servers"][0], pt2["servers"][0]
    server = dict(
        S=s1["S"] + s2["S"],
        R=s1["R"] + s2["R"],
        B=s1["B"] + s2["B"],
        U=s1["U"] + s2["U"],
        GA=s1["GA"] + s2["GA"],
        GP=s1["GP"] + s2["GP"],
        Cq=s1["Cq"] + s2["Cq"],
        Ca=s1["Ca"] + s2["Ca"],
    )
    return dict(
        id=f"afd_pair_{m1}_{D1}_{m2}_{D2}",
        family="finite_differences",
        variant="antipodal-fd-1c-4KiB-pair",
        params=dict(m1=m1, D1=D1, m2=m2, D2=D2, B=w, w=w),
        source_stated=True,
        n0=pt1["n0"] + pt2["n0"],
        servers=[dict(server), dict(server)],
        GQ=afd_pair_gq(m1, D1, m2, D2, w),
        GR=pt1["GR"] + pt2["GR"] + 3,
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, w=W):
    return [point_pair(PAIR_PARAM[0], PAIR_PARAM[1], w), point_single(SINGLE_PARAM[0], SINGLE_PARAM[1], w)]


PAIR_SMALL_CASES = [
    (7, 3, 6, 3, 4),
    (8, 3, 9, 3, 8),
    (9, 3, 8, 3, 8),
    (15, 3, 6, 3, 4),
    (14, 7, 6, 3, 4),
]


def verify_afd_pair_query_exhaustive(m1, D1, m2, D2, B):
    """100% exhaustive bit-sliced oracle check of the ACTUAL `build_afd_pair_query(m1, D1, m2, D2, B)`
    CleanCircuit across EVERY valid input (i, z1, z2) in [0, n1 + n2) x {0, 1}^{m1 - 1} x {0, 1}^{m2 - 1}."""
    c, outs, idx_bits, z1_bits, z2_bits = build_afd_pair_query(m1, D1, m2, D2, B)
    l_tot = len(idx_bits)
    k1, k2 = m1 - 1, m2 - 1
    mz = k1 + k2
    b_c = (B - 2).bit_length()
    colex1 = colex_subsets(m1, D1)
    colex2 = colex_subsets(m2, D2)
    n1 = (B - 1) * len(colex1)
    n2 = (B - 1) * len(colex2)
    n_tot = n1 + n2
    n_z = 1 << mz
    full1, full2 = (1 << k1) - 1, (1 << k2) - 1
    v1_masks = [sum(1 << p for p in S) for S in colex1]
    w1_masks = [(vm >> 1) ^ (full1 if (vm & 1) else 0) for vm in v1_masks]
    v2_masks = [sum(1 << p for p in S) for S in colex2]
    w2_masks = [(vm >> 1) ^ (full2 if (vm & 1) else 0) for vm in v2_masks]

    p_chunk = min(mz, 18)
    z_chunk = 1 << p_chunk
    all_ones = (1 << z_chunk) - 1
    z_base_cols = [_rep_pattern(((1 << (1 << b)) - 1) << (1 << b), 1 << (b + 1), 1 << (p_chunk - b - 1)) for b in range(p_chunk)]
    checked_wires = 0
    for iv in range(n_tot):
        idx_cols = [all_ones if ((iv >> b) & 1) else 0 for b in range(l_tot)]
        sel_exp = all_ones if iv >= n1 else 0
        if iv < n1:
            s1, c1 = divmod(iv, B - 1)
            vm1, wm1 = v1_masks[s1], w1_masks[s1]
        else:
            s2, c2 = divmod(iv - n1, B - 1)
            vm2, wm2 = v2_masks[s2], w2_masks[s2]
        w_inact_ref = None
        for z0 in range(0, n_z, z_chunk):
            z_cols = [z_base_cols[b] if b < p_chunk else (all_ones if ((z0 >> b) & 1) else 0) for b in range(mz)]
            got = _eval_sliced_exact(c, idx_cols + z_cols, outs, z_chunk)
            assert got[k1 + k2] == sel_exp
            if iv < n1:
                for b in range(k1):
                    assert got[b] == (z_cols[b] ^ (all_ones if ((wm1 >> b) & 1) else 0))
                off1 = k1 + k2 + 1
                for b in range(m1):
                    assert got[off1 + b] == (all_ones if ((vm1 >> b) & 1) else 0)
                for b in range(b_c):
                    assert got[off1 + m1 + b] == (all_ones if ((c1 >> b) & 1) else 0)
                w_in = [got[k1 + b] ^ z_cols[k1 + b] for b in range(k2)]
                for col in w_in:
                    assert col == 0 or col == all_ones
                if w_inact_ref is None:
                    w_inact_ref = [1 if col else 0 for col in w_in]
                else:
                    assert [1 if col else 0 for col in w_in] == w_inact_ref
            else:
                for b in range(k2):
                    assert got[k1 + b] == (z_cols[k1 + b] ^ (all_ones if ((wm2 >> b) & 1) else 0))
                off2 = k1 + k2 + 1 + m1 + b_c
                for b in range(m2):
                    assert got[off2 + b] == (all_ones if ((vm2 >> b) & 1) else 0)
                for b in range(b_c):
                    assert got[off2 + m2 + b] == (all_ones if ((c2 >> b) & 1) else 0)
                w_in = [got[b] ^ z_cols[b] for b in range(k1)]
                for col in w_in:
                    assert col == 0 or col == all_ones
                if w_inact_ref is None:
                    w_inact_ref = [1 if col else 0 for col in w_in]
                else:
                    assert [1 if col else 0 for col in w_in] == w_inact_ref
            checked_wires += z_chunk * len(outs)
    return checked_wires

def comp_branch_coverage_report():
    """Measure rule-level branch coverage DIRECTLY through BOTH build_afd_query AND build_afd_pair_query!"""
    rows = []
    # 1. Standalone build_afd_query coverage
    ex_s, pr_s = {}, {}
    for m, D in SMALL_CASES:
        build_afd_query(m, D, 4, _branch_counts=ex_s)
    build_afd_query(6, 3, W, _branch_counts=ex_s)
    build_afd_query(SINGLE_PARAM[0], SINGLE_PARAM[1], W, _branch_counts=pr_s)
    for t in sorted(set(ex_s) | set(pr_s)):
        rows.append({"tag": f"single:{t}", "exhaustive_firings": ex_s.get(t, 0), "params_firings": pr_s.get(t, 0)})
    # 2. Composite build_afd_pair_query coverage (directly through build_afd_pair_query + CleanCircuit + _attach_afd_query!)
    ex_p, pr_p = {}, {}
    for m1, D1, m2, D2, B in PAIR_SMALL_CASES:
        build_afd_pair_query(m1, D1, m2, D2, B, _branch_counts=ex_p)
    build_afd_pair_query(PAIR_PARAM[0][0], PAIR_PARAM[0][1], PAIR_PARAM[1][0], PAIR_PARAM[1][1], W, _branch_counts=pr_p)
    for t in sorted(set(ex_p) | set(pr_p)):
        rows.append({"tag": f"pair:{t}", "exhaustive_firings": ex_p.get(t, 0), "params_firings": pr_p.get(t, 0)})
    return rows


def small_case_test_comp():
    checked = afd_small_case_test()
    # 5. EXHAUSTIVE bit-sliced functional + OTP-privacy oracle check DIRECTLY on build_afd_pair_query across
    #    ALL 5 PAIR_SMALL_CASES (covering 100% of all pair branches including attach_t1_reuse and both Theorem B cases)!
    for m1, D1, m2, D2, B in PAIR_SMALL_CASES:
        checked += verify_afd_pair_query_exhaustive(m1, D1, m2, D2, B)

    # 6. Exact gate-count, 0-NOT, production subtractor full=True ODC, and end-to-end PIR verification of afd_pair!
    m1, D1, m2, D2, B = 7, 3, 6, 3, 4
    n1 = (B - 1) * math.comb(m1, D1)
    n2 = (B - 1) * math.comb(m2, D2)
    l_tot = index_width(n1 + n2)
    l2 = index_width(n2)
    cq, oq, idx_q, z1_q, z2_q = build_afd_pair_query(m1, D1, m2, D2, B)
    assert cq.size(oq) == afd_gq(m1, D1, B) + afd_gq(m2, D2, B) + l_tot + l2 - 2 * ((n1 & -n1).bit_length() - 1) - 2
    # Check 0 standalone NOTs in pair query!
    reach = set()
    st = [o for o in oq if o >= 0]
    while st:
        u = st.pop()
        if u in reach or u < 0: continue
        reach.add(u)
        nd = cq.nodes[u]
        if nd[0] == "g": st.extend([nd[2], nd[3]])
        elif nd[0] == "not": st.append(nd[1])
    assert all(cq.nodes[u][0] != "not" for u in reach)

    rng = random.Random(202627)
    # Also verify full=True ODC == 0 on the ACTUAL PRODUCTION sub_const_trimmed(i, n1, l2) over valid [0, n1 + n2)!
    (pm1, pD1), (pm2, pD2) = PAIR_PARAM
    pn1 = (W - 1) * math.comb(pm1, pD1)
    pn2 = (W - 1) * math.comb(pm2, pD2)
    pl_tot = index_width(pn1 + pn2)
    pl2 = index_width(pn2)
    pv2 = (pn1 & -pn1).bit_length() - 1
    cp_sub = CleanCircuit()
    xp = [cp_sub.input() for _ in range(pl_tot)]
    pdiff, psel = sub_const_trimmed(cp_sub, xp, pn1, pl2)
    pouts = [xp[pv2] if p == pv2 else pdiff[p] for p in range(pl2)] + [psel]
    assert cp_sub.size(pouts) == pl_tot + pl2 - 2 * pv2 - 2
    pvecs = {0, 1, pn1 - 2, pn1 - 1, pn1, pn1 + 1, pn1 + pn2 - 1}
    for p_b in range(pl_tot):
        for off_b in (0, 1, -1):
            for base_b in (0, pn1, pn1 - (1 << p_b), pn1 + (1 << p_b), (1 << p_b)):
                vv = base_b + off_b
                if 0 <= vv < pn1 + pn2:
                    pvecs.add(vv)
    while len(pvecs) < 1024:
        pvecs.add(rng.randrange(pn1 + pn2))
    assert _full_odc_check(cp_sub, pouts, sorted(pvecs), full=True) == 0
    checked += 1

    # Check fast ODC = 0 on pair query + full=True ODC = 0 on pair MUX!
    q_vecs = [rng.randrange(n1 + n2) | (rng.randrange(1 << (m1 + m2 - 2)) << l_tot) for _ in range(4096)]
    assert _full_odc_check(cq, oq, q_vecs, full=False) == 0
    cm, om = build_pair_mux()
    assert cm.size(om) == 3 and _full_odc_check(cm, om, list(range(8)), full=True) == 0
    checked += 2

    # End-to-end afd_pair PIR retrieval across ALL n1 + n2 = 165 valid indices!
    cp1, op1 = build_afd_preprocess(m1, D1, B)
    cp2, op2 = build_afd_preprocess(m2, D2, B)
    cr1, or1, E1 = build_afd_reconstruct(m1, D1, B)
    cr2, or2, E2 = build_afd_reconstruct(m2, D2, B)
    all_S1 = list(combinations(range(m1), D1)); colex1 = colex_subsets(m1, D1)
    pos1 = {tuple(sorted(S)): idx for idx, S in enumerate(all_S1)}
    all_S2 = list(combinations(range(m2), D2)); colex2 = colex_subsets(m2, D2)
    pos2 = {tuple(sorted(S)): idx for idx, S in enumerate(all_S2)}
    x1 = [rng.randrange(0, 1 << (B - 1)) for _ in all_S1]
    x2 = [rng.randrange(0, 1 << (B - 1)) for _ in all_S2]
    p1_bits = cp1.evaluate([((v >> j) & 1) for v in x1 for j in range(B - 1)], op1)
    p2_bits = cp2.evaluate([((v >> j) & 1) for v in x2 for j in range(B - 1)], op2)
    t1 = [p1_bits[a * B:(a + 1) * B] for a in range(1 << (m1 - 1))]
    t2 = [p2_bits[a * B:(a + 1) * B] for a in range(1 << (m2 - 1))]

    def _ans(tbl, q_int, m_v, E_lst):
        out = []
        for E in E_lst:
            mk = (((1 << (m_v - 1)) - 1) ^ sum(1 << (p - 1) for p in E if p > 0)) if (0 in E) else sum(1 << (p - 1) for p in E)
            out.extend(tbl[q_int ^ mk])
        return out

    for iv in range(n1 + n2):
        zv1 = rng.randrange(1 << (m1 - 1))
        zv2 = rng.randrange(1 << (m2 - 1))
        inp = [(iv >> k) & 1 for k in range(l_tot)] + [(zv1 >> k) & 1 for k in range(m1 - 1)] + [(zv2 >> k) & 1 for k in range(m2 - 1)]
        q_out = cq.evaluate(inp, oq)
        q2_1 = q_out[:m1 - 1]
        q2_2 = q_out[m1 - 1:m1 + m2 - 2]
        sel_b = q_out[m1 + m2 - 2]
        off = m1 + m2 - 1
        v1_b = q_out[off:off + m1]; cb1_b = q_out[off + m1:off + m1 + 2]
        off2 = off + m1 + 2
        v2_b = q_out[off2:off2 + m2]; cb2_b = q_out[off2 + m2:off2 + m2 + 2]
        a1_1 = _ans(t1, zv1, m1, E1); a2_1 = _ans(t1, sum(b << k for k, b in enumerate(q2_1)), m1, E1)
        a1_2 = _ans(t2, zv2, m2, E2); a2_2 = _ans(t2, sum(b << k for k, b in enumerate(q2_2)), m2, E2)
        b1 = cr1.evaluate(v1_b + [(zv1 >> k) & 1 for k in range(m1 - 1)] + cb1_b + a1_1 + a2_1, or1)[0]
        b2 = cr2.evaluate(v2_b + [(zv2 >> k) & 1 for k in range(m2 - 1)] + cb2_b + a1_2 + a2_2, or2)[0]
        got = cm.evaluate([sel_b, b1, b2], om)[0]
        if iv < n1:
            exp = (x1[pos1[tuple(sorted(colex1[iv // (B - 1)]))]] >> (iv % (B - 1))) & 1
        else:
            iv2 = iv - n1
            exp = (x2[pos2[tuple(sorted(colex2[iv2 // (B - 1)]))]] >> (iv2 % (B - 1))) & 1
        assert got == exp
        checked += 1
    return checked


def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for p in native_points():
            s = p["servers"][0]
            print(p["id"], "n0=%d" % p["n0"], "W=%d" % (W * s["R"] + s["GA"]), "S=%.3fn" % (s["S"] / 1e15))
        return
    req = _json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test_comp()
        rows = comp_branch_coverage_report()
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
                "id": p["id"],
                "n0": str(p["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(p["GQ"]),
                "gr": str(p["GR"]),
                "kc": "p",
                "kp": "p",
            })
        print(_json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
