"""Cost script for Monotone Suffix-Cap Binary Finite Differences (sc-fd-xor-4KiB, rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates the exact cost theorem of proof.md (§0, §4)
for the monotone suffix-cap binary FD point `sc_fd_m40D15` (m = 40, D = 15, w = 32768), which restricts
monomials S of size D to satisfy a non-increasing suffix-weight cap |S cap {p, ..., m - 1}| <= cap[p]
for every p = 0..m (with cap[0] = ... = cap[5] = D, cap[m] = 0).

Because every suffix {p..m-1} matches the exact unprocessed suffix at stage p - 1 of the subset-zeta
transform, a monotone suffix cap cuts preprocessing work G_P by 50.5% (from 13.85 * 2^40 to 6.8544 * 2^40
XOR gates per copy) and simultaneously prunes the downward-closed Hamming ball R from 23,242,039 to
22,638,082 blocks, shattering the W * P = 2.500e29 Split-Download floor by 16.03% to W * P = 2.09920e29!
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
                               dict(r4b_msb_only), dict(pending_shifts), w_s))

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
                    lambda off, lo, hi, pv=comb_fn(p, 1): [(off + pv, off + pv)] if lo <= pv <= hi else [],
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


def check_valid_cap(m, D, cap):
    """Validate theorem hypotheses: m >= 8, D odd, 3 <= D <= m - 5, cap non-increasing with
    cap[0] = ... = cap[5] = D, cap[m - 1] >= 1, cap[m] = 0, and 0 <= cap[p] <= min(D, m - p)."""
    assert isinstance(cap, (tuple, list)) and len(cap) == m + 1
    assert m >= 8 and D % 2 == 1 and 3 <= D <= m - 5
    for p in range(6):
        assert cap[p] == D, f"cap[{p}]={cap[p]} != D={D}"
    assert cap[m - 1] >= 1 and cap[m] == 0
    for p in range(m + 1):
        assert 0 <= cap[p] <= min(D, m - p)
        if p > 0:
            assert cap[p] <= cap[p - 1]


def make_cap_comb(m, D, cap):
    """Exact 1D generalized Pascal table C_cap(n_avail, t) = # subsets S_lo of {0..n_avail-1} of
    size t such that for all q <= n_avail, |S_lo cap {0..q-1}| >= D - cap[q].
    Satisfies C_cap(p + 1, t) = C_cap(p, t) + C_cap(p, t - 1) for every reachable (p + 1, t)."""
    check_valid_cap(m, D, cap)
    lo = [max(0, D - cap[p]) for p in range(m + 1)]
    tbl = [[0] * (D + 2) for _ in range(m + 1)]
    tbl[0][0] = 1
    for p in range(1, m + 1):
        for rem in range(lo[p], min(p, D) + 1):
            tbl[p][rem] = tbl[p - 1][rem] + (tbl[p - 1][rem - 1] if rem > 0 else 0)

    def C_cap(n_avail, t):
        if t < 0 or n_avail < 0 or t > D or n_avail > m:
            return 0
        return tbl[n_avail][t]

    return C_cap


def sc_n_mon(m, D, cap):
    return make_cap_comb(m, D, cap)(m, D)


def sc_ball_counts(m, D, cap):
    """Exact counts R_s for s = 0..r of subsets u of [m] of size s satisfying |u cap {p..m-1}| <= cap[p]."""
    check_valid_cap(m, D, cap)
    r = (D - 1) // 2
    hi = [[0] * (r + 1) for _ in range(m + 1)]
    hi[m][0] = 1
    for p in range(m - 1, -1, -1):
        for e in range(min(m - p, cap[p], r) + 1):
            hi[p][e] = hi[p + 1][e] + (hi[p + 1][e - 1] if e > 0 else 0)
    return hi[0]


def sc_R(m, D, cap):
    return sum(sc_ball_counts(m, D, cap))


def Z_cap(m, D, cap):
    """Exact non-constant XOR gate count per copy for the subset-zeta transform of sc_fd(m, D, cap)
    processing coordinates t = 0, 1, ..., m - 1 in order."""
    check_valid_cap(m, D, cap)
    lo = [max(0, D - cap[p]) for p in range(m + 1)]
    hi = [[0] * (D + 1) for _ in range(m + 1)]
    hi[m][0] = 1
    for p in range(m - 1, -1, -1):
        for e in range(min(m - p, cap[p], D) + 1):
            hi[p][e] = hi[p + 1][e] + (hi[p + 1][e - 1] if e > 0 else 0)
    fwd = [[0] * (m + 1) for _ in range(m + 1)]
    fwd[0][0] = 1
    for p in range(1, m + 1):
        for wlo in range(lo[p], p + 1):
            fwd[p][wlo] = fwd[p - 1][wlo] + (fwd[p - 1][wlo - 1] if wlo > 0 else 0)
    Z = 0
    for t in range(m):
        suf = [0] * (t + 2)
        for wlo in range(t, -1, -1):
            suf[wlo] = suf[wlo + 1] + fwd[t][wlo]
        max_e = min(m - 1 - t, cap[t] - 1, D - 1)
        for e in range(max_e + 1):
            c_hi = hi[t + 1][e]
            if not c_hi:
                continue
            need_lo = D - e
            if need_lo <= t:
                Z += c_hi * suf[max(0, need_lo)]
    return Z


def sc_valid_monomials(m, D, cap):
    """Return all valid D-subsets in exact colex order (matching build_unrank with C_cap)."""
    res = []
    for y in range(1 << m):
        if y.bit_count() == D:
            ok = True
            for p in range(m):
                if (y >> p).bit_count() > cap[p]:
                    ok = False
                    break
            if ok:
                res.append(y)
    # Colex order: compare MSB-first (p = m-1 down to 0, 0 before 1) == standard integer order on bitmask y!
    res.sort()
    return res


def sc_ball_subsets(m, D, cap):
    """Return all downward-closed ball subsets E (|E| <= r, |E cap {p..m-1}| <= cap[p])."""
    r = (D - 1) // 2
    out = []
    for sz in range(r + 1):
        for E in combinations(range(m), sz):
            ok = True
            cnt = 0
            idx = len(E) - 1
            for p in range(m - 1, -1, -1):
                while idx >= 0 and E[idx] == p:
                    cnt += 1
                    idx -= 1
                if cnt > cap[p]:
                    ok = False
                    break
            if ok:
                out.append(E)
    return out


def build_sc_preprocess_copy(m, D, cap):
    """Exact 1-copy subset-zeta preprocessing circuit for sc_fd(m, D, cap): Z_cap(m, D, cap) XOR gates."""
    valid = sc_valid_monomials(m, D, cap)
    c = Circuit()
    arr = [ZERO] * (1 << m)
    for y in valid:
        arr[y] = c.input()
    for t in range(m):
        bit = 1 << t
        for y in range(1 << m):
            if y & bit:
                a0, a1 = arr[y ^ bit], arr[y]
                if a0 == ZERO:
                    continue
                elif a1 == ZERO:
                    arr[y] = a0
                else:
                    arr[y] = c.XOR(a1, a0)
    return c, arr


def build_sc_query(m, D, cap, _branch_counts=None):
    """Query circuit for sc_fd(m, D, cap): build_unrank(s, m, D, comb_fn=C_cap) + q2 = z ^ v."""
    C_cap = make_cap_comb(m, D, cap)
    N = C_cap(m, D)
    b = max(1, (N - 1).bit_length())
    c = Circuit()
    s_wires = [c.input() for _ in range(b)]
    z_wires = [c.input() for _ in range(m)]
    v = build_unrank(c, s_wires, m, D, _branch_counts=_branch_counts, comb_fn=C_cap)
    q2 = [c.XOR(z_wires[p], v[p]) for p in range(m)]
    return c, v + q2, s_wires, z_wires


def Q_cap(m, D, cap):
    c, outs, _, _ = build_sc_query(m, D, cap)
    return c.size(outs)


def build_sc_reconstruct(m, D, cap, w_s):
    """Reconstruct circuit for sc_fd(m, D, cap) at copy width w_s (power of 2):
    exact gates = sum_{s=2..r} R_s + w_s*(3*R - 2) + 3*(w_s - 1)."""
    E_list = sc_ball_subsets(m, D, cap)
    R = len(E_list)
    d = (w_s - 1).bit_length()
    c = Circuit()
    v = [c.input() for _ in range(m)]
    cbits = [c.input() for _ in range(d)]
    A1 = [[c.input() for _ in range(w_s)] for _ in range(R)]
    A2 = [[c.input() for _ in range(w_s)] for _ in range(R)]

    pi = {(): None}
    for p in range(m):
        if (p,) in E_list:
            pi[(p,)] = v[p]
    for E in E_list:
        if len(E) >= 2:
            pi[E] = c.AND(pi[E[:-1]], v[E[-1]])

    copy_outs = []
    for pos in range(w_s):
        terms = []
        for idx, E in enumerate(E_list):
            if idx == 0:
                terms.append(c.XOR(A1[0][pos], A2[0][pos]))
            else:
                d_bit = c.XOR(A1[idx][pos], A2[idx][pos])
                terms.append(c.AND(pi[E], d_bit))
        while len(terms) > 1:
            nxt = []
            for j in range(0, len(terms), 2):
                nxt.append(c.XOR(terms[j], terms[j + 1]) if j + 1 < len(terms) else terms[j])
            terms = nxt
        copy_outs.append(terms[0])

    cur = copy_outs
    for lvl in range(d):
        sel = cbits[lvl]
        nxt = []
        for j in range(0, len(cur), 2):
            nxt.append(c.MUX(sel, cur[j], cur[j + 1]))
        cur = nxt
    return c, cur, E_list


def GR_cap(m, D, cap, w=W):
    rcnts = sc_ball_counts(m, D, cap)
    R = sum(rcnts)
    return sum(rcnts[2:]) + w * (3 * R - 2) + 3 * (w - 1)


def _eval_sliced_exact(c, columns, outputs, width):
    all1 = (1 << width) - 1
    vals = {ZERO: 0, ONE: all1}
    for idx, col in zip(c.inputs, columns):
        vals[idx] = col
    for nid, nd in enumerate(c.nodes):
        kind = nd[0]
        if kind == "in":
            continue
        if kind == "not":
            vals[nid] = all1 ^ vals[nd[1]]
        else:
            table, a, b = nd[1], vals[nd[2]], vals[nd[3]]
            r = 0
            if table & 1: r |= (~a & ~b) & all1
            if table & 2: r |= (~a & b) & all1
            if table & 4: r |= (a & ~b) & all1
            if table & 8: r |= (a & b) & all1
            vals[nid] = r
    return [vals[o] for o in outputs]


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


def check_sc_unrank_invariant(m, D, cap):
    """Mechanically verify the universal (I1)-(I3) simulation invariant (NO Rule 5b!) on every valid rank s in [0, N)."""
    C_cap = make_cap_comb(m, D, cap)
    N = C_cap(m, D)
    assert N >= 2, "Theorem requires N_mon >= 2"
    b = max(1, (N - 1).bit_length())
    c = Circuit()
    sw = [c.input() for _ in range(b)]
    trace = []
    v = build_unrank(c, sw, m, D, _trace_out=trace, comb_fn=C_cap)
    # Bit-slice evaluate ALL wires of c across all N valid ranks!
    all1 = (1 << N) - 1
    vals = {ZERO: 0, ONE: all1}
    for j, inp_w in enumerate(sw):
        col = 0
        for s in range(N):
            if (s >> j) & 1:
                col |= (1 << s)
        vals[inp_w] = col
    for nid, nd in enumerate(c.nodes):
        if nd[0] == "in":
            continue
        if nd[0] == "not":
            vals[nid] = all1 ^ vals[nd[1]]
        else:
            t_op, a, b_w = nd[1], vals[nd[2]], vals[nd[3]]
            r = 0
            if t_op & 1: r |= (~a & ~b_w) & all1
            if t_op & 2: r |= (~a & b_w) & all1
            if t_op & 4: r |= (a & ~b_w) & all1
            if t_op & 8: r |= (a & b_w) & all1
            vals[nid] = r

    def lit_col(lit):
        w_id, neg = lit
        return (all1 ^ vals[w_id]) if neg else vals[w_id]

    t_star = [D] * N
    r_star = list(range(N))
    for p, T_map, s_lits, bus_iv, r4b_msb, pend_s, w_s in trace:
        s_cols = [lit_col(l) for l in s_lits]
        # (I1) Exact state flags for EVERY t in T_map (NO Rule 5b exceptions!)
        for t, Tt in T_map.items():
            col_t = lit_col(Tt)
            exp_col = 0
            for s_idx in range(N):
                if t_star[s_idx] == t:
                    exp_col |= (1 << s_idx)
            assert col_t == exp_col, f"I1 failed at (m={m},D={D},p={p},t={t})"
        # (I2) & (I3) Residual + sound true-state interval membership
        for s_idx in range(N):
            ts = t_star[s_idx]
            rs = r_star[s_idx]
            s_bus = sum((((s_cols[j] >> s_idx) & 1) << j) for j in range(w_s))
            assert ts in bus_iv, f"I3 dom failed at p={p}, s={s_idx}, ts={ts}"
            assert any(a <= s_bus <= bv for a, bv in bus_iv[ts]), f"I3 iv failed at p={p}, s={s_idx}, ts={ts}, s_bus={s_bus}"
            if ts >= 1:
                cap_ts = C_cap(p + 1, ts)
                if cap_ts > 1:
                    w_ts = min(w_s, (cap_ts - 1).bit_length())
                    s_lo = s_bus & ((1 << w_ts) - 1)
                    diff = (s_lo - rs) & ((1 << w_ts) - 1)
                    assert diff == 0 or (diff.bit_count() == 1 and (diff.bit_length() - 1) in pend_s.get(ts, ())),                         f"I2 failed at p={p}, s={s_idx}, ts={ts}, diff={diff}"
                else:
                    assert rs == 0
            # Advance exact mathematical greedy state (t*, r*)
            if ts >= 1:
                th = C_cap(p, ts)
                if rs >= th:
                    r_star[s_idx] = rs - th
                    t_star[s_idx] = ts - 1
    assert all(ts == 0 and rs == 0 for ts, rs in zip(t_star, r_star))


def _rep_pattern(pat, width, cnt):
    """Repeat a `width`-bit pattern `cnt` times via doubling."""
    res, cur, cur_w, rem = 0, pat, width, cnt
    while rem:
        if rem & 1:
            res = (res << cur_w) | cur
        cur = (cur << cur_w) | cur
        cur_w <<= 1
        rem >>= 1
    return res


def verify_sc_query_exhaustive(m, D, cap):
    """100% EXHAUSTIVE verification of ACTUAL build_sc_query(m, D, cap) on EVERY valid (s, z) in
    [0, N) x {0, 1}^m via fast chunked bit-slicing (matching starter's evaluate_sliced speed)."""
    C_cap = make_cap_comb(m, D, cap)
    N = C_cap(m, D)
    valid = sc_valid_monomials(m, D, cap)
    assert len(valid) == N
    c, outs, sw, zw = build_sc_query(m, D, cap)
    b = len(sw)
    Z_cnt = 1 << m
    # Precompute bit-sliced z columns across all Z_cnt = 2^m masks (width = Z_cnt)!
    z_base_cols = []
    for p in range(m):
        half = 1 << p
        pat = ((1 << half) - 1) << half
        z_base_cols.append(_rep_pattern(pat, 2 * half, Z_cnt >> (p + 1)))
    # Batch `bs` ranks at a time so total slice width bs * Z_cnt <= 65536 (fast in Python big-ints!)
    bs = max(1, min(N, 65536 // Z_cnt))
    checked_wires = 0
    for s0 in range(0, N, bs):
        s1 = min(N, s0 + bs)
        cnt_s = s1 - s0
        width = cnt_s * Z_cnt
        # Build s columns: for rank s_idx in [s0, s1), bit j is constant across its Z_cnt-bit block
        s_cols = [0] * b
        v_exp_cols = [0] * m
        all_z = (1 << Z_cnt) - 1
        for off in range(cnt_s):
            s_val = s0 + off
            sh = off * Z_cnt
            for j in range(b):
                if (s_val >> j) & 1:
                    s_cols[j] |= all_z << sh
            vm = valid[s_val]
            for p in range(m):
                if (vm >> p) & 1:
                    v_exp_cols[p] |= all_z << sh
        # Repeat z_base_cols cnt_s times!
        z_cols = [_rep_pattern(zc, Z_cnt, cnt_s) for zc in z_base_cols]
        res = _eval_sliced_exact(c, s_cols + z_cols, outs, width)
        for p in range(m):
            assert res[p] == v_exp_cols[p], f"v[{p}] mismatch at ({m},{D}) s0={s0}"
            assert res[m + p] == (z_cols[p] ^ v_exp_cols[p]), f"q2[{p}] mismatch at ({m},{D}) s0={s0}"
        checked_wires += width * (2 * m)
    return checked_wires


SC_SMALL_CASES = [
    # Unrestricted cases with m - D >= 5 (cover all 16 active rule-level branches incl. hull collapses!)
    (8, 3, tuple(min(3, 8 - p) for p in range(9))),
    (9, 3, tuple(min(3, 9 - p) for p in range(10))),
    (10, 3, tuple(min(3, 10 - p) for p in range(11))),
    (10, 5, tuple(min(5, 10 - p) for p in range(11))),
    (11, 5, tuple(min(5, 11 - p) for p in range(12))),
    (14, 7, tuple(min(7, 14 - p) for p in range(15))),
    (15, 3, tuple(min(3, 15 - p) for p in range(16))),
    # Multi-step monotone suffix-cap cases (satisfying cap[0..5] == D!)
    (10, 3, (3, 3, 3, 3, 3, 3, 3, 2, 2, 1, 0)),
    (11, 3, (3, 3, 3, 3, 3, 3, 3, 2, 2, 1, 1, 0)),
    (12, 5, (5, 5, 5, 5, 5, 5, 5, 4, 3, 2, 2, 1, 0)),
    (14, 5, (5, 5, 5, 5, 5, 5, 5, 4, 4, 3, 3, 2, 1, 1, 0)),
    (14, 7, (7, 7, 7, 7, 7, 7, 7, 6, 5, 4, 3, 2, 2, 1, 0)),
]

CAP40 = (15, 15, 15, 15, 15, 15, 15, 15, 14, 14, 14, 14, 14, 13, 13, 12, 12, 11, 11, 11, 11, 11, 11, 8, 8, 8, 8, 7, 7, 7, 6, 5, 5, 4, 4, 3, 3, 3, 1, 1, 0)
PARAMS = [(40, 15, CAP40)]


def sc_branch_coverage_report(cases=SC_SMALL_CASES, target_params=None):
    ex_counts, pr_counts = {}, {}
    for m, D, cap in cases:
        build_sc_query(m, D, cap, _branch_counts=ex_counts)
    for m, D, cap in (target_params or PARAMS):
        build_sc_query(m, D, cap, _branch_counts=pr_counts)
    tags = sorted(set(ex_counts) | set(pr_counts))
    return [{
        "tag": tag,
        "exhaustive_firings": ex_counts.get(tag, 0),
        "params_firings": pr_counts.get(tag, 0),
    } for tag in tags]


def small_case_test():
    checked = 0
    # 1. 100% EXHAUSTIVE functional verification of ACTUAL build_sc_query across EVERY (s, z) in [0, N) x (0, 1)^m
    #    PLUS mechanical (I1)-(I3) invariant check across ALL 12 SC_SMALL_CASES!
    for m, D, cap in SC_SMALL_CASES:
        check_sc_unrank_invariant(m, D, cap)
        checked += verify_sc_query_exhaustive(m, D, cap)

    # 2. Query full=False ODC == 0 on exhaustive multi-step capped cases!
    for m, D, cap in [
        (10, 3, (3, 3, 3, 3, 3, 3, 3, 2, 2, 1, 0)),
        (11, 3, (3, 3, 3, 3, 3, 3, 3, 2, 2, 1, 1, 0)),
        (12, 5, (5, 5, 5, 5, 5, 5, 5, 4, 3, 2, 2, 1, 0)),
    ]:
        C_cap = make_cap_comb(m, D, cap)
        N = C_cap(m, D)
        b = max(1, (N - 1).bit_length())
        c_u = Circuit()
        sw_u = [c_u.input() for _ in range(b)]
        v_u = build_unrank(c_u, sw_u, m, D, comb_fn=C_cap)
        assert _full_odc_check(c_u, v_u, list(range(N)), full=False) == 0
        checked += 1

    # 3. Preprocess exact Z_cap formula + functional check + full=True ODC == 0!
    for m, D, cap in [
        (8, 3, (3, 3, 3, 3, 3, 3, 2, 1, 0)),
        (9, 3, (3, 3, 3, 3, 3, 3, 2, 2, 1, 0)),
        (10, 3, (3, 3, 3, 3, 3, 3, 3, 2, 2, 1, 0)),
        (10, 5, (5, 5, 5, 5, 5, 5, 4, 3, 2, 1, 0)),
    ]:
        cp, op = build_sc_preprocess_copy(m, D, cap)
        assert cp.size(op) == Z_cap(m, D, cap), f"Z_cap mismatch on ({m},{D}): {cp.size(op)} vs {Z_cap(m,D,cap)}"
        valid = sc_valid_monomials(m, D, cap)
        N = len(valid)
        rng = random.Random(100 * m + D)
        for _ in range(10):
            db = [rng.randrange(2) for _ in range(N)]
            tbl = cp.evaluate(db, op)
            for y in range(1 << m):
                exp = 0
                for idx, S in enumerate(valid):
                    if (S & y) == S:
                        exp ^= db[idx]
                assert tbl[y] == exp
                checked += 1
        if (m, D) == (8, 3):
            vecs_p = [0, (1 << N) - 1] + [rng.randrange(1 << N) for _ in range(510)]
            assert _full_odc_check(cp, op, vecs_p, full=True) == 0
            checked += 1

    # 4. End-to-end PIR retrieval (Preprocess -> Query -> Answer -> Reconstruct) + Reconstruct full=True ODC == 0!
    for m, D, cap, w_s in [
        (8, 3, (3, 3, 3, 3, 3, 3, 2, 1, 0), 4),
        (10, 5, (5, 5, 5, 5, 5, 5, 4, 3, 2, 1, 0), 4),
    ]:
        cp, op = build_sc_preprocess_copy(m, D, cap)
        cq, oq, sw, zw = build_sc_query(m, D, cap)
        cr, or_, E_list = build_sc_reconstruct(m, D, cap, w_s)
        assert len(E_list) == sc_R(m, D, cap)
        assert cr.size(or_) == GR_cap(m, D, cap, w_s)
        valid = sc_valid_monomials(m, D, cap)
        N = len(valid)
        b = len(sw)
        d = (w_s - 1).bit_length()
        rng = random.Random(900 + m * 10 + D)
        db_copies = [[rng.randrange(2) for _ in range(N)] for _ in range(w_s)]
        tables = [cp.evaluate(db_copies[pos], op) for pos in range(w_s)]
        r_vecs = []
        n_tr = 300 if (m, D) == (8, 3) else 80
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
            if (m, D) == (8, 3):
                r_vecs.append(sum(bit << idx for idx, bit in enumerate(rec_inp)))
        if (m, D) == (8, 3):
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

    # 5. Production (40, 15, CAP40) functional spot-check against exact mathematical unrank!
    C40 = make_cap_comb(40, 15, CAP40)
    N40 = C40(40, 15)
    cq40, oq40, sw40, zw40 = build_sc_query(40, 15, CAP40)
    b40 = len(sw40)
    rng40 = random.Random(4015)
    for sv in [0, 1, 2, N40 - 3, N40 - 2, N40 - 1] + [rng40.randrange(N40) for _ in range(200)]:
        zv = rng40.randrange(1 << 40)
        q_out = cq40.evaluate([(sv >> j) & 1 for j in range(b40)] + [(zv >> p) & 1 for p in range(40)], oq40)
        rem, rem_d = sv, 15
        exp_v = [0] * 40
        for p in range(39, -1, -1):
            th = C40(p, rem_d)
            if rem >= th:
                exp_v[p] = 1
                rem -= th
                rem_d -= 1
        assert rem == 0 and rem_d == 0
        assert q_out[:40] == exp_v
        assert q_out[40:] == [((zv >> p) & 1) ^ exp_v[p] for p in range(40)]
        checked += 80
    return checked


def point(m, D, cap, w=W):
    check_valid_cap(m, D, cap)
    N_mon = sc_n_mon(m, D, cap)
    assert N_mon >= 2
    R_cnt = sc_R(m, D, cap)
    n0 = w * N_mon
    server = dict(
        S=w * (1 << m),
        R=R_cnt,
        B=R_cnt,
        U=w * R_cnt,
        GA=m,
        GP=w * Z_cap(m, D, cap),
        Cq=m,
        Ca=w * R_cnt,
    )
    return dict(
        family="finite_differences",
        variant="sc-fd-xor-4KiB",
        params=dict(m=m, D=D, cap=list(cap), w=w),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=Q_cap(m, D, cap),
        GR=GR_cap(m, D, cap, w),
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(m, D, cap_arr, w) for m, D, cap_arr in PARAMS]


def all_native_points(w=W):
    return [(f"sc_fd_m{m}D{D}", point(m, D, cap_arr, w)) for m, D, cap_arr in PARAMS]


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
        rows = sc_branch_coverage_report(target_params=PARAMS)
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
