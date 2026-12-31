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


def gp_cube_2dt4r(L, G):
    """Exact XOR gate count per L x L x L 3-block cube X^(a,b,c) (all 3 pairs (a,b), (a,c), (b,c)
    simultaneously, sharing Line_0, C0_0 on U x U, Line_1[m=1] with T^(0,1)[0,1], and E2_uu)."""
    bt = B_tot_2d(L, G)
    return 3 * L * bt * bt + (2 * L * L + 3 * L * G - G * G) * bt - 5 * L * L * G - 6 * L * G * G



def u_dec_gates(d):
    """Exact gate count U_dec(d) of recursive factored unenabled d-bit binary decoder."""
    assert d >= 1
    if d == 1: return 0
    if d == 2: return 4
    if d == 3: return 12
    a = d // 2
    return u_dec_gates(a) + u_dec_gates(d - a) + (1 << d)


def e5_smooth_gates(k):
    """Exact gate count E_{5}(k) of recursive factored enabled decoder for L = 5 * 2^k (k >= 2)."""
    assert k >= 2
    k_lo = (k + 3) // 2
    k_hi = k - k_lo
    hi_g = 8 if k_hi == 0 else (8 + u_dec_gates(k_hi) + 5 * (1 << k_hi))
    return hi_g + u_dec_gates(k_lo) + 5 * (1 << k)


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


def build_e5_dec_lits(lgate, en, q_bits, pos_out=False):
    """Exact 8-gate enabled decoder for q in {0, 1, 2, 3, 4} (3 bits LSB first)."""
    b0, b1, b2 = q_bits[0], q_bits[1], q_bits[2]
    lo4 = lgate(0b0100, en, b2)
    o4 = lgate(0b1000, en, b2, allow_neg_out=not pos_out)
    lo2 = lgate(0b0100, lo4, b1)
    hi2 = lgate(0b1000, lo4, b1)
    o0 = lgate(0b0100, lo2, b0, allow_neg_out=not pos_out)
    o1 = lgate(0b1000, lo2, b0, allow_neg_out=not pos_out)
    o2 = lgate(0b0100, hi2, b0, allow_neg_out=not pos_out)
    o3 = lgate(0b1000, hi2, b0, allow_neg_out=not pos_out)
    return [o0, o1, o2, o3, o4]


def build_e5_smooth_lits(lgate, en, r_bits, q_bits, pos_out=False):
    """Exact E_{5}(k)-gate enabled decoder for (r in [2^k], q in [5]) indexing x = q * 2^k + r in [5 * 2^k]."""
    k = len(r_bits)
    assert k >= 2 and len(q_bits) == 3
    k_lo = (k + 3) // 2
    k_hi = k - k_lo
    e5 = build_e5_dec_lits(lgate, en, q_bits, pos_out=False)
    if k_hi == 0:
        hi = e5
    else:
        u_hi = build_full_dec_lits(lgate, r_bits[k_lo:])
        hi = [lgate(0b1000, q_w, rh_w) for q_w in e5 for rh_w in u_hi]
    u_lo = build_full_dec_lits(lgate, r_bits[:k_lo])
    return [lgate(0b1000, hb, la, allow_neg_out=not pos_out) for hb in hi for la in u_lo]


def divmod5_capped(c, x, max_val):
    """Range-aware restoring long division of x in [0, max_val] by 5 (zero dead leading steps)."""
    lh = len(x)
    r, rmax, started = [], 0, False
    q_hi = [ZERO] * lh
    for j in range(lh - 1, -1, -1):
        xv = [x[j]] + r
        xmax = (2 * rmax + 1) if started else (max_val >> j)
        if xmax < 5:
            r, rmax = xv, xmax
            continue
        if not started and xmax == 5:
            started = True
            ge = c.AND(xv[2], xv[0])
            q_hi[j] = ge
            r = [c.XOR(xv[0], ge), xv[1], c.XOR(xv[2], ge)]
            rmax = 4
            continue
        started = True
        w_diff = (xmax - 5).bit_length()
        w_xv = len(xv)
        neg_w = (1 << w_xv) - 5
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
        for p in range(3):
            if p == 0 or (j > 0 and p == 2):
                new_r.append(c.XOR(xv[p], ge))
            elif p >= w_diff:
                new_r.append(c.gate(0b0100, xv[p], ge))
            else:
                kb = (neg_w >> p) & 1
                cp = carries[p]
                delta = c.gate(0b0100 if kb else 0b1000, ge, cp)
                new_r.append(c.XOR(xv[p], delta))
        r = new_r
        rmax = 4
    r = r + [ZERO] * (3 - len(r))
    return q_hi, r[:3]


def build_divmod5_triple(B):
    """Exact 3-stage range-aware division by 5 mapping q0 in [0, 125*C(B,3)) to (r_idx, x1_hi, x2_hi, x3_hi)."""
    c3 = comb(B, 3)
    N0, N1, N2 = 125 * c3, 25 * c3, 5 * c3
    w0 = (N0 - 1).bit_length()
    w1 = (N1 - 1).bit_length()
    w2 = (N2 - 1).bit_length()
    w3 = (c3 - 1).bit_length()
    c = Circuit()
    x = [c.input() for _ in range(w0)]
    q1, r1 = divmod5_capped(c, x, N0 - 1)
    q1 = q1[:w1]
    q2, r2 = divmod5_capped(c, q1, N1 - 1)
    q2 = q2[:w2]
    q3, r3 = divmod5_capped(c, q2, N2 - 1)
    q3 = q3[:w3]
    return c, q3, r1, r2, r3


_D5_CACHE = {}
def D5_triple(B):
    if B not in _D5_CACHE:
        c, q3, r1, r2, r3 = build_divmod5_triple(B)
        _D5_CACHE[B] = c.size(q3 + r1 + r2 + r3)
    return _D5_CACHE[B]


def build_bs_s5_query(B, k):
    """Smooth-5 Recursive-Factored Block-Simplex Query circuit (B >= 8, k >= 2, L = 5 * 2^k, m = B * L)."""
    assert B >= 8 and k >= 2
    L = 5 * (1 << k)
    m = B * L
    c3 = comb(B, 3)
    N0, N1, N2 = 125 * c3, 25 * c3, 5 * c3
    w0 = (N0 - 1).bit_length()
    w1 = (N1 - 1).bit_length()
    w2 = (N2 - 1).bit_length()
    w3 = (c3 - 1).bit_length()
    c = Circuit()
    x1_lo = [c.input() for _ in range(k)]
    x2_lo = [c.input() for _ in range(k)]
    x3_lo = [c.input() for _ in range(k)]
    q0 = [c.input() for _ in range(w0)]
    zw = [c.input() for _ in range(m)]

    q1, x1_hi = divmod5_capped(c, q0, N0 - 1)
    q1 = q1[:w1]
    q2, x2_hi = divmod5_capped(c, q1, N1 - 1)
    q2 = q2[:w2]
    sw, x3_hi = divmod5_capped(c, q2, N2 - 1)
    sw = sw[:w3]

    u_lits, h2, h3, lgate = build_unrank3(c, sw, B)
    k_eff = k + 3
    x1l = [(w, 0) for w in (x1_lo + x1_hi)]
    x2l = [(w, 0) for w in (x2_lo + x2_hi)]
    x3l = [(w, 0) for w in (x3_lo + x3_hi)]
    d12 = [lgate(0b0110, x1l[j], x2l[j]) for j in range(k_eff)]
    d13 = [lgate(0b0110, x1l[j], x3l[j]) for j in range(k_eff)]
    d23 = [lgate(0b0110, x2l[j], x3l[j]) for j in range(k_eff)]

    v_lits = []
    for t in range(B):
        en = u_lits[t]
        if t == 0:
            yt = x1l
        elif t == 1:
            yt = [lgate(0b0110, x1l[j], lgate(0b1000, h2[1], d12[j])) for j in range(k_eff)]
        elif t == B - 2:
            yt = [lgate(0b0110, x2l[j], lgate(0b1000, h3[B - 2], d23[j])) for j in range(k_eff)]
        elif t == B - 1:
            yt = x3l
        else:
            yt = [lgate(0b0110, lgate(0b0110, x1l[j], lgate(0b1000, h2[t], d12[j])),
                        lgate(0b1000, h3[t], d13[j])) for j in range(k_eff)]
        v_lits.extend(build_e5_smooth_lits(lgate, en, yt[:k], yt[k:], pos_out=True))

    v_outs = [w for w, ng in v_lits]
    assert all(ng == 0 for _, ng in v_lits)
    q2_outs = [c.XOR(zw[p], v_outs[p]) for p in range(m)]
    return c, v_outs, q2_outs


def build_bs_answer(B, L):
    """Exact Answer circuit computing all m = B * L partial derivatives of f(q)."""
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
    assert B >= 8 and k >= 5
    L = 5 * (1 << k)
    m = B * L
    c3 = comb(B, 3)
    n0 = c3 * (L ** 3)
    r_blocks = ceil_div(n0, w)
    ga = c3 * (4 * (L ** 3) + 4 * (L ** 2) - 3 * L) + m * (comb(B - 1, 2) - 1)
    k_eff = k + 3
    gq = U3(B) + D5_triple(B) + 3 * k_eff + (4 * B - 12) * k_eff + B * e5_smooth_gates(k) + m
    gr = 3 * m - 1
    server = dict(S=n0, R=r_blocks, B=r_blocks, U=n0, GA=ga, GP=0, Cq=m, Ca=m)
    return dict(
        family="block-simplex",
        variant="block-simplex3-smooth5",
        params=dict(B=B, k=k, L=L, m=m),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=gq,
        GR=gr,
        kc="perfect",
        kp="perfect",
    )


PARAMS = [(72, 9)]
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
        m = 0
        for r in range(cap):
            if (r >> bi) & 1:
                m |= 1 << r
        val[w] = m
    for i, node in enumerate(c.nodes):
        if node[0] == "g":
            val[i] = _slice(node[1], val[node[2]], val[node[3]], mk)
        elif node[0] == "not":
            val[i] = (~val[node[1]]) & mk
    def eval_lit(lit):
        w, ng = lit
        return ((~val[w]) & mk) if ng else val[w]
    subsets = sorted(combinations(range(B), 3), key=lambda S: tuple(reversed(S)))
    exp_u = [0] * B
    exp_h2 = [0] * B
    exp_h3 = [0] * B
    for r, S in enumerate(subsets):
        bit = 1 << r
        for p in S:
            exp_u[p] |= bit
        exp_h2[S[1]] |= bit
        exp_h3[S[2]] |= bit
    for p in range(B):
        assert eval_lit(u_lits[p]) == exp_u[p]
    for p, lit in h2.items():
        assert eval_lit(lit) == exp_h2[p]
    for p, lit in h3.items():
        assert eval_lit(lit) == exp_h3[p]
    return cap * (B + len(h2) + len(h3))


def branch_coverage_report():
    ex_counts, pr_counts = {}, {}
    for B in SMALL_B:
        c = Circuit()
        bw = (comb(B, 3) - 1).bit_length()
        build_unrank3(c, [c.input() for _ in range(bw)], B, _branch_counts=ex_counts)
    for B, _k in PARAMS:
        c = Circuit()
        bw = (comb(B, 3) - 1).bit_length()
        build_unrank3(c, [c.input() for _ in range(bw)], B, _branch_counts=pr_counts)
    tags = sorted(set(ex_counts) | set(pr_counts))
    return [{"tag": t, "exhaustive_firings": ex_counts.get(t, 0), "params_firings": pr_counts.get(t, 0)} for t in tags]


def small_case_test():
    import random
    checked = 0
    for B in SMALL_B:
        checked += check_unrank3_invariant(B)

    # Exhaustive bit-sliced functional verification of D5_triple(B) on ALL 100% of valid inputs
    # for small instances B in (8, 9, 10) AND on ALL 7,455,000 valid inputs of production B = 72!
    def _bs_add(a, b, mask):
        n_b = max(len(a), len(b))
        out = []
        c_in = 0
        for j in range(n_b):
            aj = a[j] if j < len(a) else 0
            bj = b[j] if j < len(b) else 0
            s = aj ^ bj ^ c_in
            c_in = (aj & bj) | (c_in & (aj ^ bj))
            out.append(s)
        if c_in:
            out.append(c_in)
        return out

    def _bs_mul_const(a, const, mask):
        res = [0]
        shift = 0
        k_c = const
        while k_c:
            if k_c & 1:
                res = _bs_add(res, ([0] * shift) + a, mask)
            k_c >>= 1
            shift += 1
        return res

    def _eval_d5_exhaustive(B_t):
        nonlocal checked
        c3_t = comb(B_t, 3)
        N0_t = 125 * c3_t
        w0_t = (N0_t - 1).bit_length()
        w3_t = (c3_t - 1).bit_length()
        cd, q3, r1, r2, r3 = build_divmod5_triple(B_t)
        d_outs = q3 + r1 + r2 + r3
        assert cd.size(d_outs) == D5_triple(B_t)
        CHUNK_LG = 15  # 32,768 lanes per chunk
        CHUNK = 1 << CHUNK_LG
        full_mask = (1 << CHUNK) - 1
        # Precompute repeating bit-plane patterns for low CHUNK_LG bits
        low_pats = []
        for j in range(CHUNK_LG):
            period = 1 << (j + 1)
            unit = ((1 << (1 << j)) - 1) << (1 << j)
            pat = (full_mask // ((1 << period) - 1)) * unit
            low_pats.append(pat)
        for base in range(0, N0_t, CHUNK):
            cnt = min(CHUNK, N0_t - base)
            mask = (1 << cnt) - 1
            val = {ZERO: 0, ONE: mask}
            x_bp = []
            for j in range(w0_t):
                if j < CHUNK_LG:
                    bp = low_pats[j] & mask
                else:
                    bp = mask if ((base >> j) & 1) else 0
                val[cd.inputs[j]] = bp
                x_bp.append(bp)
            for idx, node in enumerate(cd.nodes):
                if node[0] == "g":
                    val[idx] = _slice(node[1], val[node[2]], val[node[3]], mask)
                elif node[0] == "not":
                    val[idx] = mask ^ val[node[1]]
            q3_bp = [val[w] for w in q3]
            r1_bp = [val[w] for w in r1]
            r2_bp = [val[w] for w in r2]
            r3_bp = [val[w] for w in r3]
            # 1. Exact range check: r1, r2, r3 in [0, 4] for EVERY lane
            for r_bp in (r1_bp, r2_bp, r3_bp):
                assert (r_bp[2] & (r_bp[1] | r_bp[0])) == 0
            # 2. Exact algebraic identity: 125*q3 + 25*r3 + 5*r2 + r1 == v for EVERY lane
            tot = _bs_add(_bs_mul_const(q3_bp, 125, mask), _bs_mul_const(r3_bp, 25, mask), mask)
            tot = _bs_add(tot, _bs_mul_const(r2_bp, 5, mask), mask)
            tot = _bs_add(tot, r1_bp, mask)
            for j in range(max(len(tot), w0_t)):
                tj = tot[j] if j < len(tot) else 0
                xj = x_bp[j] if j < w0_t else 0
                assert tj == xj
            checked += cnt
        return cd, d_outs, N0_t

    for B_sm in (8, 9, 10):
        cd_s, do_s, N0_s = _eval_d5_exhaustive(B_sm)
        assert _full_odc_check(cd_s, do_s, list(range(N0_s)), full=True) == 0
        checked += 1

    cd, d_outs, N0_p = _eval_d5_exhaustive(72)
    assert cd.size(d_outs) == D5_triple(72) == 390
    rng = random.Random(2026072)
    d_vecs = list(range(200)) + list(range(N0_p - 200, N0_p)) + [rng.randrange(N0_p) for _ in range(2000)]
    assert _full_odc_check(cd, d_outs, d_vecs, full=True) == 0
    checked += 1

    def _make_lg(c_obj):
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

    ce5 = Circuit()
    e5_in = [(ce5.input(), 0) for _ in range(4)]
    e5_l = build_e5_dec_lits(_make_lg(ce5), e5_in[0], e5_in[1:], pos_out=True)
    assert all(ng == 0 for _, ng in e5_l)
    e5_o = [w for w, _ in e5_l]
    assert ce5.size(e5_o) == 8
    v5 = [en_v | (qv << 1) for en_v in (0, 1) for qv in range(5)]
    for en_v in (0, 1):
        for qv in range(5):
            assert ce5.evaluate([en_v, qv & 1, (qv >> 1) & 1, (qv >> 2) & 1], e5_o) == [1 if (en_v and i == qv) else 0 for i in range(5)]
            checked += 1
    assert _full_odc_check(ce5, e5_o, v5, full=True) == 0
    checked += 1

    for k_t in (2, 3, 4):
        ck = Circuit()
        en_w = (ck.input(), 0)
        rb = [(ck.input(), 0) for _ in range(k_t)]
        qb = [(ck.input(), 0) for _ in range(3)]
        ol = build_e5_smooth_lits(_make_lg(ck), en_w, rb, qb, pos_out=True)
        assert all(ng == 0 for _, ng in ol)
        ow = [w for w, _ in ol]
        assert ck.size(ow) == e5_smooth_gates(k_t)
        L_t = 5 * (1 << k_t)
        vecs_k = []
        for en_v in (0, 1):
            for qv in range(5):
                for rv in range(1 << k_t):
                    idx_exp = qv * (1 << k_t) + rv
                    got = ck.evaluate([en_v] + [(rv >> j) & 1 for j in range(k_t)] + [(qv >> j) & 1 for j in range(3)], ow)
                    assert got == [1 if (en_v and idx == idx_exp) else 0 for idx in range(L_t)]
                    vecs_k.append(en_v | (rv << 1) | (qv << (1 + k_t)))
                    checked += 1
        if k_t in (2, 3):
            assert _full_odc_check(ck, ow, vecs_k, full=True) == 0
            checked += 1

    ck9 = Circuit()
    en9 = (ck9.input(), 0)
    rb9 = [(ck9.input(), 0) for _ in range(9)]
    qb9 = [(ck9.input(), 0) for _ in range(3)]
    ol9 = build_e5_smooth_lits(_make_lg(ck9), en9, rb9, qb9, pos_out=True)
    ow9 = [w for w, _ in ol9]
    assert ck9.size(ow9) == e5_smooth_gates(9) == 2708
    for en_v, qv, rv in [(0, 0, 0), (0, 4, 511), (1, 0, 0), (1, 2, 317), (1, 4, 511)]:
        got = ck9.evaluate([en_v] + [(rv >> j) & 1 for j in range(9)] + [(qv >> j) & 1 for j in range(3)], ow9)
        assert got == [1 if (en_v and idx == qv * 512 + rv) else 0 for idx in range(2560)]
        checked += 1

    for B_t, k_t in [(8, 2), (9, 2), (10, 2), (8, 3)]:
        L_t = 5 * (1 << k_t); m_t = B_t * L_t; ke = k_t + 3
        cq, vo, q2o = build_bs_s5_query(B_t, k_t)
        assert cq.size(vo + q2o) == U3(B_t) + D5_triple(B_t) + 3 * ke + (4 * B_t - 12) * ke + B_t * e5_smooth_gates(k_t) + m_t
        checked += 1

    ca4, oa4 = build_bs_answer(4, 5)
    assert ca4.size(oa4) == comb(4, 3) * (4 * 125 + 4 * 25 - 3 * 5) + 20 * (comb(3, 2) - 1)
    cr, ro = build_bs_reconstruct(160)
    assert cr.size([ro]) == 3 * 160 - 1
    checked += 2

    B_e, k_e = 8, 2
    L_e, m_e = 20, 160
    c3_e = comb(B_e, 3)
    w0_e = (125 * c3_e - 1).bit_length()
    subsets = sorted(combinations(range(B_e), 3), key=lambda S: tuple(reversed(S)))
    h = 0xD1B54A32D192ED03
    db = {}
    for tr in subsets:
        cube = [[[0] * L_e for _ in range(L_e)] for _ in range(L_e)]
        for u in range(L_e):
            for v in range(L_e):
                for w_i in range(L_e):
                    h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                    cube[u][v][w_i] = (h >> 33) & 1
        db[tr] = cube

    def eval_ans(q_vec):
        ans = [0] * m_e
        for b1, b2, b3 in subsets:
            cube = db[(b1, b2, b3)]
            q1s = q_vec[b1 * L_e:(b1 + 1) * L_e]
            q2s = q_vec[b2 * L_e:(b2 + 1) * L_e]
            q3s = q_vec[b3 * L_e:(b3 + 1) * L_e]
            for u in range(L_e):
                for v in range(L_e):
                    for w_i in range(L_e):
                        if cube[u][v][w_i]:
                            if q2s[v] & q3s[w_i]: ans[b1 * L_e + u] ^= 1
                            if q1s[u] & q3s[w_i]: ans[b2 * L_e + v] ^= 1
                            if q1s[u] & q2s[v]: ans[b3 * L_e + w_i] ^= 1
        return ans

    cq, vo, q2o = build_bs_s5_query(B_e, k_e)
    for rk in (0, 1, 17, 55):
        b1, b2, b3 = subsets[rk]
        for x1v, x2v, x3v in [(0, 0, 0), (19, 0, 12), (4, 15, 19)]:
            x1_lo, x1_hi = x1v & 3, x1v >> 2
            x2_lo, x2_hi = x2v & 3, x2v >> 2
            x3_lo, x3_hi = x3v & 3, x3v >> 2
            q0_v = ((rk * 5 + x3_hi) * 5 + x2_hi) * 5 + x1_hi
            inp_i = ([(x1_lo >> j) & 1 for j in range(2)]
                     + [(x2_lo >> j) & 1 for j in range(2)]
                     + [(x3_lo >> j) & 1 for j in range(2)]
                     + [(q0_v >> j) & 1 for j in range(w0_e)])
            zb = [rng.randrange(2) for _ in range(m_e)]
            q_res = cq.evaluate(inp_i + zb, vo + q2o)
            v_vec, q2_vec = q_res[:m_e], q_res[m_e:]
            a1 = eval_ans(zb); a2 = eval_ans(q2_vec)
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
                "id": f"bs_s5_B{p['params']['B']}_k{p['params']['k']}",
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
