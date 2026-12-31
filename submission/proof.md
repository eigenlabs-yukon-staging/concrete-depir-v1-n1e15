# Hybrid Half-Cube Finite-Difference + Antipodal Even-Odd Hadamard Two-Server PIR (`hc-aeh4-4KiB`)

> Written against `rules.md` revision 6.4, sections 2 to 8. This submission combines two self-contained, perfectly
> correct (`ε_c = 0`), perfectly one-server private (`ε_p = 0`) two-server PIR schemes with 4 KiB (`w = 32768`)
> records via direct sum (`rules.md` §6.1):
> - **Part A (`halfcube-fd-4KiB`):** Half-Cube finite-difference PIR (`m = 2D − 1`, odd `D ≥ 5`), storing only the
>   upper half-cube `|y| ≥ D` (`S = w·2^{m−1}`).
> - **Part B (`aeh4-1c-4KiB`):** Antipodal Even-Odd Hadamard PIR over one's-complement rings `Z_{2^B − 1}`
>   (`B = 2^k ≥ 4` dividing `w = 32768`, `m_w = w / B`), achieving `S = 4w ≈ 1.000n`, `R = 1` (`W ≈ 0.250n`),
>   `G_A,j = 0`, `G_P,j = m_w·(48B − 52)`, and `G_R = 6w + 6B − 8` (all verified `0` findings under
>   `checkers/odc_scan.py` with `full=True`).
>
> At `n = 10^{15}` bits, their nominated direct sums shatter both the `S ≤ 1.1n` and `S ≤ 2.0n` storage-budget regimes:
> - **`S ≤ 1.1n` (`263·hc_D13 + 7,287,697,210·aeh4_B32768`):** `W = 240,919,028,969,808` (`31.17%` below `4de94be`),
>   `S = 1,099,798,827,761,664` (`1.0998n`), `C = 240,919,028,957,211`, `L = 1,441,283,253,781,285`, `P = 13,858,982,251,161,656`.
> - **`S ≤ 2.0n` (`2,636·hc_D13 + 4,202,525,083·aeh4_B32768`):** `W = 158,914,278,288,960` (`26.44%` below `6e3d6bc`
>   and `36.44%` below `eoh_k4`), `S = 1,999,989,693,087,744` (`1.99999n`), `C = 158,914,278,162,459`,
>   `L = 911,079,944,639,847`, `P = 21,609,419,051,297,924`.

---

# Part A: Half-Cube Finite-Difference PIR (`halfcube-fd-4KiB`)

# Half-Cube finite-difference two-server PIR with complement-pair addressing (4 KiB records)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every odd integer `D ≥ 5` with `m = 2D − 1` and
> `r = (D − 1) / 2`, the homogeneous degree-`D` multilinear polynomial `f_c(y)` over F₂ vanishes identically on the
> entire lower half-cube `{y ∈ {0, 1}^m : |y| < D}`. We store only the upper half-cube `{y : |y| ≥ D}` — exactly
> `2^{m − 1}` 4 KiB blocks, cutting server storage in half (`S_j = w·2^{m−1}` instead of `w·2^m`) — indexed without
> any ranking circuit via the explicit complement-pair bijection `φ(y) = (y_0 XNOR y_{m−1}, …, y_{m−2} XNOR y_{m−1})`
> onto `{0, 1}^{m − 1}`, costing only `G_A,j = 2·(m − 1)` total server answer gates across all `V(m, r)` reads.

Notation. `w = 32768` (one 4 KiB block). `C(a, b)` is a binomial coefficient (`0` when `b < 0` or `b > a`).
`V(m, r) = Σ_{s=0..r} C(m, s)`. `[m] = {0, …, m − 1}`. For `U ⊆ [m]`, `1_U ∈ {0, 1}^m` is its indicator vector and
`int(x) = Σ_p x_p 2^p`. All arithmetic on bits is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `D ≥ 5` be an odd integer, put `m = 2D − 1` and `r = (D − 1) / 2`. There is a two-server PIR scheme
for databases of `n0 = w·C(m, D)` bits, with perfect correctness and perfect one-server privacy, whose circuits have,
for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `w·2^{m − 1}` |
| `R_j` (read nodes) | `V(m, r)` |
| `B_j` (distinct blocks read) | `V(m, r)` |
| `U_j` (distinct stored bits used) | `w·V(m, r)` |
| `G_A,j` (answer gates) | `2·(m − 1)` |
| `G_P,j` (preprocessing gates) | `w·Z(m, D)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `w·V(m, r)` |

and, for the client,

    G_Q = Q_hc(D),
    G_R = Σ_{s=2..r} C(m, s) + 2·(14·r^2 + 4·r + G_dp(m, D)) + 2·(V(m, r) − 1) + w·(4·V(m, r) − 1) + 3·(w − 1),

where

    Z(m, D)   = Σ_{p=0..m−1} Σ_{t=1..min(D, m−p)} C(m − p − 1, t − 1)·(2^p − V(p, D − t)),
    G_dp(m,D) = 2 · Σ_{s=1..r} Σ_{p=s−1..m−1} C(p, s − 1)·(2·min(r − s, m − 1 − p) + 1),

and `Q_hc(D)` is the exact number of gates of the complement-unranking query circuit `build_query(D)` of §4.3,
computed deterministically by `costs.py`. Hence the scored costs for one native point are

    W = w·V(m, r) + 2·(m − 1),   S = w·2^{m − 1},   C = m + w·V(m, r),
    L = Q_hc(D) + G_R,           P = w·2^{m − 1} + w·Z(m, D),

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index (complement colex numbering).** The index `i ∈ [n0]` arrives as `⌈log₂ n0⌉` binary wires. Because `w = 2^{15}`,
the low 15 wires are `c = i mod w` and the high wires are `s = ⌊i / w⌋ ∈ [C(m, D)]` (pure wiring). Since
`C(m, D) = C(m, D − 1)`, `s` names the `s`-th `(D − 1)`-subset `S^c ⊆ [m]` in colex order, and the target `D`-subset
is its complement `S = [m] \ S^c` (`|S| = D`). Let `u = 1_{S^c} ∈ {0, 1}^m`, so `1_S = ¬u`.

**Polynomials.** Copy `c ∈ [w]` has one coefficient `a^c_T = x_{w·rank(T^c) + c}` for each `D`-subset `T ⊆ [m]`
and defines the homogeneous degree-`D` multilinear polynomial

    f_c(y) = ⊕_{|T| = D} a^c_T · Π_{p ∈ T} y_p,    y ∈ {0, 1}^m.

Observe that `f_c(y) = 0` identically whenever `|y| < D`, because no `D`-subset `T` is contained in `y`.

**Complement-pair bijection and layout of `DS_1`, `DS_2` (both identical).** Define
`φ: {0, 1}^m → {0, 1}^{m − 1}` by

    φ(y) = (y_0 XNOR y_{m−1},  y_1 XNOR y_{m−1},  …,  y_{m−2} XNOR y_{m−1}).

**Lemma 1 (Half-cube bijection).** The restriction of `φ` to `H^+ = {y ∈ {0, 1}^m : |y| ≥ D}` is a bijection onto
`{0, 1}^{m − 1}`.

*Proof.* Since `m = 2D − 1` is odd, `y ↦ ¬y` pairs every vector of weight `≥ D` with a unique vector of weight
`≤ D − 1`, so `|H^+| = 2^{m − 1} = |{0, 1}^{m − 1}|`. If `φ(y) = φ(y')` for `y, y' ∈ H^+`, then either
`y_{m−1} = y'_{m−1}` (forcing `y_p = y'_p` for all `p < m − 1`, hence `y = y'`) or `y_{m−1} = ¬y'_{m−1}` (forcing
`y_p = ¬y'_p` for all `p < m − 1`, hence `y' = ¬y`, impossible since `|y| + |¬y| = 2D − 1` implies `|¬y| ≤ D − 1`).
Thus `φ|_{H^+}` is injective between finite sets of equal size, hence bijective. ∎

For each `y ∈ H^+`, block number `int(φ(y)) ∈ [0, 2^{m − 1})` of `DS_j` stores the `w` bits
`f_0(y), …, f_{w − 1}(y)`. Thus `S_j = w·2^{m − 1}` bits, with one 4 KiB record per upper-half-cube evaluation point.

**Query.** The client computes `u = 1_{S^c}` from `s`, draws `z` uniformly from `{0, 1}^m` (`m` fair coins), sets
`q_1 = z` and `q_2 = z ⊕ (¬u) = z XNOR u`, sends `q_1` to server 1 and `q_2` to server 2, and keeps client state
`(u, q_1, q_2, c)`.

**Answer.** Server `j ∈ {1, 2}` receives `q_j ∈ {0, 1}^m`. For each set `E ⊆ [m]` with `|E| ≤ r`, in fixed public
order `E_0 = ∅, E_1, …, E_{V − 1}` (by size, then lexicographically), it reads block `int(φ(q_j ⊕ 1_E))` of `DS_j`
and forwards all `V(m, r)` blocks as `a_j ∈ {0, 1}^{w·V(m, r)}`.

**Reconstruction.** For each listed `E`, the client computes:
- the subset predicate `π_E = [E ⊆ S] = ∧_{p ∈ E} (¬u_p)`,
- the half-cube validity predicates `w_{1,E} = [|q_1 ⊕ 1_E| ≥ D]` and `w_{2,E} = [|q_2 ⊕ 1_E| ≥ D]`, and
- the combined masks `m_{1,E} = π_E ∧ w_{1,E}` and `m_{2,E} = π_E ∧ w_{2,E}`.

It computes `Y = ⊕_{|E| ≤ r} ((m_{1,E} ∧ A_1[E]) ⊕ (m_{2,E} ∧ A_2[E]))` bitwise over all `w` copies, and outputs
bit `c` of `Y`.

## 2. Correctness

Fix any database `x`, any index `i = w·s + c` (determining `S = [m] \ S^c` with `|S| = D`), and any coin string
`z ∈ {0, 1}^m`. Let `y_{1,E} = q_1 ⊕ 1_E = z ⊕ 1_E` and `y_{2,E} = q_2 ⊕ 1_E = z ⊕ 1_{S △ E}`.

- For any `j ∈ {1, 2}` and `|E| ≤ r`: if `|y_{j,E}| ≥ D` (i.e., `w_{j,E} = 1`), then `y_{j,E} ∈ H^+`, so by Lemma 1
  block `int(φ(y_{j,E}))` holds `f(y_{j,E})`, and `w_{j,E} ∧ A_j[E] = f(y_{j,E})`. If `|y_{j,E}| < D`
  (i.e., `w_{j,E} = 0`), then `f(y_{j,E}) = 0` identically and `w_{j,E} ∧ A_j[E] = 0 = f(y_{j,E})`.
- Thus for every `E` with `|E| ≤ r` and `E ⊆ S` (`π_E = 1`), server 1 contributes `f(z ⊕ 1_E)` (covering every
  `U ⊆ S` with `|U| ≤ r`) and server 2 contributes `f(z ⊕ 1_{S \ E})` (covering every `U ⊆ S` with
  `|U| = D − |E| ≥ r + 1`). Since `D = 2r + 1`, every `U ⊆ S` appears exactly once.
- By the standard finite-difference identity on homogeneous degree-`D` multilinear polynomials over F₂,
  `⊕_{U ⊆ S} f_c(z ⊕ 1_U) = a^c_S = x_i`.

Correctness holds for every database, index, and coin string: `ε_c = 0` (perfect).

## 3. Privacy

Server `j`'s data structure `DS_j` depends only on `x`, and `Answer_j` is deterministic with no server coins.
`q_1 = z` is uniform on `{0, 1}^m`, and for every fixed `u = 1_{S^c}`, `q_2 = z XNOR u` is uniform on `{0, 1}^m`.
Hence each server's complete view has identical distribution for all indices: `ε_p = 0` (perfect).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = w·Z(m, D)`, `S_j = w·2^{m − 1}`

Per copy, initialize `F(y) = a_y` for `|y| = D` and `F(y) = 0` otherwise, and run the subset zeta transform for
`p = 0, …, m − 1`: for every `y` with `y_p = 1`, set `F(y) ← F(y) ⊕ F(y ⊕ e_p)`. As shown in standard zeta-transform
counting, step `p` combines two non-constant wires iff `t = |y ∩ {p, …, m − 1}| ∈ [1, min(D, m − p)]` and
`a = |y ∩ {0, …, p − 1}| ≥ D − t + 1`, which in particular implies `|y| = t + a ≥ D + 1 > D`. Every output `F(y)`
with `|y| < D` remains constant `0`, and every charged gate feeds the stored outputs `{F(y) : |y| ≥ D}`, wired to
block `int(φ(y))` of `DS_j`. Total: `w·Z(m, D)` gates and `S_j = w·2^{m − 1}` stored bits. Every stored block `b`
corresponds to a unique `y ∈ H^+` and is read and used on executions with `q_j = y` (`E = ∅`, `w_{j,∅} = 1`), so
no stored bit is padding.

### 4.2 Answer: `G_A,j = 2·(m − 1)`, `R_j = B_j = V(m, r)`, `U_j = w·V(m, r)`

Given `q_j ∈ {0, 1}^m`:
1. Compute `u_p = q_{j, p} XNOR q_{j, m−1}` for `p = 0, …, m − 2` (`m − 1` XNOR gates).
2. Compute `¬u_p` for `p = 0, …, m − 2` (`m − 1` NOT gates).

For any `E ⊆ [m]` with `|E| ≤ r` and `y = q_j ⊕ 1_E`, bit `p ∈ {0, …, m − 2}` of `φ(y)` satisfies

    y_p XNOR y_{m−1} = (q_{j,p} ⊕ E_p) XNOR (q_{j,m−1} ⊕ E_{m−1}) = u_p ⊕ (E_p ⊕ E_{m−1}),

which is wire `u_p` if `E_p = E_{m−1}` and wire `¬u_p` if `E_p ≠ E_{m−1}`. Thus every one of the `V(m, r)` read
addresses `int(φ(q_j ⊕ 1_E)) ∈ [0, 2^{m − 1})` is pure wiring (`0` additional gates), and every `u_p` and `¬u_p`
feeds read addresses directly (`E = ∅` uses every `u_p`; `E = {p}` uses `¬u_p` since `r ≥ 2`), so no NOT gate is
absorbable (`rules.md` §5 kind 3).

**Distinctness of read addresses (`B_j = R_j = V(m, r)`):** For any two distinct sets `E ≠ E'` with `|E|, |E'| ≤ r`,
`φ(q_j ⊕ 1_E) = φ(q_j ⊕ 1_{E'})` would imply `(q_j ⊕ 1_E) ⊕ (q_j ⊕ 1_{E'}) = 1_E ⊕ 1_{E'} ∈ {0^m, 1^m}`. Since
`0 < |E △ E'| ≤ 2r = D − 1 < 2D − 1 = m`, this is impossible. Hence all `V(m, r)` read addresses are distinct on
every execution (`B_j = R_j = V(m, r)`, no static duplicate reads). Every bit of every read block is sent in `a_j`
and used on executions with `E ⊆ S` and `|q_j ⊕ 1_E| ≥ D` (`U_j = w·V(m, r)`). Total answer gates: `G_A,j = 2·(m − 1)`.

### 4.3 Query: `G_Q = Q_hc(D)` (procedure-defined count)

The query circuit `build_query(D)` takes the rank `s ∈ [0, C(m, D_c))` (`b = ⌈log₂ C(m, D_c)⌉` binary wires, where
`m = 2D − 1` and `D_c = D − 1`) and `m` uniform coin wires `z`, computes the complement membership vector
`u = 1_{S^c} = build_unrank(s, m, D_c)`, and outputs `u` together with `q_2 = z ⊕ (1^m ⊕ u)` (`q_{2,p} = z_p XNOR u_p`
for `p = 0, …, m − 1`, absorbing any negated literal of `u_p` into an XOR gate).

**Uniform structural unranking procedure `build_unrank(s, m, D_c)` (valid for all `m, D_c` with `3 ≤ D_c ≤ (m − 1)/2`,
and in particular for every odd `D ≥ 5` with `m = 2D − 1, D_c = D − 1`):**
All internal wires are tracked as signed literals `(wire, polarity)` so `lgate(table, a, b, allow_neg_out)` folds
constants, equal/complementary inputs, single-variable tables, and input polarities into the 4-bit truth table of a
single `Circuit.gate` call (and canonicalizes/deduplicates identical gates; `allow_neg_out = False` forces a positive
output wire when required). State flags `τ_1, …, τ_{D_c}` are maintained only for non-zero remaining counts
`t ∈ {1, …, D_c}` (no `τ_0` gate is built). At compile time the builder tracks, for each reachable true state
`t* ∈ {0, 1, …, D_c}`, a sorted union `I_{t*}` of closed integer intervals (merged by `merge_iv_c`, which collapses
to the enclosing hull `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`; block decompositions
`split_blocks_c` over `width`-bit blocks collapse soundly to `[(k << width, ((ke + 1) << width) - 1)]` whenever
`ke − k > BLOCK_CAP = 4`) and a set `P_{t*}` of pending Rule-4b shift bit positions.

*Pseudocode of `build_unrank(s_wires, m, D_c)`:*
```text
Init: T = {D_c: 1}, I = {D_c: [(0, C(m, D_c) - 1)]}, P = {D_c: ∅}, s = s_wires, u = [0]^m
For p = m - 1 down to 0:
  1. Bus trim:
     w_s = ceil(log2(max_{t in T} C(p+1, t)))  (0 if max <= 1);  s = s[:w_s]
     For t* in dom(I) intersect ({0} U T): I[t*] = mod_iv_c(I[t*], 2^{w_s})  (or [(0,0)] if w_s = 0)
  2. Per-state comparison & Rule 3 (cap-prefix carry folding):
     For each t in T with T[t] != 0:
       const = C(p, t); cap_t = C(p+1, t)
       If const == 0: incs[t] = T[t]; continue
       If const >= cap_t: continue
       w_t = min(len(s), ceil(log2(cap_t))); rem_w = ceil(log2(C(p, t-1)))  (0 if C(p,t-1) <= 1)
       neg = 2^{w_t + 1} - const; carry = 0; skipped_mask = 0
       For j = 0 .. w_t - 1:
         kb = (neg >> j) & 1; record carries[j] = (carry, kb)
         If P[t] == ∅ and kb == 1 and ((const >> j) & 1) == 0 and j >= rem_w
            and ((const & ~((1 << (j+1)) - 1)) | (1 << j)) >= cap_t:
           skipped_mask |= (1 << j); continue          # Rule 3: omit OR gate
         carry = OR(s[j], carry) if kb == 1 else AND(s[j], carry)
  3. Rule 5 (sound guard omission):
     can_omit = True
     For each t2 in dom(I) \ {t}:
       iv2 = mod_iv_c(I[t2], 2^{w_t})
       If max_{x in iv2} (x & ~skipped_mask) < const: continue                  # Clause (a)
       If t == 1 and t2 > 0 and (C(p, t2) == 0 or (C(p, t2) <= const and w_{t2} >= w_t)):
         continue                                                               # Clause (b)
       can_omit = False; break
     incs[t] = carry if can_omit else AND(T[t], carry)
     If t >= 2: append (t, const, cap_t, incs[t], carries, w_t, rem_w) to new_s_terms   # Rules 1 & 2
  4. Membership output:
     u[p] = OR_{t in incs} incs[t]  (positive wire at final OR)
  5. Rule 4b (multi-step carry-delta eligibility):
     r4_fold = ∅
     For (t, const, cap_t, inc, carries, w_t, rem_w) in new_s_terms, for j = 0 .. min(w_t, rem_w) - 1:
       If every j1 in P[t] satisfies (j1 >= rem_w and j < j1) or (j1 == j and carries[j].kb == 1):
         If carries[j].carry != 0 and _check_multistep_r4b(p, t, j, const, cap_t):
           add (t, j) to r4_fold
     where _check_multistep_r4b(p, t, j, const, cap_t) checks:
       low = const mod 2^j > 0; s_min = (const & ~(2^j - 1)) + 2^j; s_min + 2^j >= cap_t;
       lo = s_min - const; hi = min(cap_t - 1, s_min + low - 1) - const < 2^j;
       and stepping (pp, tt) = (p-1, t-1), (p-2, t-2), ...: while tt >= 1, require
       lo >= C(pp, tt) and hi < 2^j; return True once tt == 1 or ceil(log2(C(pp, tt-1))) <= j,
       else update lo -= C(pp, tt), hi -= C(pp, tt).
  6. State & compile-time interval/shift updates:
     Update I'[0] from I[0] and (I[1] restricted to s mod 2^{w_1} = p).
     For each t in (T U {t'-1 : t' in incs}) \ {0}:
       stay = T[t] & ~incs[t]  (if t in incs else T[t]);  T'[t] = stay | incs[t+1]
       Update I'[t] by merging: (i) staying values in I[t] with s mod 2^{w_t} < C(p, t), and
       (ii) taking values from I[t+1] with s mod 2^{w_{t+1}} in [C(p, t+1), hi_cap] shifted by
            -C(p, t+1) mod 2^{rem_w_{t+1}} plus +{0, 2^{sj}} for all active shifts sj in P'[t],
       where P'[t] = {j < rem_w_{t+1} : (t+1, j) in r4_fold or j in P[t+1]}.
  7. Residual bus update (Rules 1, 2, 4):
     next_w = ceil(log2(max_{t in T'} C(p, t)))  (0 if max <= 1);  s = s[:next_w]
     For (t, const, cap_t, inc, carries, w_t, rem_w) in new_s_terms:
       For j = 0 .. min(next_w, w_t, rem_w) - 1 with (cy, kb) = carries[j]:
         If (t, j) in r4_fold:
           if kb == 0: s[j] = s[j] ^ inc          # kb == 1: no gate (0 flip)
         Else:
           delta = (inc & ~cy) if kb == 1 else (inc & cy)
           s[j] = s[j] ^ delta
Return u[0..m-1].
```

**Theorem (Universal correctness of `build_unrank` for all `3 ≤ D_c ≤ (m − 1)/2`, hence every odd `D ≥ 5`).**
For any valid rank `s_0 ∈ [0, C(m, D_c))`, let `S^c ⊆ [m]` be the `s_0`-th `D_c`-subset in colex order, and at the start
of step `p ∈ {m − 1, …, 0}` let `(t*, r*)` be the exact mathematical greedy unranking state:
`t* = |S^c ∩ {0, …, p}| ∈ {0, …, D_c}` and `r* = Σ_{u=1..t*} C(c_u, u) ∈ [0, C(p + 1, t*))`. Let
`s_bus = int(s[:w_s])`. We prove by downward induction on `p = m − 1, …, 0` that:
- **(I1 — Exact one-hot state flags):** For every `t ∈ T` (all `t ≥ 1`), `τ_t = [t* = t]`.
- **(I2 — Residual and pending-shift contract):** Whenever `t* ≥ 1`, `s_bus mod 2^{w_{t*}} = r* + δ`, where either
  `δ = 0`, or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain:
  for every `k ≥ 0` while `t* − k ≥ 1` and (`k = 0` or `rem_w(p − k + 1, t* − k + 1) > j`), the residual
  `r*_k = r* − Σ_{a=0..k-1} C(p − a, t* − a)` satisfies `C(p − k, t* − k) ≤ r*_k < 2^j`.
- **(I3 — Sound true-state interval inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}`.

*Proof.*
- **Base (`p = m − 1`):** `t* = D_c ≥ 1`, `r* = s_0 ∈ [0, C(m, D_c))`, `T = {D_c: 1}`, `s_bus = s_0 ∈ I_{D_c} = [(0, C(m, D_c) − 1)]`, `δ = 0`, `P_{D_c} = ∅`. Thus (I1)–(I3) hold.
- **Step `p` comparison (`carry = [r* ≥ C(p, t*)]` when `t* ≥ 1`):**
  If `C(p, t*) = 0` (`p < t*`), `incs[t*] = τ_{t*} = 1 = [r* ≥ 0]`. Otherwise let `x = s_bus mod 2^{w_{t*}} = r* + δ`.
  - If `δ = 0`: `x = r* < cap_{t*} = C(p + 1, t*)`. The full ripple-carry chain of `x + (2^{w_{t*}} − const)` computes
    `c_{w_{t*}} = [x ≥ const]`. Whenever Rule 3 omits an OR gate at `j ≥ rem_w`, we have `kb = 1`, bit `j` of `const`
    is `0`, and `(const & ~(2^{j+1} − 1)) | 2^j ≥ cap_{t*}`. For any `x < cap_{t*}`, if `x` agrees with `const` on all
    bits `> j` (the only case where bit `j` can affect `[x ≥ const]`), then `x_j` must be `0`, so `OR(x_j, c_j) = c_j`
    identically; and since `j ≥ rem_w`, `c_{j+1}` is never used for residual subtraction. Hence `carry = [r* ≥ const]`
    and every carry `c_0, …, c_{rem_w − 1}` is exact.
  - If `δ = 2^j` (`j ∈ P_{t*}`): then `P_{t*} ≠ ∅` disables Rule 3 (`skipped_mask = 0`), and (I2) gives
    `const ≤ r* < 2^j`, so bit `j` and all higher bits of `r*` are `0`; adding `2^j` therefore sets bit `j` to `1`
    without carrying into bit `j + 1`, yielding `const ≤ r* < x = r* + 2^j < 2^{j+1} ≤ 2^{w_{t*}}` (since `j < w_{t*}`).
    Hence `carry = [x ≥ const] = 1 = [r* ≥ const]`, and `x` agrees with `r*` on all bits `< j`, giving exact carries
    `c_0, …, c_{j−1}` and exact low-`j` difference bits.
- **Step `p` guard omission (Rule 5) and exactness of `incs` and `u[p]`:**
  For any active `t ≠ t*`, (I3) guarantees `s_bus ∈ I_{t*}`, so `s_bus mod 2^{w_t} ∈ mod_iv_c(I_{t*}, 2^{w_t})`.
  - Under clause (a), clearing `skipped_mask` bits on `s_bus mod 2^{w_t}` gives a value `< C(p, t)`. Since the skipped
    positions are `kb = 1` OR gates omitted from the ripple carry, the masked ripple chain computes
    `[(s_bus mod 2^{w_t}) & ~skipped_mask ≥ C(p, t)] = 0` (every omitted OR gate simply behaves as if its `s_j` input
    were `0`). Hence `carry = 0 = τ_t ∧ carry`, so `incs[t] = 0`!
  - Under clause (b), `t = 1` and `t* ≥ 1`. If `carry = 1` on `t = 1`, then either `C(p, t*) = 0` (so `incs[t*] = 1`)
    or `C(p, t*) ≤ C(p, 1)` and `w_{t*} ≥ w_1`, in which case
    `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)` (note `C(p, 1) = p`, and for `t = 1` we have
    `rem_w = 0`, `const = p`, so `carry = 1` implies the masked value — and hence `s_bus mod 2^{w_1}` — is `≥ p ≥ C(p, t*)`),
    so `incs[t*] = 1` already fires! Because `t = 1` performs no residual update (Rule 1) and `T'[1]` uses `stay = τ_1 ∧ ¬incs[1]`
    where `τ_1 = 0` on `t* ≠ 1`, a spurious `incs[1] = 1` when `t* ≥ 2` leaves `T'[1] = incs[2]`, leaves `u[p] = 1`
    unchanged (since `incs[t*] = 1`), and leaves `s` unchanged.
  Therefore, for every `t ≥ 2`, `incs[t] = [t* = t ∧ r* ≥ C(p, t)]` is **exact**; `incs[1] = [r* ≥ C(p, 1)]` whenever
  `t* = 1`, and `incs[1] = 0` whenever `t* = 0`; and `u[p] = ∨_t incs[t] = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S^c]`.
- **Preservation of (I1) to `p − 1`:**
  Because `incs[t] = [t* = t ∧ take]` for all `t ≥ 2`, `τ_1 = [t* = 1]`, and `incs[1] = [take]` on `t* = 1`, we obtain
  for every `t ≥ 1`: `stay_t = τ_t ∧ ¬incs[t] = [t* = t ∧ ¬take]` and `T'[t] = stay_t ∨ incs[t + 1] = [t*' = t]`.
  This establishes (I1) at step `p − 1` universally (no `p ≤ 4` special case exists).
- **Preservation of (I2) to `p − 1`:**
  If `t* ≤ 1` or `r* < C(p, t*)` (non-take), then `incs[t] = 0` for all `t ≥ 2`, so `s` is unmodified; moreover, on a
  non-take with `t* ≥ 1`, (I2) at step `p` forces `δ = 0` (since any pending shift requires `r* ≥ C(p, t*)`), so
  `s'_bus mod 2^{w'_{t*}} = r* = r*'` with `δ' = 0`.
  If `t* ≥ 2` and `r* ≥ C(p, t*)` (take), then `incs[t*] = 1` is the **unique** firing term in `new_s_terms`. For each
  bit `j < min(next_w, w_{t*}, rem_w)`:
  - Let `x = r* + δ`. In exact two's-complement subtraction, bit `j` of `(x − const) mod 2^{rem_w}` is
    `x_j ⊕ (c_j ⊕ kb_j)`.
  - First verify that no two shifts can ever stack: for any `(t*, j) ∈ r4_fold`, `j < rem_w ⇒ 2^j < C(p, t* − 1)`;
    if `j ≤ rem_w − 2`, then `s_min + 2^j < const + 2^{j+1} ≤ const + 2^{rem_w − 1} < const + C(p, t* − 1) = cap_{t*}`,
    violating `s_min + 2^j ≥ cap_{t*}`. Thus **only `j = rem_w − 1`** can ever enter `r4_fold`.
  - Case A: `δ = 0`. For every `j < rem_w` not in `r4_fold`, `s'[j]` receives the exact bit `j` of `r*' = r* − const`.
    If `(t*, j) ∈ r4_fold` (`j = rem_w − 1`): on `[const, cap_{t*})`, the carry `c_j` into bit `j` of `r* + (2^{w_{t*}} − const)`
    equals `0` **only** on the single interval `[s_min, min(cap_{t*} − 1, s_min + low − 1)]` (because `s_min + 2^j ≥ cap_{t*}`
    rules out any higher block). When `c_j = 1`, replacing `c_j` by `1` in `c_j ⊕ kb_j` (giving `0` when `kb_j = 1` and
    `1` when `kb_j = 0`) is exact (`δ' = 0`). When `c_j = 0`, we flip bit `j` relative to the exact bit of `r*'`; since
    `_check_multistep_r4b` verified `r*' ≤ hi < 2^j`, bit `j` of `r*'` is `0`, so flipping it produces `r*' + 2^j`
    (`δ' = 2^j`, `j ∈ P'_{t* − 1}`), AND `_check_multistep_r4b` explicitly verified the entire forced-take chain
    `C(p − k, t* − k) ≤ r*'_k < 2^j` until `t* − k = 1` or `rem_w ≤ j`!
  - Case B: `δ = 2^{j_1}` (`j_1 ∈ P_{t*}`). Because `r* < 2^{j_1}`, `x = r* + 2^{j_1}` agrees with `r*` on all bits
    `< j_1`, so subtracting `const` produces `(r* − const) + 2^{j_1} mod 2^{rem_w}`. If `j_1 ≥ rem_w`, the `+2^{j_1}`
    term is completely dropped by the `rem_w`-bit window (and any new `j < j_1` in `r4_fold` faces exact carries
    `c_0, …, c_j`, reducing to Case A!). If `j_1 < rem_w`: the eligibility guard only allows `j = j_1` with `kb_{j_1} = 1`,
    in which case `r* < 2^{j_1}` and `const ≤ r* < 2^{j_1}` imply bit `j_1` of `const` is `0` and bit `j_1` of `x` is
    `1`; since `kb_{j_1} = 1` omits the flip on bit `j_1`, `s'[j_1]` stays `1`, preserving `r*' + 2^{j_1}` without
    stacking (`δ' = 2^{j_1}`, continuing the forced-take chain already verified when `j_1` was introduced).
  In all cases, if `t*' = t* − 1 ≥ 1`, then `w'_{t*'} ≤ rem_w` (since `C(p, t* − 1) = rem_cap`), so `s'_bus mod 2^{w'_{t*'}} = r*' + δ'`
  satisfies (I2) at step `p − 1`.
- **Preservation of (I3) to `p − 1`:**
  Every true transition into `t*'` is covered in `I'[t*']`: `t* = 0` stays or receives `t* = 1` taking `p` (`s_bus mod 2^{w_1} = p`);
  `t* = t` staying has `δ = 0` and `s_bus mod 2^{w_t} < C(p, t)`; `t* = t + 1` taking `p` has
  `s_bus mod 2^{w_{t+1}} ∈ [C(p, t + 1), hi_cap]`, updates its low `rem_w_{t+1}` bits by `−C(p, t + 1) mod 2^{rem_w_{t+1}}`
  plus `{0, +2^{sj}}` for every `sj ∈ P'[t]` while keeping higher bits unchanged. Because `merge_iv_c` and `split_blocks_c`
  are monotone over-approximations (hull collapses can only enlarge intervals) and step `p − 1` applies `mod 2^{w'_s}`,
  `s'_bus ∈ I'[t*']` holds universally. ∎

**Exhaustive small-case, invariant, branch-coverage, line-coverage, and ODC verification (`rules.md` §8.5):**
- `costs.small_case_test()` verifies `branch_coverage_report()` (`0` of the 17 firing rule-level branches used across
  all 11 listed points `D ∈ {5, 7, …, 25}` missed by the 4 exhaustive small cases `SMALL_UNRANK = [(9, 4), (11, 5), (13, 6), (15, 3)]`),
  mechanically verifies `(I1)–(I3)` (`check_unrank_invariant`) at every step and every valid rank on all 4 small cases,
  and exhaustively bit-sliced evaluates `build_query_pair(m, D_c)` on **every** valid rank `s ∈ [0, C(m, D_c))` and
  **every** mask `z ∈ {0, 1}^m` (834,757,088 total checks in ~2 s).
- Source-line coverage (`sys.settrace` over `build_unrank` and its helpers): **285** lines executed by `SMALL_UNRANK`
  vs. **285** lines executed by all 11 listed `D_PARAMS` (**0** missing lines).
- `checkers/odc_scan.py` exhaustively verified `0` single-gate ODC-removable gates and `0` absorbable NOTs on
  `build_query(D)` for `D = 5` (`m = 9`, 126 ranks, `Q = 180`), `D = 7` (`m = 13`, 1,716 ranks, `Q = 500`), and
  `D = 9` (`m = 17`, 24,310 ranks, `Q = 1,136`).

| Construction branch | Exhaustive firings (`SMALL_UNRANK`) | Listed `D_PARAMS` firings (11 pts) | Exhaustive cases firing it |
|---|---:|---:|---|
| `block_hull_collapse` | 8 | 1,101 | `(15,3)`×8 |
| `carry_kb0` | 308 | 21,907 | `(9,4)`×31, `(11,5)`×68, `(13,6)`×115, `(15,3)`×94 |
| `carry_kb1` | 305 | 21,289 | `(9,4)`×47, `(11,5)`×71, `(13,6)`×112, `(15,3)`×75 |
| `const_zero` | 18 | 154 | `(9,4)`×4, `(11,5)`×5, `(13,6)`×6, `(15,3)`×3 |
| `iv_hull_collapse` | 1 | 34 | `(15,3)`×1 |
| `rule1_skip_t1` | 30 | 165 | `(9,4)`×5, `(11,5)`×6, `(13,6)`×7, `(15,3)`×12 |
| `rule2_trim_rem_w` | 98 | 2,585 | `(9,4)`×15, `(11,5)`×24, `(13,6)`×35, `(15,3)`×24 |
| `rule3_cap_prefix_skip` | 13 | 231 | `(9,4)`×1, `(11,5)`×1, `(13,6)`×1, `(15,3)`×10 |
| `rule4_normal_kb0` | 213 | 20,317 | `(9,4)`×18, `(11,5)`×51, `(13,6)`×92, `(15,3)`×52 |
| `rule4_normal_kb1` | 200 | 18,992 | `(9,4)`×31, `(11,5)`×47, `(13,6)`×77, `(15,3)`×45 |
| `rule4b_1step_kb0` | 7 | 263 | `(9,4)`×2, `(11,5)`×2, `(13,6)`×2, `(15,3)`×1 |
| `rule4b_1step_kb1` | 7 | 248 | `(9,4)`×1, `(11,5)`×2, `(13,6)`×3, `(15,3)`×1 |
| `rule4b_multistep_kb1` | 1 | 145 | `(13,6)`×1 |
| `rule4b_pend_skip` | 2 | 845 | `(13,6)`×2 |
| `rule5_guarded` | 122 | 2,738 | `(9,4)`×18, `(11,5)`×28, `(13,6)`×41, `(15,3)`×35 |
| `rule5_t1_dom` | 4 | 2 | `(9,4)`×2, `(11,5)`×2 |
| `rule5_unguarded` | 6 | 12 | `(9,4)`×2, `(11,5)`×2, `(13,6)`×1, `(15,3)`×1 |

Exact `Q_hc(D)` values for the 11 listed points `D = 5, 7, …, 25`:

| `D` | `m = 2D−1` | `Q_hc(D)` | `D` | `m = 2D−1` | `Q_hc(D)` | `D` | `m = 2D−1` | `Q_hc(D)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 9 | 180 | 7 | 13 | 500 | 9 | 17 | 1,136 |
| 11 | 21 | 2,161 | 13 | 25 | 3,622 | 15 | 29 | 5,598 |
| 17 | 33 | 8,360 | 19 | 37 | 11,979 | 21 | 41 | 16,385 |
| 23 | 45 | 21,660 | 25 | 49 | 28,015 | | | |

### 4.4 Reconstruction: `G_R` (exact closed form)

Inputs: `(u, q_1, q_2, c)` and server answers `A_1[E], A_2[E]` (`|E| ≤ r`). The circuit has five stages:

- **Stage 1 — Subset predicates `π_E = ∧_{p ∈ E} (¬u_p)` for `2 ≤ |E| ≤ r` (`Σ_{s=2..r} C(m, s)` gates).**
  For `|E| = 2`, `π_{{p_1, p_2}} = ¬u_{p_1} ∧ ¬u_{p_2}` (one 2-input NOR gate, table `0b0001`). For `3 ≤ |E| ≤ r`,
  `π_E = π_{E \ {max E}} ∧ ¬u_{max E}` (one 2-input gate, table `0b0100`). Zero standalone NOT gates are emitted.
  Total: `Σ_{s=2..r} C(m, s)` gates.

- **Stage 2 — Half-cube weight predicates `w_{j,E} = [|q_j ⊕ 1_E| ≥ D]` (`2·(14·r^2 + 4·r + G_dp(m, D))` gates).**
  Run the following identical subcircuit separately on `q_1` and on `q_2`:
  1. *Unary threshold counter (`14·r^2 + 4·r` gates):* Compute `P[k] = [|q| ≥ k]` for `k ∈ [D − r, D + r] = [r + 1, 3r + 1]`
     via prefix DP over `i = 0, …, m − 1` (`m = 4r + 1`), keeping only thresholds `k ∈ [k_min(i), k_max(i)]` reachable
     from `[r + 1, 3r + 1]`, where `k_min(i) = max(1, i − 3r + 1)` and `k_max(i) = min(i + 1, 3r + 1)`:
     `dp_i[k] = dp_{i−1}[k] ∨ (q_i ∧ dp_{i−1}[k − 1])` (with `dp[0] = 1` and `dp_{i−1}[i + 1] = 0`).
     *Exact gate count:*
     - Bottom edge `k = 1` (`i = 0, …, 3r`): `i = 0` gives wire `q_0` (`0` gates); `i = 1, …, 3r` give `dp_{i−1}[1] ∨ q_i` (`1` gate each, `3r` gates).
     - Top diagonal `k = i + 1` (`i = 1, …, 3r`): `dp_{i−1}[i] ∧ q_i` (`1` gate each, `3r` gates).
     - Interior cells `2 ≤ k ≤ i`: both inputs are distinct non-constant wires (`2` gates per cell). For `i = 2, …, 3r`,
       there are `i − 1` cells, summing to `(3r − 1)·3r / 2 = (9r^2 − 3r) / 2`. For `i = 3r + 1, …, 4r`, write
       `i = 3r + u` (`u = 1, …, r`); there are `(3r + 1) − (u + 1) + 1 = 3r + 1 − u` cells, summing to
       `r·(3r + 1) − r(r + 1) / 2 = (5r^2 + r) / 2`. Total interior cells: `(14r^2 − 2r) / 2 = 7r^2 − r`, costing
       `2·(7r^2 − r) = 14r^2 − 2r` gates.
     Summing all three: `3r + 3r + (14r^2 − 2r) = 14·r^2 + 4·r` gates, exact for every `r ≥ 1`.
  2. *Monotone subset weight DP (`G_dp(m, D)` gates):* Put `g(∅, k) = P[k]` for `k ∈ [D − r, D + r]`. For each
     non-empty `E` with `|E| = s ∈ {1, …, r}`, `p = max E`, `E' = E \ {p}`, let `h(E) = min(r − s, m − 1 − p)` be
     the maximum number of elements appendable after `p` without exceeding size `r`. For every `δ ∈ [−h(E), h(E)]`
     and `k = D + δ`, compute `g(E, k) = [|q ⊕ 1_E| ≥ k]` from `a = g(E', k − 1)` and `b = g(E', k + 1)`:
     - When `q_p = 0`, flipping bit `p` increases Hamming weight by `+1`, so `g(E, k) = g(E', k − 1) = a`.
     - When `q_p = 1`, flipping bit `p` decreases Hamming weight by `−1`, so `g(E, k) = g(E', k + 1) = b`.
     Because `|q ⊕ 1_{E'}| ≥ k + 1 ⇒ |q ⊕ 1_{E'}| ≥ k − 1`, we have `a ≥ b` identically on every input, so the
     multiplexer simplifies without loss to the **2-gate** monotone update `g(E, k) = b ∨ (a ∧ ¬q_p)` (table `0b0100`
     plus OR). Output `w_E = g(E, D)`. Since `|E| = s` with `max E = p` has `C(p, s − 1)` sets and `2·h(E) + 1`
     thresholds each, the exact gate count is `G_dp(m, D) = 2·Σ_{s=1..r} Σ_{p=s−1..m−1} C(p, s − 1)·(2·min(r − s, m − 1 − p) + 1)`.

  Across both `q_1` and `q_2`, Stage 2 uses `2·(14·r^2 + 4·r + G_dp(m, D))` gates.

- **Stage 3 — Combined masks `m_{j,E} = π_E ∧ w_{j,E}` (`2·(V(m, r) − 1)` gates).**
  For `E = ∅`, `m_{j,∅} = w_{j,∅}` (`0` gates). For `|E| = 1` (`E = {p}`), `m_{j,{p}} = ¬u_p ∧ w_{j,{p}}` (table
  `0b0010`, `1` gate per server). For `2 ≤ |E| ≤ r`, `m_{j,E} = π_E ∧ w_{j,E}` (`1` gate per server). Total:
  `2·(V(m, r) − 1)` gates.

- **Stage 4 — Masked block accumulation (`w·(4·V(m, r) − 1)` gates).**
  Every one of the `2·V(m, r)` blocks (including `E = ∅`, since `w_{j,∅}` is non-constant) is ANDed bitwise with its
  mask `m_{j,E}` (`2·w·V(m, r)` AND gates), and all `2·V(m, r)` masked blocks are XORed bitwise (`w·(2·V(m, r) − 1)`
  XOR gates). Total: `w·(4·V(m, r) − 1)` gates.

- **Stage 5 — Copy selection (`3·(w − 1)` gates).**
  Reference binary multiplexer tree `M(w, 1)` driven by the 15 wires of `c`: `3·(w − 1)` gates.

**Small-case hand check and ODC scan.** At the smallest parameter `D = 5` (`m = 9, r = 2, V = 46`) with `w = 2`:
- Stage 1: `C(9, 2) = 36` gates.
- Stage 2: `14·4 + 8 = 64` threshold gates; `G_dp(9, 5) = 2·(8·3 + 1·1 + 36·1) = 122` DP gates; times 2 servers `= 372` gates.
- Stage 3: `2·(46 − 1) = 90` gates.
- Stage 4: `2·(4·46 − 1) = 366` gates.
- Stage 5: `3·(2 − 1) = 3` gates.
- Total: `36 + 372 + 90 + 366 + 3 = 867` gates, matching `build_reconstruct(5, 2)` in `costs.py` identically.
Moreover, `checkers/odc_scan.py` scanned the entire Stages 1–3 mask generator (`m_{1,E}`, 267 gates) over all
`126 × 512 = 64,512` valid `(S, z)` vectors at `D = 5` and confirmed `0` ODC-removable gates and `0` absorbable NOTs.

## 5. The cost theorem and headline direct sum at `n = 10^15`

Collecting §4 yields the exact theorem of §0. At `n = 10^15`, the nominated direct sum (`rules.md` §5.3) of
`a = 1` copy of `hc_D19` (`D = 19, m = 37, n0 = 579,096,802,099,200`) and `b = 12` copies of `hc_D17`
(`D = 17, m = 33, n0 = 38,233,804,308,480`) covers `1·n_X + 12·n_Y = 1,037,902,453,800,960 ≥ 10^{15}` bits with
perfect correctness and perfect privacy, achieving:

- `W = 13,458,435,736,392` (`1.346 × 10^{13}`)
- `S = 3,940,649,673,949,184` (`3.941 n ≤ 4 n`)
- `C = 13,458,435,735,622` (`1.346 × 10^{13}`)
- `L = 53,837,576,513,385` (`5.384 × 10^{13}`)
- `P = 56,632,758,439,641,088` (`56.63 n`)

This establishes a `17×` improvement in `W` over full-cube finite differences within the `S ≤ 4n` storage regime
(`37×` lower than split full-download) and simultaneously reduces `W·P` by `19.4%` below the starter baseline.

## 6. Native points and nominated direct sums

`costs.py` declares the 11 native points `hc_D5, hc_D7, …, hc_D25` (odd `D ∈ {5, …, 25}`) and lists the nominated
direct sum `{"x": "hc_D19", "a": 1, "y": "hc_D17", "b": 12}` for `k = 15` (`n = 10^{15}`) in `NOMINATED_DIRECT_SUMS`
and in the `"direct_sums"` field of its `{"mode": "size", "k": 15}` output (`rules.md` §5.3, §8.5).

## 7. Relation to published work

- **Source.** Builds on Henzinger and Ragavan, *Two-Server Private Information Retrieval in Sublinear Time and
  Quasilinear Space* (EUROCRYPT 2026; ePrint 2025/2008), Construction 3.1 (homogeneous odd-degree multilinear
  polynomials over F₂).
- **What is new here.** (1) Exploiting the vanishing of homogeneous degree-`D` polynomials on `{|y| < D}` at the
  symmetric boundary `m = 2D − 1` via the explicit complement-pair bijection `φ: H^+ → {0, 1}^{m − 1}`, halving
  server storage from `w·2^m` to `w·2^{m − 1}` with zero unused holes and only `2(m − 1)` total server answer gates
  (pure wiring per read node); (2) complement colex unranking `D_c = D − 1 < m/2` with zero ODC-removable gates and
  no Rule-5b corner case; and (3) a closed-form `14·r^2 + 4·r` unary threshold counter plus 2-gate monotone weight DP
  for exact client-side half-cube masking with zero server-side masking gates.


---

# Part B: Antipodal Even-Odd Hadamard PIR over `Z_{2^B − 1}` (`aeh4-1c-4KiB`)

# Antipodal Even-Odd Hadamard Two-Server PIR over One's-Complement Rings (`aeh4-1c-4KiB`)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every power-of-two lane width `B ≥ 4` dividing the
> 4 KiB block size `w = 32768` (`m_w = w / B = 2^d ≥ 1` parallel lanes per block), we encode 4 database records of
> `m_w·(B − 1)` bits each into the one's-complement ring `Z_{2^B − 1}^{m_w}`, where `2` is invertible
> (`2^{−1} = 2^{B − 1}` is a zero-gate cyclic bit shift) and antipodal folding `{s, −s}` on the 16 sign vectors
> `s ∈ {−1, +1}^4` halves both servers' storage to **4 blocks (`S = 4w ≈ 1.000n`)** with **1 block read per server
> (`R = 1`, `W ≈ 0.250n`)** and **zero online server gates (`G_A,j = 0`)**. Combined via a tiny direct sum (`0.049%`
> of `n`) with `split_download` (`S = 0.5n, W = 0.5n`) to fit strictly inside `S ≤ 1.000000n`, `aeh4_B4096 + split_download`
> achieves `W = 250,183,060,815,872` within `S ≤ 1.0n` at `n = 10^{15}` — **`33.29%` lower `W`, `33.28%` lower `C`,
> and `24.95%` lower `L`** than our validated `eoh_k3 + eoh_k1` record (`5e8a0ce`, `W = 375.01T`), and **`2.00×`
> lower `W`** than Split-Download.

Notation. `w = 32768 = 2^{15}`. All bit operations are over `F_2` (`⊕` is XOR, `¬` is NOT, `∧` is AND, `∨` is OR).
For `B ≥ 4`, `M = 2^B − 1` is odd, so `2` is invertible in `Z_M` with `2^{−1} ≡ 2^{B − 1} (mod M)`.

## 0. The theorem

**Theorem.** Let `w = 32768` and let `B ≥ 4` and `m_w ≥ 1` be powers of two with `m_w · B = w`.

1. **Antipodal Even-Odd Hadamard (`aeh4_B{B}`):** There is a two-server PIR scheme for databases of
   `n_0 = 4 · m_w · (B − 1)` bits, with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`),
   whose circuits have, for each server `j ∈ {1, 2}` (both identical):

   | Quantity | Exact value |
   |---|---|
   | `S_j` (bits stored) | `4 · w` |
   | `R_j` (read nodes) | `1` |
   | `B_j` (distinct blocks read) | `1` |
   | `U_j` (distinct stored bits used) | `w` |
   | `G_A,j` (answer gates) | `0` |
   | `G_P,j` (preprocessing gates) | `m_w · (48 · B − 52)` |
   | `C_q,j`, `C_a,j` (message lengths) | `2`, `w` |

   and, for the client,

       G_Q = 2,
       G_R = 6 · w + 6 · B − 8.

2. **Split Half-Download (`split_download`):** There is a two-server PIR scheme for databases of `n_0 = 2 · w` bits,
   with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits have, for each
   server `j ∈ {1, 2}` (both identical):
   `S_j = w`, `R_j = B_j = 1`, `U_j = w`, `G_A,j = G_P,j = 0`, `C_q,j = 0`, `C_a,j = w`, and for the client
   `G_Q = 0`, `G_R = 6 · w − 3`.

Every gate count is an exact closed-form integer formula with zero procedure-defined counts and zero §5 padding
(verified `0` removable gates, `0` equivalent/complementary wires, and `0` absorbable NOTs under
`checkers/odc_scan.py` with `full=True`).

## 1. The scheme

### 1.1 `aeh4_B{B}` (Antipodal Even-Odd Hadamard over `Z_{2^B − 1}`)

**Database layout and index decomposition (`0` gates).**
Partition the `n_0 = 4 · m_w · (B − 1)` database bits into `m_w` independent lanes `ℓ ∈ [m_w]`, each holding four
`(B − 1)`-bit unsigned integers `x^{(ℓ)}_0, x^{(ℓ)}_1, x^{(ℓ)}_2, x^{(ℓ)}_3 ∈ {0, …, 2^{B − 1} − 1} ⊂ Z_M`
(`M = 2^B − 1`). Index `i ∈ [0, n_0)` decomposes by pure wiring (`0` gates, since `m_w = 2^d` is a power of two):
- `r' = (r'_1, r'_0) = (i_1, i_0) ∈ {0, 1, 2, 3}`, naming record `k = 3 − r' ∈ {0, 1, 2, 3}`,
- `ℓ = (i >> 2) mod m_w ∈ [m_w]` (`d = log_2 m_w` bits), naming the lane,
- `pos = i >> (2 + d) ∈ [0, B − 1)`, naming bit `pos` of `x^{(ℓ)}_{3 − r'}`.

**One's-complement representation of `Z_M`.**
Every `B`-bit string `u = (u_0, …, u_{B − 1}) ∈ {0, 1}^B` represents `val(u) = (Σ_{j=0}^{B − 1} u_j 2^j) mod M`.
Every nonzero element of `Z_M` has a unique representation; `0 mod M` has two representations (`0^B` and `1^B`).
Bitwise complement satisfies `val(¬u) ≡ −val(u) (mod M)` (since `u + ¬u = 2^B − 1 = M ≡ 0`).

**Stored structures (`S_1 = S_2 = 4w`).**
Among the 16 sign vectors `s = (s_0, s_1, s_2, s_3) ∈ {−1, +1}^4`, even parity (`∏ s_k = +1`) and odd parity
(`∏ s_k = −1`) are both preserved under negation `s ↦ −s` (since `(−1)^4 = +1`). Fixing `s_0 = +1` picks one
canonical representative per antipodal pair `{s, −s}`:
- **Server 1** stores 4 blocks `A_{00}, A_{01}, A_{10}, A_{11} ∈ {0, 1}^w`, where lane `ℓ` of `A_{u_1, u_0}` holds:
  `A_{u_1, u_0}^{(ℓ)} ≡ x_0 + (−1)^{u_1} x_1 + (−1)^{u_0} x_2 + (−1)^{u_1 ⊕ u_0} x_3 (mod M)`.
- **Server 2** stores 4 blocks `B_{00}, B_{01}, B_{10}, B_{11} ∈ {0, 1}^w`, where lane `ℓ` of `B_{v_1, v_0}` holds:
  `B_{v_1, v_0}^{(ℓ)} ≡ x_0 + (−1)^{v_1} x_1 + (−1)^{v_0} x_2 − (−1)^{v_1 ⊕ v_0} x_3 (mod M)`.

**Query (`C_q,1 = C_q,2 = 2`, `G_Q = 2`).**
The client draws two independent uniform coins `u = (u_1, u_0) ∈ {0, 1}^2`, sets `v = u ⊕ r'`, sends `q_1 = (u_0, u_1)`
to server 1 and `q_2 = (v_0, v_1)` to server 2, and keeps `(r', ℓ, pos, u)`.

**Answer (`R_j = B_j = 1`, `U_j = w`, `G_A,j = 0`, `C_a,j = w`).**
Server 1 reads block `A_{q_1}` directly (0 address gates) and returns it; Server 2 reads block `B_{q_2}` directly
(0 address gates) and returns it.

**Reconstruction (`G_R = 6w + 6B − 8`).**
The client selects lane `ℓ` from `A_u` and `B_v` to obtain `B`-bit words `Aw, Bw`, forms `add_flag = r'_1 ∧ r'_0`,
`neg_flag = (u_1 ∧ ¬r'_0) ⊕ (u_0 ∧ ¬r'_1)`, `flip_B = neg_flag XNOR add_flag`, computes `Ap = Aw ⊕ neg_flag^B` and
`Bp = Bw ⊕ flip_B^B`, computes their `B`-bit truncated sum `t = (Ap + Bp) mod 2^B` and the single MSB generate bit
`g_{B−1} = Ap_{B−1} ∧ Bp_{B−1}`, sets `d_1 = t_0 ∨ g_{B−1}`, computes `S_{1..B−1} = (t_{1..B−1} + d_1) mod 2^{B−1}`,
and outputs `S_{pos + 1}` via a `(B − 1)`-to-1 MUX tree on `pos`.

### 1.2 `split_download` (`n_0 = 2w`)

Database `x ∈ {0, 1}^{2w}` splits into `X_0 = x[0..w − 1]` (Server 1) and `X_1 = x[w..2w − 1]` (Server 2). Index
`i ∈ [2w)` splits by wiring (`0` gates, `w = 2^{15}`) into `r = ⌊i / w⌋ ∈ {0, 1}` and `pos = i mod w ∈ [w]`. Queries
are empty (`C_q,j = 0`, `G_Q = 0`); each server reads and returns its single block (`R_j = B_j = 1`, `U_j = w`,
`G_A,j = G_P,j = 0`, `C_a,j = w`). Reconstruction selects bit `pos` from `A_1` (`3(w − 1)` gates) and `A_2`
(`3(w − 1)` gates) and outputs `MUX(r, b_1, b_2)` (`3` gates), totaling `6w − 3` gates.

## 2. Correctness (`ε_c = 0`)

For `split_download`, `MUX(r, X_0[pos], X_1[pos]) = X_r[pos]` identically.

For `aeh4_B{B}`, fix any database `x`, lane `ℓ`, target `r' = (r'_1, r'_0)` (`k = 3 − r'`), `pos ∈ [0, B − 1)`, and
coins `u = (u_1, u_0)`. Let `v = u ⊕ r'`, `A = val(Aw)`, and `B_v = val(Bw)` in `Z_M`. Checking all 4 values of `r'`:
- `r' = 11` (`k = 0`, `v = (¬u_1, ¬u_0)`, `add_flag = 1, neg_flag = 0, flip_B = 0`): `val(Ap) + val(Bp) ≡ A + B_v ≡ 2 x_0 (mod M)`.
- `r' = 10` (`k = 1`, `v = (¬u_1, u_0)`, `add_flag = 0, neg_flag = u_1, flip_B = ¬u_1`): `val(Ap) + val(Bp) ≡ (−1)^{u_1}(A − B_v) ≡ 2 x_1 (mod M)`.
- `r' = 01` (`k = 2`, `v = (u_1, ¬u_0)`, `add_flag = 0, neg_flag = u_0, flip_B = ¬u_0`): `val(Ap) + val(Bp) ≡ (−1)^{u_0}(A − B_v) ≡ 2 x_2 (mod M)`.
- `r' = 00` (`k = 3`, `v = (u_1, u_0)`, `add_flag = 0, neg_flag = u_1 ⊕ u_0, flip_B = ¬(u_1 ⊕ u_0)`): `val(Ap) + val(Bp) ≡ (−1)^{u_1 ⊕ u_0}(A − B_v) ≡ 2 x_3 (mod M)`.

Thus `Ap + Bp ∈ [0, 2^{B+1} − 2]` satisfies `Ap + Bp ≡ 2 x_k (mod 2^B − 1)` with `0 ≤ 2 x_k ≤ 2^B − 2`. Exhaustive
five-case check of `S_{1..B−1} = (t_{1..B−1} + d_1) mod 2^{B−1}` where `t = (Ap + Bp) mod 2^B` and
`d_1 = t_0 ∨ (Ap_{B−1} ∧ Bp_{B−1})`:
1. **`x_k > 0` and `Ap + Bp < 2^B`:** Then `Ap + Bp = 2 x_k` is even (`t_0 = 0`, `t_{1..B−1} = x_k`), and
   `Ap_{B−1} ∧ Bp_{B−1} = 0` (otherwise `Ap + Bp ≥ 2^B`). Hence `d_1 = 0` and `S_{1..B−1} = x_k`.
2. **`x_k > 0` and `Ap + Bp ≥ 2^B`:** Since `Ap + Bp ≡ 2 x_k (mod 2^B − 1)` and `2^B ≤ Ap + Bp ≤ 2^{B+1} − 2`,
   `Ap + Bp = 2^B + (2 x_k − 1)`, so `t = 2 x_k − 1` is odd (`t_0 = 1`, `t_{1..B−1} = x_k − 1`). Hence `d_1 = 1`
   and `S_{1..B−1} = (x_k − 1) + 1 = x_k`.
3. **`x_k = 0` and `Ap + Bp = 0`:** Then `Ap = Bp = 0^B`, so `t = 0^B`, `t_0 = 0`, `Ap_{B−1} ∧ Bp_{B−1} = 0`, `d_1 = 0`,
   and `S_{1..B−1} = 0^{B−1} = x_k`.
4. **`x_k = 0` and `Ap + Bp = 2^B − 1`:** Then `t = 1^B`, so `t_0 = 1`, `d_1 = 1`, and
   `S_{1..B−1} = (1^{B−1} + 1) mod 2^{B−1} = 0^{B−1} = x_k`.
5. **`x_k = 0` and `Ap + Bp = 2^{B+1} − 2`:** Then `Ap = Bp = 1^B`, so `t = 2^B − 2 = (0, 1, …, 1)`,
   `Ap_{B−1} ∧ Bp_{B−1} = 1`, `d_1 = 1`, and `S_{1..B−1} = (1^{B−1} + 1) mod 2^{B−1} = 0^{B−1} = x_k`.

In all five cases without exception, `S_{pos + 1} = x_k[pos]` identically (`ε_c = 0`). ∎

## 3. Privacy (`ε_p = 0`)

For `split_download`, both queries are empty. For `aeh4_B{B}`, `u ∈ {0, 1}^2` is uniform and independent of `i`, so
`q_1 = u` is uniform on `{0, 1}^2` and, for every fixed `r'`, `q_2 = u ⊕ r'` is uniform on `{0, 1}^2` (`ε_p = 0`). ∎

## 4. Circuits and exact gate counts

All circuits use the standard 2-input gate basis (`Circuit.gate`: any 2-input Boolean function costs 1; wires,
fan-out, and constants are free).

### 4.1 Preprocessing: `G_P,1 = G_P,2 = m_w · (48 · B − 52)` (`aeh4_B{B}`), `0` (`split_download`)

Each lane runs a two-stage 4-point **shared-parity** Walsh-Hadamard butterfly over `Z_M`, sharing every pairwise
parity wire `p_j = a_j ⊕ b_j` across each `(a + b, a − b)` pair so zero complementary `XOR`/`XNOR` gate pairs exist:
- **Stage 1 (`butterfly_unsigned` on `(x_0, x_1)` and `(x_2, x_3)`, `(B − 1)`-bit unsigned inputs):**
  Let `n = B − 1`.
  - Shared parities `p_j = a_j ⊕ b_j` (`j = 0..n − 1`): **`n = B − 1` gates**.
  - Sum `a + b` (`0 ≤ a + b ≤ 2^B − 2 < M`, zero end-around carry): bit 0 uses `p_0` (`0` gates) and `cy_1 = a_0 ∧ b_0`
    (`1` gate); bits `1..n − 1` use `s_j = p_j ⊕ cy_j` and `cy_{j+1} = (a_j ∧ b_j) ∨ (p_j ∧ cy_j)` (`4(n − 1)` gates);
    MSB is `cy_n` (`0` gates). Subtotal: **`4B − 7` gates**.
  - Difference `(a − b) mod M`: writing `−b ≡ 2^{B−1} + ¬b[0..n−1]`, bit 0 reuses `t_0 = ¬p_0` as signed literal
    `(p_0, 1)` (`0` gates) and computes `cy_1 = a_0 ∧ ¬b_0` (`1` gate); bits `1..n − 1` reuse `p_j` directly via
    `t_j = p_j XNOR cy_j` and `cy_{j+1} = (a_j ∧ ¬b_j) ∨ (¬p_j ∧ cy_j)` (`4(n − 1)` gates). At bit `B − 1`,
    `0 + 1 + cy_n` gives carry-out `cy_n` and MSB `(cy_n, 1)` (`0` gates, absorbed into Stage 2). Adding `cy_n` back
    into `t[0..n − 1]` cannot overflow bit `n − 1` (since `cy_n = 1 ⇔ a > b ⇒ t[0..n−1] = a − b − 1 ≤ 2^{B−1} − 2`),
    using `2n − 1 = 2B − 3` gates (absorbing `(p_0, 1)` at bit 0 into `t_0 ⊕ cy_n` and `t_0 ∧ cy_n`). Subtotal:
    `1 + 4(B − 2) + (2B − 3) = 6B − 10` gates.
  Exact gates per `butterfly_unsigned`: `(B − 1) + (4B − 7) + (6B − 10) = 11B − 18`. Across both pairs: **`22B − 36` gates**.
- **Stage 2 (two `butterfly_1c` calls on `B`-bit signed literals):**
  Server 1 calls `butterfly_1c(p_{12}, p_{34})` and `butterfly_1c(m_{12}, m_{34})`; Server 2 calls
  `butterfly_1c(p_{12}, m_{34})` and `butterfly_1c(m_{12}, p_{34})`. Each `butterfly_1c(a, b)` absorbs all input literal
  polarities directly into 2-input truth tables (`lgate_pos`):
  - Shared parities `p_j = a_j ⊕ b_j` (`j = 0..B − 1`): **`B` gates**.
  - Sum `(a + b) mod M`: bit 0 uses `p_0` (`0` gates) and `cy_1 = a_0 ∧ b_0` (`1` gate); bits `1..B − 1` use `4(B − 1)`
    gates; end-around carry uses `2B − 1` gates (`u + v ≤ 2^{B+1} − 2` prevents carry out of bit `B − 1`). Subtotal:
    **`6B − 4` gates**.
  - Difference `(a − b) mod M`: bit 0 reuses `(p_0, 1)` (`0` gates) and computes `cy_1 = a_0 ∧ ¬b_0` (`1` gate); bits
    `1..B − 1` reuse `p_j` via `t_j = p_j XNOR cy_j` and `cy_{j+1} = (a_j ∧ ¬b_j) ∨ (¬p_j ∧ cy_j)` (`4(B − 1)` gates);
    end-around carry absorbs `(p_0, 1)` at bit 0 (`2B − 1` gates). Subtotal: **`6B − 4` gates**.
  Exact gates per `butterfly_1c`: `B + 2(6B − 4) = 13B − 8`. Across both calls: **`26B − 16` gates**.

Total per lane (both servers identical): `(22B − 36) + (26B − 16) = 48B − 52` gates. Across `m_w` lanes:
**`G_P,1 = G_P,2 = m_w · (48B − 52)` gates**.

**Non-removability (§5 kind 3) of `Preprocess`:** All pairwise parity wires `p_j` are shared across each `(a + b, a − b)`
pair and all signed literals (`¬p_0`, `¬cy_n`) are absorbed into 2-input consumers; zero standalone `NOT` gates and
zero complementary-wire pairs exist. Exhaustive `checkers/odc_scan.py` with **`full=True`** (testing constants, own
inputs, absorbable NOTs, AND every other non-descendant wire and its negation) over all `4,096` databases at `B = 4`
confirmed **`0` removable gates (`0` const, `0` input-wire, `0` other-wire, `0` absorbable NOT)** on both Server 1
(`140` gates) and Server 2 (`140` gates).

### 4.2 Query: `G_Q = 2` (`aeh4_B{B}`), `0` (`split_download`)

`build_aeh4_query` computes `v_0 = u_0 ⊕ r'_0` and `v_1 = u_1 ⊕ r'_1` (`2` XOR gates).

### 4.3 Answer: `R_j = B_j = 1`, `U_j = w`, `G_A,j = 0`

Direct 1-block lookup indexed by `q_j` (`0` answer gates; all `w` bits returned and used).

### 4.4 Reconstruction: `G_R = 6w + 6B − 8` (`aeh4_B{B}`), `6w − 3` (`split_download`)

`build_aeh4_reconstruct(m_w, B)` consists of five disjoint stages:
1. **Lane selection (`6(m_w − 1)B = 6w − 6B` gates):** `2B` independent `m_w`-to-1 MUX trees (`0` when `m_w = 1`).
2. **Control flags (`5` gates):** `add_flag = r'_1 ∧ r'_0`, `t_a = u_1 ∧ ¬r'_0`, `t_b = u_0 ∧ ¬r'_1`, `neg_flag = t_a ⊕ t_b`,
   `flip_B = neg_flag XNOR add_flag`.
3. **Conditional one's-complement negation (`2B` gates):** `Ap_j = Aw_j ⊕ neg_flag`, `Bp_j = Bw_j ⊕ flip_B`.
4. **Truncated sum + unified round-up carry (`7B − 7` gates):**
   - `B`-bit sum `t[0..B − 1]` without final carry-out: bit 0 half-adder (`2`), bits `1..B − 2` full adders (`5(B − 2)`),
     bit `B − 1` sum only `t_{B−1} = (Ap_{B−1} ⊕ Bp_{B−1}) ⊕ cy_{B−1}` (`2`), totaling `5B − 6` gates.
   - Unified carry-in `d_1 = t_0 ∨ (Ap_{B−1} ∧ Bp_{B−1})`: `2` gates.
   - Truncated `(B − 1)`-bit increment `(t_{1..B−1} + d_1) mod 2^{B−1}`: `B − 2` half-adders + final XOR = `2B − 3` gates.
   Subtotal: `(5B − 6) + 2 + (2B − 3) = 7B − 7` gates.
5. **Bit selection (`3(B − 2) = 3B − 6` gates):** `(B − 1)`-to-1 MUX tree on `S[1..B − 1]` with `pos_bits`.

Total: `(6w − 6B) + 5 + 2B + (7B − 7) + (3B − 6) = 6w + 6B − 8` gates.

**Jointly valid-execution non-removability (§5 kind 3) for `aeh4_B32768` (`m_w = 1, B = 32768`) and every `(m_w = 2^d ≥ 1, B ≥ 4)`:**
Let `H = 2^{B−1}` and `M = 2^B − 1`. Every bit of `Aw` and `Bw` is individually observable at both polarities (`0 → 1` and `1 → 0`) on valid `Preprocess`-generated executions:
- *At `x = (0, 0, 0, 0), r' = 00, u = 00`* (`v = 00, neg_flag = 0, flip_B = 1`): `Preprocess(0, 0, 0, 0)` outputs `A_{00} = 0^B, B_{00} = 1^B`, so `Ap = Bw ⊕ 1^B = 0^B` and `S = 0`. Flipping any single bit `j ∈ [B]` of `Ap` or `Bp` from `0` to `1` yields `Ap + Bp = 2^j`, giving `S = 1 ≠ 0` when `j = 0` (`t_0 = 1 ⇒ d_1 = 1`) and `S = 2^{j−1} ≠ 0` when `j ≥ 1`.
- *At `x = (0, 0, 0, 0), r' = 11, u = 01`* (`v = 10, neg_flag = 0, flip_B = 0`): `Preprocess(0, 0, 0, 0)` outputs `A_{01} = 1^B, B_{10} = 1^B`, so `Ap = Bp = 1^B` and `S = 0`. Flipping any single bit `j ∈ [B]` of `Ap` or `Bp` from `1` to `0` yields `Ap + Bp = 2M − 2^j`, giving `S = H − 1 ≠ 0` (`j = 0`), `S = H − 2^{j−1} ≠ 0` (`1 ≤ j ≤ B − 2`), and `S = H/2 − 1 ≠ 0` (`j = B − 1`).
1. **Lane MUXes (`0` gates at `m_w = 1`; verified for all `m_w = 2^d ≥ 1`) and bit MUX (`B − 1 = 32767`):** Because lanes are preprocessed independently and every bit of `Aw, Bw` is observable in both polarities at `(0, 0, 0, 0)` (`Ap = Bp = 0^B` vs `Ap = Bp = 1^B`), placing contrasting lane contents `(0, 0, 0, 0)` and `(H − 1, 0, 0, 0)` across lanes separates every gate of all `2B` `m_w`-to-1 lane MUX trees from `{0, 1, w, ¬w}`. Similarly, setting `r' = 11, u = 00` and `x = (x_0, 0, 0, 0)` gives `S_{1..B−1} = x_0` for arbitrary `x_0 ∈ [0, H − 1]`, separating every gate of the `(B − 1)`-to-1 bit MUX tree.
2. **Control flags (`5` gates) and conditional-negation XORs (`2B` gates):** Varying `(r', u) ∈ {0, 1}^4` across databases `(0, 0, 0, 0)`, `(1, 0, 0, 0)`, `(0, 1, 0, 0)`, `(0, 0, 1, 0)`, `(0, 0, 0, 1)` visits all 4 truth-table rows of `add_flag = r'_1 ∧ r'_0`, `t_a = u_1 ∧ ¬r'_0`, `t_b = u_0 ∧ ¬r'_1`, `neg_flag = t_a ⊕ t_b`, and `flip_B = neg_flag XNOR add_flag`, and all 4 pairs `(Aw_j, neg_flag)` and `(Bw_j, flip_B)` at observable executions.
3. **Truncated adder (`5B − 6` gates), unified round-up carry `d_1 = t_0 ∨ (Ap_{B−1} ∧ Bp_{B−1})` (`2` gates), and incrementer (`2B − 3` gates):**
   - For any `x_0 ∈ [0, H − 1]` and any `a ∈ [0, M − 1]`, the system `x_1 + x_2 + x_3 ≡ a − x_0 (mod M)` with `x_1, x_2, x_3 ∈ [0, H − 1]` always has a solution (since `3(H − 1) = 3·2^{B−1} − 3 > M`), so `(Ap, Bp)` at `r' = 11, u = 00` realizes every pair with `Ap + Bp ≡ 2 x_0 (mod M)`. In particular, for every bit `j ∈ [1, B − 2]`, the carry-chain databases `(2^j − 1, 1, 2^j, 0)`, `(2^j, 2^j − 1, 1, 0)`, `(H − 1, 2^j, 2^j − 1, 0)`, `(H − 1, 2^j − 1, 2^j, 0)` exercise all 4 input pairs of every full-adder and incrementer gate at observable executions.
   - For `d_1 = t_0 ∨ g_{B−1}` (`g_{B−1} = Ap_{B−1} ∧ Bp_{B−1}`), four explicit valid `Preprocess`-generated executions for every `B ≥ 4` visit all 4 input tuples `(t_0, g_{B−1}) ∈ {0, 1}^2` with flipping `d_1` changing `S[1]` (`pos = 0`):
     - `(0, 0)`: `x = (0, 0, 0, 0), r' = 00, u = 00 ⇒ Ap = 0^B, Bp = 0^B, d_1 = 0` (`S = 0` vs `1`);
     - `(0, 1)`: `x = (0, 0, 0, 0), r' = 11, u = 01 ⇒ Ap = 1^B, Bp = 1^B, d_1 = 1` (`S = 0` vs `H − 1`);
     - `(1, 0)`: `x = (0, 0, 0, 0), r' = 00, u = 10 ⇒ Ap = 0^B, Bp = 1^B, d_1 = 1` (`S = 0` vs `H − 1`);
     - `(1, 1)`: `x = (1, H − 1, H − 1, 0), r' = 01, u = 00 ⇒ Ap = 1^B, Bp = M − 1, d_1 = 1` (`S = H − 1` vs `H − 2`).
4. **Executable `full=True` single-gate replacement verification inside `costs.py` (`small_case_test`):** Running `{"mode": "small_case_test"}` directly executes an exact bit-sliced single-gate replacement scan (`_full_odc_check`, testing `{0, 1, w, ¬w}` for every non-descendant existing wire `w` plus absorbable `NOT`s) across `Preprocess` on both servers at `B = 4` (exhaustive over all `4,096` databases) and `B = 8` (explicit carry-chain + seeded databases), `Query` (exhaustive over all `16` inputs), `Reconstruct` at `(m_w = 1, B = 4)` and `(m_w = 2, B = 4)` (real `Preprocess`-generated valid executions), asserting **`0` removable gates** in every case.

## 5. Exact cost expressions for `aeh4` native points

For `aeh4_B4096` (`B = 4096, m_w = 8, w = 32768`): `n_0 = 131,040`, `S_j = 131,072`,
`R_j = B_j = 1`, `U_j = 32,768`, `G_A,j = 0`, `G_P,j = 8 · (48 · 4096 − 52) = 1,572,448`,
`C_q,j = 2`, `C_a,j = 32,768`, `G_Q = 2`, `G_R = 6 · 32768 + 6 · 4096 − 8 = 221,176`.
For `aeh4_B32768` (`B = 32768, m_w = 1, w = 32768`): `n_0 = 131,068`, `S_j = 131,072`,
`R_j = B_j = 1`, `U_j = 32,768`, `G_A,j = 0`, `G_P,j = 48 · 32768 − 52 = 1,572,812`,
`C_q,j = 2`, `C_a,j = 32,768`, `G_Q = 2`, `G_R = 6 · 32768 + 6 · 32768 − 8 = 393,208`.

## 6. Relationship to published PIR constructions (`rules.md` §7)

Classical two-server information-theoretic PIR schemes fall into three main families:
1. **Linear / Hadamard / Four-Russians schemes (Chor–Goldreich–Kushilevitz–Sudan 1995; Beimel–Ishai–Malkin 2000;
   Beimel–Ishai–Kushilevitz–Raymond 2002):** Standard 2-server CGKS over `F_2` with `k`-block Four-Russians tables
   stores all `2^k − 1` non-empty subset XORs per server (`S/n = (2^k − 1)/k`, `W/n = 1/k`). Splitting even-weight and
   odd-weight subsets across the two servers (`eoh_k`) halves storage to `S/n = (2^k − 1)/(2k)` (`1.167n` at `k = 3`,
   `1.875n` at `k = 4`), but hits a characteristic-2 wall at `k = 4` because `+1 = −1` collapses antipodal pairs.
2. **Low-degree polynomial / matching-vector low-communication schemes (Woodruff–Yekhanin 2005; Dvir–Gopi 2015):**
   Minimize communication `C` (`O(n^{1/3})` or sub-polynomial) at linear server work `W = Ω(n)` without sublinear-work
   preprocessing.
3. **Doubly-efficient / finite-difference DEPIR (Lin–Mook–Wichs 2023; Henzinger–Ragavan ePrint 2025/2008):**
   Achieve sublinear `W = n^{1 − ε}` using super-linear storage `S ≫ n` (`S ≥ 3n` even in the Half-Cube regime).

**Novelty of `aeh4-1c-4KiB`:** By replacing `F_2` with the odd-modulus one's-complement ring `Z_{2^B − 1}` (where `2`
is invertible and `2^{−1} = 2^{B−1}` is a zero-gate cyclic bit shift), antipodal folding `{s, −s}` on `{-1, +1}^4`
breaks the characteristic-2 Hadamard barrier at `k = 4` with `99.976%`–`99.997%` binary packing efficiency, halving
per-server storage from `1.875n` (binary `eoh_k4`) to `1.000n` at the same `W = 0.250n` work rate (`R = 1, G_A = 0`)
and cutting `W` within `S ≤ 1.0n` by `33.29%` below binary `eoh_k3 + eoh_k1` (`5e8a0ce`) and `2.00×` below Split-Download.


---

# Part C: Nominated Direct Sums at `n = 10^{15}` (`rules.md` §6.1)

Both schemes are perfectly correct (`ε_c = 0`) and perfectly one-server private (`ε_p = 0`), with identical servers.
By `rules.md` §6.1, their nominated direct sums at `n = 10^{15}` bits have exact costs verified by `checkers/depir_point.py`:

- **`hc_D13` (Part A, `D = 13`, `m = 25`):** `n_0 = 170,403,430,400`, `S_j = 549,755,813,888`,
  `R_j = B_j = 245,506`, `U_j = 8,044,740,608`, `G_A,j = 48`,
  `G_P,j = 4,931,580,985,344`, `C_q,j = 25`, `C_a,j = 8,044,740,608`,
  `G_Q = 3,622`, `G_R = 32,181,294,731`.
- **`aeh4_B32768` (Part B, `B = 32768`, `m_w = 1`):** `n_0 = 131,068`, `S_j = 131,072`,
  `R_j = B_j = 1`, `U_j = 32,768`, `G_A,j = 0`,
  `G_P,j = 1,572,812`, `C_q,j = 2`, `C_a,j = 32,768`,
  `G_Q = 2`, `G_R = 393,208`.

1. **`S ≤ 1.1n` direct sum (`263 · hc_D13 + 7,287,697,210 · aeh4_B32768`):**
   - Coverage: `263 · 170,403,430,400 + 7,287,697,210 · 131,068 = 1,000,000,000,115,480 ≥ 10^{15}`.
   - Exact scores: `W = 240,919,028,969,808`, `S = 1,099,798,827,761,664` (`≤ 1.1 × 10^{15}`),
     `C = 240,919,028,957,211`, `L = 1,441,283,253,781,285`, `P = 13,858,982,251,161,656`.

2. **`S ≤ 2.0n` direct sum (`2,636 · hc_D13 + 4,202,525,083 · aeh4_B32768`):**
   - Coverage: `2,636 · 170,403,430,400 + 4,202,525,083 · 131,068 = 1,000,000,000,113,044 ≥ 10^{15}`.
   - Exact scores: `W = 158,914,278,288,960`, `S = 1,999,989,693,087,744` (`≤ 2.0 × 10^{15}`),
     `C = 158,914,278,162,459`, `L = 911,079,944,639,847`, `P = 21,609,419,051,297,924`.
