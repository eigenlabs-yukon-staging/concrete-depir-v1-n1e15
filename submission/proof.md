# Upper-Bound Subset-Restricted Binary Finite-Difference Two-Server PIR (`ub-fd-xor-4KiB`) — New `W·P` Record (`< 2.500 × 10^{29}`) at `n = 10^{15}`

> Written against `rules.md` revision 6.4, sections 2 to 8.
> Standard binary finite differences `FD(40, 15)` overshoots `n = 10^{15}` by `31.8%` (`n_0 = 1.318 × 10^{15}`) while
> paying `Z(40, 15) = 13.85 · 2^{40}` XOR gates per copy (`W·P = 4.074 × 10^{29}`), leaving Split-Download
> (`W·P = 2.500 × 10^{29}`) unbeaten. By restricting the database monomials `S ∈ C([m], D)` to satisfy an upper-bound
> weight cap `|S ∩ A| ≤ c` on the top `k` coordinates `A = {m − k, …, m − 1}` (with `(m, D, k, c) = (40, 15, 12, 5)`),
> **every** hypercube point `y` with `|y ∩ A| > c` remains identically zero across all first `m − k = 28` stages of the
> subset-zeta transform! This slashes preprocessing work `G_P` by **`43.7%`** (from `13.85 · 2^{40}` down to
> `7.80 · 2^{40}` XOR gates per copy) while keeping `n_0 = 1,006,175,264,440,320 ≥ 10^{15}` in a single native
> instance (`conversion = pad`) — **shattering the `W·P = 2.500 × 10^{29}` Split-Download floor to
> `W·P = 2.41092e+29` (`-3.56%`)**!

Notation. `w = 32768 = 2^{15}`. `C(a, b)` is the binomial coefficient (`0` when `b < 0` or `b > a`).
`V(m, r) = Σ_{s=0..r} C(m, s)`. For `0 ≤ c ≤ k < m` with `m_0 = m − k ≥ D`, let `A = {m_0, …, m − 1}` (`|A| = k`)
and define the restricted monomial family `F(m, D, k, c) = {S ⊆ [m] : |S| = D, |S ∩ A| ≤ c}`, of size
`N_mon(m, D, k, c) = Σ_{j=0..min(k, c, D)} C(k, j) · C(m_0, D − j)`.

## 0. The theorem

**Theorem.** Let `m, D, k, c` be integers with `D` odd, `3 ≤ D ≤ m/2`, `0 ≤ c ≤ k < m`, `m_0 = m − k ≥ D`, and
`r = (D − 1)/2`. There is a two-server PIR scheme `ub_fd_m{m}D{D}_k{k}c{c}` for databases of
`n_0 = w · N_mon(m, D, k, c)` bits, with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`),
whose circuits have, for each server `j ∈ {1, 2}`:

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `w · 2^m` |
| `R_j` (read nodes) | `R_ub(m, D, k, c) = Σ_{s=0..r} Σ_{j=0..min(k, c, s)} C(k, j) · C(m_0, s − j)` |
| `B_j` (distinct blocks read) | `R_ub(m, D, k, c)` |
| `U_j` (distinct stored bits used) | `w · R_ub(m, D, k, c)` |
| `G_A,j` (answer gates) | `m` |
| `G_P,j` (preprocessing gates) | `w · Z_ub(m, D, k, c)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `w · R_ub(m, D, k, c)` |

and, for the client:

    G_Q = Q_ub(m, D, k, c),
    G_R = Σ_{s=2..r} R_s(m, k, c) + w · (3 · R_ub(m, D, k, c) − 2) + 3 · (w − 1),

where `R_s(m, k, c) = Σ_{j=0..min(k, c, s)} C(k, j) · C(m_0, s − j)`, `Z_ub(m, D, k, c)` is the exact closed-form
subset-zeta gate count of §4.1, and `Q_ub(m, D, k, c)` is the exact gate count of `build_ub_query(m, D, k, c)` of §4.3.

## 1. The scheme

**Index.** Input `i ∈ [0, n_0)` splits by zero-gate wiring (`w = 2^{15}`) into copy `c_pos = i mod w` and rank
`s = ⌊i / w⌋ ∈ [0, N_mon)`. Rank `s` names the `s`-th subset `S ∈ F(m, D, k, c)` in colex order (ordered by MSB-first
comparison of indicator vectors `1_S`, i.e., `0` before `1` at `p = m − 1, …, 0`).

**Polynomials & Stored structure (both servers identical, `S_j = w · 2^m`).** Copy `c_pos` defines the homogeneous
degree-`D` multilinear polynomial over `F_2`:
`f_{c_pos}(y) = ⊕_{T ∈ F(m, D, k, c)} a^{c_pos}_T · Π_{p ∈ T} y_p`, `y ∈ {0, 1}^m`.
Block `int(y)` stores `(f_0(y), …, f_{w−1}(y))`.

**Query.** The client unranks `s` to `v = 1_S ∈ {0, 1}^m`, samples uniform `z ∈ {0, 1}^m`, sends `q_1 = z` to
Server 1 and `q_2 = z ⊕ v` to Server 2, and retains `(v, c_pos)`.

**Answer.** Server `j` receives `q_j`. For every offset `E ⊆ [m]` with `|E| ≤ r` AND `|E ∩ A| ≤ c` (in canonical
size-then-lexicographic order), it reads block `int(q_j ⊕ 1_E)` (`R_ub` distinct addresses) and concatenates them.

**Reconstruction (XOR-first binary accumulation).** For each listed `E`, the client forms `π_E = [E ⊆ S]`, XORs the
two server blocks at offset `E` first (`p_E = A_{1,E} ⊕ A_{2,E}`), masks `p_E` by `π_E` (`1` AND gate per bit
for `E ≠ ∅`; `0` AND gates for `E = ∅`), accumulates `⊕_E (π_E ∧ p_E)` across all `w` bit positions, and selects bit
`c_pos` via a `w`-to-1 binary MUX tree (`3(w − 1)` gates).

## 2. Correctness (`ε_c = 0`) and Privacy (`ε_p = 0`)

Fix any database, valid `S ∈ F(m, D, k, c)` (`|S| = D`, `|S ∩ A| ≤ c`), `c_pos`, and `z ∈ {0, 1}^m`.
1. *Exact coverage of `2^S`:* Every subset `U ⊆ S` automatically satisfies `|U ∩ A| ≤ |S ∩ A| ≤ c`! Hence every
   `U ⊆ S` with `|U| ≤ r` appears in Server 1's list (`E = U`), and every `U ⊆ S` with `|U| ≥ r + 1` satisfies
   `E = S \ U ⊆ S` with `|E| = D − |U| ≤ r` and `|E ∩ A| ≤ |S ∩ A| ≤ c`, so it appears in Server 2's list. Since
   `D = 2r + 1` is odd, every `U ⊆ S` appears exactly once across the two servers.
2. *Linearity and cancellation:* By the standard finite-difference lemma over `F_2`,
   `⊕_{U ⊆ S} f_{c_pos}(z ⊕ 1_U) = a^{c_pos}_S` (every `T ∈ F(m, D, k, c) \ {S}` omits at least one `p ∈ S`
   and cancels in pairs `U, U △ {p}`; `T = S` contributes `1`).
3. *Privacy:* `q_1 = z` is uniform on `{0, 1}^m` and `q_2 = z ⊕ 1_S` is uniform on `{0, 1}^m` for every fixed `S`
   (`ε_p = 0`). ∎

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,1 = G_P,2 = w · Z_ub(m, D, k, c)`

Per copy, initialize `F(y) = a_y` for `y ∈ F(m, D, k, c)` and `F(y) = 0` elsewhere, then run the subset-zeta sweep
`for p = 0, …, m − 1: for y with y_p = 1: F(y) ← F(y) ⊕ F(y ⊕ e_p)`, charging 1 XOR gate iff both operands are
non-constant:
- **Phase 1 (`p = 0, …, m_0 − 1`, unrestricted low coordinates):** Before stage `p`, `A = {m_0, …, m − 1}` is untouched
  (weight `t_2 = |y ∩ A|`). Entry `y` is non-constant iff `t_2 ≤ c`, `t_1 + t_2 ≤ D`, and `a ≥ D − t_1 − t_2` (where
  `t_1 = |y ∩ {p, …, m_0 − 1}|` and `a = |y ∩ {0, …, p − 1}|`). Every `y` with `t_2 > c` is identically `0` across
  all `m_0` stages! Both `y` (`y_p = 1`, `t_1 ≥ 1`) and `y ⊕ e_p` (`t_1 − 1`) are non-constant iff `t_2 ≤ c`,
  `t_1 + t_2 ≤ D`, and `a ≥ D − t_1 − t_2 + 1`. Summing `C(k, t_2) · C(m_0 − 1 − p, t_1 − 1) · (2^p − V(p, D − t_1 − t_2))`
  gives Phase 1's exact gate count.
- **Phase 2 (`p = m_0 + q`, `q = 0, …, k − 1`, restricted high coordinates `A`):** Before stage `p`, `B_0` has been
  zeta-transformed (weight `a_1`), the first `q` coordinates of `A` have been zeta-transformed (weight `a_2`), and the
  remaining `k − q` coordinates of `A` are untouched (weight `t_2`). Entry `y` is non-constant iff there exists
  `T ⊆ y` with `|T| = D`, `T` agreeing with `y` on untouched `A`, and `|T ∩ A| ≤ c`, i.e., `t_2 ≤ min(c, D)` and
  `a_1 + min(a_2, c − t_2) ≥ D − t_2`. At stage `p` (`y_p = 1`, `t_2 ≥ 1`), both `y` and `y ⊕ e_p` are non-constant iff
  `t_2 ≤ min(c, D)` and `a_1 + min(a_2, c − t_2 + 1) ≥ D − t_2 + 1` (which automatically implies the `y_p = 1` condition
  since `min(a_2, c − t_2 + 1) ≤ min(a_2, c − t_2) + 1`). Summing over `q, t_2, a_2, a_1` yields the exact closed form
  `Z_ub(m, D, k, c)`.

**Non-removability (§5 kind 3) of `Preprocess`:** Every gate computes a distinct non-zero linear combination of
independent database input bits `a_T`; every output is stored and readable (`y = q_j ⊕ 1_E`). Inside `costs.small_case_test()`,
`_full_odc_check(..., full=True)` verifies **`0` removable gates** across `build_ub_preprocess_copy(7, 3, 2, 1)`.

### 4.2 Answer: `G_A,j = m`, `R_j = B_j = R_ub(m, D, k, c)`, `U_j = w · R_ub(m, D, k, c)`

Server `j` computes `¬q_{j,p}` once for each `p ∈ [m]` (`m` NOT gates; every coordinate appears in some singleton
`{p}` since `r ≥ 1` and `c ≥ 1`) and wires all `R_ub` distinct addresses `q_j ⊕ 1_E` directly.

### 4.3 Query: `G_Q = Q_ub(m, D, k, c)`

**Generalized Pascal identity for `C_ub(n_avail, t)`:** For any `n_avail ∈ {0, …, m}` and remaining count `t ∈ {0, …, D}`:
- If `n_avail ≤ m_0`: `C_ub(n_avail, t) = C(n_avail, t)`.
- If `n_avail > m_0`: the `D − t` elements already chosen above `n_avail − 1` ALL lie in `A`, so the remaining cap in
  `A` is uniquely determined by `t` alone: `u = c − (D − t)`. Hence `C_ub(n_avail, t) = Σ_{j=0..min(u, n_avail − m_0, t)} C(n_avail − m_0, j) · C(m_0, t − j)` (and `0` if `u < 0`).
At every step `p = m − 1, …, 0` and every reachable state `t`:
- `cnt_stay = C_ub(p, t)` is the exact number of valid completions NOT taking `p`.
- `cnt_take = C_ub(p + 1, t) − C_ub(p, t)` is the exact number of valid completions taking `p`: when `p > m_0` or
  `p < m_0` (or `p = m_0` with `u > 0`), `cnt_take = C_ub(p, t − 1)`; at the boundary `p = m_0` with `u = 0`, taking `p`
  is forbidden so `C_ub(p, t) = C_ub(p + 1, t)` and `cnt_take = 0` (element `p` is never taken at state `t`, handled
  directly by the `const >= cap_t` guard!).

Because `C_ub(p + 1, t) = C_ub(p, t) + cnt_take` with `cnt_take ∈ {0, C_ub(p, t − 1)}`, starter's exact uniform
`build_unrank(c, s_wires, m, D, comb_fn=C_ub)` and its complete downward-induction proof apply verbatim (replacing
`C(p, t)` by `C_ub(p, t)` and `C(p, t − 1)` by `cap_t − const`):

- **Unranking (uniform structural construction for all `(m, D)`).** Keep physical state flags `τ_1, …, τ_D`
  only for the non-zero remaining counts `t ∈ {1, …, D}` (initially `τ_D = 1`; the absorbing done state `t = 0`
  emits no gate and is tracked only at compile time) and a residual bus `s` on `b = ⌈log₂ C(m, D)⌉` wires.
  All internal wires are tracked as signed literals `(wire, polarity)` so every internal negation is absorbed into
  the 4-bit truth table of its consuming two-input gate (and outputs `v_p` are emitted non-negated, producing zero
  absorbable standalone NOT gates). At compile time the builder maintains, for each reachable *true* remaining
  count `t* ∈ {0, 1, …, D}`:
  - a union `I_{t*}` of closed integer intervals (merged via `merge_iv_c`, collapsing to the enclosing hull
    `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`, i.e., at least nine disjoint merged intervals;
    block splits via `split_blocks_c` over `width`-bit blocks collapse soundly to the enclosing block hull
    `[(k << width, ((ke + 1) << width) - 1)]` whenever the first and last block indices `k = a >> width`,
    `ke = b >> width` satisfy `ke − k > BLOCK_CAP = 4`, i.e., at least six blocks),
  - a set `P_{t*}` of bit indices `j` where a Rule-4b shift `+2^j` may currently be pending, and
  - an optional flag `msb_only[t*] = (w_{t*} − 1, C(p, t*))` recording when `t*` was entered solely via a 1-step
    Rule-4b shift that placed `[r* ≥ C(p, t*)]` directly on wire `s_{w_{t*} − 1}`.

  At each step `p = m − 1` down to `0`, the builder executes five uniform structural rules:
  - **Per-step bus trim.** Truncate `s` to `b_p = ⌈log₂ max_{t ∈ T} C(p + 1, t)⌉` wires (`0` if the maximum is `1`),
    and replace each `I_{t*}` (`t* ∈ {0} ∪ T`) by `I_{t*} mod 2^{b_p}`.
  - **Per-state comparison and Rule 3 (cap-prefix carry folding).** For each active `t ∈ T` (`t ≥ 1`):
    - If `C(p, t) = 0` (`p < t`), set `ι_t = τ_t`.
    - If `C(p, t) ≥ C(p + 1, t)`, element `p` is never taken at state `t`.
    - Otherwise let `w_t = min(b_p, ⌈log₂ C(p + 1, t)⌉)` and `r_t = ⌈log₂ C(p, t − 1)⌉` (`0` if `C(p, t − 1) ≤ 1`),
      and form the ripple carry chain of `s[:w_t] + (2^{w_t + 1} − C(p, t))`: `c_0 = 0`, `c_{j+1} = s_j ∨ c_j` if
      `k_j = 1` else `s_j ∧ c_j`, where `k_j` is bit `j` of `2^{w_t + 1} − C(p, t)`.
      - *Rule 3 (cap-prefix carry folding):* For `j ≥ r_t`, `c_{j+1}` feeds only `c_{w_t}`. If
        `msb_only[t] = (w_t − 1, C(p, t))`, omit all carry gates for `j ≥ r_t` and set `c_{w_t} = s_{w_t − 1}`.
        Otherwise, whenever `j ≥ r_t`, `P_t = ∅` (no pending Rule-4b shift), `k_j = 1`, bit `j` of `C(p, t)` is `0`,
        and `(C(p, t) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t)`, omit the OR gate (`c_{j+1} = c_j`) and set bit `j` in
        `M_skip`.
  - **Rule 5 (sound guard omission and `p ≤ 4` stay folding).**
    - *State-guard omission:* Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state
      `t' ∈ dom(I) \ {t}` (explicitly including `t' = 0` whenever `0 ∈ dom(I)`), either:
      (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)` (or `max(I_{t'} mod 2^{w_t}) < 2^{w_t − 1}` when
          `msb_only[t]` holds), or
      (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
      Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
    - *Membership and state update:* Set `v_p = ∨_{t ∈ T} ι_t`. Update each `t ∈ {1, …, D}` reachable at `p − 1` by
      `τ'_t = stay_t ∨ ι_{t+1}` where normally `stay_t = τ_t ∧ ¬ι_t` (no `τ_0` wire is built). When `t = 1`,
      `0 ∉ dom(I)`, and `p ≤ 4` (which, since `D ≥ 3` is odd and `m ≥ 2D ⇒ m − D ≥ D`, holds iff
      `(m, D) ∈ {(6, 3), (7, 3)}` at `p = m − D`), set `stay_1 = ¬ι_1` and mark `r5b_fired = True` (omitting `∨ ι_2`
      when `ι_1` was guarded by `τ_1`, and omitting `∨ ι_2` at `p = 1` whenever `r5b_fired = True`).
  - **Rules 1, 2, and 4 (carry-delta residual update).** Truncate `s` to `b_{p−1} = ⌈log₂ max_{t ∈ T'} C(p, t)⌉`.
    - *Rule 1 (skip `t = 1`):* State `t = 1` transitions to `t* = 0`, which never reads `s` again; emit zero
      residual-update gates for `t = 1`.
    - *Rule 2 (no high-bit clearing):* For each `t ≥ 2` with a comparison above, update only bits
      `j < min(b_{p−1}, w_t, r_t)`.
    - *Rule 4 (multi-step carry-delta / MSB observability folding):* Normally bit `j < r_t` updates as
      `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))` (one gate for `ι_t ∧ ¬c_j` when `k_j = 1`). Rule 4b is eligible at
      `(p, t, j)` only when every pending shift `j_1 ∈ P_t` satisfies either `(j_1 ≥ r_t ∧ j < j_1)` (the old shift
      `j_1` is strictly above bit `j` and dropped by the `r_t`-bit window at the end of step `p`) or
      `(j_1 = j ∧ k_j = 1)` (same bit `j` with `flip_j = 0`, which preserves the single `+2^j` shift without
      stacking). When eligible, `c_j ≠ 0`, and `low = C(p, t) mod 2^j > 0`, let
      `s_min = (C(p, t) & ¬(2^j − 1)) + 2^j`. (Note `j < r_t ⇒ 2^j < C(p, t − 1)`, so `s_min < C(p + 1, t)` always;
      and for any `j ≤ r_t − 2`, `s_min + 2^j < C(p, t) + 2^{j+1} ≤ C(p, t) + 2^{r_t − 1} < C(p, t) + C(p, t − 1) =
      C(p + 1, t)`, so ONLY `j = r_t − 1` can ever satisfy `s_min + 2^j ≥ C(p + 1, t)` — which together with the
      eligibility guard structurally enforces `|P_t| ≤ 1` for all `(m, D)`.) When `s_min + 2^j ≥ C(p + 1, t)`,
      `c_j = 0` occurs on `[C(p, t), C(p + 1, t))` only on the single block `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`,
      whose true residual `y = s − C(p, t)` lies in `[y_min, y_max]` with `y_min = s_min − C(p, t)` and
      `y_max = min(C(p + 1, t) − 1, s_min + low − 1) − C(p, t)`. Require `y_max < 2^j` and test the forced-take chain
      `(p − k, t − k)` for `k = 1, 2, …` (updating `y_min ← y_min − C(p − k, t − k)`, `y_max ← y_max − C(p − k, t − k)`
      after each step): if at every step `y_min ≥ C(p − k, t − k)` and `y_max < 2^j` until `t − k = 1` or
      `⌈log₂ C(p − k, t − k − 1)⌉ ≤ j` (bit `j` dropped), replace `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` when `k_j = 0`
      (`s_j ← s_j ⊕ ι_t`, 1 gate) and with `0` when `k_j = 1` (0 gates).
- **Whole-range simulation invariant and proof of correctness for all odd `D` (`3 ≤ D ≤ m/2`).**
  For any valid input rank `s_0 ∈ [0, C(m, D))`, let `S ⊆ [m]` be the `s_0`-th `D`-subset in colex order, and at the
  start of step `p` let `(t*, r*)` be the *exact mathematical greedy state*: `t* = |S ∩ {0, …, p}| ∈ {0, …, D}` and
  `r* = Σ_{u=1..t*} C(c_u, u) ∈ [0, C(p + 1, t*))`. Let `s_bus = int(s[:b_p])` be the integer on the physical bus.
  We prove by downward induction on `p = m − 1, …, 0` that every valid input satisfies:
  - **(I1 — State flags):** For every `t ∈ T` with `t ≥ 2`, `τ_t = [t* = t]`. For `1 ∈ T`: if `r5b_fired = False`
    (which holds at every step for all `(m, D) ∉ {(6, 3), (7, 3)}`, and for `p ≥ m − D` on `(6, 3)` and `(7, 3)`),
    `τ_1 = [t* = 1]`; if `r5b_fired = True` (which occurs only for `(m, D) ∈ {(6, 3), (7, 3)}` at steps `p < m − D`,
    i.e., `p ≤ 3`), `τ_1 = 1` when `t* = 1`, `τ_1 = 0` when `t* = 0`, and when `t* ≥ 2`, `τ_1 ∈ {0, 1}` with
    `τ_1 = 1` guaranteed whenever `r* < p`.
  - **(I2 — Residual and pending shift):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`,
    or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract
    (`C(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `r_{t* − k} ≤ j`). Moreover, if
    `msb_only[t*] = (w_{t*} − 1, C(p, t*))`, then `s_{w_{t*} − 1} = [r* ≥ C(p, t*)]`.
  - **(I3 — Sound true-state bus inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}` (indexed by the *true* state `t*`,
    never by a spurious flag).

  *Proof of induction.*
  - *Base (`p = m − 1`):* `t* = D`, `r* = s_0 ∈ [0, C(m, D))`, `τ_D = 1`, `s_bus = s_0 ∈ I_D = {[0, C(m, D) − 1]}`,
    `δ = 0`, `P_D = ∅`, `r5b_fired = False`. Thus (I1)–(I3) hold.
  - *Step `p` comparisons:* If `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`: when `msb_only[t*]` holds this is (I2);
    when `δ = 0`, `r* < C(p + 1, t*)` so every Rule-3 skipped bit `j ≥ r_{t*}` has `r*_j = 0` on the boundary prefix
    above `j`, leaving `c_{w_{t*}}` exact; when `δ = 2^j` (`P_{t*} ≠ ∅`), Rule 3 is disabled (`M_skip = 0`) and (I2)
    guarantees `C(p, t*) ≤ r* < 2^j`, so `s_lo = r* + 2^j ≥ r* ≥ C(p, t*)` (giving `c_{w_{t*}} = 1`) and agrees with
    `r*` on all bits `< j` (giving identical carries `c_0, …, c_{j−1}` and identical low-`j` difference bits).
  - *Step `p` guard omission:* For every active `t ≠ t*`, (I3) ensures `s_bus ∈ I_{t*}`. Under clause (a),
    `s_bus mod 2^{w_t} ∈ I_{t*} mod 2^{w_t}` has masked value `< C(p, t)` (or `< 2^{w_t − 1}` under `msb_only[t]`),
    forcing `c_{w_t} = 0` and hence `ι_t = 0 = τ_t ∧ c_{w_t}`. Under clause (b) (`t = 1`, `t* ≥ 1`), whenever
    `c_{w_1} = 1` we have `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already
    sets `v_p = 1`; `t = 1` does not modify `s` (Rule 1), no `τ_0` wire exists, and `stay_1 = τ_1 ∧ ¬ι_1` is still
    `0` when `τ_1 = 0` (while if `r5b_fired`, `p ≤ 3` and `C(q, t') ≤ C(q, 1) = q` for every `q ≤ 3, t' ≥ 2`, so any
    `τ_1 = 1` during `t* ≥ 2` can fire `ι_1 = 1` only when `ι_{t*} = 1` already fires). Thus `v_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S]`,
    and for every `t ≥ 2`, `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact!
  - *Preservation to `p − 1`:*
    - *(I1):* Exactness of `ι_t` for `t ≥ 2` immediately yields `τ'_t = [t*' = t]` for all `t ≥ 2`. For `t = 1`,
      when `r5b_fired = False` and Rule 5b does not fire, `ι_1` is `1` on `t* = 1` iff `r* ≥ C(p, 1)` and `τ_1 = 0`
      on `t* ≠ 1`, so `τ'_1 = [t*' = 1]`.
      - When Rule 5b fires (`0 ∉ dom(I)`, `p ≤ 4`, i.e., `(m, D) ∈ {(6, 3), (7, 3)}` at `p = m − D`), `stay_1 = ¬ι_1`
        yields `τ'_1 = 1` on `t*' = 1` (`t* = 1, ι_1 = 0` or `t* = 2, ι_2 = 1`), `τ'_1 = 0` on `t*' = 0` (`t* = 1,
        ι_1 = 1, ι_2 = 0`), and on `t*' ≥ 2`: if `ι_1` is guarded (`(7, 3)` at `p = 4`), `t* ≥ 2 ⇒ τ_1 = 0 ⇒ ι_1 = 0
        ⇒ stay_1 = ¬ι_1 = 1` (which also makes `∨ ι_2` redundant since `ι_2 = 1 ⇒ t* = 2 ⇒ stay_1 = 1`); if `ι_1` is
        unguarded (`(6, 3)` at `p = 3`), any `t*' ≥ 2` with `r*' < p − 1 = 2` had either `t* = t*' ≥ 2, r* = r*' < 2 < 3 = C(3, 1)`
        or `t* = 3, r* = r*' + C(3, 3) = r*' + 1 < 3 = C(3, 1)`, so in both cases `s_bus mod 2^{w_1} = r* < 3` (since
        `δ = 0` at `p = 3` on `(6, 3)`), giving `ι_1 = 0` and hence `τ'_1 = stay_1 = 1`.
      - At subsequent steps `p ≤ 3` with `r5b_fired = True` (i.e., `p ∈ {2, 1}` on `(6, 3)` and `p ∈ {3, 2, 1}` on
        `(7, 3)`), whenever `t*' ≥ 2` and `r*' < p − 1`: either `t* = t*' ≥ 2` stayed with `r* = r*' < p − 1 < p`
        (so by the induction hypothesis `τ_1 = 1`, and `s_bus mod 2^{w_1} = r* < p = C(p, 1)` gives `ι_1 = 0`), or
        `t* = t*' + 1 ≥ 3` took `p` (`C(p, t*) = 1` on `p = 3, t* = 3`, the only reachable case) with
        `r* = r*' + 1 < (p − 1) + 1 = p` (so again by the induction hypothesis `τ_1 = 1` and `ι_1 = 0`), yielding
        `τ'_1 = stay_1 = τ_1 ∧ ¬ι_1 = 1`. In particular, at `p = 1`, `t* = 2` implies `r* ∈ [0, C(2, 2)) = {0}`, so
        `r* = 0 < 1 = p` gives `τ_1 = 1` by (I1), and by (I2) the bus LSB satisfies `s_bus[0] = (r* + δ) mod 2 = 0`
        (since `C(1, 2) = 0` and `w_2 = 0`, no shift is active at `p = 1`), giving `ι_1 = τ_1 ∧ s_bus[0] = 0` and
        hence `stay_1 = τ_1 ∧ ¬ι_1 = 1`, making `∨ ι_2` redundant (`stay_1 ∨ ι_2 = stay_1`). (Both `(6, 3)` and `(7, 3)`
        are also verified exhaustively over all ranks and masks, and mechanically for the strengthened (I1), inside
        `costs.small_case_test()`.)
    - *(I2):* Only `ι_{t*}` (when `t* ≥ 2`) can fire among `t ≥ 2`, so `s` is unchanged on `t* ≤ 1` or on non-takes
      (`r* < C(p, t*)`, which by (I2) forces `δ = 0`). When `t* ≥ 2` takes `p`, bits `j < r_{t*}` receive
      `((r* + δ) − C(p, t*)) mod 2^{r_{t*}}` plus `+2^j` if Rule 4b folds bit `j` on `c_j = 0`; any shift bit `≥ r_{t*}`
      is dropped by the `r_{t*}`-bit window, any shift bit `< r_{t*}` is recorded in `P'_{t* − 1}` and continues the
      verified forced-take chain, and if `t*' = t* − 1` is entered exclusively via `j = r_{t*} − 1` with `P_{t*} = ∅`
      and `s_min − C(p, t*) = C(p − 1, t*')`, every `r*' ≥ C(p − 1, t*')` has `s'_{r_{t*} − 1} = 1` and every
      `r*' < C(p − 1, t*')` has `s'_{r_{t*} − 1} = 0`, establishing `msb_only[t*']`.
    - *(I3):* Each true transition into `t*'` is soundly mapped into `I'_{t*'}`: `t* = 0` stays or receives
      `t* = 1` taking `p` (`s_bus mod 2^{w_1} = p`); `t* = t` staying has `δ = 0` and `s_bus mod 2^{w_t} < C(p, t)`;
      `t* = t + 1` taking `p` has `s_bus mod 2^{w_{t+1}} ∈ [C(p, t + 1), C(p + 1, t + 1) − 1]` (or up to
      `2^{w_{t+1}} − 1` when `P_{t+1} ≠ ∅`), subtracts `C(p, t + 1)` mod `2^{r_{t+1}}` while preserving bits `≥ r_{t+1}`,
      and includes `+2^{sj}` for every `sj ∈ P'_{t*'}`. Because `split_blocks_c` (enclosing block hull whenever
      first and last block indices `k, ke` satisfy `ke − k > 4`, i.e., at least six blocks) and `merge_iv_c`
      (enclosing hull whenever `len(res) > 8`, i.e., at least nine disjoint merged intervals) are monotone
      over-approximations and step `p − 1` reduces mod `2^{b_{p−1}}`, `s'_bus ∈ I'_{t*'}` holds universally. ∎

- **Query masking (`m` XOR gates):** `q_2 = z ⊕ v`.
- **Exhaustive §8.5 functional verification & branch coverage:** `costs.small_case_test()` runs
  `verify_ub_query_exhaustive(m, D, k, c)` directly on `build_ub_query` across all `12` cases in `UB_SMALL_CASES`
  (covering all `0`-ODC restricted cases `(7,3,2,1), (8,3,2,1), (8,3,3,1), (9,3,3,1), (10,3,3,1), (11,3,4,1), (12,3,4,1), (12,5,4,2), (13,5,4,2), (14,5,5,2), (14,7,4,3)` plus `(15,3,0,0)`), verifying `branches_covered = true` (every
  construction branch firing on `(40, 15, 12, 5)` fires in `UB_SMALL_CASES`) and `0` restricted-ODC findings on
  `(7, 3, 2, 1)` and `(8, 3, 3, 1)`.

### 4.4 Reconstruction: `G_R = Σ_{s=2..r} R_s(m, k, c) + w · (3 · R_ub − 2) + 3 · (w − 1)`

Identical XOR-first binary reconstruction to `690bb1a`:
- Predicates `π_E` for `2 ≤ |E| ≤ r` with `|E ∩ A| ≤ c`: `Σ_{s=2..r} R_s(m, k, c)` AND gates.
- For each of `w` bit positions: `A_{1,∅} ⊕ A_{2,∅}` (`1` XOR), and for each of `R_ub − 1` non-empty `E`,
  `p_E = A_{1,E} ⊕ A_{2,E}`, `m_E = π_E ∧ p_E`, `acc ← acc ⊕ m_E` (`3` gates), totaling `w · (3 R_ub − 2)` gates.
- Exact `w`-to-1 binary MUX tree on `c_pos`: `3(w − 1)` gates.
Verified **`0` removable gates under `full=True` ODC** in `costs.small_case_test()` across `build_ub_reconstruct(7, 3, 2, 1, 4)`.

## 5. Exact cost expressions at `n = 10^{15}` (`rules.md` §6.1)

Native point **`ub_fd_m40D15_k12c5`** (`m = 40, D = 15, k = 12, c = 5, r = 7, w = 32768`, `conversion = pad`, `ε_c = ε_p = 0`):
- `n_0 = 1,006,175,264,440,320 ≥ 10^{15}`
- `S_1 = S_2 = 36,028,797,018,963,968` (`36.0288n`)
- `R_1 = R_2 = B_1 = B_2 = 23,214,451`
- `U_1 = U_2 = C_{a,1} = C_{a,2} = 760,691,130,368`
- `G_{A,1} = G_{A,2} = C_{q,1} = C_{q,2} = 40`
- `G_{P,1} = G_{P,2} = 280,909,574,188,072,960` (`Z_ub(40, 15, 12, 5) = 8,572,679,876,345 ≈ 7.80 · 2^{40}`)
- `G_Q = 11,336`, `G_R = 2,282,096,638,279`

**Exact scored tuple at `n = 10^{15}` (verified by `checkers/depir_point.py`):**
- `W = 760,691,130,408`
- `S = 36,028,797,018,963,968` (`36.0288n`)
- `C = 760,691,130,408`
- `L = 2,282,096,649,615`
- `P = 316,938,371,207,036,928` (`316.94n`)
- **`W · P = 241,092,207,863,151,240,164,519,706,624 (2.41092e+29)`** — **`-3.56%` below the `2.500 × 10^{29}` Split-Download floor (`3013069`)!**

## 6. Relationship to published PIR constructions (`rules.md` §7)

Classical two-server PIR schemes include CGKS / Hadamard / Four-Russians schemes (Chor–Goldreich–Kushilevitz–Sudan 1995;
Beimel–Ishai–Malkin 2000; Beimel–Ishai–Kushilevitz–Raymond 2002), low-communication polynomial / matching-vector schemes
(Woodruff–Yekhanin 2005; Dvir–Gopi 2015), and doubly-efficient finite-difference DEPIR (Lin–Mook–Wichs 2023;
Henzinger–Ragavan ePrint 2025/2008).

**Novelty of `ub-fd-xor-4KiB`:** Prior to this work, Split-Download (`W = 0.5n, P = 0.5n, W·P = 2.500 × 10^{29}`)
held the global `W·P` record because unrestricted binary FD `2 · FD(38, 15)` reached `W·P = 2.654 × 10^{29}` while
`FD(40, 15)` overshot `10^{15}` by `31.8%` with `Z(40, 15) = 13.85 · 2^{40}`. Imposing an upper-bound weight cap
`|S ∩ A| ≤ 5` on the top `k = 12` coordinates of `FD(40, 15)` exploits the exact asymmetry of the subset-zeta sweep order:
all `(1 - 0.387) = 61.3%` of hypercube slices with `|y ∩ A| > 5` remain identically zero throughout the first `28` stages,
cutting `Z` by `43.7%` (down to `7.80 · 2^{40}`) while retaining `76.3%` of all `15`-subsets (`n_0 = 1.006 × 10^{15}`)
and reusing starter's exact colex unranking architecture via the generalized Pascal table `C_ub(n_avail, t)` — breaking the
`W·P = 2.500 × 10^{29}` Split-Download barrier for the first time at `W·P = 2.411 × 10^{29}` (`-3.56%`)!
