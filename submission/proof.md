# Monotone Suffix-Cap Binary Finite-Difference Two-Server PIR (`sc-fd-xor-4KiB`) — New `W·P` Record (`2.076 × 10^{29}`, `-16.95%` below Split-Download) at `n = 10^{15}`

> Written against `rules.md` revision 6.4, sections 2 to 8.
> Standard binary finite differences `FD(40, 15)` overshoots `n = 10^{15}` by `31.8%` (`n_0 = 1.318 × 10^{15}`) while
> paying `Z(40, 15) = 13.85 · 2^{40}` XOR gates per copy (`W·P = 4.074 × 10^{29}`), leaving Split-Download
> (`W·P = 2.500 × 10^{29}`) unbeaten. By restricting the database monomials `S ∈ C([m], D)` to satisfy a non-increasing
> **monotone suffix-weight cap** `|S ∩ {p, …, m − 1}| ≤ cap[p]` for every `p = 0, …, m` (matching the exact unprocessed
> suffix at every stage `t = p − 1` of the subset-zeta transform!), preprocessing work `G_P` drops by **`51.1%`** (from
> `13.85 · 2^{40}` down to `6.7685 · 2^{40}` XOR gates per copy) while simultaneously pruning the downward-closed
> Hamming ball read count `R` from `23,242,039` to `22,638,006` blocks — **shattering the `W·P = 2.500 × 10^{29}`
> Split-Download floor to `W·P = 2.07623e+29` (`-16.95%`)** in a single native instance (`conversion = pad`)!

Notation. `w = 32768 = 2^{15}`. `[m] = {0, …, m − 1}`. For integers `m ≥ 8`, `D` odd with `3 ≤ D ≤ m − 5`, and a
non-increasing integer sequence `cap = (cap[0], …, cap[m])` with `cap[0] = … = cap[5] = D`, `cap[m] = 0`, and
`0 ≤ cap[p] ≤ min(D, m − p)`, define the suffix-capped monomial family
`F(m, D, cap) = {S ⊆ [m] : |S| = D and |S ∩ {p, …, m − 1}| ≤ cap[p] for all p = 0, …, m}`
and the downward-closed capped Hamming ball (`r = (D − 1)/2`)
`U(m, D, cap) = {E ⊆ [m] : |E| ≤ r and |E ∩ {p, …, m − 1}| ≤ cap[p] for all p = 0, …, m}`.
Put `lo[p] = D − cap[p]` (non-decreasing, `lo[0] = … = lo[5] = 0`, `lo[m] = D`). Since `|S ∩ {p, …, m − 1}| = D − |S ∩ {0, …, p − 1}|`,
a `D`-subset `S` lies in `F(m, D, cap)` iff `|S ∩ {0, …, p − 1}| ≥ lo[p]` for all `p = 0, …, m`.

## 0. The theorem

**Theorem.** Let `m ≥ 8`, `D` odd with `3 ≤ D ≤ m − 5`, `r = (D − 1)/2`, and let `cap = (cap[0], …, cap[m])` be any
non-increasing integer sequence satisfying `cap[0] = … = cap[5] = D`, `cap[m − 1] ≥ 1`, `cap[m] = 0`,
`0 ≤ cap[p] ≤ min(D, m − p)`, and `N_mon = |F(m, D, cap)| ≥ 2`. There is a two-server PIR scheme `sc_fd_m{m}D{D}` for databases of
`n_0 = w · N_mon` bits, with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits
have, for each server `j ∈ {1, 2}`:

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `w · 2^m` |
| `R_j` (read nodes) | `R_cap = |U(m, D, cap)| = Σ_{s=0..r} R_s` |
| `B_j` (distinct blocks read) | `R_cap` |
| `U_j` (distinct stored bits used) | `w · R_cap` |
| `G_A,j` (answer gates) | `m` |
| `G_P,j` (preprocessing gates) | `w · Z_cap(m, D, cap)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `w · R_cap` |

and, for the client:

    G_Q = Q_cap(m, D, cap),
    G_R = Σ_{s=2..r} R_s + w · (3 · R_cap − 2) + 3 · (w − 1),

where `R_s = |{E ∈ U(m, D, cap) : |E| = s}|`, `Z_cap(m, D, cap)` is the exact closed-form DP count of §4.1, and
`Q_cap(m, D, cap)` is the exact gate count of `build_sc_query(m, D, cap)` (§4.3).

## 1. The scheme

**Index.** Input `i ∈ [0, n_0)` splits by zero-gate wiring (`w = 2^{15}`) into copy `c_pos = i mod w` and rank
`s = ⌊i / w⌋ ∈ [0, N_mon)`. Rank `s` names the `s`-th subset `S ∈ F(m, D, cap)` in colex order (MSB-first comparison of
indicator vectors `1_S` at `p = m − 1, …, 0`, with `0` before `1`).

**Polynomials & Stored structure (both servers identical, `S_j = w · 2^m`).** Copy `c_pos ∈ [w]` defines the
homogeneous degree-`D` multilinear polynomial over `F_2`:
`f_{c_pos}(y) = ⊕_{T ∈ F(m, D, cap)} a^{c_pos}_T · Π_{p ∈ T} y_p`, `y ∈ {0, 1}^m`.
Block `int(y)` stores `(f_0(y), …, f_{w−1}(y))`.

**Query.** The client unranks `s` to `v = 1_S ∈ {0, 1}^m`, draws `m` uniform independent fair coins `z ∈ {0, 1}^m`,
sends `q_1 = z` to Server 1 and `q_2 = z ⊕ v` to Server 2 (`C_q,j = m`), and keeps `(v, c_pos)`.

**Answer.** Server `j` negates each query bit once (`G_A,j = m` `NOT` gates), then for every offset `E ∈ U(m, D, cap)`
reads block `q_j ⊕ 1_E` (`R_j = B_j = R_cap`, `U_j = C_a,j = w · R_cap`) and returns the `R_cap` blocks.

**Reconstruction.** The client builds the product mask `π_E = ∧_{p ∈ E} v_p` for every `E ∈ U(m, D, cap)` with
`|E| ≥ 2` (since `U(m, D, cap)` is downward-closed, every `E` has `E \ {max E} ∈ U(m, D, cap)` so each takes 1 AND
gate), computes for each copy `pos ∈ [w]` the masked XOR-sum `⊕_{E ∈ U} π_E ∧ (A_1[E, pos] ⊕ A_2[E, pos])` (omitting
the trivial mask `π_∅ = 1` at `E = ∅`), and selects copy `c_pos` via a `w`-to-1 MUX tree (`3(w − 1)` gates).

## 2. Correctness (`ε_c = 0`)

Fix any database, copy `pos`, target `S ∈ F(m, D, cap)`, and coins `z ∈ {0, 1}^m`. By the standard binary
order-`D` finite-difference identity on the homogeneous degree-`D` polynomial `f_{pos}`:
`⊕_{T ⊆ S} f_{pos}(z ⊕ 1_T) = a^{pos}_S`.
Partition the `2^D` subsets `T ⊆ S` into `|T| ≤ r` (where `E = T`) and `|T| ≥ r + 1` (where `E = S \ T` has
`|E| = D − |T| ≤ r` and `z ⊕ 1_T = (z ⊕ 1_S) ⊕ 1_E = q_2 ⊕ 1_E`). Because `S ∈ F(m, D, cap)`, **every** subset
`E ⊆ S` automatically satisfies `|E ∩ {p, …, m − 1}| ≤ |S ∩ {p, …, m − 1}| ≤ cap[p]` for all `p`, so every `E ⊆ S`
with `|E| ≤ r` belongs to `U(m, D, cap)`! Conversely, every `E ∈ U(m, D, cap)` with `E ⊄ S` has `π_E = 0` and
contributes `0`. Therefore `⊕_{E ∈ U} π_E ∧ (f_{pos}(q_1 ⊕ 1_E) ⊕ f_{pos}(q_2 ⊕ 1_E)) = a^{pos}_S` identically (`ε_c = 0`). ∎

## 3. Privacy (`ε_p = 0`)

`z ∈ {0, 1}^m` is uniform and independent of `(i, S)`, so `q_1 = z` is uniform on `{0, 1}^m` and for every fixed
`v = 1_S`, `q_2 = z ⊕ v` is uniform on `{0, 1}^m` (`ε_p = 0`). ∎

## 4. Circuits, exact gate counts, and §5 non-removability

### 4.1 Preprocessing: `G_P,1 = G_P,2 = w · Z_cap(m, D, cap)`

Each copy `pos ∈ [w]` runs the `m`-stage subset-zeta transform (`t = 0, 1, …, m − 1`) on the sparse initial array
`arr_0[y] = a^{pos}_y` for `y ∈ F(m, D, cap)` and `0` elsewhere. At stage `t`, for each `y` with `y_t = 1`, we set
`arr_{t+1}[y] = arr_t[y] ⊕ arr_t[y ⊕ 2^t]`, omitting any gate where either operand is structurally `0` (wire copy
when `arr_t[y] ≡ 0`; no-op when `arr_t[y ⊕ 2^t] ≡ 0`).

**Exact characterization of active butterflies (`Z_cap(m, D, cap)`):**
After stages `0, …, t − 1`, `arr_t[y] = ⊕_{S ∈ F : S_{≥t} = y_{≥t}, S_{<t} ⊆ y_{<t}} a_S`.
Therefore `arr_t[y]` is structurally nonzero iff there exists `S ∈ F(m, D, cap)` agreeing with `y` on `{t, …, m − 1}`
and contained in `y` on `{0, …, t − 1}`.
- On `{t, …, m − 1}`: `y_{≥t} = S_{≥t}` must satisfy `|y_{≥p}| ≤ cap[p]` for all `p ≥ t`.
- On `{0, …, t − 1}`: choosing the **leftmost** (smallest-index) `d = D − |y_{≥t}|` ones of `y_{<t}` simultaneously
  maximizes `|S_{<p}|` (minimizing `|S_{≥p}|`) for every `p ≤ t`. Thus a valid `S_{<t} ⊆ y_{<t}` of weight `d`
  exists iff `|y_{<t}| ≥ d` and `|y_{<p}| ≥ lo[p]` for every `p ≤ t` (since `lo[p]` is non-decreasing and `d ≥ lo[t]`
  is equivalent to `|y_{≥t}| ≤ cap[t]`).

For a pair `(y^0 = y ⊕ 2^t, y^1 = y)` with `y_t = 1` and suffix weight `e = |y_{>t}|`:
- `arr_t[y^0]` is nonzero iff `y_{>t}` satisfies `|y_{≥p}| ≤ cap[p]` for all `p ≥ t + 1`, `e ≤ cap[t]`, `y_{<t}` satisfies `|y_{<p}| ≥ lo[p]` for all `p ≤ t`, and `|y_{<t}| ≥ D − e`.
- `arr_t[y^1]` is nonzero iff `y_{>t}` satisfies `|y_{≥p}| ≤ cap[p]` for all `p ≥ t + 1`, `e + 1 ≤ min(cap[t], D)`, `y_{<t}` satisfies `|y_{<p}| ≥ lo[p]` for all `p ≤ t`, and `|y_{<t}| ≥ D − e − 1`.

Both operands are structurally nonzero simultaneously iff `y_{>t}` is valid for `p ≥ t + 1` (counted by backward DP
`hi[t + 1][e]`), `0 ≤ e ≤ min(m − 1 − t, cap[t] − 1, D − 1)`, and `y_{<t}` satisfies `|y_{<p}| ≥ lo[p]` for all
`p ≤ t` with `|y_{<t}| ≥ D − e` (counted by forward DP `Σ_{w_{lo} ≥ D − e} fwd[t][w_{lo}]`). Summing over
`t = 0, …, m − 1` gives the exact integer `Z_cap(m, D, cap)`.

**Non-removability (§5 kind 3):** Every emitted gate `arr_{t+1}[y] = arr_t[y] ⊕ arr_t[y ⊕ 2^t]` combines two
linearly independent nonzero linear forms over `F_2` (`arr_t[y]` depends exclusively on monomials containing `t`, while
`arr_t[y ⊕ 2^t]` depends exclusively on monomials excluding `t`) and feeds final outputs `arr_m[y']` for `y' ⊇ y`
(specifically `arr_m[y]` itself is a primary output). Thus every XOR gate is strictly non-removable (also verified with
`full=True` ODC `= 0` at `(8, 3)` inside `small_case_test()`).

### 4.2 Answer: `G_A,1 = G_A,2 = m`, `R_j = B_j = R_cap`, `U_j = w · R_cap`

Negating each of the `m` query bits once (`m` `NOT` gates) yields all `R_cap` distinct read addresses `q_j ⊕ 1_E` by
pure wiring (`0` further gates). Because `cap[0] = … = cap[5] = D ≥ 3` and `cap[m - 1] ≥ 1` (for any coordinate used in
a valid monomial; specifically `cap40[39] = 1`), every coordinate `p ∈ [m]` appears as a singleton `{p} ∈ U(m, D, cap)`
so every `NOT(q_{j,p})` drives an output address bit and is non-removable.

### 4.3 Query (`G_Q = Q_cap(m, D, cap)`): Universal Generalized-Pascal Unranker (No Rule 5b!)

**Generalized Pascal table `C_cap(p, t)`.** Define `C_cap(p, t)` for `0 ≤ p ≤ m`, `0 ≤ t ≤ D` as the number of subsets
`S_{<p} ⊆ {0, …, p − 1}` of size `t` satisfying `|S_{<p} ∩ {0, …, q − 1}| ≥ lo[q]` for all `0 ≤ q ≤ p`.
Clearly `C_cap(0, 0) = 1`, `C_cap(0, t) = 0` (`t > 0`), and for `p ≥ 1`:
- `C_cap(p, t) = 0` whenever `t < lo[p]` or `t > p`;
- `C_cap(p, t) = C_cap(p − 1, t) + C_cap(p − 1, t − 1)` whenever `lo[p] ≤ t ≤ min(p, D)`.

Therefore, for every reachable `(p + 1, t)` (`lo[p + 1] ≤ t ≤ min(p + 1, D)`):
- The `C_cap(p + 1, t)` valid completions of `(p + 1, t)` in colex order consist of the first `C_cap(p, t)` completions
  with `v_p = 0` (ranks `0 ≤ r < C_cap(p, t)`), followed by the remaining `C_cap(p, t − 1) = C_cap(p + 1, t) − C_cap(p, t)`
  completions with `v_p = 1` (ranks `C_cap(p, t) ≤ r < C_cap(p + 1, t)`).
- Notice two degenerate boundary cases handled automatically:
  1. `C_cap(p, t) = 0` (forced take `v_p = 1`, e.g., `t = p + 1` or `t = lo[p] - 1` impossible since `lo[p] <= lo[p+1]`): `ι_t = τ_t`.
  2. `C_cap(p, t) = C_cap(p + 1, t)` (i.e., `C_cap(p, t − 1) = 0`, cap tight at `t = lo[p]`): `v_p = 0` is forced, so `t`
     is skipped from `incs` (`ι_t = 0`), `t` stays at `t` with `r < C_cap(p, t)`, and zero comparison gates are emitted.

**Complete self-contained specification of the uniform structural unranker `build_unrank(c, s_wires, m, D, comb_fn=C_cap)` (Rule 5b completely omitted):**
Input: `s_wires` of width `b = ⌈log_2 C_cap(m, D)⌉` representing `s_0 ∈ [0, C_cap(m, D))`.
State maintained across steps `p = m − 1, …, 0`:
- `T`: map of active remaining-weight states `t ∈ {1, …, D}` to physical indicator literals `τ_t` (initialized `T = {D: 1}`; no `τ_0` wire is built);
- `s`: current residual wire-literal bus (initialized to `s_wires`);
- `bus_iv`: map from each reachable true state `t* ∈ {0} ∪ T` to a sorted list `I_{t*}` of disjoint inclusive integer intervals over-approximating all possible physical bus values `s_bus` when the true greedy state is `t*` (initialized `I_D = {[0, C_cap(m, D) − 1]}`; `merge_iv_c` merges adjacent/overlapping intervals and soundly collapses to the enclosing hull `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`; `split_blocks_c` partitions an interval `[a, b]` across `width`-bit blocks and soundly collapses to the enclosing block hull `[(k << width, ((ke + 1) << width) − 1)]` whenever `ke − k > BLOCK_CAP = 4`, i.e., at least six blocks);
- `pending_shifts`: map from `t*` to a set `P_{t*}` of bit indices `j` where a Rule-4b shift `+2^j` may currently be pending (initialized `P_D = ∅`);
- `r4b_msb_only`: optional map `msb_only[t*] = (w_{t*} − 1, C_cap(p, t*))` recording when `t*` was entered exclusively via a 1-step Rule-4b shift placing `[r* ≥ C_cap(p, t*)]` directly on wire `s_{w_{t*} − 1}`.

At each step `p = m − 1` down to `0`, the builder executes the following exact deterministic rules:
1. **Per-step bus trim:** Put `max_cap = max_{t ∈ T} C_cap(p + 1, t)` and `b_p = ⌈log_2 max_cap⌉` (`0` if `max_cap ≤ 1`). Truncate `s` to `s[:b_p]` and replace each `I_{t*}` (`t* ∈ {0} ∪ T`) by `I_{t*} mod 2^{b_p}` (`[(0, 0)]` if `b_p = 0`).
2. **Per-state comparison and Rule 3 (cap-prefix carry folding):** For each `t ∈ T` (`t ≥ 1`, `τ_t ≠ 0`):
   - Put `const = C_cap(p, t)` and `cap_t = C_cap(p + 1, t)`.
   - If `const = 0`: forced take — set `ι_t = τ_t` (`inc_unguarded[t] = False`), continue.
   - If `const ≥ cap_t` (i.e., `C_cap(p, t − 1) = 0`, cap tight at `t = lo[p]`): forced skip (`p ∉ S`) — omit `t` from `incs`, continue.
   - Otherwise (`0 < const < cap_t`, hence `cap_t ≥ 2`): let `w_t = min(b_p, ⌈log_2 cap_t⌉)`, `rem_cap = cap_t − const = C_cap(p, t − 1)`, `r_t = ⌈log_2 rem_cap⌉` (`0` if `rem_cap ≤ 1`), and `neg = 2^{w_t + 1} − const`. Form the ripple carry chain of `s[:w_t] + neg`: `c_0 = 0`, and for `j = 0, …, w_t − 1` with `k_j = (neg >> j) & 1`:
     - *Rule 3 (`msb_only`):* If `msb_only[t] = (w_t − 1, const)` and `j ≥ r_t`, omit carry gates and set `c_{w_t} = s_{w_t − 1}` at `j = w_t − 1`.
     - *Rule 3 (`cap_prefix_skip`):* Otherwise, if `P_t = ∅`, `k_j = 1`, bit `j` of `const` is `0`, `j ≥ r_t`, and `(const & ¬(2^{j+1} − 1)) | 2^j ≥ cap_t`, omit the OR gate (`c_{j+1} = c_j`) and set bit `j` in `M_skip`.
     - Otherwise emit `c_{j+1} = s_j ∨ c_j` (`k_j = 1`) or `c_{j+1} = s_j ∧ c_j` (`k_j = 0`).
3. **Rule 5 (sound state-guard omission), membership, and uniform state update (NO Rule 5b):**
   - For each `t` with a comparison in Step 2, set `ι_t = c_{w_t}` (unguarded) iff for every other `t' ∈ dom(I) \ {t}` (explicitly including `t' = 0` when `0 ∈ dom(I)`), either:
     (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < const` (or `max(I_{t'} mod 2^{w_t}) < 2^{w_t − 1}` under `msb_only[t]`), or
     (b) `t = 1`, `t' ≥ 1`, and either `C_cap(p, t') = 0` or (`C_cap(p, t') ≤ const` and `min(b_p, ⌈log_2 C_cap(p + 1, t')⌉) ≥ w_1`).
     Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
   - If `incs` is empty, `v_p = 0` and state `T` is unchanged. Otherwise set `v_p = ∨_{t ∈ incs} ι_t`.
   - Update every `t ∈ (T ∪ {t' − 1 : t' ∈ incs}) \ {0}` uniformly: `stay_t = τ_t ∧ ¬ι_t` (if `t ∈ incs`, else `τ_t`), and `τ'_t = stay_t ∨ ι_{t+1}`. (Rule 5b is completely absent.)
4. **Rules 1, 2, 4, and 4b (carry-delta residual update):**
   - *Rule 1:* State `t = 1` transitions to `t* = 0`, which never reads `s` again; emit zero residual-update gates for `t = 1`.
   - *Rule 2:* For each `t ≥ 2` in `new_s_terms` (`0 < const < cap_t`), update only bits `j < min(b_{p − 1}, w_t, r_t)`.
   - *Rule 4 / 4b:* Normally bit `j < r_t` updates as `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))` (1 gate for `ι_t ∧ ¬c_j` when `k_j = 1`). Rule 4b is eligible at `(p, t, j)` iff every `j_1 ∈ P_t` satisfies `(j_1 ≥ r_t ∧ j < j_1)` or `(j_1 = j ∧ k_j = 1)`. When eligible, `c_j ≠ 0`, and `low = const mod 2^j > 0`, put `s_min = (const & ¬(2^j − 1)) + 2^j`. When `s_min + 2^j ≥ cap_t`, `c_j = 0` occurs on `[const, cap_t)` only on `[s_min, min(cap_t − 1, s_min + low − 1)]`, whose true residual `y = s − const` lies in `[y_min, y_max]` (`y_min = s_min − const`, `y_max = min(cap_t − 1, s_min + low − 1) − const`). `_check_multistep_r4b` checks `y_max < 2^j` and simulates the forced-take chain `(p − k, t − k)` for `k = 1, 2, …` using `C_cap`: if `y_min ≥ C_cap(p − k, t − k)` and `y_max < 2^j` hold at every step until `t − k = 1` or `⌈log_2 C_cap(p − k, t − k − 1)⌉ ≤ j` (bit `j` dropped), then replace `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` (`k_j = 0`, 1 gate `s_j ← s_j ⊕ ι_t`) or `0` (`k_j = 1`, 0 gates). If `j = r_t − 1`, record `r4b_applied[t] = (j, s_min − const)`.
   - *Interval & shift propagation:* Update `new_bus_iv[0]` by keeping `bus_iv[0]` and, when `1 ∈ incs ∩ bus_iv`, mapping `bus_iv[1]` across `w_1`-bit blocks via exact `pv = C_cap(p, 1)` (`[(off + pv, off + pv)]` if `lo ≤ pv ≤ hi`), setting `new_pend[0] = ∅`. For each `t ≥ 1` with `τ'_t ≠ 0`, initialize `iv_list = []`, `pend_t = ∅`, and collect:
     - staying branch (`has_true_stay`: `t ∈ bus_iv` and `C_cap(p, t) > 0`): `split_blocks_c` restricts each `w_s_t`-bit block (`w_s_t = ⌈log_2 C_cap(p + 1, t)⌉`, `0` if `≤ 1`) to `[lo, min(hi, C_cap(p, t) − 1)]`, adding **no** shifts to `pend_t` (by (I2), any actual non-take has `δ = 0`);
     - incoming take branch (`has_true_above`: `t + 1 ∈ bus_iv ∩ incs`): let `const_ab = C_cap(p, t + 1)`, `cap_ab = C_cap(p + 1, t + 1)`, `rem_ab = cap_ab − const_ab`, `rem_w_ab = ⌈log_2 rem_ab⌉` (`0` if `rem_ab ≤ 1`), `w_ab = ⌈log_2 cap_ab⌉` (`0` if `cap_ab ≤ 1`); set `shifts_in = {j : (t + 1, j) ∈ r4_fold, j < rem_w_ab} ∪ {j ∈ P_{t+1} : j < rem_w_ab}`, update `pend_t ← pend_t ∪ shifts_in`, put `hi_cap = 2^{w_ab} − 1` if `P_{t+1} ≠ ∅` else `cap_ab − 1`, and use `split_blocks_c` on `w_ab`-bit blocks restricted to `[max(lo, const_ab), min(hi, hi_cap)]`, subtracting `const_ab` mod `2^{rem_w_ab}` while preserving bits `≥ rem_w_ab` and appending `+2^{sj}` (clamped at `2^{rem_w_ab} − 1`) for every `sj ∈ shifts_in`;
     - set `new_bus_iv[t] = merge_iv_c(iv_list)` and `new_pend[t] = pend_t` (so `P'_t` contains ONLY incoming take-branch shifts `< rem_w_ab`), and record `new_msb[t] = r4b_applied[t + 1]` iff `has_true_above`, `¬has_true_stay`, `(t + 1) ∈ dom(r4b_applied)`, and `P_{t+1} = ∅`.
   - Gate builder (`Circuit.gate`) folds constant inputs, single-argument tables, equal inputs `f(x, x)`, and complementary inputs `f(x, ¬x)` / `f(¬x, x)`, cancels double negations, canonicalizes argument order, and deduplicates identical gates.

**Whole-range simulation invariant (I1)–(I3) — Complete self-contained downward-induction proof for ALL `(m, D, cap)` satisfying the Theorem:**
For any valid rank `s_0 ∈ [0, C_cap(m, D))`, let `S ∈ F(m, D, cap)` be the `s_0`-th subset in colex order, and at the
start of step `p` let `(t*, r*)` be the exact mathematical greedy state: `t* = |S ∩ {0, …, p}| ∈ {0, …, D}` and
`r* ∈ [0, C_cap(p + 1, t*))` the colex rank of `S ∩ {0, …, p}` among valid completions of `(p + 1, t*)`. Let
`s_bus = int(s[:b_p])`. We prove by downward induction on `p = m − 1, …, 0`:
- **(I1 — Exact State Flags, zero exceptions):** For EVERY `t ∈ T` (including `t = 1`), `τ_t = [t* = t]`.
- **(I2 — Residual & Pending Shift):** If `t* ≥ 1` and `C_cap(p + 1, t*) > 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`,
  where either `δ = 0`, or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take
  chain contract (`C_cap(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `r_{t* − k} ≤ j`). (When `C_cap(p + 1, t*) = 1`,
  `r* = 0` is the unique completion and Step 2 takes the `const = 0` or `const ≥ cap_t` branch without reading `s`.)
  Moreover, if `msb_only[t*] = (w_{t*} − 1, C_cap(p, t*))`, then `s_{w_{t*} − 1} = [r* ≥ C_cap(p, t*)]`.
- **(I3 — Sound True-State Bus Inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}`.

*Proof of induction.*
- *Base (`p = m − 1`):* `t* = D`, `r* = s_0 ∈ [0, C_cap(m, D))`, `τ_D = 1`, `s_bus = s_0 ∈ I_D = {[0, C_cap(m, D) − 1]}`,
  `δ = 0`, `P_D = ∅`. Thus (I1)–(I3) hold.
- *Step `p` comparisons & boundary cases:*
  - If `t* ≥ 1` and `C_cap(p, t*) = 0`: `r* ≥ 0 = C_cap(p, t*)` always (`p ∈ S` forced), and `ι_{t*} = τ_{t*} = 1`.
  - If `t* ≥ 1` and `C_cap(p, t*) ≥ C_cap(p + 1, t*)`: `r* < C_cap(p + 1, t*) ≤ C_cap(p, t*)` always (`p ∉ S` forced),
    and `t*` is omitted from `incs` (`ι_{t*} = 0`).
  - Otherwise `0 < C_cap(p, t*) < C_cap(p + 1, t*)` (so `C_cap(p + 1, t*) ≥ 2` and (I2) applies): when `msb_only[t*]`
    holds, (I2) gives `c_{w_{t*}} = s_{w_{t*} − 1} = [r* ≥ C_cap(p, t*)]`; when `δ = 0`, `r* < C_cap(p + 1, t*)`
    ensures every Rule-3 skipped bit `j ≥ r_{t*}` has `r*_j = 0` on the boundary prefix above `j`, leaving `c_{w_{t*}}`
    exact; when `δ = 2^j` (`P_{t*} ≠ ∅`), Rule 3 is disabled (`M_skip = 0`) and (I2) guarantees `C_cap(p, t*) ≤ r* < 2^j`,
    so `s_lo = r* + 2^j ≥ r* ≥ C_cap(p, t*)` (giving `c_{w_{t*}} = 1`) and agrees with `r*` on all bits `< j` (giving
    identical carries `c_0, …, c_{j−1}` and identical low-`j` difference bits).
- *Step `p` guard omission (Rule 5):* For any active `t ≠ t*`, (I3) guarantees `s_bus ∈ I_{t*}`. Under clause (a),
  `s_bus mod 2^{w_t} ∈ I_{t*} mod 2^{w_t}` has masked value `< C_cap(p, t)` (or `< 2^{w_t − 1}` under `msb_only[t]`),
  forcing `c_{w_t} = 0` and hence `ι_t = 0 = τ_t ∧ c_{w_t}`. Under clause (b) (`t = 1`, `t* ≥ 1`), whenever `c_{w_1} = 1`,
  `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C_cap(p, 1) ≥ C_cap(p, t*)`, so `ι_{t*} = 1` already sets `v_p = 1`;
  `t = 1` emits zero residual updates (Rule 1), no `τ_0` wire exists, and by (I1) `τ_1 = 0` (as `t* ≠ 1`), so
  `stay_1 = τ_1 ∧ ¬ι_1 = 0` identically. Thus `v_p = [t* ≥ 1 ∧ r* ≥ C_cap(p, t*)] = [p ∈ S]`, and for every `t ≥ 2`,
  `ι_t = [t* = t ∧ r* ≥ C_cap(p, t)]` is exact.
- *Preservation to `p − 1`:*
  - *(I1):* Exactness of `ι_t` for `t ≥ 2` yields `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1} = [t*' = t]` for all `t ≥ 2`. For
    `t = 1`: if `t* = 1`, `τ_1 = 1`, `ι_1 = [r* ≥ C_cap(p, 1)]`, `ι_2 = 0`, so `τ'_1 = ¬ι_1 = [t*' = 1]`; if `t* = 0`,
    `τ_1 = 0` and `ι_2 = 0`, so `τ'_1 = 0 = [t*' = 1]`; if `t* ≥ 2`, `τ_1 = 0`, so `stay_1 = 0` and
    `τ'_1 = ι_2 = [t* = 2 ∧ p ∈ S] = [t*' = 1]`. Hence (I1) holds unconditionally for EVERY `t ∈ T'`.
  - *(I2):* Only `ι_{t*}` (when `t* ≥ 2` and `0 < C_cap(p, t*) < C_cap(p + 1, t*)`) can modify `s`, so `s` is unchanged
    on `t* ≤ 1`, on forced takes (`C_cap(p, t*) = 0`, where `r*' = r*`), or on non-takes (`r* < C_cap(p, t*)`, which by
    (I2) forces `δ = 0`, keeping `r*' = r*` and `δ' = 0`). When `t* ≥ 2` takes `p` with `0 < C_cap(p, t*) < C_cap(p + 1, t*)`,
    bits `j < r_{t*}` receive `((r* + δ) − C_cap(p, t*)) mod 2^{r_{t*}}` plus `+2^j` if Rule 4b folds bit `j` on `c_j = 0`:
    any pending shift bit `j_1 ≥ r_{t*}` is dropped by the `r_{t*}`-bit window (and the Rule-4b eligibility guard
    guarantees `j_1` never stacks with a new shift); any shift bit `< r_{t*}` is recorded in `P'_{t* − 1}` and satisfies
    the forced-take chain verified statically by `_check_multistep_r4b` using `C_cap`. When `new_msb[t*']` is set
    (`t*'` has no staying branch, `P_{t*} = ∅`, `j = r_{t*} − 1 = w'_{t*'} − 1`, and `s_min − C_cap(p, t*) = C_cap(p − 1, t*')`),
    every `r*' ≥ C_cap(p − 1, t*')` has `s'_{w'_{t*'} − 1} = 1` and every `r*' < C_cap(p − 1, t*')` has
    `s'_{w'_{t*'} − 1} = 0`, establishing `msb_only[t*']`.
  - *(I3):* Each true transition into `t*'` is soundly mapped into `I'_{t*'}`: `t* = 0` stays or receives `t* = 1`
    taking `p` (`s_bus mod 2^{w_1} = C_cap(p, 1) = pv`); `t* = t` staying has `δ = 0` and `s_bus mod 2^{w_t} < C_cap(p, t)`
    (preserving bits `≥ w_t` and including the cap-tight case `C_cap(p, t) = C_cap(p + 1, t)`); `t* = t + 1` taking `p` has
    `s_bus mod 2^{w_{t+1}} ∈ [C_cap(p, t + 1), C_cap(p + 1, t + 1) − 1]` (or up to `2^{w_{t+1}} − 1` when `P_{t+1} ≠ ∅`),
    subtracts `C_cap(p, t + 1)` mod `2^{r_{t+1}}` while preserving bits `≥ r_{t+1}`, and adds `+2^{sj}` for every
    `sj ∈ P'_{t*'}`. Because `split_blocks_c` and `merge_iv_c` are monotone over-approximations and step `p − 1`
    reduces mod `2^{b_{p − 1}}`, `s'_bus ∈ I'_{t*'}` holds universally. ∎

**Query circuit (`build_sc_query`) and §8.5 verification:**
`build_sc_query(m, D, cap)` feeds `s` into `build_unrank(..., comb_fn=C_cap)` to produce `v = 1_S`, then computes
`q_{2,p} = z_p ⊕ v_p` (`m` XOR gates). `costs.py`'s `small_case_test()` mechanically verifies `(I1)–(I3)` (`check_sc_unrank_invariant`)
and verifies the actual `build_sc_query` circuit against the exact mathematical oracle across all 12 `SC_SMALL_CASES`
(covering 100% of all 16 rule-level branches that fire at `(40, 15, CAP40)` with `branches_covered: true`), confirms
`full=False` ODC `= 0` on multi-step capped query unrankers `(10, 3), (11, 3), (12, 5)`, and verifies `206` production
`(40, 15, CAP40)` inputs including endpoints `0, 1, 2, N-3, N-2, N-1`.

### 4.4 Reconstruction: `G_R = Σ_{s=2..r} R_s + w · (3 · R_cap − 2) + 3 · (w − 1)`

1. **Product masks (`Σ_{s=2..r} R_s` gates):** Every `E ∈ U(m, D, cap)` with `|E| ≥ 2` has `E \ {max E} ∈ U(m, D, cap)`
   (downward closure), so `π_E = π_{E \ {max E}} ∧ v_{max E}` uses 1 AND gate.
2. **Per-copy masked XOR-sum (`w · (3 · R_cap − 2)` gates):** For each `pos ∈ [w]`: `R_cap` XORs `d_{E,pos} = A_1[E,pos] ⊕ A_2[E,pos]`,
   `R_cap − 1` ANDs `π_E ∧ d_{E,pos}` (`E ≠ ∅`), and `R_cap − 1` XORs summing the `R_cap` terms = `3 R_cap − 2` gates/copy.
3. **Copy selection (`3(w − 1)` gates):** Complete binary MUX tree on `c_pos`.

**Non-removability (§5 kind 3):** Every `E ∈ U(m, D, cap)` extends to at least one valid `S ∈ F(m, D, cap)` by
adding the `D − |E|` smallest elements `A ⊆ [m] \ E`: fix any `p ∈ {0, …, m}`. If `A` contains no element `≥ p`,
then `|S ∩ {p..m-1}| = |E ∩ {p..m-1}| ≤ cap[p]` since `E ∈ U(m, D, cap)`. Otherwise, because `A` took the smallest
available elements outside `E`, `{0, …, p − 1} ⊆ S`, so `|S ∩ {p..m-1}| = D − p`; meanwhile, since `N_mon ≥ 1`,
there exists some `S_0 ∈ F(m, D, cap)` with `cap[p] ≥ |S_0 ∩ {p..m-1}| = D − |S_0 ∩ {0..p-1}| ≥ D − p`. Thus
`S ∈ F(m, D, cap)` always, proving every mask `π_E` is activated (`π_E = 1`) on valid executions! Moreover, each copy
`pos` holds an independent database, and on any `E ⊆ S`, flipping a single monomial `M ∈ F` with `M ≠ S` (or varying
`z` and `a_S`) flips `A_1[E, pos] ⊕ A_2[E, pos]` independently of the copy selection bits `c_pos` (verified `full=True`
ODC `= 0` across all gates of `build_sc_reconstruct` at `(8, 3, w_s = 4)` inside `small_case_test()`).

## 5. Exact headline point at `n = 10^{15}` (`sc_fd_m40D15`, `conversion = pad`)

Production parameters: `m = 40`, `D = 15`, `r = 7`, `w = 32768`, and monotone suffix cap:
```
CAP40 = [15, 15, 15, 15, 15, 15, 15, 15, 15, 14, 14, 14, 13, 13, 13, 12, 12, 11, 11, 10, 10, 10, 9, 9, 8, 8, 7, 7, 7, 6, 6, 5, 5, 4, 4, 3, 3, 2, 1, 1, 0]
```
(14 distinct positive step drops `(m − p, cap[p])`: `(31, 14), (28, 13), (25, 12), (23, 11), (21, 10), (18, 9), (16, 8), (14, 7), (11, 6), (9, 5), (7, 4), (5, 3), (3, 2), (2, 1)`, with `cap[0..8] = 15`, `cap[40] = 0`).

Exact verified quantities from `costs.py` and `checkers/depir_point.py`:
- `N_mon = 30,524,783,189`, `n_0 = w · N_mon = 1,000,236,095,537,152 ≥ 10^{15}` (`1.000694n`, `conversion = pad`).
- `S_1 = S_2 = 36,028,797,018,963,968` (`36.028797n`).
- `R_1 = R_2 = B_1 = B_2 = 22,638,006` (pruned from `V(40, 7) = 23,242,039`, saving `603,957` reads!).
- `U_1 = U_2 = C_a,1 = C_a,2 = 741,802,180,608`, `G_A,1 = G_A,2 = C_q,1 = C_q,2 = 40`.
- `Z_cap = 7,442,057,565,414` (`6.7685 · 2^{40}` XORs/copy — **`-51.1%`** below starter `FD(40, 15)`!),
  `G_P,1 = G_P,2 = 243,861,342,303,485,952`.
- `G_Q = 11,513`, `G_R = 2,225,429,212,554`.
- **Exact padded scores at `n = 10^{15}`:**
  - `W = 741,802,180,648` (`741.805 B`)
  - `S = 36,028,797,018,963,968` (`36.029 n`)
  - `C = 741,802,180,648` (`741.805 B`)
  - `L = 2,225,429,224,067` (`2,225.437 B`)
  - `P = 279,890,139,322,449,920` (`282.985 n`)
  - **`W · P = 207,623,115,691,265,883,877,773,148,160` (`2.07623e+29`, `-16.95%` below Split-Download `2.500 × 10^{29}`!)**

## 6. Relationship to published PIR constructions (`rules.md` §7)

Binary finite-difference DEPIR (Lin–Mook–Wichs 2023; Henzinger–Ragavan ePrint 2025/2008) evaluates a full degree-`D`
multilinear polynomial on `{0, 1}^m` via the `m`-stage subset-zeta transform, paying `Z(m, D) ≈ (D - 1) · 2^m` XOR
gates per copy (`13.85 · 2^{40}` at `(40, 15)`). Monotone suffix-cap restriction aligns the combinatorial monomial
restriction `|S ∩ {p..m-1}| ≤ cap[p]` directly with the unprocessed suffix of every subset-zeta stage `t = p − 1`,
halving `Z` to `6.7685 · 2^{40}` while keeping a 1D generalized-Pascal DP `C_cap(p, t)` drop-in into the unranker and
pruning `R` via downward closure — breaking the `W·P = 2.500 × 10^{29}` Split-Download barrier by `16.95%`!
