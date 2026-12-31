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

`build_query(D)` calls `build_unrank(c, s, m, D − 1)` (where `m = 2D − 1` and `Dc = D − 1` satisfy
`4 ≤ Dc = (m − 1) / 2` and `m − Dc = D ≥ 5 > 4`) to produce `u = 1_{S^c}` from rank `s` (`⌈log₂ C(m, D − 1)⌉`
wires), and then computes `q_{2,p} = z_p XNOR u_p` for `p = 0, …, m − 1` (absorbing any negated output wire of `u_p`
into an XOR gate). Because `m − Dc = D ≥ 5 > 4`, the `p ≤ 4` special case (Rule 5b) of `build_unrank` is never
needed and is omitted: physical state flags `τ_1, …, τ_{Dc}` satisfy the exact one-hot invariant `τ_t = [t* = t]`
for all `t ≥ 1` at every step `p = m − 1, …, 0`, together with the residual/pending-shift invariant (I2) and sound
true-state interval inclusion (I3).

**Exhaustive small-case, invariant, branch-coverage, and ODC verification (`rules.md` §8.5):**
- `costs.small_case_test()` verifies `branch_coverage_report()` (0 branches of `build_unrank` used across all 11
  listed points `D ∈ {5, 7, …, 25}` missed by the 4 exhaustive small cases `SMALL_UNRANK = [(9, 4), (11, 5), (13, 6), (15, 3)]`),
  mechanically verifies the simulation invariant `(I1)–(I3)` at every step and every valid rank on all 4 small cases,
  and exhaustively bit-sliced evaluates `build_query_pair(m, Dc)` on **every** valid rank `s ∈ [0, C(m, Dc))` and
  **every** mask `z ∈ {0, 1}^m` (834,757,088 total checks in ~2 s).
- `checkers/odc_scan.py` exhaustively verified `0` single-gate ODC-removable gates and `0` absorbable NOTs on
  `build_query(D)` for `D = 5` (`m = 9`, 126 ranks, `Q = 180`), `D = 7` (`m = 13`, 1,716 ranks, `Q = 500`), and
  `D = 9` (`m = 17`, 24,310 ranks, `Q = 1,136`).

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

## 6. Native points

`costs.py` declares the 11 native points `hc_D5, hc_D7, …, hc_D25` (odd `D ∈ {5, …, 25}`). At `n = 10^15`, the
headline candidate is the direct sum `(hc_D19, a = 1, hc_D17, b = 12)`.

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
