# Three-dimensional power-of-two cube two-server PIR over F₂

> Written against `rules.md` revision 6.4, sections 2 to 8. The scheme arranges an `n0 = 2^{k1 + k2 + k3}`-bit
> database as an `L_1 × L_2 × L_3` cube (`L_d = 2^{k_d}`) and retrieves `x_{a,b,c}` via the three-dimensional finite
> difference of the trilinear F₂ polynomial `F(u, v, w) = ⊕_{a,b,c} x_{a,b,c} u_a v_b w_c` using only its `L_1 + L_2 + L_3`
> first partial derivatives (since `4·F(q_j) = 0` in F₂). It uses zero preprocessing gates (`G_P,j = 0`), achieves
> `O(n^{1/3})` communication and client work (`C = 655,360` bits and `L = 1,640,783` gates at `n = 10^15`), and
> has exact closed-form gate counts across all four circuits.

Notation. `w = 32768` (one 4 KiB block). For an integer `k ≥ 1`, define `T_full(k)` recursively by `T_full(1) = 1`
and, for `k ≥ 2` with `k_1 = ⌊k / 2⌋` and `k_2 = ⌈k / 2⌉ = k − k_1`,

    T_full(k) = (0 if k_1 = 1 else T_full(k_1)) + (0 if k_2 = 1 else T_full(k_2)) + 2^k.

(For `k = 16, 17`: `T_full(16) = 66,144`, `T_full(17) = 131,960`.) All arithmetic on bits is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `k1, k2, k3 ≥ 2` be integers, and put `L_1 = 2^{k1}`, `L_2 = 2^{k2}`, `L_3 = 2^{k3}`,
`n0 = L_1·L_2·L_3 = 2^{k1 + k2 + k3}`, and `M = L_1 + L_2 + L_3`. There is a two-server PIR scheme for databases
of `n0` bits, with perfect correctness and perfect one-server privacy, whose circuits have, for each server
`j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `n0` |
| `R_j` (read nodes) | `⌈n0 / w⌉` |
| `B_j` (distinct blocks read) | `⌈n0 / w⌉` |
| `U_j` (distinct stored bits used) | `n0` |
| `G_A,j` (answer gates) | `4·n0 + 3·L_1·L_2 + L_1·L_3 − M` |
| `G_P,j` (preprocessing gates) | `0` |
| `C_q,j`, `C_a,j` (message lengths) | `M`, `M` |

and, for the client,

    G_Q = T_full(k1) + T_full(k2) + T_full(k3) + M,
    G_R = 3·M − 1.

Hence the scored costs are

    W = w·⌈n0 / w⌉ + 4·n0 + 3·L_1·L_2 + L_1·L_3 − M,     S = n0,     C = 2·M,
    L = T_full(k1) + T_full(k2) + T_full(k3) + 4·M − 1,  P = n0,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index and layout of `DS_1`, `DS_2`.** The index `i ∈ {0, …, n0 − 1}` arrives as `k1 + k2 + k3` binary wires
(LSB first). Writing `i = a + L_1·(b + L_2·c)` with `a ∈ [L_1]`, `b ∈ [L_2]`, `c ∈ [L_3]`:
- `a` is the low `k1` wires `i[0..k1 − 1]`,
- `b` is the middle `k2` wires `i[k1..k1 + k2 − 1]`,
- `c` is the high `k3` wires `i[k1 + k2..k1 + k2 + k3 − 1]`.
All three splits are pure wiring (`0` gates). Both servers store the unmodified database `DS_1 = DS_2 = x ∈ {0, 1}^{n0}`
with bit `x_{a,b,c} = x_{a + L_1·(b + L_2·c)}` at bit position `a + L_1·(b + L_2·c)` (`S_1 = S_2 = n0`,
`G_P,1 = G_P,2 = 0`).

**Trilinear polynomial.** View `x` as the trilinear polynomial over F₂:

    F(u, v, w) = ⊕_{a ∈ [L_1]} ⊕_{b ∈ [L_2]} ⊕_{c ∈ [L_3]} x_{a,b,c} · u_a · v_b · w_c,

for `(u, v, w) ∈ {0, 1}^{L_1} × {0, 1}^{L_2} × {0, 1}^{L_3}`. Its `M` first partial derivatives at `(u, v, w)` are

    U_a(u, v, w) = ∂F/∂u_a = ⊕_{b, c} x_{a,b,c} · v_b · w_c    (a ∈ [L_1]),
    V_b(u, v, w) = ∂F/∂v_b = ⊕_{a, c} x_{a,b,c} · u_a · w_c    (b ∈ [L_2]),
    W_c(u, v, w) = ∂F/∂w_c = ⊕_{a, b} x_{a,b,c} · u_a · v_b    (c ∈ [L_3]).

**Query.** The client computes the one-hot indicator vectors `e_a ∈ {0, 1}^{L_1}`, `e_b ∈ {0, 1}^{L_2}`,
`e_c ∈ {0, 1}^{L_3}` from the wire slices `a, b, c`. It draws `M` independent fair coins
`(u^{(1)}, v^{(1)}, w^{(1)}) ∈ {0, 1}^M`, sends `q_1 = (u^{(1)}, v^{(1)}, w^{(1)})` to server 1 and
`q_2 = (u^{(1)} ⊕ e_a, v^{(1)} ⊕ e_b, w^{(1)} ⊕ e_c)` to server 2, and keeps client state `st = (e_a, e_b, e_c) ∈ {0, 1}^M`.

**Answer.** Server `j ∈ {1, 2}` receives `q_j = (u, v, w) ∈ {0, 1}^M`, reads all `R_j = ⌈n0 / w⌉` blocks of `DS_j`
once at distinct constant addresses `0, 1, …, R_j − 1`, computes the `M` partial derivatives
`a_j = (U(q_j), V(q_j), W(q_j)) ∈ {0, 1}^M` via the factored two-pass circuit of §4.2, and returns `a_j`.

**Reconstruction.** Given client state `st = (e_a, e_b, e_c)` and answers `a_1, a_2 ∈ {0, 1}^M`, the client outputs

    ⊕_{t=0}^{M−1} st_t ∧ (a_{1,t} ⊕ a_{2,t}).

## 2. Correctness

Fix any database `x`, any index `i = a* + L_1·(b* + L_2·c*)`, and any coin string `q_1 = (u, v, w) ∈ {0, 1}^M`.
Then `q_2 = (u ⊕ e_{a*}, v ⊕ e_{b*}, w ⊕ e_{c*})`. Consider the 3-dimensional finite difference of `F` along
`(e_{a*}, e_{b*}, e_{c*})`:

    Δ := ⊕_{α, β, γ ∈ {0, 1}} F(u ⊕ α·e_{a*}, v ⊕ β·e_{b*}, w ⊕ γ·e_{c*}).

By linearity over F₂, for each monomial `x_{a,b,c} · u_a v_b w_c`:
- If `(a, b, c) ≠ (a*, b*, c*)`, at least one of `a ≠ a*`, `b ≠ b*`, `c ≠ c*` holds, so flipping that coordinate's
  bit (`α`, `β`, or `γ`) pairs identical terms in `Δ` that cancel mod 2.
- If `(a, b, c) = (a*, b*, c*)`, the sum factors as `x_{a*,b*,c*}·(u_{a*} ⊕ (u_{a*} ⊕ 1))·(v_{b*} ⊕ (v_{b*} ⊕ 1))·(w_{c*} ⊕ (w_{c*} ⊕ 1)) = x_{a*,b*,c*}`.
Hence `Δ = x_{a*,b*,c*} = x_i`.

On the other hand, split the 8 terms of `Δ` into the 4 terms with `α + β + γ ≤ 1` and the 4 terms with `α + β + γ ≥ 2`:
- Because `F` is linear in each variable, `F(u ⊕ e_{a*}, v, w) = F(q_1) ⊕ U_{a*}(q_1)`,
  `F(u, v ⊕ e_{b*}, w) = F(q_1) ⊕ V_{b*}(q_1)`, and `F(u, v, w ⊕ e_{c*}) = F(q_1) ⊕ W_{c*}(q_1)`.
  Summing the 4 terms with `α + β + γ ≤ 1`, the four copies of `F(q_1)` cancel (`4·F(q_1) = 0` in F₂), leaving
  `U_{a*}(q_1) ⊕ V_{b*}(q_1) ⊕ W_{c*}(q_1)`.
- Similarly, the 4 terms with `α + β + γ ≥ 2` are `q_2` and its three single-coordinate flips along
  `e_{a*}, e_{b*}, e_{c*}`, whose XOR is `4·F(q_2) ⊕ U_{a*}(q_2) ⊕ V_{b*}(q_2) ⊕ W_{c*}(q_2) = U_{a*}(q_2) ⊕ V_{b*}(q_2) ⊕ W_{c*}(q_2)`.

Therefore:

    x_i = (U_{a*}(q_1) ⊕ U_{a*}(q_2)) ⊕ (V_{b*}(q_1) ⊕ V_{b*}(q_2)) ⊕ (W_{c*}(q_1) ⊕ W_{c*}(q_2))
        = ⊕_{t=0}^{M−1} st_t ∧ (a_{1,t} ⊕ a_{2,t}),

since `st = (e_{a*}, e_{b*}, e_{c*})` has `1` at exactly the three positions corresponding to `a*`, `b*`, and `c*`.
Correctness is perfect (`ε_c = 0`).

## 3. Privacy

Server `j`'s data structure `DS_j = x` is independent of `i`, and its answer circuit is deterministic. The query
`q_1 = (u^{(1)}, v^{(1)}, w^{(1)})` is uniform on `{0, 1}^M` (directly the `M` fair coins). For every fixed
`st = (e_a, e_b, e_c)`, `q_2 = q_1 ⊕ st` is also uniform on `{0, 1}^M`. Hence for every database and every two
indices `i, i'`, each server's complete view has the exact same distribution: privacy is perfect (`ε_p = 0`).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = 0`, `S_j = n0`

Both servers store `x` verbatim by wiring (`G_P,1 = G_P,2 = 0`, `S_1 = S_2 = n0`).

### 4.2 Answer: `G_A,j = 4·n0 + 3·L_1·L_2 + L_1·L_3 − M`, `R_j = B_j = ⌈n0 / w⌉`, `U_j = n0`

Server `j` evaluates `R_j = ⌈n0 / w⌉` read nodes at distinct hard-wired constant addresses `0, …, R_j − 1` (`0`
address gates, `B_j = R_j`, no static duplicate reads). All `n0` stored bits feed the answer circuit (`U_j = n0`).
Given `x_{a,b,c}` and `(u, v, w) ∈ {0, 1}^M`, `Answer_j` computes `(U, V, W)` in two factored passes:

- **Pass 1 (computing `Y`, `U`, and `V`):**
  1. For each `(a, b) ∈ [L_1] × [L_2]`, compute `Y_{a,b} = ⊕_{c=0}^{L_3 − 1} (x_{a,b,c} ∧ w_c)`: `L_3` AND gates
     and `L_3 − 1` XOR gates per pair, totaling `L_1·L_2·(2·L_3 − 1) = 2·n0 − L_1·L_2` gates.
  2. For each `a ∈ [L_1]`, compute `U_a = ⊕_{b=0}^{L_2 − 1} (Y_{a,b} ∧ v_b)`: `L_1·(2·L_2 − 1) = 2·L_1·L_2 − L_1` gates.
  3. For each `b ∈ [L_2]`, compute `V_b = ⊕_{a=0}^{L_1 − 1} (Y_{a,b} ∧ u_a)`: `L_2·(2·L_1 − 1) = 2·L_1·L_2 − L_2` gates.
- **Pass 2 (computing `Z` and `W`):**
  4. For each `(a, c) ∈ [L_1] × [L_3]`, compute `Z_{a,c} = ⊕_{b=0}^{L_2 − 1} (x_{a,b,c} ∧ v_b)`: `L_1·L_3·(2·L_2 − 1) = 2·n0 − L_1·L_3` gates.
  5. For each `c ∈ [L_3]`, compute `W_c = ⊕_{a=0}^{L_1 − 1} (Z_{a,c} ∧ u_a)`: `L_3·(2·L_1 − 1) = 2·L_1·L_3 − L_3` gates.

Every gate combines two distinct non-constant wires with no shared `(table, inputs)` pair across steps 1–5 (Pass 1
multiplies `x_{a,b,c}` by `w_c`, Pass 2 multiplies `x_{a,b,c}` by `v_b`, and `U, V, W` multiply intermediate
projections `Y, Z` by `v_b, u_a`). Summing all five terms:

    G_A,j = (2·n0 − L_1·L_2) + (2·L_1·L_2 − L_1) + (2·L_1·L_2 − L_2) + (2·n0 − L_1·L_3) + (2·L_1·L_3 − L_3)
          = 4·n0 + 3·L_1·L_2 + L_1·L_3 − (L_1 + L_2 + L_3)
          = 4·n0 + 3·L_1·L_2 + L_1·L_3 − M.

No two answer bits are equal on every execution (each `U_a, V_b, W_c` depends on a distinct slice of `x`, and setting
all query bits in two axes to `1` and the third to `0` makes the third axis's derivatives arbitrary independent bits).

### 4.3 Query: `G_Q = T_full(k1) + T_full(k2) + T_full(k3) + M`

- **Three balanced tensor 1-hot decoders:** Apply `build_full_decoder` separately to `i[0..k1 − 1]`,
  `i[k1..k1 + k2 − 1]`, and `i[k1 + k2..k1 + k2 + k3 − 1]`. For each `k ≥ 2`, `build_full_decoder` recursively
  splits `k = k_1 + k_2` (`k_1 = ⌊k / 2⌋`), keeps base `k = 1` outputs as signed literals `(wire, 1), (wire, 0)` so
  every leaf negation is absorbed into its parent's 4-bit truth table, and emits `2^k` positive two-input gates at
  each level `k ≥ 2`. Exact gate count: `T_full(k1) + T_full(k2) + T_full(k3)` gates, with zero standalone NOT gates
  and disjoint input wire sets across the three decoders.
- **Masking `q_2`:** `q_{2,t} = coin_t ⊕ st_t` for `t = 0, …, M − 1`: `M` XOR gates. (`q_1 = coin` is wiring.)

Total: `G_Q = T_full(k1) + T_full(k2) + T_full(k3) + M`. Since `i` ranges over all `2^{k1 + k2 + k3}` values and the
`M` coins are independent, `Query` is output-level ODC-irredundant (mechanically verified with `odc_scan.py` on
`(2, 2, 2)`, `(2, 2, 3)`, `(2, 3, 3)`, and `(3, 3, 3)` with `0` removable gates).

### 4.4 Reconstruction: `G_R = 3·M − 1`

For each `t ∈ {0, …, M − 1}`:
1. Compute `d_t = a_{1,t} ⊕ a_{2,t}` (`M` XOR gates),
2. Compute `m_t = st_t ∧ d_t` (`M` AND gates),
3. Combine `m_0, …, m_{M−1}` via a chain of `M − 1` XOR gates (`acc_0 = m_0`, `acc_t = acc_{t−1} ⊕ m_t`).

Total: `M + M + (M − 1) = 3·M − 1` gates. Every `st_t` takes both `0` and `1` across valid indices and every
`a_{1,t}, a_{2,t}` varies independently across databases and coins, so every gate is non-removable and distinct.

**Small-case hand check.** At the smallest valid parameter `(k1, k2, k3) = (2, 2, 2)` (`L_1 = L_2 = L_3 = 4`,
`n0 = 64`, `M = 12`):
- `G_Q = T_full(2) + T_full(2) + T_full(2) + 12 = 4 + 4 + 4 + 12 = 24`.
- `G_A,j = 4·64 + 3·16 + 16 − 12 = 256 + 48 + 16 − 12 = 308`.
- `G_R = 3·12 − 1 = 35`.
At `(2, 2, 3)` (`L_1 = 4, L_2 = 4, L_3 = 8, n0 = 128, M = 16`): `G_Q = 4 + 4 + 12 + 16 = 36`,
`G_A,j = 512 + 48 + 32 − 16 = 576`, `G_R = 47`. All match `costs.small_case_test()` exactly.

## 5. The cost theorem

Collecting §4, for all integers `k1, k2, k3 ≥ 2`, both servers are identical with `S_j = n0`, `R_j = B_j = ⌈n0 / w⌉`,
`U_j = n0`, `G_A,j = 4·n0 + 3·L_1·L_2 + L_1·L_3 − M`, `G_P,j = 0`, `C_q,j = C_a,j = M`, and the client has
`G_Q = T_full(k1) + T_full(k2) + T_full(k3) + M`, `G_R = 3·M − 1`, with perfect correctness and perfect privacy.

At `n = 10^15`, taking `(k1, k2, k3) = (16, 17, 17)` (`L_1 = 65,536`, `L_2 = L_3 = 131,072`,
`n0 = 2^{50} = 1,125,899,906,842,624 ≥ 10^{15}`, `M = 327,680`, padded to `10^{15}`):
- `R_j = B_j = 2^{50} / 2^{15} = 2^{35} = 34,359,738,368` (`w·R_j = 1,125,899,906,842,624`)
- `G_A,j = 4·2^{50} + 3·2^{33} + 2^{33} − 327,680 = 4,503,599,627,370,496 + 34,359,738,368 − 327,680 = 4,503,633,986,781,184`
- `W = 1,125,899,906,842,624 + 4,503,633,986,781,184 = 5,629,533,893,623,808`
- `S = 1,125,899,906,842,624` (`1.126 n`)
- `C = 2·327,680 = 655,360` bits
- `G_Q = 66,144 + 131,960 + 131,960 + 327,680 = 657,744`
- `G_R = 3·327,680 − 1 = 983,039`
- `L = 657,744 + 983,039 = 1,640,783`
- `P = 1,125,899,906,842,624` (`1.126 n`)

## 6. Native points

`costs.py` declares one balanced power-of-two triple `(k1, k2, k3)` (`k1 ≤ k2 ≤ k3`, `k1 + k2 + k3 = ⌈log₂(10^k)⌉`)
for each grid size `k = 9, …, 24`. No direct sums are nominated.

## 7. Relation to published work

- **Source.** Two-server `O(n^{1/3})` PIR via degree-3 polynomials / partial derivatives originates in
  Chor–Goldreich–Kushilevitz–Sudan (1995), Beimel–Ishai–Kushilevitz (2002), and Woodruff–Yekhanin (2005). Working
  over F₂ with a trilinear cube exploits `4·F(q_j) = 0` to omit `F(q_j)` from the server answers completely.
- **What is new here.** Exact concrete circuit specification in the rev 6.4 4 KiB block + `B_2` gate model,
  combining: (i) zero-index-decoding power-of-two axes with ODC-irredundant balanced tensor 1-hot decoders,
  (ii) two-pass factored server evaluation achieving `4·n0 + O(n0^{2/3})` answer gates with `0` preprocessing gates,
  and (iii) XOR-first reconstruction reusing the client's one-hot state wires in `3·M − 1` gates.
