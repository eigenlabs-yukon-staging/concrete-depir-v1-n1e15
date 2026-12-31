# 2D-Bilinear Cyclic-Telescoping Four-Russians Block-Simplex Degree-3 Two-Server PIR over F₂ (`block-simplex3-2d-t4r-rdec`)

> Written against `rules.md` revision 6.4, sections 2 to 8.
> For every integer `B ≥ 8`, `k ≥ 8` (`L = 2^k`), and `3 ≤ G ≤ L / 2` such that `M_bits = (B − 2)·L` is an exact
> multiple of `w / 2 = 16384` (`M_bits = k_full·w + half_flag·(w/2)` with `half_flag ∈ {0, 1}`, and whenever
> `half_flag = 1`, `L | (w / 2)` [i.e. `k ≤ 14`] and `B ≥ 4·h + 2` where `h = (w / 2) / L`), we upgrade
> Block-Simplex degree-3 two-server PIR (`m = B·L`, `n0 = C(B, 3)·L^3`, `C = 2m`) from 1D single-axis Four-Russians
> (`2ea7fef`, `baf0f43`) to **2D-bilinear cyclic-telescoping Four-Russians**! For each unordered block pair
> `{a, b} ⊆ [B]` (`C(B, 2)` pairs), all `B − 2` third blocks `c ∈ [B] \ {a, b}` share the exact same query slices
> `(q_{a, g_1}, q_{b, g_2})` and are concatenated into one `M_bits`-bit vector packed with zero zero-padding bits
> (`k_full` full 4 KiB blocks + `half_flag` shared half-block packing consecutive entries `(m, 2j)` and `(m, 2j + 1)`).
> At `n = 10^{15}`, `bs_2dt4r_rdec_B90_k11_G294` combines **Linearity-Factored Half-Block MUXing** (validated in
> `9df4402`) with **Recursive Factored Per-Block Enabled Decoders** (`E_dec(k)` replacing flat 2D binary trees,
> cutting `E_dec(11)` from `2,234` down to `2,186` gates per block = `-4,320` gates!), strictly dominating `9df4402`
> and setting THREE simultaneous global records: **`L = 942,304`**, **`C·L = 3.4737e+11`**, AND **`W·L = 1.2830e+20`**
> while preserving our global **`W·C = 5.0194e+19`** (`W = 136.16 T`)!

Notation. `w = 32768 = 2^{15}`. `C(a, b)` is the binomial coefficient (`0` if `b < 0` or `b > a`). `[B] = {0, …, B − 1}`.
All bit arithmetic is over `F_2` (`⊕` is XOR, `¬` is NOT).

## 0. The theorem

**Theorem.** Let `B ≥ 8`, `k ≥ 8` (`L = 2^k`), and `3 ≤ G ≤ L / 2` be integers such that `M_bits = (B − 2)·L` is
divisible by `w / 2 = 16384`. Put `k_full = ⌊M_bits / w⌋`, `half_flag = 1` if `M_bits mod w = w / 2` else `0`,
and assume whenever `half_flag = 1` that `L | (w / 2)` (i.e. `k ≤ 14`) and `B ≥ 4·h + 2` where `h = (w / 2) / L`.
Put `b_read = k_full + half_flag`, `m = B·L`, `n0 = C(B, 3)·L^3`, `(q, r) = divmod(L, G)` (`q ≥ 2`), and
`B_tot = r·2^{q + 1} + (G − r)·2^q` (note `B_tot` is even since `q ≥ 2`). There is a two-server PIR scheme
`bs_2dt4r_rdec_B{B}_k{k}_G{G}` for databases of `n0` bits, with perfect correctness (`ε_c = 0`) and perfect
one-server privacy (`ε_p = 0`), whose circuits have, for each server `j ∈ {1, 2}` (both identical):

| Quantity | Exact value |
|---|---|
| `S_j` (bits stored) | `C(B, 2)·B_tot^2·M_bits` |
| `R_j` (read nodes) | `C(B, 2)·G^2·b_read` |
| `B_j` (distinct blocks read) | `C(B, 2)·G^2·b_read` |
| `U_j` (distinct stored bits used) | `C(B, 2)·G^2·b_read·w` |
| `G_A,j` (answer gates) | `C(B, 2)·((G^2 − 1)·k_full·w + (2·G^2 + 2·G − 1)·half_flag·(w/2)) + m·(C(B − 1, 2) − 1)` |
| `G_P,j` (preprocessing gates) | `C(B, 3)·(3·L·B_tot^2 + (2·L^2 + 3·L·G − G^2)·B_tot − 5·L^2·G − 6·L·G^2)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `m` |

and, for the client (where `U_dec(d)` and `E_dec(d)` are the exact recursive factored binary decoder sizes defined by
`U_dec(1) = 0, U_dec(2) = 4, U_dec(3) = 12, U_dec(d) = U_dec(⌊d/2⌋) + U_dec(⌈d/2⌉) + 2^d` for `d ≥ 4`, and
`E_dec(d) = U_dec(d) + 2` — i.e., `E_dec(1) = 2, E_dec(2) = 6, E_dec(3) = 14, E_dec(d) = E_dec(⌊d/2⌋) + U_dec(⌈d/2⌉) + 2^d`):

    G_Q = U_3(B) + 3k + (4B − 12)k + B·E_dec(k) + m,
    G_R = 3m − 1,

where `U_3(B)` is the exact gate count of the validated colex 3-subset unranking circuit `build_unrank3(B)` (§4.2).

## 1. The scheme

**Index, polynomial, query, and reconstruction.** Identical to validated Block-Simplex degree-3 PIR (`2ea7fef`, `b3b1f24`):
- `i ∈ [n0]` splits by wiring (`0` gates) into `(x_1, x_2, x_3) ∈ [L]^3` and colex rank `r_idx ∈ [C(B, 3)]` naming
  `{b_1 < b_2 < b_3} ⊆ [B]`.
- Database bits `X^{(b_1, b_2, b_3)}_{u, v, w}` define the homogeneous degree-3 multilinear polynomial
  `f(y) = ⊕_{b_1 < b_2 < b_3} ⊕_{u, v, w ∈ [L]} X^{(b_1, b_2, b_3)}_{u, v, w}·y_{b_1, u}·y_{b_2, v}·y_{b_3, w}`.
- Query forms the 3-hot vector `v = 1_{{(b_1, x_1), (b_2, x_2), (b_3, x_3)}} ∈ {0, 1}^m`, draws uniform
  `z ∈ {0, 1}^m`, sends `q_1 = z` and `q_2 = z ⊕ v` (`C_q,j = m`), and keeps `v`.
- Server `j` computes and returns all `m` partial derivatives `A_j[c, t] = ∂_{c, t} f(q_j)` (`C_a,j = m`).
- Reconstruction outputs `⊕_{p=0}^{m − 1} (v_p ∧ (A_1[p] ⊕ A_2[p]))`.

**2D-Bilinear Cyclic-Telescoping Four-Russians Tables (both servers identical).**
Notice that for every block `c ∈ [B]` and coordinate `t ∈ [L]`, the partial derivative `∂_{c, t} f(q)` is the sum
over all `C(B − 1, 2)` unordered pairs `{a, b} ⊆ [B] \ {c}` of the bilinear form:
`B^{(a, b; c, t)}(q_a, q_b) = ⊕_{u, v ∈ [L]} X^{(a, b, c)}_{u, v, t} · q_{a, u} · q_{b, v}`.
Crucially, for a fixed unordered pair `{a, b}` (`a < b`), ALL `M_bits = (B − 2)·L` slices `(c, t)` (`c ∈ [B] \ {a, b}`,
`t ∈ [L]`) share the **exact same** query vectors `(q_a, q_b) ∈ {0, 1}^L × {0, 1}^L`!

Partition `[L]` into `G` contiguous balanced groups `I_0, …, I_{G − 1}` of sizes `s_g = q + 1` (`0 ≤ g < r`) and
`s_g = q` (`r ≤ g < G`), with `G ≥ 3` and `s_g ≥ q ≥ 2`. Write `I_g = {idx(g, 0), …, idx(g, s_g − 1)}` and
`u_g = idx(g, 0)`. For any `L × L` slice `X[u, v]` (computed in parallel across all `M_bits` bits `(c, t)` for pair
`{a, b}`), define for each `(g_1, g_2) ∈ [G] × [G]` and each mask pair
`(m, n) ∈ {0, 1}^{s_{g_1}} × {0, 1}^{s_{g_2}}` (putting `m̃ = (1 ⊕ m_0, m_1, …, m_{s_1 − 1})` and
`ñ = (1 ⊕ n_0, n_1, …, n_{s_2 − 1})`):

    T̃_{g_1, g_2}[m, n] = (⊕_{a=0}^{s_1 − 1} ⊕_{b=0}^{s_2 − 1} m̃_a ñ_b X[idx(g_1, a), idx(g_2, b)])
                         ⊕ (⊕_{a=0}^{s_1 − 1} m_a X[idx(g_1, a), u_{(g_2 + 1) mod G}])
                         ⊕ (⊕_{b=0}^{s_2 − 1} n_b X[u_{(g_1 + 1) mod G}, idx(g_2, b)])
                         ⊕ X[u_{(g_1 + 1) mod G}, u_{(g_2 + 1) mod G}].

**Exact zero-padding 4 KiB block packing with triple-disjoint half-block assignment (`B ≥ 4·h + 2`):**
When `half_flag = 1`, put `h = (w / 2) / L` (`h` is an exact integer whenever `L | (w/2)`, e.g. `h = 16384 / 2048 = 8` at
`L = 2048`, and `B = 90 ≥ 4·8 + 2 = 34`). For each unordered pair `{a, b}` (`0 ≤ a < b < B`), define the trailing
endpoint of its shorter cyclic arc on `Z_B` as `start(a, b) = b` if `2(b − a) ≤ B` else `a`, and let `H(a, b)` be the
first `h` blocks clockwise from `start(a, b)` modulo `B` skipping `{a, b}`. For each `(g_1, g_2)`:
- The `B − 2 − h` third blocks `c ∉ H(a, b)` (`k_full · w` bits) occupy `k_full` dedicated 4 KiB blocks indexed
  directly by `(m, n)` (read directly with zero MUX gates).
- The `h` third blocks `c ∈ H(a, b)` (`w / 2 = 16384` bits) of consecutive entries `(m, 2j)` and `(m, 2j + 1)`
  (`j ∈ [2^{s_2 − 1}]`, exact since `s_2 ≥ 2`) are packed side-by-side into one shared 4 KiB block indexed by `(m, j)`
  (low `w/2` bits for `n_0 = 0`, high `w/2` bits for `n_0 = 1`).
Total stored bits: `C(B, 2) · (Σ_{g_1, g_2} 2^{s_{g_1} + s_{g_2}}) · M_bits = C(B, 2) · B_tot^2 · M_bits` with **zero
zero-padding bits anywhere in storage**!

**Lemma (Triple-Disjoint Half-Block Assignment).** *Whenever `B ≥ 4·h + 2`, every 3-block cube `{u, v, w} ⊆ Z_B`
satisfies `w ∈ H(u, v)`, `u ∈ H(v, w)`, `v ∈ H(w, u)` for **at most ONE** of its three pairs!*

*Proof.* Order `{u, v, w}` clockwise on `Z_B` with positive clockwise gaps `d_1 = (v − u) mod B`, `d_2 = (w − v) mod B`,
`d_3 = (u − w) mod B` (`d_1 + d_2 + d_3 = B`). Suppose for contradiction that two pairs both place the third vertex in
`H`; by cyclic symmetry assume `w ∈ H(u, v)` and `u ∈ H(v, w)`.
- For `w ∈ H(u, v)`: if `start(u, v) = v`, then `d_2 ≤ h`; if `start(u, v) = u`, stepping clockwise from `u` skipping `v`
  reaches `w` in `d_1 + d_2 − 1 ≤ h` steps, which also forces `d_2 ≤ h`. Thus `d_2 ≤ h`.
- Symmetrically, `u ∈ H(v, w)` forces `d_3 ≤ h`.
- Therefore `d_2 + d_3 ≤ 2h < B / 2` (since `B ≥ 4h + 2`), so the strictly shorter cyclic arc between `u` and `v` is
  `v → w → u`, forcing `start(u, v) = u`! Stepping clockwise from `u` skipping `v` reaches `w` in
  `d_1 + d_2 − 1 = B − d_3 − 1 ≥ B − h − 1 ≥ 3h + 1 > h` steps — contradicting `w ∈ H(u, v)`! ∎

## 2. Correctness (`ε_c = 0`)

**Lemma (2D Cyclic Telescoping Identity).** For every `L × L` binary matrix `X` and every `(q_a, q_b) ∈ {0, 1}^L × {0, 1}^L`,
letting `m^{(g_1)} = q_a|_{I_{g_1}}` and `n^{(g_2)} = q_b|_{I_{g_2}}`, we have:
`⊕_{g_1 = 0}^{G − 1} ⊕_{g_2 = 0}^{G − 1} T̃_{g_1, g_2}[m^{(g_1)}, n^{(g_2)}] = ⊕_{u, v ∈ [L]} X[u, v] · q_{a, u} · q_{b, v}`.

*Proof.* Rewrite `m̃_0 = 1 ⊕ m_0` and `ñ_0 = 1 ⊕ n_0` in the first sum of `T̃_{g_1, g_2}[m, n]`:
`⊕_{a, b} m̃_a ñ_b X[idx(g_1, a), idx(g_2, b)]` equals
`(⊕_{a, b} m_a n_b X[idx(g_1, a), idx(g_2, b)]) ⊕ (⊕_a m_a X[idx(g_1, a), u_{g_2}]) ⊕ (⊕_b n_b X[u_{g_1}, idx(g_2, b)]) ⊕ X[u_{g_1}, u_{g_2}]`.
Combining with the remaining three terms of `T̃_{g_1, g_2}[m, n]` yields:
- The target bilinear sum `⊕_{a, b} m_a n_b X[idx(g_1, a), idx(g_2, b)]`, plus
- `⊕_a m_a (X[idx(g_1, a), u_{g_2}] ⊕ X[idx(g_1, a), u_{(g_2 + 1) mod G}])`, which telescopes identically to `0` when summed over `g_2 = 0, …, G − 1` for each fixed `g_1`; plus
- `⊕_b n_b (X[u_{g_1}, idx(g_2, b)] ⊕ X[u_{(g_1 + 1) mod G}, idx(g_2, b)])`, which telescopes identically to `0` when summed over `g_1 = 0, …, G − 1` for each fixed `g_2`; plus
- `X[u_{g_1}, u_{g_2}] ⊕ X[u_{(g_1 + 1) mod G}, u_{(g_2 + 1) mod G}]`, which telescopes identically to `0` when summed over all `(g_1, g_2) ∈ [G] × [G]` (since `(g_1, g_2) ↦ ((g_1 + 1) mod G, (g_2 + 1) mod G)` is a bijection on `[G] × [G]`)!

Thus summing over all `(g_1, g_2)` recovers `B^{(a, b; c, t)}(q_a, q_b)` identically, and summing over all `{a, b} ⊆ [B] \ {c}`
recovers `∂_{c, t} f(q_j)` identically. Correctness of Block-Simplex reconstruction then gives `ε_c = 0`. ∎

## 3. Privacy (`ε_p = 0`)

Identical to validated Block-Simplex (`2ea7fef`, `b3b1f24`): `q_1 = z` and `q_2 = z ⊕ v` are each individually uniform
on `{0, 1}^m` and independent of `i` (`ε_p = 0`). ∎

## 4. Circuits, exact gate counts, and §5 non-removability

### 4.1 Preprocessing: `G_P,j = C(B, 3)·(3·L·B_tot^2 + (2·L^2 + 3·L·G − G^2)·B_tot − 5·L^2·G − 6·L·G^2)`

Because the `C(B, 3)` 3-block cubes `X^{(a, b, c)}` (`0 ≤ a < b < c < B`, each `L × L × L`) partition all `n0` database
bits into pairwise-disjoint input sets, preprocessing decomposes into `C(B, 3)` independent cube circuits
`build_2dt4r_cube_preprocess(L, G)`. Within each cube `X[i, j, k]`, the three unordered block pairs `(a, b)`, `(a, c)`,
and `(b, c)` orient their smaller block index on axis 1 and larger block index on axis 2, and share every common 1D
line/edge wire across all three pairs:
Let `U = {u_0, …, u_{G−1}}` (`|U| = G`) be the group-start indices, and `u_next[g] = u_{(g+1) mod G}`.
1. **Shared 1D `Line_0` along axis `0`:** For every `g_0 ∈ [G]`, `(j, k) ∈ [L]^2`, and `m ∈ [1, 2^{s_{g_0}} − 1]`,
   `Line_0[g_0, j, k, m] = X[u_next[g_0], j, k] ⊕ ⊕_{r ∈ m} X[I_{g_0}[r], j, k]` via LSB incremental XOR:
   **`L^2·(B_tot − G)` XOR gates** (reused as BOTH `Base` and `C_b` by pair `(0, 1)` AND pair `(0, 2)`!).
2. **Shared 1D `C0_0` along axis `0`:** For every `g_0 ∈ [G]`, `(j, k)` with `j ∈ U ∨ k ∈ U` (`2·L·G − G^2` pairs), and
   `|mt| ≥ 2`, `C0_0[g_0, j, k, mt] = ⊕_{r ∈ mt} X[I_{g_0}[r], j, k]`: **`(2·L·G − G^2)·(B_tot − L − G)` XOR gates**
   (the `G^2` pairs in `U × U` are shared between `(0, 1)` and `(0, 2)`!).
3. **1D `Line_1` along axis `1`:** For every `g_1 ∈ [G]`, `(i, k) ∈ [L]^2`, and `m ∈ [1, 2^{s_{g_1}} − 1]`,
   `Line_1[g_1, i, k, m] = X[i, u_next[g_1], k] ⊕ ⊕_{r ∈ m} X[i, I_{g_1}[r], k]`: **`L^2·(B_tot − G)` XOR gates**
   (used by pair `(1, 2)` AND reused at `m = 1, i ∈ U` for `T^{(0, 1)}[0, 1]`!).
4. **1D `C0_1` along axis `1`:** For every `g_1 ∈ [G]`, `i ∈ [L]`, `k ∈ U` (`L·G` pairs), and `|mt| ≥ 2`:
   **`L·G·(B_tot − L − G)` XOR gates** (used by pair `(1, 2)`).
5. **Shared edge `E2_uu` along axis `2`:** For every `g_2 ∈ [G]` and `(i, j) ∈ U × U`,
   `E2_uu[g_2, i, j] = X[i, j, u_next[g_2]] ⊕ X[i, j, I_{g_2}[0]]`: **`G^3` XOR gates** (reused as BOTH
   `T^{(0, 2)}[0, 1]` and `T^{(1, 2)}[0, 1]` on `U × U`!).
6. **Table entries `T̃[m, n]` across all `3·L` slices:**
   - Single-slice unshared `T̃[m, n]` count per slice is `Σ_{g_1, g_2} (2^{s_1 + s_2} − 1) = B_tot^2 − G^2` (since
     `T̃[1, 0] = Base[1]` is wiring, `0` gates).
   - Across `3·L` slices (`3·L·(B_tot^2 − G^2)` gates), deduplicating `T^{(0, 1)}[0, 1] = Line_1[g_1, u_next[g_0], k, 1]`
     saves `G^2·L` gates, and deduplicating `T^{(0, 2)}[0, 1]` and `T^{(1, 2)}[0, 1]` on `U × U` to `E2_uu` saves
     `2·G^3` gates (`T`-stage total: `3·L·B_tot^2 − 4·L·G^2 − 2·G^3`).

Summing stages 1–6 gives the exact closed-form per-cube gate count:
`G_{P,cube}(L, G) = 3·L·B_tot^2 + (2·L^2 + 3·L·G − G^2)·B_tot − 5·L^2·G − 6·L·G^2`
(strictly saving `L^2·(B_tot − G) + G^2·(B_tot − L − G) + G^2·L + G^3` duplicate XOR gates per cube relative to
independent slice preprocessing!), and `G_P,j = C(B, 3)·G_{P,cube}(L, G)`.

*Algebraic proof of non-removability (§5 kind 3) across the ENTIRE server preprocessing circuit for every `G ≥ 3, L ≥ 2G`:*
Because the `C(B, 3)` cubes `X^{(a, b, c)}` operate on pairwise-disjoint database variables, no two cubes can ever
share a wire. Within a single cube `X[i, j, k]`, every XOR gate computes a nonzero `F_2`-linear form of weight `≥ 2`.
Partitioning all gates by their coordinate projection `(I_0, I_1, I_2)` onto the three axes:
- *2D-support gates (`|I_α| ≥ 2` on two axes, `|I_γ| = 1` on one axis):* Exclusively the non-1D table outputs `T̃[m, n]`
  (all entries except `T̃[1, 0]` and `T̃[0, 1]`). The constant axis `γ` uniquely identifies the pair `{0, 1, 2} \ {γ}`
  and slice coordinate `t ∈ [L]`, and within each slice all `2^{s_1 + s_2}` entries have pairwise-distinct supports
  (since `G ≥ 3` makes the four index sets `I_{g_1} × I_{g_2}`, `I_{g_1} × {u_{g_2+1}}`,
  `{u_{g_1+1}} × I_{g_2}`, and `{(u_{g_1+1}, u_{g_2+1})}` pairwise disjoint).
- *1D-support gates along axis `0` (varying `i`, constant `(j, k)`):* Only `Line_0` (support always contains
  `u_next[g_0] ∉ I_{g_0}`) and `C0_0` (support strictly inside `I_{g_0}`). Because `G ≥ 3` ensures that
  `{g_0, (g_0 + 1) mod G}` uniquely determines `g_0`, all `Line_0` and `C0_0` wires are pairwise distinct; every
  `Line_0` wire feeds `T̃[m, n]` in `(0, 1)` and `(0, 2)`, and every `C0_0` wire feeds `T̃[mt ⊕ 1, 0]`.
- *1D-support gates along axis `1` (varying `j`, constant `(i, k)`):* Only `Line_1` and `C0_1`, pairwise distinct by the
  same `G ≥ 3` argument; `T^{(0, 1)}[0, 1]` reuses `Line_1[m = 1]` directly (`0` new gates).
- *1D-support gates along axis `2` (varying `k`, constant `(i, j)`):* Only `E2_uu` on `U × U`, `T^{(0, 2)}[0, 1]` on
  `U × ([L] \ U)`, and `T^{(1, 2)}[0, 1]` on `([L] \ U) × U` — three pairwise-disjoint index regions!

Thus ALL `G_{P,cube}(L, G)` gates compute pairwise-distinct nonzero `F_2`-linear forms feeding linearly independent
primary outputs. Inside `costs.small_case_test()`, `_full_odc_check(..., full=True)` directly verifies **`0` removable
gates** (`0` const, `0` input-wire, `0` other-wire, `0` absorbable NOT) across ALL **`3,132` gates** of the entire
3-block cube `build_2dt4r_cube_preprocess(6, 3)`!

### 4.2 Query: `G_Q = U_3(B) + 3k + (4B − 12)k + B·E_dec(k) + m`

The query circuit has three disjoint stages:
1. **Stage 1 — Block-triple unranking `build_unrank3(B)` (procedure-defined count `U_3(B)`).**
   Given the `⌈log₂ C(B, 3)⌉`-wire rank `r ∈ [0, C(B, 3))` (`B ≥ 8`, so `B − 3 ≥ 5 > 4` and no `p ≤ 4` special case
   ever occurs), `build_unrank3(B)` computes the signed literals `u[0..B − 1]` (`u[p] = [p ∈ {b_1, b_2, b_3}]`),
   `h_2[1..B − 2]` (`h_2[p] = [b_2 = p]`), and `h_3[2..B − 1]` (`h_3[p] = [b_3 = p]`). All internal wires are tracked
   as signed literals `(wire, polarity)` via `lgate`, and compile-time true-state intervals `I_{t*}` (`IV_CAP = 8`,
   `BLOCK_CAP = 4`) and pending shifts `P_{t*}` track exact reachability.

   *Pseudocode of `build_unrank3(s_wires, B)`:*
   ```text
   Init: T = {3: 1}, I = {3: [(0, C(B, 3) - 1)]}, P = {3: ∅}, s = s_wires, u = [0]^B, h2 = {}, h3 = {}
   For p = B - 1 down to 0:
     1. Bus trim: w_s = ceil(log2(max_{t in T} C(p+1, t))) (0 if <=1); s = s[:w_s]; reduce I mod 2^{w_s}.
     2. Per-state comparison & Rule 3 (cap-prefix carry folding):
        For each active t in T: const = C(p, t); cap_t = C(p+1, t). If const == 0: incs[t] = T[t].
        Else if const < cap_t: ripple-carry s[:w_t] + (2^{w_t+1} - const), omitting kb=1 OR gate at j >= rem_w
        when P[t] == ∅, bit j of const is 0, and ((const & ~((1<<(j+1))-1)) | (1<<j)) >= cap_t (mark skipped_mask).
     3. Rule 5 (sound guard omission):
        Omit T[t] guard iff for every t2 in dom(I) \ {t}, either max_{x in I[t2] mod 2^{w_t}} (x & ~skipped_mask) < const,
        or (t == 1, t2 > 0, and (C(p, t2) == 0 or (C(p, t2) <= const and w_{t2} >= w_t))).
     4. Record outputs: h2[p] = incs[2] (if 2 in incs), h3[p] = incs[3] (if 3 in incs), u[p] = OR_{t in incs} incs[t].
     5. Rule 4b: for each t >= 2 in new_s_terms and j < min(w_t, rem_w), if every j1 in P[t] satisfies
        (j1 >= rem_w and j < j1) or (j1 == j and kb_j == 1), and carry_j != 0 and _check_multistep_r4b(p,t,j,const,cap_t),
        add (t, j) to r4_fold.
     6. Update T'[t] = (T[t] & ~incs[t]) | incs[t+1] (t >= 1), and soundly update I'[t], P'[t] via merge_iv_c/split_blocks_c.
     7. Residual bus update (Rules 1, 2, 4): trim s to next_w; for t >= 2 and j < min(next_w, w_t, rem_w):
        if (t, j) in r4_fold: s[j] ^= inc (if kb==0) else unchanged; else s[j] ^= (inc & ~cy if kb==1 else inc & cy).
   Return (u, h2, h3).
   ```

   **Whole-range simulation invariant and proof of correctness for every `B ≥ 8`:**
   For any valid input rank `r_0 ∈ [0, C(B, 3))` naming `{b_1 < b_2 < b_3} ⊆ [B]`, at the start of step `p`
   (`p = B − 1, …, 0`) let `(t*, r*)` be the exact mathematical greedy state:
   `t* = |{b_1, b_2, b_3} ∩ {0, …, p}| ∈ {0, 1, 2, 3}` and `r* = Σ_{u=1..t*} C(b_u, u) ∈ [0, C(p + 1, t*))`.
   Let `s_bus = int(s[:w_s])` be the integer on the physical bus after bus trimming in line 1, and let
   `w_t = min(w_s, ⌈log₂ C(p + 1, t)⌉)` and `rem_w(p, t) = ⌈log₂ C(p, t − 1)⌉` (`0` if `C(p, t − 1) ≤ 1`).
   Note that `B ≥ 8` implies no `r5b` or `msb_only` special case exists in `build_unrank3`. We prove by downward
   induction on `p = B − 1, …, 0` that every valid input satisfies:
   - **(I1 — State flags):** For every active `t ∈ T` (`t ∈ {1, 2, 3}`), `T[t] = [t* = t]`.
   - **(I2 — Residual and pending shift):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`,
     or `δ = 2^j` with `j ∈ P[t*]`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract:
     for every `k = 0, 1, …` until `t* − k = 1` or `rem_w(p − k, t* − k) ≤ j`, the exact greedy residual `r*_k`
     at step `p − k` satisfies `C(p − k, t* − k) ≤ r*_k < 2^j` (so every step along the chain is a forced take
     `r*_k ≥ C(p − k, t* − k)` with `r*_k + 2^j < 2^{j+1} ≤ 2^{w_{t* − k}}` and identical bits `< j`).
   - **(I3 — Sound true-state bus inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I[t*]`, where `I[t*]` is indexed by the
     *true* state `t*`.

   *Proof of induction:*
   - *Base case (`p = B − 1`):* `t* = 3`, `r* = r_0 ∈ [0, C(B, 3))`, `T = {3: 1}`, `s_bus = r_0 ∈ I[3] = [(0, C(B, 3) − 1)]`,
     `δ = 0`, and `P[3] = ∅`. Thus (I1)–(I3) hold.
   - *Step `p` — arithmetic correctness of the `t*` comparison and Rule 3:*
     Suppose `t* ≥ 1` (`T[t*] = 1` by (I1)). If `const = C(p, t*) = 0`, then `p < t*`, so `p` must be taken (`r* ≥ 0`)
     and `incs[t*] = T[t*] = 1` is exact. If `const ≥ cap_{t*} = C(p + 1, t*)`, `p` cannot be taken (`r* < cap_{t*} ≤ const`).
     Otherwise `0 < const < cap_{t*}`. Let `s_lo = s_bus mod 2^{w_{t*}}` and `neg = 2^{w_{t*} + 1} − const`.
     The unskipped ripple-carry chain computes `c_0 = 0`, `c_{j+1} = maj(s_j, kb_j, c_j)` = `OR(s_j, c_j)` if `kb_j = 1`
     else `AND(s_j, c_j)`, which is the exact carry into bit `j + 1` of `s_lo + (2^{w_{t*}} − const)`; hence the final
     carry `c_{w_{t*}}` equals `[s_lo ≥ const]`, and the `j`-th difference bit of `(s_lo − const) mod 2^{w_{t*}}` is
     `s_j ⊕ (c_j ⊕ kb_j)` (since `kb_j = 1 ⊕ ((const >> j) & 1)` for `j > v_2(const)`, and for `j ≤ v_2(const)` the
     low-zero trailing bits have `c_j = 0` and `kb_j = 0`, matching two's-complement negation `(2^{w_{t*}} − const)`).
     - *Case `δ = 0`:* Here `s_lo = r* < cap_{t*}`. Rule 3 skips an OR gate (`kb_j = 1`) only when `P[t*] = ∅`,
       `j ≥ rem_w`, bit `j` of `const` is `0`, and `(const & ¬(2^{j+1} − 1)) | 2^j ≥ cap_{t*}`.
       Because `j ≥ rem_w`, carries `c_0, …, c_{rem_w − 1}` are completely untouched. For the final carry `c_{w_{t*}}`,
       skipping `s_j ∨ c_j → c_j` could alter `c_{w_{t*}}` only if `s_j = 1` while `c_j = 0` and all bits `> j` of `s_lo`
       match `const` — in which case `s_lo ≥ (const & ¬(2^{j+1} − 1)) | 2^j ≥ cap_{t*}`, contradicting `s_lo = r* < cap_{t*}`. And if `s_lo` exceeds
       `const` at some bit `j' > j`, the higher bit already forces `c_{w_{t*}} = 1` regardless of `c_{j+1}`; if `s_lo`
       is strictly below `const` at some bit `j' > j`, `c_{w_{t*}} = 0` regardless of `c_{j+1}`. Thus `c_{w_{t*}} = [r* ≥ const]`
       exactly, and `c_0, …, c_{rem_w − 1}` are exact.
     - *Case `δ = 2^j` (`j ∈ P[t*]`):* Here `P[t*] ≠ ∅`, so Rule 3 is completely disabled (`skipped_mask = 0`).
       By (I2), `const ≤ r* < 2^j`, so `s_lo = r* + 2^j` satisfies `const ≤ s_lo < 2^{j+1} ≤ 2^{w_{t*}}`, giving
       `c_{w_{t*}} = [s_lo ≥ const] = 1 = [r* ≥ const]`. Moreover `s_lo mod 2^j = r* mod 2^j`, so carries
       `c_0, …, c_{j−1}` and all difference bits `< j` are identical to those of `r* − const`.
   - *Step `p` — soundness of Rule 5 guard omission:*
     For any active `t ≠ t*`, (I3) guarantees `s_bus ∈ I[t*]`, so `s_bus mod 2^{w_t} ∈ iv_2 = mod_iv_c(I[t*], 2^{w_t})`.
     When guard omission (`can_omit = True`) is authorized for `t`, every `t_2 ∈ dom(I) \ {t}` (including `t_2 = t*`,
     and explicitly including `t_2 = 0` whenever `0 ∈ dom(I)`) satisfies either:
     - *Clause (a):* `max_{x ∈ iv_2} (x & ¬skipped_mask) < const`. Notice that skipping OR gates at positions in
       `skipped_mask` replaces each `s_j` at `j ∈ skipped_mask` by `0` in the ripple-carry chain, so the computed
       `carry` equals `[(s_bus mod 2^{w_t}) & ¬skipped_mask ≥ const] = 0`. Thus `incs[t] = carry = 0 = T[t] ∧ carry`!
     - *Clause (b):* `t = 1`, `t_2 > 0`, and either `C(p, t_2) = 0` or (`C(p, t_2) ≤ C(p, 1)` and `w_{t_2} ≥ w_1`).
       If `t* = t_2` and `incs[1] = carry = 1` spuriously fires, then: if `C(p, t*) = 0`, `incs[t*] = T[t*] = 1` already
       fires; otherwise `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ (s_bus mod 2^{w_1}) & ¬skipped_mask ≥ C(p, 1) ≥ C(p, t*)`,
       so `incs[t*] = 1` ALSO fires! Since `t = 1` never writes to `h_2`, `h_3`, or `s` (Rule 1), `T[1] = 0` by (I1)
       so `stay_1 = 0 ∧ ¬incs[1] = 0`, and `u[p] = OR_t incs[t] = 1` is unchanged, a spurious `incs[1] = 1` on `t* ≥ 2`
       has zero effect on any output (`u[p], h_2[p], h_3[p]`) or next state (`T', s`).
     Consequently, for EVERY valid rank `r_0`:
     - `incs[3] = [t* = 3 ∧ r* ≥ C(p, 3)] = [b_3 = p]` (`h_3[p]` is exact),
     - `incs[2] = [t* = 2 ∧ r* ≥ C(p, 2)] = [b_2 = p]` (`h_2[p]` is exact),
     - `incs[1] = [t* = 1 ∧ r* ≥ C(p, 1)] = [b_1 = p]` whenever `t* ∈ {0, 1}`, and
     - `u[p] = OR_{t ∈ incs} incs[t] = [p ∈ {b_1, b_2, b_3}]` is exact!
   - *Step `p` — structural analysis of Rule 4b and non-stacking (`|P[t]| ≤ 1`):*
     Rule 4b is tested for `t ≥ 2` and `j < min(w_t, rem_w)` with `carries[j].carry ≠ 0` and `_check_multistep_r4b(p, t, j, const, cap_t) = True`.
     Let `low = const mod 2^j`. `_check_multistep_r4b` requires `low > 0` and `s_min + 2^j ≥ cap_t`, where
     `s_min = (const & ¬(2^j − 1)) + 2^j`. Observe: since `j < rem_w = ⌈log₂ C(p, t − 1)⌉`, we have `2^j < C(p, t − 1)`,
     and for any `j ≤ rem_w − 2`, `s_min + 2^j < const + 2^{j+1} ≤ const + 2^{rem_w − 1} < const + C(p, t − 1) = cap_t`.
     Hence **only `j = rem_w − 1` can ever satisfy `s_min + 2^j ≥ cap_t`**!
     On `[const, cap_t)`, the exact carry into bit `j` of `s + (2^{w_t} − const)` is `c_j = [(s mod 2^j) ≥ low]` when
     `low > 0`. Since `s_min` is the unique multiple of `2^j` strictly above `const` and `s_min + 2^j ≥ cap_t`:
     - On `[const, s_min − 1]`, `s mod 2^j ≥ low`, so `c_j = 1` identically!
     - On `[s_min, min(cap_t − 1, s_min + low − 1)]`, `s mod 2^j < low`, so `c_j = 0`, and the true residual
       `y = s − const` lies in `[y_min, y_max]` where `y_min = s_min − const` and
       `y_max = min(cap_t − 1, s_min + low − 1) − const`.
     - On `[s_min + low, cap_t − 1]` (if non-empty), `s mod 2^j ≥ low`, so `c_j = 1` identically!
     Therefore, replacing the normal bit-`j` update `s_j ← s_j ⊕ (inc ∧ (c_j ⊕ kb_j))` by the folded update
     `s_j ← s_j ⊕ inc` (if `kb_j = 0`) or `s_j ← s_j` (if `kb_j = 1`) — i.e., assuming `c_j = 1` — produces the
     EXACT residual bit `y_j` everywhere except when `c_j = 0`, where `y ∈ [y_min, y_max]` and flipping bit `j` (which
     satisfies `y_j = 0` because `_check_multistep_r4b` enforces `y_max < 2^j`!) adds `+2^j` to `y`!
     Furthermore, `_check_multistep_r4b` explicitly verifies by simulating `(p − k, t − k)` for `k = 1, 2, …` that
     every `y ∈ [y_min, y_max]` satisfies `C(p − k, t − k) ≤ y_k < 2^j` until `t − k = 1` or `rem_w(p − k, t − k) ≤ j`,
     establishing the forced-take chain contract of (I2)!
     Finally, the eligibility guard requires every existing `j_1 ∈ P[t]` to satisfy either `(j_1 ≥ rem_w ∧ j < j_1)`
     (in which case `j_1` is discarded by the `rem_w`-bit window `s[:next_w]` / `rem_w`, so it does NOT enter `P'[t − 1]`)
     or `(j_1 = j ∧ kb_j = 1)` (in which case `s_j` is unchanged when `kb_j = 1`, so an incoming shift `δ = 2^j`
     with `r* < 2^j` keeps `s'_j = s_j = 1`, yielding `(r* − const) + 2^j` with NO second `+2^j` added!).
     Thus shifts NEVER stack (`|P[t]| ≤ 1` for every `t` at every step `p`).
   - *Preservation of (I1)–(I3) to step `p − 1`:*
     - **(I1):** By exactness of `incs[2], incs[3]` everywhere and exactness of `incs[1]` on `t* ∈ {0, 1}`, for every
       `t ∈ {1, 2, 3}`, `stay = T[t] ∧ ¬incs[t] = [t* = t ∧ ¬take]` and `inc_above = incs[t + 1] = [t* = t + 1 ∧ take]`,
       so `T'[t] = stay ∨ inc_above = [t*' = t]`!
     - **(I2):** Among `t ≥ 2`, only `incs[t*]` can be `1`. If `t* ≤ 1` or `r* < C(p, t*)` (non-take, which forces
       `δ = 0` by (I2)), `s` is unchanged except for trimming to `next_w ≥ w_{t*'}`, preserving `s'_bus mod 2^{w_{t*'}} = r*'`.
       If `t* ≥ 2` takes `p`, Rule 2 updates bits `j < min(next_w, w_{t*}, rem_w)` (note `w_{t*'} ≤ rem_w` since
       `C(p, t* − 1)` is the capacity of `t*' = t* − 1` at step `p − 1`!). For every bit `j < w_{t*'}` not in `r4_fold`,
       the carry-delta XOR computes the exact bit `j` of `(r* + δ − const) mod 2^{rem_w}` (which equals bit `j` of
       `r*' + (δ mod 2^{rem_w})` because any `δ = 2^{j_1}` with `j_1 < rem_w` has `r* < 2^{j_1}` and `const ≤ r*`,
       so `0 ≤ r* − const < 2^{j_1}` produces no carry into bit `j_1`!). For `j ∈ r4_fold`, as proved above, either
       `c_j = 1` (exact bit `j`) or `c_j = 0` (exact `r*' + 2^j`, with `j` added to `P'[t* − 1]` and verified forced-take
       chain). Any old `j_1 ∈ P[t*]` with `j_1 < rem_w` is copied into `P'[t* − 1]` and continues its verified chain;
       any `j_1 ≥ rem_w` vanishes mod `2^{rem_w}`. Thus (I2) holds at step `p − 1`.
     - **(I3):** Every true transition into `t*'` is soundly covered in `I'[t*']`:
       - Into `t*' = 0`: either `t* = 0` stays (`bus_iv[0]` unchanged), or `t* = 1` takes `p`. When `t* = 1` takes `p`,
         `C(p, 1) = p ≤ r* < p + 1` forces `r* = p`; any pending `δ = 2^j` must satisfy `p = r* < 2^j`, which implies
         `2^j ≥ p + 1 = cap_1 ⇒ j ≥ w_1`, so `δ mod 2^{w_1} = 0` always on `t* = 1 → 0`. Hence `s_bus mod 2^{w_1} = p`
         always, so `split_blocks_c` on `lo ≤ p ≤ hi` is 100% sound.
       - Staying `t* = t → t` (`t ≥ 1`): non-take forces `δ = 0` and `s_bus mod 2^{w_t} = r* ∈ [0, C(p, t) − 1]`,
         soundly captured by `split_blocks_c` clamping `hi` to `C(p, t) − 1`.
       - Taking `t* = t + 1 → t` (`t ≥ 1`): `s_bus mod 2^{w_{t+1}} ∈ [C(p, t + 1), hi_cap]` where
         `hi_cap = C(p + 1, t + 1) − 1` when `P[t + 1] = ∅` and `hi_cap = 2^{w_{t+1}} − 1` when `P[t + 1] ≠ ∅`.
         Within each `2^{rem_w}` block `[rlo, rhi]`, `_shift_blk` maps `[rlo, rhi]` to `(rlo − const) mod 2^{rem_w} .. (rhi − const) mod 2^{rem_w}`
         (or the full block `[0, 2^{rem_w} − 1]` on wrap-around) AND appends the `+2^{sj}` shifted interval (clamped at
         `2^{rem_w} − 1`, which never clips any valid `y + 2^{sj} < 2^{sj+1} ≤ 2^{rem_w}`) for every `sj ∈ shifts_in`
         (covering every newly folded Rule-4b bit `j = rem_w − 1`; any inherited `j_1 < rem_w` is already included in
         `s_bus` before subtraction and preserved by non-stacking!).
       Finally, `split_blocks_c` (enclosing block hull when `ke − k > BLOCK_CAP = 4`), `merge_iv_c` (enclosing hull when
       `len(res) > IV_CAP = 8`), and `mod_iv_c` at the start of step `p − 1` are all monotone over-approximations
       (`A ⊆ B ⇒ f(A) ⊆ f(B)` and `x ∈ A ⇒ x ∈ hull(A)`), so `s'_bus ∈ I'[t*']` holds universally. ∎

2. **Stage 2 — Local offset selection and recursive factored per-block enabled decoders (`3k + (4B − 12)k + B·E_dec(k)` gates).**
   Precompute `d_{12} = x_1 ⊕ x_2`, `d_{13} = x_1 ⊕ x_3`, `d_{23} = x_2 ⊕ x_3` (`3k` gates). Set `en_t = u[t]` (`0`
   gates), `y_0 = x_1`, `y_{B − 1} = x_3` (`0` gates), `y_1 = x_1 ⊕ (h_2[1] ∧ d_{12})` (`2k` gates),
   `y_{B − 2} = x_2 ⊕ (h_3[B − 2] ∧ d_{23})` (`2k` gates), and `y_t = (x_1 ⊕ (h_2[t] ∧ d_{12})) ⊕ (h_3[t] ∧ d_{13})`
   for `2 ≤ t ≤ B − 3` (`(4B − 16)k` gates). For each block `t ∈ [B]`, decode `(en_t, y_t[0..k − 1])` via the
   recursive factored enabled decoder `build_enabled_dec_lits(lgate, en_t, y_t, pos_out=True)`:
   - *Unenabled `build_full_dec_lits(lgate, bits)` (`d = len(bits)`, exact count `U_dec(d)`):* For `d = 1`, emit signed
     literals `(b_0, ¬b_0)` (`0` gates); for `d = 2`, form all `4` minterms of `(b_0, b_1)` (`4` gates); for `d = 3`,
     extend by `b_2` (`12` gates); for `d ≥ 4`, split at `a = ⌊d / 2⌋`, recurse on `bits[:a]` and `bits[a:]`, and take
     the outer product `hb ∧ la` (`2^d` gates), giving exact count `U_dec(d) = U_dec(⌊d/2⌋) + U_dec(⌈d/2⌉) + 2^d`.
   - *Enabled `build_enabled_dec_lits(lgate, en, bits, pos_out)` (`d = len(bits)`, exact count `E_dec(d) = U_dec(d) + 2`):*
     For `d ≤ 3`, run the flat enabled binary tree (`2^{d+1} − 2` gates: `2, 6, 14` for `d = 1, 2, 3`); for `d ≥ 4`,
     split at `a = ⌊d / 2⌋`, compute enabled `lo` on `(en, bits[:a])` (`E_dec(a)` gates) and unenabled `hi` on
     `bits[a:]` (`U_dec(d − a)` gates), and take the outer product `hb ∧ la` (`2^d` gates, forcing positive outputs when
     `pos_out = True`). At `k = 11`: `E_dec(5) = 6 + 12 + 32 = 50`, `U_dec(6) = 12 + 12 + 64 = 88`, so
     `E_dec(11) = 50 + 88 + 2048 = 2,186` gates per block (saving `48` gates per block = `4,320` gates across `B = 90`
     blocks relative to the 2-level decoder `2,234` of `9df4402`!).
   - *Non-removability (§5 kind 3) of `build_enabled_dec_lits`:* Every internal gate in `build_enabled_dec_lits` and
     `build_full_dec_lits` computes a distinct non-constant minterm over a distinct subset of input wires (zero duplicates,
     zero complement pairs, zero absorbable `NOT`s since `lgate` absorbs all literal polarities). Inside `small_case_test()`,
     `_full_odc_check(..., full=True)` directly verifies **`0` removable gates** across all gates of `build_enabled_dec_lits`
     for `d ∈ {3, 4, 5}` (exercising both base and recursive cases), and verifies exact gate count `2,186` + functional
     correctness at `d = 11`.
   Across all `B` blocks: `B·E_dec(k)` gates.
3. **Stage 3 — Query masking (`m` gates).** `q_{2, p} = z_p ⊕ v_p` (`m` XOR gates).

`costs.small_case_test()` verifies `branch_coverage_report()` (`0` of 15 branches missed across all 5 listed `PARAMS`
by `SMALL_B = [8, 9, 10, 15]`), mechanically verifies `(I1)–(I3)` and exact `(u, h_2, h_3)` for all ranks on `SMALL_B`,
verifies exact `G_Q`, `G_P`, and `G_R` gate counts (including `build_bs_query(B, k)` at `(8, 3), (8, 4), (8, 5), (9, 3), (10, 3)` plus recursive decoders `d = 1..6` and `d = 11`),
and runs end-to-end Telescoping 4R Block-Simplex PIR simulation at `(B = 8, k = 3, G = 3)`. Exhaustive ODC scans
(`checkers/odc_scan.py`, `full=False`) confirmed `0` ODC-removable gates and `0` absorbable NOTs on the full
2D-factored `build_bs_query(8, 3)` circuit across all `28,672` valid index vectors (`346` gates).

### 4.3 Answer: `R_j = B_j = C(B, 2)·G^2·b_read`, `U_j = R_j·w`, `G_A,j = C(B, 2)·((G^2 − 1)·k_full·w + (2·G^2 + 2·G − 1)·half_flag·(w/2)) + m·(C(B − 1, 2) − 1)`

For each of the `C(B, 2)` unordered pairs `{a, b}` (`a < b`) and each `(g_1, g_2) ∈ [G] × [G]`, the server reads:
- `k_full` full 4 KiB blocks (for the `B − 2 − h` third blocks `c ∉ H(a, b)`) at address `(m, n)` (`0` address gates), and
- when `half_flag = 1`, `1` shared 4 KiB block (for the `h` third blocks `c ∈ H(a, b)`) at address `(m, n >> 1)` (`0` address gates),
  yielding the two `w/2`-bit halves `lo_{g_1, g_2}` (for `n_0 = 0`) and `hi_{g_1, g_2}` (for `n_0 = 1`).

Because all `b_read` blocks read per lookup are distinct stored blocks and EVERY bit of every read block (both halves
of every shared block) feeds an XOR gate in `Answer`, `rules.md §4.1` gives `R_j = B_j = C(B, 2)·G^2·b_read` and
`U_j = R_j·w = C(B, 2)·G^2·b_read·w`.

**Linearity-Factored Half-Block MUX Reduction (exact identity over `F_2`):**
- For each of the `k_full · w` full-block bits (`c ∉ H(a, b)`): XOR-reduce the `G^2` read bits directly: **`(G^2 − 1) · k_full · w`** XOR gates.
- For each of the `w / 2` shared-half-block bits (`c ∈ H(a, b)`): observe that for fixed `g_2 ∈ [G]`, ALL `G` lookups
  `g_1 = 0, …, G − 1` share the **identical** MUX selector bit `n_{0, g_2} = q_{b, I_{g_2}[0]}`! By distributivity of
  `∧` over `⊕` in `F_2`:
  `⊕_{g_1, g_2} MUX(n_{0, g_2}, lo_{g_1, g_2}, hi_{g_1, g_2}) = ⊕_{g_2 = 0}^{G − 1} MUX(n_{0, g_2}, ⊕_{g_1} lo_{g_1, g_2}, ⊕_{g_1} hi_{g_1, g_2})`.
  Computing `L_{g_2} = ⊕_{g_1 = 0}^{G − 1} lo_{g_1, g_2}` (`G − 1` XORs), `H_{g_2} = ⊕_{g_1 = 0}^{G − 1} hi_{g_1, g_2}` (`G − 1` XORs),
  ONE 3-gate MUX `M_{g_2} = L_{g_2} ⊕ (n_{0, g_2} ∧ (L_{g_2} ⊕ H_{g_2}))` per `g_2` (`3` gates), and XOR-reducing
  `M_0, …, M_{G − 1}` (`G − 1` XORs) takes exactly `G·(2(G − 1) + 3) + (G − 1) = 2·G^2 + 2·G − 1` gates per shared
  half-block bit (saving `2·G^2 − 2·G` gates per bit — **`11.305 trillion` gates** at `B = 90, k = 11, G = 294`, within
  `2G` gates of the `2G^2 − 1` information-theoretic lower bound for combining `2G^2` read bits!).
- Finally, XOR-reducing the `C(B − 1, 2)` pair contributions for each of the `m` outputs takes `m·(C(B − 1, 2) − 1)` XORs.
Total: `G_A,j = C(B, 2)·((G^2 − 1)·k_full·w + (2·G^2 + 2·G − 1)·half_flag·(w/2)) + m·(C(B − 1, 2) − 1)`.

*Non-removability (§5 kind 3) across the ENTIRE server `Answer` circuit (zero cross-pair or intra-pair duplicates):*
1. **Cross-pair disjointness of ALL shared-half-block gates:** By the Triple-Disjoint Half-Block Lemma (§1, verified
   exhaustively across all `C(90, 3) = 117,480` triples inside `small_case_test()`), every 3-block cube `X^{(a, b, c)}`
   appears in `H` for **at most ONE** of its three pairs `(a, b), (a, c), (b, c)`. Consequently, ALL factored-MUX gates
   (`L_{g_2}`, `H_{g_2}`, `D_{g_2} = L_{g_2} ⊕ H_{g_2}`, `A_{g_2} = n_{0, g_2} ∧ D_{g_2}`, `M_{g_2} = L_{g_2} ⊕ A_{g_2}`)
   belonging to DIFFERENT pairs operate on **pairwise-disjoint 3-block cubes `X^{(a, b, c)}`** — making any cross-pair
   duplicate mathematically impossible!
2. **Intra-pair disjointness of ALL factored-MUX gates:** Within a fixed pair `(a, b)` and `c ∈ H(a, b)`, different
   `t ∈ [L]` access disjoint `L × L` slices `X^{(a, b, c)}[*, *, t]`. Within one slice `X[u, v]`, for each `g_2 ∈ [G]`,
   every prefix XOR in `L_{g_2}` and `H_{g_2}` sums a distinct subset of `(g_1, g_2)` table entries; the telescopic
   difference `D_{g_2} = L_{g_2} ⊕ H_{g_2} = ⊕_{u ∈ [L]} X[u, I_{g_2}[0]] · q_{a, u}` is a distinct nonzero linear form
   on column `I_{g_2}[0]`; `A_{g_2} = D_{g_2} ∧ q_{b, I_{g_2}[0]}` multiplies by the distinct query bit `q_{b, I_{g_2}[0]}`;
   and `M_{g_2}` sums all `G` groups for `g_2`. Inside `small_case_test()`, `_full_odc_check(..., full=True)` verifies
   **`0` removable gates** across all `23` gates of `build_factored_halfblock_mux(3)` AND a full-server Answer scan
   directly verifies that ALL **`11,544` Answer gates** at `(B = 8, L = 6, G = 3, h = 1)` (all 28 pairs, 56 cubes,
   factored-MUX stages, and both XOR reductions) compute **`11,544` pairwise-distinct non-constant functions** of
   `(X, q)` (`0` duplicates, `0` complements, `0` constants)!

### 4.4 Reconstruction: `G_R = 3m − 1`

Compute `D_p = A_1[p] ⊕ A_2[p]` (`m` XOR gates), `M_p = v_p ∧ D_p` (`m` AND gates), and `Y_0 = M_0`,
`Y_p = Y_{p − 1} ⊕ M_p` (`m − 1` XOR gates): exact total `G_R = 3m − 1`.

**Jointly valid-execution non-removability (§5 kind 3) for every `B ≥ 8, k ≥ 8`:**
Since `A_j[p] = ∂_p f(q_j)` is identical to raw Block-Simplex, the exact same explicit jointly valid executions
`(X, S, z)` separate every gate from `{0, 1, a, ¬a, b, ¬b}` at the output `Y_{m − 1}`:
- *`D_p` (`v_p = 1` on `S = {p, p', p''}`):* `(0, 0)` at `X = 0`; `(1, 0)` at `X = e_S, z = 1_{{p', p''}}`; `(0, 1)` at
  `X = e_S, z = 0^m`; `(1, 1)` at `X = e_T, z = 1_{{u, v}}` for `T = {p, u, v}` with `u, v` in two blocks disjoint from
  `S` (exists since `B ≥ 8 ≥ 5`).
- *`M_p`:* `(1, 0)` and `(1, 1)` above; `(0, 0)` on `S ∌ p, X = 0`; `(0, 1)` on `S = {a, b, c} ∌ p`, `T = {p, a, u}`
  (`u` in a block disjoint from `p, S`), `X = e_T, z = 1_{{a, u}}`.
- *`Y_p` (`p ≥ 1`):* `(0, 0) → 0` at `X = 0`; `(0, 1) → 1` at `S ∋ p, X = e_S, z = 1_{S \ {p}}` (giving `M_p = 1` and
  `M_q = 0` for all `q ≠ p`); `(1, 0) → 1` at `S = {0, p_2, p_3} ∌ p, X = e_S, z = 1_{{p_2, p_3}}` (giving `M_0 = 1`
  and `M_q = 0` for all `q ≠ 0`). These rule out all six replacements `{0, 1, a, ¬a, b, ¬b}` for every gate. ∎

## 5. Exact headline point at `n = 10^{15}` (`bs_2dt4r_rdec_B90_k11_G294`, `conversion = pad`)

Production parameters: `B = 90`, `k = 11` (`L = 2048`, `m = B·L = 184,320`), `G = 294` (`q = 6, r = 284`,
`B_tot = 284·128 + 10·64 = 36,992`), `M_bits = 88·2048 = 180,224 = 5.5·w` (`k_full = 5, half_flag = 1, h = 8, b_read = 6`),
`n0 = C(90, 3)·2048^3 = 1,009,145,515,868,160 ≥ 10^{15}` (`1.009146n`, `conversion = pad`).

Exact verified quantities from `costs.py` and `checkers/depir_point.py`:
- `S_1 = S_2 = 987,712,999,579,975,680` (`987.713n ≤ 1000n`)
- `R_1 = R_2 = B_1 = B_2 = 2,077,057,080`, `U_1 = U_2 = 68,061,006,397,440`
- `G_A,1 = G_A,2 = 68,099,589,550,080` (`-11.305 T` gates vs `70b2f49`!), `G_P,1 = G_P,2 = 1,030,793,641,076,305,920`
- `C_q,1 = C_q,2 = C_a,1 = C_a,2 = 184,320`
- `G_Q = 389,345`, `G_R = 552,959`
- **Exact padded scores at `n = 10^{15}`:**
  - **`W = 136,160,595,947,520`** (`136.16 T` — **`-7.67%` below validated `70b2f49` `147.47 T` and `2.39×` below `2ea7fef`!**)
  - `S = 987,712,999,579,975,680` (`987.713 n`)
  - `C = 368,640` (`368,640`)
  - `L = 942,304` (`942,304` — **NEW GLOBAL `L` RECORD**, `-4,320` gates below `9df4402`!)
  - `P = 2,018,506,640,656,281,600` (`2018.51 n`)
  - **`W · C = 50,194,242,090,093,772,800` (`5.0194e+19`, NEW GLOBAL `W · C` RECORD — `2.38×` better than `baf0f43`!)**
  - **`W · L = 128,304,674,264,530,944,000` (`1.2830e+20`, **NEW GLOBAL `W · L` RECORD** — `2.40×` better than `2ea7fef`!)**
  - **`C · L = 347,370,946,560` (`3.4737e+11`, **NEW GLOBAL `C · L` RECORD** — `-1.59B` below `9df4402`!)**

## 6. Relationship to published PIR constructions (`rules.md` §7)

Classical cubic two-server PIR (Beimel–Ishai–Kushilevitz–Raymond 2002; Woodruff–Yekhanin 2005) evaluates a degree-3
polynomial over `F_2` with communication `O(n^{1/3})`. Our validated 1D-T4R Block-Simplex schemes (`baf0f43`, `2ea7fef`)
contracted one axis at a time (`W ≈ 325 T`, `S ≈ 985n`). By grouping all `B − 2` third blocks sharing the same query
pair `(q_a, q_b)` and introducing **2D-bilinear cyclic-telescoping Four-Russians** with zero-padding half-block packing
and **Linearity-Factored Half-Block MUXing**, we contract TWO axes simultaneously per lookup and reduce shared-half-block
Answer gates from `4G^2 − 1` to `2G^2 + 2G − 1` per bit — slashing server work by **`2.39×`** to `136.16 T` (`-7.67%`
below our validated `70b2f49` `147.47 T`!) and shattering both `W·C` (`5.019 × 10^{19}`) and `W·L` (`1.289 × 10^{20}`)
and with recursive factored per-block decoders cutting `L` to `942,304`, `C·L` to `3.4737 × 10^{11}`, and `W·L` to `1.2830 × 10^{20}`!
