# 2D-Bilinear Cyclic-Telescoping Four-Russians Block-Simplex Degree-3 Two-Server PIR over F₂ (`block-simplex3-2d-t4r-2k888`)

> Written against `rules.md` revision 6.4, sections 2 to 8.
> For every integer `B ≥ 8`, `k ≥ 8` (`L = 2^k`), and `3 ≤ G ≤ L / 2` such that `M_bits = (B − 2)·L` is an exact
> multiple of `w / 2 = 16384` (`M_bits = k_full·w + half_flag·(w/2)` with `half_flag ∈ {0, 1}`, and whenever
> `half_flag = 1`, `L | (w / 2)` [i.e. `k ≤ 14`] and `B ≥ 4·h + 2` where `h = (w / 2) / L`), we upgrade
> Block-Simplex degree-3 two-server PIR (`m = B·L`, `n0 = C(B, 3)·L^3`, `C = 2m`) from 1D single-axis Four-Russians
> (`2ea7fef`, `baf0f43`) to **2D-bilinear cyclic-telescoping Four-Russians**! For each unordered block pair
> `{a, b} ⊆ [B]` (`C(B, 2)` pairs), all `B − 2` third blocks `c ∈ [B] \ {a, b}` share the exact same query slices
> `(q_{a, g_1}, q_{b, g_2})` and are concatenated into one `M_bits`-bit vector packed with zero zero-padding bits
> (`k_full` full 4 KiB blocks + `half_flag` shared half-block statically pairing consecutive group columns `(g_1, 2j)` in `lo` and `(g_1, 2j + 1)` in `hi` — **ZERO half-block MUX gates**!).
> At `n = 10^{15}`, `bs_2dt4r_2k888_B90_k11_s8_A79_G293_292_c1_1` introduces **Tripartite-Pruned Block-Simplex
> (`K_90 \\ (2 × K_{8, 8, 8})`)** on top of validated `17c95a4` (`sub36`), excluding `2 · 8^3 = 1,024` excess cubes in two
> disjoint complete tripartite hypergraphs `K_{8,8,8}`: **`384` inner pairs** (`96.24%` of the `399` double-counting bound!)
> drop from `5.5w` (`b_read = 6`) to **`5.0w` (`b_read = 5`, ZERO half-block!)**, while globally optimal mixed group counts
> (`A = 79` at `G_0 = 293`, `11` at `G_1 = 292` with `c_1 = c_2 = 1` inside `K_{8,8,8}^{(1)}`) hit `S = 999.90n ≤ 1000n`!
> Cuts server work to **`W = 127,836,397,318,144` (`127.84 T`, `-1.984 T` below `17c95a4`!)**, setting TWO new global records:
> **`W·C = 4.71256e+19`** AND **`W·L = 1.20540e+20`** (`C = 368,640`, `L = 942,923`)!

Notation. `w = 32768 = 2^{15}`. `C(a, b)` is the binomial coefficient (`0` if `b < 0` or `b > a`). `[B] = {0, …, B − 1}`.
All bit arithmetic is over `F_2` (`⊕` is XOR, `¬` is NOT).

## 0. The theorem

**Theorem.** Let `B ≥ 14`, `k ≥ 8` (`L = 2^k`), `s = 2^q` (`q ≥ 1`, `6s ≤ B − 2`, `2 s^3 ≤ C(B − 1, 2)`), `0 ≤ A ≤ B`
(`B_1 = B − A`), `3 ≤ G_0, G_1 ≤ L / 2`, and `0 ≤ c_1, c_2 ≤ s` (`c_1 + c_2 ≤ B_1`, `B_1 − c_1 − c_2 ≤ B − 6s`) be integers
such that `s·L = w / 2 = 16384`, `M_in = (B − 2 − s)·L = k_full·w` (`k_full ≥ 1`, exact integer multiple of `w`), and
`M_out = (B − 2)·L = k_full·w + w / 2` (`b_{read,in} = k_full`, `b_{read,out} = k_full + 1`).
Put `m = B·L`, `n_excl = 2 s^3`, `n0 = (C(B, 3) − n_excl)·L^3`, and for `t ∈ {0, 1}` let `(q_t, r_t) = divmod(L, G_t)`
(`q_t ≥ 2`) and `b_t = B_tot(G_t) = r_t·2^{q_t + 1} + (G_t − r_t)·2^{q_t}`.
Define the `6 s^2` inner cross-pairs of `H = K_{s,s,s}^{(0)} ∪ K_{s,s,s}^{(1)}` (`{0..s−1}×{s..2s−1}×{2s..3s−1}`
and `{3s..4s−1}×{4s..5s−1}×{5s..6s−1}`), and assign `G(a) = G_1` to `c_1` blocks in `{4s..5s−1}`, `c_2` blocks in
`{5s..6s−1}`, and `B_1 − c_1 − c_2` blocks in `{6s..B−1}`, and `G(a) = G_0` to all remaining `A` blocks.
Set `p_{11} = c_1 c_2`, `p_{00} = 3 s^2 + s(s − c_1) + s(s − c_2) + (s − c_1)(s − c_2)`, `p_{01} = 6 s^2 − p_{00} − p_{11}`,
`o_{00} = C(A, 2) − p_{00}`, `o_{01} = A·B_1 − p_{01}`, `o_{11} = C(B_1, 2) − p_{11}`,
`ex_{000} = s^3 + s(s − c_1)(s − c_2)`, `ex_{001} = s(c_1(s − c_2) + (s − c_1)c_2)`, `ex_{011} = s c_1 c_2`,
`T_in = p_{00} G_0^2 + p_{01} G_0 G_1 + p_{11} G_1^2`, `T_out = o_{00} G_0^2 + o_{01} G_0 G_1 + o_{11} G_1^2`.
Assume `G_1`, `r_1`, and `r_0` are all even, and if `G_0` is odd then `o_{00}` is even.
Let `G_{P,cube}(L, G_a, G_b, G_c) = L·(b_a b_b + b_a b_c + b_b b_c) + L^2·(b_a + b_b − G_a − G_b) + (L·(G_b + G_c) − G_b G_c)·(b_a − G_a − L) + L·G_c·(b_b − G_b − L) − L·(2 G_a G_b + G_a G_c + G_b G_c) − G_a G_b G_c`.

Then the Tripartite-Pruned (`K_B \\ (2 × K_{s, s, s})`) Mixed-Block Fixed-Half Paired-Group 2D-bilinear cyclic-telescoping
Four-Russians Block-Simplex two-server PIR scheme over `F_2` (`block-simplex3-2d-t4r-2k888`) handles `n0` database bits with
**perfect correctness** (`ε_c = 0`), **perfect one-server privacy** (`ε_p = 0`), and the following exact per-server
(`j ∈ {1, 2}`) and client costs:

| Quantity | Exact formula |
|---|---|
| `S_j` (storage bits) | `(p_{00} b_0^2 + p_{01} b_0 b_1 + p_{11} b_1^2)·M_in + (o_{00} b_0^2 + o_{01} b_0 b_1 + o_{11} b_1^2)·M_out` |
| `R_j` (read nodes) | `T_in·k_full + T_out·(k_full + 1)` |
| `B_j` (4 KiB blocks read) | `T_in·k_full + T_out·(k_full + 1)` |
| `U_j` (distinct stored bits used) | `T_in·M_in + T_out·M_out` |
| `G_A,j` (answer gates) | `(p_{00}(G_0^2−1) + p_{01}(G_0 G_1−1) + p_{11}(G_1^2−1))·M_in + (o_{00}(G_0^2−1) + o_{01}(G_0 G_1−1) + o_{11}(G_1^2−1))·M_out + (B(C(B−1, 2) − 1) − 3 n_excl)·L` |
| `G_P,j` (preprocessing gates) | `(C(A, 3) − ex_{000})·G_{P,cube}(L, G_0, G_0, G_0) + (C(A, 2)B_1 − ex_{001})·G_{P,cube}(L, G_0, G_0, G_1) + (A C(B_1, 2) − ex_{011})·G_{P,cube}(L, G_0, G_1, G_1) + C(B_1, 3)·G_{P,cube}(L, G_1, G_1, G_1)` |
| `C_q,j` / `C_a,j` (comm bits) | `m` / `m` |
| `G_Q` (client query gates) | `U_{3,2ksss}(B, s) + 3k + (4B − 12)k + B·E_dec(k) + m` |
| `G_R` (client reconstruct gates) | `3m − 1` |

## 1. The Scheme: Tripartite-Pruned Block-Simplex (`K_B \\ (2 × K_{s, s, s})`), Mixed-Block 2D-T4R, and Zero-Gate Contiguous 4 KiB Block Layout

**Database indexing, tripartite-pruned cubic polynomial, and Block-Simplex reconstruction (self-contained):**
Partition the `m = B·L` coordinates into `B` blocks `0, …, B − 1` of `L = 2^k` coordinates each, writing coordinate
`(b, u) ∈ [B] × [L]` as `p = b·L + u ∈ [m]`. Exclude the `n_excl = 2 s^3` 3-block triples in the two disjoint complete
tripartite 3-uniform hypergraphs `H = H_0 ∪ H_1`, where
`H_0 = {0..s−1} × {s..2s−1} × {2s..3s−1}` and `H_1 = {3s..4s−1} × {4s..5s−1} × {5s..6s−1}`.
Because `6s ≤ B − 2` and `2 s^3 ≤ C(B − 1, 2)`, every excluded triple in `H` has colex rank `< C(6s, 3) < C(B − 1, 3) ≤ C(B, 3) − n_excl`,
whereas every one of the `n_excl` trailing triples `r_tail ∈ [C(B, 3) − n_excl, C(B, 3))` has `b_3 = B − 1` and lies outside `H`.
Hence the swap bijection `Φ: [0, C(B, 3) − n_excl) → K_B \\ H` defined by:
- `Φ(r) = U_colex(r)` if `U_colex(r) ∉ H`,
- `Φ(r) = U_colex(C(B, 3) − n_excl + idx(U_colex(r)))` if `U_colex(r) ∈ H`, where `idx(a, b, c) = (t_H ≪ 3q) | ((c mod s) ≪ 2q) | ((b mod s) ≪ q) | (a mod s) ∈ [0, 2 s^3)` (`t_H ∈ {0, 1}` identifies `H_0` vs `H_1`),
is an exact bijection from `[0, C(B, 3) − n_excl)` onto `K_B \\ H`!

The `n0 = (C(B, 3) − n_excl)·L^3`-bit database `X ∈ {0, 1}^{n0}` is indexed by `i ∈ [0, n0)`, uniquely decomposed as
`i = x_1 + L·x_2 + L^2·x_3 + L^3·r`, with `x_1, x_2, x_3 ∈ [L]` and `r = ⌊i / L^3⌋ ∈ [0, C(B, 3) − n_excl)`.
Let `(b_1, b_2, b_3) = Φ(r) ∈ K_B \\ H`, set `X[b_1, b_2, b_3][x_1, x_2, x_3] = X[i]`, and set `X[a, b, c] ≡ 0` for all `(a, b, c) ∈ H`.
Define the homogeneous degree-3 multilinear polynomial over `F_2`:
`f(q) = ⊕_{0 ≤ a < b < c < B, (a, b, c) ∉ H} ⊕_{u, v, t ∈ [L]} X[a, b, c][u, v, t] · q_{a, u} · q_{b, v} · q_{c, t}`.
For every `(c, t) ∈ [B] × [L]`, its partial derivative is
`∂_{c, t} f(q) = ⊕_{{a, b} ⊆ [B] \\ {c} : {a, b, c} ∉ H} ⊕_{u, v ∈ [L]} X[{a, b, c}][u, v, t] · q_{a, u} · q_{b, v}`.
- **Query(i; z):** Compute `(b_1, b_2, b_3) = Φ(r)` via `build_unrank3_2ksss(B, s)`, form the 3-hot indicator
  `v = 1_{(b_1, x_1), (b_2, x_2), (b_3, x_3)} ∈ {0, 1}^m`, draw uniform `z ∈ {0, 1}^m`, and send `q_1 = z` to Server 1 and `q_2 = z ⊕ v` to Server 2 (`st = v`).
- **Answer(q_j):** Server `j ∈ {1, 2}` evaluates and returns `A_j = ∇f(q_j) ∈ {0, 1}^m`.
- **Reconstruct(A_1, A_2, v):** Outputs `⊕_{p=0}^{m−1} v_p ∧ (A_1[p] ⊕ A_2[p]) = ⊕_{p ∈ S} (∂_p f(z) ⊕ ∂_p f(z ⊕ 1_S))`,
  where `S = {(b_1, x_1), (b_2, x_2), (b_3, x_3)}`. Every monomial `T` with `|S ∩ T| ≤ 2` cancels modulo 2, while `T = S` contributes
  `3 ⊕ 2(z_{p_1} ⊕ z_{p_2} ⊕ z_{p_3}) ≡ 1 (mod 2)`, recovering `X[b_1, b_2, b_3][x_1, x_2, x_3] = X[i]` identically (`ε_c = 0`)!

**Tripartite-Pruned Mixed-Block 2D-T4R & Zero-MUX Fixed-Half Paired-Group 4 KiB Block Packing:**
- Each block `a ∈ [B]` has ONE fixed balanced partition of `[L]` into `G(a) ∈ {G_0, G_1}` contiguous groups.
- Every **inner cross-pair** `{a, b}` of `H_0` or `H_1` (`6 s^2` pairs: `p_{00}` of `(G_0, G_0)`, `p_{01}` of `(G_0, G_1)`, `p_{11}` of `(G_1, G_1)`)
  loses **exactly `s` third blocks** (the `s` vertices of the third part of its `K_{s,s,s}`), shrinking its per-tile payload from
  `M_out = (B − 2)·L = k_full·w + w / 2` to **`M_in = (B − 2 − s)·L = k_full·w`** (`b_{read,in} = k_full`, **ZERO half-block!**).
- Every **outer pair** (`o_{00} + o_{01} + o_{11}` pairs) keeps all `B − 2` third blocks (`M_out = k_full·w + w / 2`, `b_{read,out} = k_full + 1`),
  designating its last `s = (w / 2) / L` third blocks as its shared half-block `H(a, b)` of exact size `w / 2 = 16,384` bits.
- Because `G_1`, `r_1`, `r_0` are all even, and `o_{00}` is even when `G_0` is odd, ALL outer shared half-block tiles pair side-by-side
  (`lo = [0, w/2)`, `hi = [w/2, w)`) with ZERO padding and ZERO half-block MUX gates!

**Explicit Contiguous Linear 4 KiB Block Numbering & Zero-Gate Physical Read-Address Wires (`MEM[0 .. N_blocks − 1]`):**
Every full-block table (for all inner and outer pairs) and every paired half-block table (for outer pairs) has an exact power-of-two size `2^d` 4 KiB blocks
(`d = s_{g_1} + s_{g_2} ∈ {16, 15, 14, 13, 12}` at `L = 2048, G_0 = 293, G_1 = 292`). Laying all tables out contiguously in strictly
decreasing order of `d` guarantees `2^d` alignment, `N_blocks = S / w`, `0` gap blocks, `0` padding bits, and `0`-gate bit-concatenation addressing!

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

### 4.1 Preprocessing: `G_P,j = Σ_{c ∈ {0,1,2,3}} N_c · G_{P,cube}(L, G_a, G_b, G_c)`

Every retained 3-block cube `{a, b, c} ∉ H` is canonically axis-ordered as `(a', b', c')` by sorting its three block indices
by `(G(x) == G_1, x)` so all `G_0`-blocks precede all `G_1`-blocks (pure zero-gate input wiring into `build_2dt4r_cube_preprocess_3`,
with each output pair table `(u, v)` routed to its canonical pair `{min(u, v), max(u, v)}` by zero-gate bit-wiring). This partitions
all retained cubes into four canonical axis-sorted classes: `C(A, 3) − ex_{000}` cubes of type `(G_0, G_0, G_0)`, `C(A, 2)·B_1 − ex_{001}`
of type `(G_0, G_0, G_1)`, `A·C(B_1, 2) − ex_{011}` of type `(G_0, G_1, G_1)`, and `C(B_1, 3)` of type `(G_1, G_1, G_1)`. Within each cube, `build_2dt4r_cube_preprocess_3(L, G_0, G_1, G_2)`
computes all three pair tables `(0, 1), (0, 2), (1, 2)` simultaneously via eight disjoint XOR stages (`b_x = B_tot(G_x)`):
1. `Line_0` along axis 0 for all `(j, k) ∈ [L]^2`: `L^2·(b_0 − G_0)` gates.
2. `C0_0` along axis 0 for `j ∈ U_1 ∨ k ∈ U_2` (`L·(G_1 + G_2) − G_1 G_2` pairs): `(L·(G_1 + G_2) − G_1 G_2)·(b_0 − G_0 − L)` gates.
3. `Line_1` along axis 1 for all `(i, k) ∈ [L]^2`: `L^2·(b_1 − G_1)` gates.
4. `C0_1` along axis 1 for `i ∈ [L], k ∈ U_2`: `L·G_2·(b_1 − G_1 − L)` gates.
5. `E2_uu` along axis 2 on `U_0 × U_1`: `G_0 G_1 G_2` gates.
6. Pair `(0, 1)` (`T[1][0]` omitted and `T[0][1]` reused from `Line_1`): `L·(b_0 b_1 − 2 G_0 G_1)` gates.
7. Pair `(0, 2)` (`T[1][0]` omitted and `T[0][1]` reused from `E2_uu` on `j ∈ U_1`): `L·(b_0 b_2 − G_0 G_2) − G_0 G_1 G_2` gates.
8. Pair `(1, 2)` (`T[1][0]` omitted and `T[0][1]` reused from `E2_uu` on `i ∈ U_0`): `L·(b_1 b_2 − G_1 G_2) − G_0 G_1 G_2` gates.

Summing gives the exact closed-form `G_{P,cube}(L, G_0, G_1, G_2)`. Every gate is a distinct non-constant parity of a distinct
input subset of `X[i][j][k]`, verified directly in `costs.small_case_test()` for all five mixed/uniform configurations
`(6,3,3,3), (8,3,3,4), (8,3,4,4), (8,4,4,4), (10,3,4,4)` plus **`full=True ODC == 0`** across ALL `3,132` gates of `(6,3,3,3)`
AND ALL `10,808` gates of the mixed cube `(8, 3, 3, 4)`!

### 4.2 Query: `G_Q = U_{3,2ksss}(B, s) + 3k + (4B − 12)k + B·E_dec(k) + m`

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

   **Stage 1b — Exact Bijective `2 × K_{s, s, s}` Swap Remapper `build_unrank3_2ksss(B, s)` (`U_{3,2ksss}(B, s)` gates total):**
   On top of the whole-range `build_unrank3(B)` outputs `(u, h_2, h_3)` and intermediate state snapshots `(T_{at}[p], s_{at}[p])`
   (already proven via (I1)–(I3) for all `B ≥ 8`), `build_unrank3_2ksss(B, s)` implements the exact swap bijection `Φ` on `r ∈ [0, C(B, 3) − 2 s^3)`:
   1. *Exact 6-gate `T_{at}` hit detector:* By invariant (I1), `T_{at}[p][t] = [|{b_1, b_2, b_3} ∩ {0..p}| = t]`. Therefore
      `hit_0 = T_{at}[3s−1][3] ∧ T_{at}[2s−1][2] ∧ T_{at}[s−1][1]` (`2` gates) equals `[U_colex(r) ∈ H_0]`,
      `hit_1 = T_{at}[6s−1][3] ∧ T_{at}[5s−1][2] ∧ T_{at}[4s−1][1] ∧ ¬T_{at}[3s−1][1]` (`3` gates) equals `[U_colex(r) ∈ H_1]`,
      and `hit = hit_0 ∨ hit_1` (`1` gate).
   2. *Zero-gate `i_1` extraction & `(3q + 1)`-bit index `idx`:* Whenever `hit = 1`, `b_2 ≥ s` (`hit_0`) or `b_2 ≥ 4s` (`hit_1`),
      and at every step `p ≥ s` where `t = 2 → 1` occurs, `_check_multistep_r4b` enforces `2^j > hi ≥ lo ≥ C(p−1, 1) = p − 1 ≥ s − 1`,
      so **no pending shift `j < q` can ever exist in `P[1]` at `p ≥ s − 1`**. Moreover `t ≤ 1` never modifies `s`, so
      `s_{at}[s − 1][:q] = b_1 mod s = i_1` identically (**0 gates**!). The remaining `2q` bits `(i_2, i_3)` are OR-encoded from
      `e_2[j] = h_2[s+j] ∨ h_2[4s+j]` and `e_3[j] = h_3[2s+j] ∨ h_3[5s+j]` (`j ∈ [1..s−1]`), with MSB `idx[3q] = hit_1`.
   3. *Direct-threshold `0`-ODC tail unranker `build_unrank2_tail_direct`:* Maps `(hit, idx ∈ [0, 2 s^3))` to the unique 2-subset
      `(b'_1, b'_2)` of rank `r_2 = r_base + idx ∈ [C(B − 1, 2) − 2 s^3, C(B − 1, 2))` by comparing `idx` directly against
      thresholds `t_p = C(p, 2) − r_base` (`p = B − 2` down to `p_min + 1`, skipping trailing zeros `v_2(t_p)`). Because `idx[3q] = hit_1 ⇒ hit = 1`,
      every `p` with `t_p ≥ s^3` omits the redundant `& hit` guard (`msb_implies_hit = True`). For `p = p_min`, `b'_1 = idx + d_0`
      (`d_0 = r_base − C(p_min, 2)`) reuses `cy = ~s_rem[j]` whenever `j = w_0 − 1`, `kb = 1`, and `(max_idx_0 mod 2^j) + (d_0 mod 2^j) < 2^j`.
      Finally `build_trunc_enabled_dec` decodes `s_rem` into `h1_tail[0..B−3]` (using the 3-way top selector when `B − 2 ≤ 3·2^{rem_w−2}`,
      and `build_enabled_dec_lits[:B−2]` otherwise), verified `100%` exhaustively with **`full=True ODC == 0`** across all `1,536` valid
      production tail inputs!
   4. *Output merge:* Clears `u[0..6s−1]`, `h_2[s..2s−1 ∪ 4s..5s−1]`, `h_3[2s..3s−1 ∪ 5s..6s−1]` by `∧ ¬hit`, ORs `h1_tail` into `u`
      and `h2_tail[p]` into `u[p]` (and into `h_2[p]` for `p ≤ B − 3`, omitting unused `h_2[B − 2]` since block `B − 2` in Stage 2
      selects exclusively on `h_3[B − 2]`), and sets `h3_out[B − 1] = u_out[B − 1] = h3[B − 1] ∨ hit`. Every block `t ∈ [1..B−3]`
      retains reachable `h2_out[t]` (`(0, t, B − 1) ∉ H`) and every `t ∈ [2..B−2]` retains reachable `h3_out[t]` (`(0, 1, t) ∉ H` since
      `s ≥ 2`), so Stage 2 uses exact `3k + (4B − 12)k` gates for all admitted `(B, k, s)`!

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

### 4.3 Answer: `R_j = B_j = T_in·k_full + T_out·(k_full + 1)`, `U_j = T_in·M_in + T_out·M_out`

For each unordered pair `{a, b}` (`a < b`) with tile grid `G(a) × G(b)`:
- If `{a, b}` is one of the `6 s^2` inner cross-pairs of `H_0 ∪ H_1`, every tile reads `k_full` full 4 KiB blocks (`M_in = k_full·w`,
  `0` half-blocks!) via `0`-gate bit-concatenated physical addresses into `MEM[0 .. N_blocks − 1]` (§1).
- If `{a, b}` is an outer pair, every tile reads `k_full` full 4 KiB blocks plus `1` paired shared half-block (`M_out = k_full·w + w / 2`),
  statically wiring ONLY its designated half (`lo` or `hi`, `0` MUX gates, `0` unused-half XOR gates).
- Total reads: `R_j = B_j = T_in·k_full + T_out·(k_full + 1)`. Distinct used stored bits: `U_j = T_in·M_in + T_out·M_out ≤ B_j·w`.
- Per-pair tile reductions take `(G(a)·G(b) − 1)·M_bits` XOR gates; final per-block pair reductions take `(C(B − 1, 2) − s^2 − 1)·L`
  XOR gates for each of the `6s` blocks in `H_0 ∪ H_1` and `(C(B − 1, 2) − 1)·L` for each of the `B − 6s` outer blocks,
  summing to `(B(C(B − 1, 2) − 1) − 3 n_excl)·L` XOR gates. Every gate is a distinct non-constant XOR (`0` removable gates).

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

## 5. Exact headline point at `n = 10^{15}` (`bs_2dt4r_2k888_B90_k11_s8_A79_G293_292_c1_1`, `conversion = pad`)

Production parameters: `B = 90`, `k = 11` (`L = 2048`, `m = B·L = 184,320`), `s = 8` (`q = 3`, excluding `n_excl = 2·8^3 = 1,024`
triples in `H = K_{8,8,8}^{(0)} ∪ K_{8,8,8}^{(1)}`), `A = 79` blocks at `G_0 = 293` (`q_0 = 6, r_0 = 290` even, `B_tot(293) = 37,312`)
and `B_1 = 11` blocks at `G_1 = 292` (`q_1 = 7, r_1 = 4` even, `B_tot(292) = 37,888`) with `c_1 = 1, c_2 = 1` inside `K_{8,8,8}^{(1)}`
(`p_{00} = 353, p_{01} = 30, p_{11} = 1`, `o_{00} = 2,728` even!, `o_{01} = 839, o_{11} = 54`),
`M_in = 80·2048 = 163,840 = 5.0·w` (`b_{read,in} = 5`, ZERO half-block!), `M_out = 88·2048 = 180,224 = 5.5·w` (`b_{read,out} = 6`),
`n0 = (C(90, 3) − 1,024)·2048^3 = 1,000,349,422,845,952 ≥ 10^{15}` (`1.000349n`, `conversion = pad`).

Exact verified quantities (`costs.py` and `checkers/depir_point.py`):
- `S_1 = S_2 = 999,900,496,892,264,448` (`999.9005n ≤ 1000n` — `99.9901%` of storage cap!)
- `R_1 = R_2 = B_1 = B_2 = 2,028,274,077`, `U_1 = U_2 = 61,373,912,547,328`
- `G_A,1 = G_A,2 = 61,373,912,363,008`
- `G_P,1 = G_P,2 = 1,042,969,114,310,389,440`
- `C_q,1 = C_q,2 = C_a,1 = C_a,2 = 184,320`
- `G_Q = 389,964` (`U_{3,2ksss}(90, 8) = 5,043` vs `U_3(90) = 4,424`, offset selection `3,861`, recursive decoders `90·2,186 = 196,740`, mask `184,320`)
- `G_R = 552,959` (`3·184,320 − 1`)
- **Exact padded scores at `n = 10^{15}`:**
  - **`W = 127,836,397,318,144`** (`127.84 T` — **`-1.984 T` below `17c95a4` and `-6.11%` below `ead74e7`!**)
  - `S = 999,900,496,892,264,448` (`999.90n`)
  - `C = 368,640`
  - `L = 942,923`
  - `P = 2,042,869,611,202,653,888` (`2042.87n`)
  - **`W · C = 47,125,609,507,360,604,160` (`4.71256e+19`, NEW GLOBAL `W · C` RECORD!)**
  - **`W · L = 120,539,879,268,416,294,912` (`1.20540e+20`, NEW GLOBAL `W · L` RECORD!)**

## 6. Relationship to published PIR constructions (`rules.md` §7)

Extends cubic two-server PIR (Beimel–Ishai–Kushilevitz–Raymond 2002; Woodruff–Yekhanin 2005) and our validated
Mixed-Block Fixed-Half Paired-Group 2D-T4R Block-Simplex record (`17c95a4`) via **Tripartite-Pruned Block-Simplex
(`K_90 \\ (2 × K_{8, 8, 8})`)**, dropping `1,024` excess cubes in two disjoint complete tripartite hypergraphs so **`384` inner pairs**
(`96.24%` of the `399` double-counting bound!) drop from `5.5w` (`b_read = 6`) to `5.0w` (`b_read = 5`, zero half-block!), paired with
a `+619`-gate `0`-ODC bijective swap unranker to set massive new global records **`W·C = 4.71256e+19`** and **`W·L = 1.20540e+20`**!
