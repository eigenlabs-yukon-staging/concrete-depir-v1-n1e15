# Telescoping Four-Russians Block-Simplex Degree-3 Two-Server PIR over F₂ (`block-simplex3-t4r`)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every integer `B ≥ 8`, `k ≥ 8` (`L = 2^k`, so
> `w = 32768` divides `L^2 = 2^{2k}`), and `3 ≤ G ≤ L / 2`, we combine the Block-Simplex degree-3 two-server PIR
> scheme over F₂ (`m = B·L`, `n0 = C(B, 3)·L^3`, `C = 2m`) with balanced-group cyclic telescoping Four-Russians
> lookup tables packed in exact `L^2 / w = 2^{2k − 15}` blocks of 4 KiB per entry. At `n = 10^{15}`, `bs_t4r_B356_k9_G41`
> reduces server work `W` by `15.26×` below raw Block-Simplex (to `3.284 × 10^{14}`) while preserving `C = 364,544`
> bits and using a 2D-factored per-block enabled decoder to cut client work `L` below one million gates (`981,110`
> gates), shattering `W·C` (`1.197 × 10^{20}`, `2.05×` below Telescoping 4R 3D Cube and `464×` below starter), `W·L`
> (`3.222 × 10^{20}`, `1.91×` below Telescoping 4R 3D Cube and `690×` below starter), and `C·L` (`3.577 × 10^{11}`,
> `3.01×` below 3D Cube).

Notation. `w = 32768 = 2^{15}`. `C(a, b)` is a binomial coefficient (`0` if `b < 0` or `b > a`). `[B] = {0, …, B − 1}`.
All bit arithmetic is over F₂ (`⊕` is XOR, `¬` is NOT).

## 0. The theorem

**Theorem.** Let `B ≥ 8`, `k ≥ 8`, and `G` be integers with `3 ≤ G ≤ L / 2` where `L = 2^k`. Put `m = B·L`,
`n0 = C(B, 3)·L^3`, `(q, r) = divmod(L, G)` (so `q ≥ 2`, `r ∈ [0, G)`), and `B_tot = r·2^{q + 1} + (G − r)·2^q`.
There is a two-server PIR scheme for databases of `n0` bits, with perfect correctness (`ε_c = 0`) and perfect
one-server privacy (`ε_p = 0`), whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Exact value |
|---|---|
| `S_j` (bits stored) | `2·C(B, 3)·L^2·B_tot` |
| `R_j` (read nodes) | `2·C(B, 3)·G·(L^2 / w)` |
| `B_j` (distinct blocks read) | `2·C(B, 3)·G·(L^2 / w)` |
| `U_j` (distinct stored bits used) | `2·C(B, 3)·G·L^2` |
| `G_A,j` (answer gates) | `C(B, 3)·(2·(G − 1)·L^2 + 6·L^2 − 3·L) + m·(C(B − 1, 2) − 1)` |
| `G_P,j` (preprocessing gates) | `2·C(B, 3)·L^2·(B_tot − G)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `m` |

and, for the client (putting `k_1 = ⌊k / 2⌋`, `k_2 = k − k_1`, `L_1 = 2^{k_1}`, `L_2 = 2^{k_2}`),

    G_Q = U_3(B) + 3k + (4B − 12)k + B·(L + 2·L_1 + 2·L_2 − 6) + m,
    G_R = 3m − 1,

where `U_3(B)` is the procedure-defined gate count of the colex 3-subset unranking circuit `build_unrank3(B)` (§4.2),
an exact integer computed by `costs.py`.

## 1. The scheme

**Index, polynomial, query, and reconstruction.** Identical to Block-Simplex degree-3 PIR over F₂:
- Since `L^3 = 2^{3k}` is a power of two, `i ∈ [n0]` splits by wiring into `(x_1, x_2, x_3) ∈ [L]^3` and colex rank
  `r_idx ∈ [C(B, 3)]` naming `{b_1 < b_2 < b_3} ⊆ [B]`.
- The database bits `X^{(b_1, b_2, b_3)}_{u, v, w}` define the homogeneous degree-3 polynomial
  `f(y) = ⊕_{b_1 < b_2 < b_3} ⊕_{u, v, w ∈ [L]} X^{(b_1, b_2, b_3)}_{u, v, w}·y_{b_1, u}·y_{b_2, v}·y_{b_3, w}`.
- Query forms the 3-hot vector `v = 1_{\{(b_1, x_1), (b_2, x_2), (b_3, x_3)\}} ∈ {0, 1}^m`, draws uniform
  `z ∈ {0, 1}^m`, sends `q_1 = z` and `q_2 = z ⊕ v` (`C_q,j = m`), and keeps `v`.
- Server `j` computes and returns all `m` partial derivatives `A_j[b, t] = ∂_{b, t} f(q_j)` (`C_a,j = m`).
- Reconstruction outputs `⊕_{p=0}^{m − 1} (v_p ∧ (A_1[p] ⊕ A_2[p]))`.

**Balanced-group cyclic telescoping Four-Russians tables (both servers identical).**
Partition `[L] = {0, …, L − 1}` into `G` contiguous groups `I_0, …, I_{G − 1}` with sizes `s_g = q + 1` for
`0 ≤ g < r` and `s_g = q` for `r ≤ g < G` (note `G ≥ 3` and `s_g ≥ q ≥ 2` for every `g`). Denote the `s_g`
elements of group `g` by `I_g = {idx(g, 0), …, idx(g, s_g − 1)}`. For any vector of `L` slice vectors
`Z_0, …, Z_{L − 1} ∈ {0, 1}^{L^2}` (each slice occupying exactly `L^2 / w = 2^{2k − 15}` blocks of `w = 32768` bits,
since `k ≥ 8 ⇒ 2k ≥ 16 > 15`), define for each group `g ∈ [G]` and each mask `mask = (m_0, …, m_{s_g − 1}) ∈ {0, 1}^{s_g}`
the cyclic telescoping XOR entry:

    T_g[mask] = Z_{idx((g + 1) mod G, 0)}  ⊕  ((1 ⊕ m_0)·Z_{idx(g, 0)})  ⊕  ⊕_{j=1}^{s_g − 1} (m_j·Z_{idx(g, j)})  ∈ {0, 1}^{L^2}.

For each of the `C(B, 3)` disjoint sub-cubes `X^{(b_1, b_2, b_3)}`, each server stores two such tables:
- **Table 1 (axis-3 contraction):** slices `Z_t[u, v] = X^{(b_1, b_2, b_3)}_{u, v, t}` (`t ∈ [L]`, `B_tot` entries of
  `L^2` bits each), enabling direct lookup of `A[u, v] = ⊕_{t=0}^{L − 1} X_{u, v, t}·q_{b_3, t}`.
- **Table 2 (axis-1 contraction):** slices `U_u[v, t] = X^{(b_1, b_2, b_3)}_{u, v, t}` (`u ∈ [L]`, `B_tot` entries of
  `L^2` bits each), enabling direct lookup of `B_mat[v, t] = ⊕_{u=0}^{L − 1} X_{u, v, t}·q_{b_1, u}`.

Total stored bits per server: `S_j = 2·C(B, 3)·L^2·B_tot` (an exact multiple of `w = 32768`). Every entry `T_g[mask]`
contains at least the term `Z_{idx((g + 1) mod G, 0)}` (never constant `0`, zero padding!).

## 2. Correctness

**Lemma 1 (Cyclic telescoping dot-product identity).** For any `Z_0, …, Z_{L − 1} ∈ {0, 1}^{L^2}` and any query
vector `q ∈ {0, 1}^L` split into chunks `chunk_g = (q_{idx(g, 0)}, …, q_{idx(g, s_g − 1)}) ∈ {0, 1}^{s_g}`,

    ⊕_{g = 0}^{G − 1} T_g[chunk_g] = ⊕_{t = 0}^{L − 1} q_t·Z_t.

*Proof.* Expanding the left-hand side over F₂:
`⊕_{g=0}^{G−1} T_g[chunk_g] = ⊕_{g=0}^{G−1} (Z_{idx((g+1) mod G, 0)} ⊕ Z_{idx(g, 0)}) ⊕ ⊕_{g=0}^{G−1} (q_{idx(g, 0)}·Z_{idx(g, 0)} ⊕ ⊕_{j=1}^{s_g − 1} q_{idx(g, j)}·Z_{idx(g, j)})`.
The first sum telescopes around the cycle `0 → 1 → … → G − 1 → 0`, where every `Z_{idx(g, 0)}` appears twice and
cancels over F₂! The remaining sum is identically `⊕_{t = 0}^{L − 1} q_t·Z_t`. ∎

Therefore, on every sub-cube `(b_1, b_2, b_3)`, XORing the `G` entries read from Table 1 (indexed by the `G` chunks of
`q_{j, b_3}`) yields `A[u, v] = ⊕_t X_{u, v, t} q_{j, b_3, t}` identically, and XORing the `G` entries read from
Table 2 (indexed by the `G` chunks of `q_{j, b_1}`) yields `B_mat[v, t] = ⊕_u X_{u, v, t} q_{j, b_1, u}` identically.
Contracting `A` with `q_{j, b_2}` and `q_{j, b_1}`, contracting `B_mat` with `q_{j, b_2}`, and XORing over all
`C(B − 1, 2)` sub-cubes containing block `b` produces the exact partial derivatives `A_j[b, t] = ∂_{b, t} f(q_j)`.

**Lemma 2 (Partial-derivative cancellation).** For any target 3-subset `S = {p_1, p_2, p_3} ⊆ [B] × [L]` spanning
three distinct blocks and any `z ∈ {0, 1}^m`, every degree-3 monomial `g(y) = y_{u_1} y_{u_2} y_{u_3}` on `T`
satisfies `⊕_{p ∈ S} (∂_p g(z) ⊕ ∂_p g(z ⊕ 1_S)) = [T = S]`: zero for `|S ∩ T| = 0`; cancels pointwise for
`|S ∩ T| = 1`; equals `z_w ⊕ z_w = 0` for `|S ∩ T| = 2`; and equals `(1 ⊕ z_{p_2} ⊕ z_{p_3}) ⊕ (1 ⊕ z_{p_1} ⊕ z_{p_3})
⊕ (1 ⊕ z_{p_1} ⊕ z_{p_2}) = 1` for `T = S`. By F₂ linearity, reconstruction outputs `X_S = x_i` with `ε_c = 0`. ∎

## 3. Privacy

`q_1 = z` is uniform on `{0, 1}^m`, and for every fixed `v`, `q_2 = z ⊕ v` is uniform on `{0, 1}^m`. Servers use no
coins and compute deterministic answers from `(DS_j, q_j)`. Privacy is perfect (`ε_p = 0`).

## 4. Circuits, exact gate counts, and absence of §5 padding

### 4.1 Preprocessing: `G_P,j = 2·C(B, 3)·L^2·(B_tot − G)`

Each of the `2·C(B, 3)` tables has `L^2` independent bit-slices. On one bit-slice of `L` inputs partitioned into `G`
groups `grp_0, …, grp_{G − 1}` of sizes `s_g ≥ 2` (`G ≥ 3`), build each group `g`'s table `T_g[0 .. 2^{s_g} − 1]` as:
- `T_g[1] = grp_{(g + 1) mod G}[0]` (`0` gates, pure input wire: `m_0 = 1, m_1 = … = m_{s_g − 1} = 0`),
- `T_g[0] = grp_{(g + 1) mod G}[0] ⊕ grp_g[0]` (`1` XOR gate),
- For `mask = 2, …, 2^{s_g} − 1`: let `j ≥ 1` be the index of the highest set bit of `mask` above bit `0` and
  `prev = mask ⊕ 2^j`; compute `T_g[mask] = T_g[prev] ⊕ grp_g[j]` (`1` XOR gate).

**Exactness and zero gate merging.** Each group `g` emits `2^{s_g} − 1` XOR gates, totaling
`Σ_{g=0}^{G − 1} (2^{s_g} − 1) = B_tot − G` gates per bit-slice. Every gate computes a distinct linear combination of
the `L` inputs:
- For `mask = 0`, `T_g[0] = grp_{(g + 1) mod G}[0] ⊕ grp_g[0]` has support `{idx(g, 0), idx((g + 1) mod G, 0)}`, an
  edge of the undirected cycle `C_G`. Because `G ≥ 3`, all `G` edges of `C_G` are pairwise distinct!
- For `mask ≥ 2`, `T_g[mask]` contains at least one variable `grp_g[j]` (`j ≥ 1`) that appears in NO other group `g' ≠ g`,
  and distinct masks in group `g` have distinct supports inside `I_g`.
Hence no two gates compute the same function or merge, every gate directly outputs a distinct stored bit, and every
stored block is read with probability `2^{−s_g} > 0` on every query. Across `2·C(B, 3)·L^2` independent bit-slices,
`G_P,j = 2·C(B, 3)·L^2·(B_tot − G)` exactly. Exhaustive ODC scans (`checkers/odc_scan.py`) confirmed `0`
ODC-removable gates and `0` absorbable NOTs on `build_t4r_preprocess_1bit(L_s, G_s)` for `(6, 3)`, `(7, 3)`, `(8, 3)`,
and `(8, 4)`.

### 4.2 Query: `G_Q = U_3(B) + 3k + (4B − 12)k + B·(L + 2·L_1 + 2·L_2 − 6) + m`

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

2. **Stage 2 — Local offset selection and 2D-factored per-block enabled decoders (`3k + (4B − 12)k + B·(L + 2·L_1 + 2·L_2 − 6)` gates).**
   Precompute `d_{12} = x_1 ⊕ x_2`, `d_{13} = x_1 ⊕ x_3`, `d_{23} = x_2 ⊕ x_3` (`3k` gates). Set `en_t = u[t]` (`0`
   gates), `y_0 = x_1`, `y_{B − 1} = x_3` (`0` gates), `y_1 = x_1 ⊕ (h_2[1] ∧ d_{12})` (`2k` gates),
   `y_{B − 2} = x_2 ⊕ (h_3[B − 2] ∧ d_{23})` (`2k` gates), and `y_t = (x_1 ⊕ (h_2[t] ∧ d_{12})) ⊕ (h_3[t] ∧ d_{13})`
   for `2 ≤ t ≤ B − 3` (`(4B − 16)k` gates). For each block `t ∈ [B]`, split `y_t` into `k_1 = ⌊k / 2⌋ ≥ 4` low bits
   and `k_2 = k − k_1 ≥ 4` high bits (`L_1 = 2^{k_1}`, `L_2 = 2^{k_2}`, `L_1·L_2 = L`):
   - Decode `y_t[0..k_1 − 1]` via a full binary decoder `lo[0..L_1 − 1]`: `2·L_1 − 4` gates (level 2 forms all 4
     minterms of `y_t[0], y_t[1]` in 4 gates; levels `2..k_1 − 1` double the minterms via `w ∧ ¬b` and `w ∧ b`).
   - Decode `y_t[k_1..k − 1]` via an enabled binary decoder rooted at `en_t`, yielding `hi[0..L_2 − 1]`: `2·L_2 − 2` gates.
   - Form the outer product `v[t·L + b·L_1 + a] = hi[b] ∧ lo[a]` (forcing positive outputs): `L_1·L_2 = L` AND gates.
   Total per block: `L + 2·L_1 + 2·L_2 − 6` gates (saving `(L − 2·L_1 − 2·L_2 + 4)` gates per block over a flat
   `2L − 2` enabled decoder!). Across all `B` blocks: `B·(L + 2·L_1 + 2·L_2 − 6)` gates.
3. **Stage 3 — Query masking (`m` gates).** `q_{2, p} = z_p ⊕ v_p` (`m` XOR gates).

`costs.small_case_test()` verifies `branch_coverage_report()` (`0` of 15 branches missed across all 5 listed `PARAMS`
by `SMALL_B = [8, 9, 10, 15]`), mechanically verifies `(I1)–(I3)` and exact `(u, h_2, h_3)` for all ranks on `SMALL_B`,
verifies exact `G_Q`, `G_P`, and `G_R` gate counts (including `build_bs_query(B, k)` at `(8, 3), (8, 4), (9, 3), (10, 3)`),
and runs end-to-end Telescoping 4R Block-Simplex PIR simulation at `(B = 8, k = 3, G = 3)`. Exhaustive ODC scans
(`checkers/odc_scan.py`, `full=False`) confirmed `0` ODC-removable gates and `0` absorbable NOTs on the full
2D-factored `build_bs_query(8, 3)` circuit across all `28,672` valid index vectors (`346` gates).

### 4.3 Answer: `R_j = B_j = 2·C(B, 3)·G·(L^2 / w)`, `G_A,j = C(B, 3)·(2(G − 1)L^2 + 6L^2 − 3L) + m·(C(B − 1, 2) − 1)`

For each of the `C(B, 3)` sub-cubes `(b_1, b_2, b_3)`:
- **Table 1 & Table 2 reads (`0` address gates):** Read `G` entries of `L^2 / w` blocks from Table 1 (addressed directly
  by the `G` chunks of `q_{j, b_3}` plus constant base) and `G` entries of `L^2 / w` blocks from Table 2 (addressed
  directly by the `G` chunks of `q_{j, b_1}` plus constant base). All `2·C(B, 3)·G·(L^2 / w)` reads target distinct
  table/group/block regions (`B_j = R_j`), and every bit read is XORed into `A` or `B_mat` (`U_j = 2·C(B, 3)·G·L^2`).
- **Telescoping XOR accumulation (`2·(G − 1)·L^2` XOR gates per sub-cube):** Bitwise XOR the `G` read `L^2`-bit entries
  to form `A[u, v]` (`(G − 1)·L^2` XORs) and `B_mat[v, t]` (`(G − 1)·L^2` XORs).
- **Remaining 2D contractions (`6L^2 − 3L` gates per sub-cube):** Compute `P_1[u] = ⊕_v (A[u, v] ∧ q_{j, b_2, v})`,
  `P_2[v] = ⊕_u (A[u, v] ∧ q_{j, b_1, u})`, and `P_3[t] = ⊕_v (B_mat[v, t] ∧ q_{j, b_2, v})`: `3·L·(2L − 1) = 6L^2 − 3L`
  gates.
- **Cross-sub-cube accumulation (`m·(C(B − 1, 2) − 1)` XOR gates):** Each output `(b, t)` XORs its `C(B − 1, 2)`
  sub-cube contributions.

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

## 5. Cost theorem and headline scores at `n = 10^{15}`

Collecting §4 establishes §0. At `n = 10^{15}`, padding `bs_t4r_B356_k9_G41` (`B = 356, k = 9, G = 41, L = 512,
m = 182,272, n0 = 1,000,783,751,413,760 ≥ 10^{15}`) achieves exact scored costs:

- `W = 328,382,168,250,368` (`3.284 × 10^{14}`, `15.26×` lower than raw Block-Simplex and `12.5%` lower than 3D-Cube T4R!)
- `S = 976,764,941,379,829,760` (`976.76 n ≤ 1000 n`)
- `C = 364,544` (`44.4%` lower than 3D-Cube T4R!)
- `L = 981,110` (`40.2%` lower than 3D-Cube T4R; `< 10^6` gates!)
- `P = 1,953,369,600,986,972,160` (`1,953.37 n`)
- **`W·C = 1.197 × 10^{20}`** (`2.05×` lower than 3D-Cube T4R `2.460 × 10^{20}`; `464×` lower than starter!)
- **`W·L = 3.222 × 10^{20}`** (`1.91×` lower than 3D-Cube T4R `6.159 × 10^{20}`; `690×` lower than starter!)
- **`C·L = 3.577 × 10^{11}`** (`3.01×` lower than 3D Cube!)

## 6. Native points

`costs.py` declares 5 native points at `n = 10^{15}`: `(356, 9, 41)` (headline), `(356, 9, 43)` (strictly dominates
3D-Cube T4R on all 5 axes with `S = 656.5n`), `(179, 10, 82)`, `(90, 11, 164)` (`L = 946,624`, `W·L = 3.079 × 10^{20}`),
and `(46, 12, 330)`. No direct sums are nominated.

## 7. Relation to published work

- **Source.** Builds on Woodruff–Yekhanin (2005) degree-3 partial-derivative PIR, Arlazarov–Dinic–Kronrod–Faradzev
  (1970) Method of Four Russians, and our Block-Simplex (`block-simplex3-pow2`) and Cyclic Telescoping Four-Russians
  (`cube3d-telescoping-4r`, submission `0b0c9737`) constructions.
- **What is new here.** Applying balanced-group cyclic telescoping Four-Russians lookup tables (packing `L^2 / w = 2^{2k − 15}`
  exact 4 KiB blocks per entry with zero constant-zero blocks, zero address gates, zero masking gates, and exact
  merge-free `(B_tot − G)`-gate preprocessing for `G ≥ 3`) to the `L × L × L` sub-cubes of Block-Simplex degree-3 PIR,
  cutting `W` by `15.26×` while preserving `C = 364,544` and `L = 1,130,630` — setting dramatic new records on both
  `W·C` (`1.197 × 10^{20}`) and `W·L` (`3.713 × 10^{20}`).


### Nominated Headline Operating Point (`submission.json`)

This submission nominates `bs_t4r_B90_k11_G164` (`conversion = pad`) at `n = 10^{15}` with exact scores `W = 325,212,910,202,880`, `S = 984,926,023,487,324,160`, `C = 368,640`, `L = 946,624`, `P = 1,969,690,426,013,122,560` (identical to `costs.py` and verified by `checkers/depir_point.py`).
