# Telescoping Four-Russians 3D power-of-two cube two-server PIR over F₂

> Written against `rules.md` revision 6.4, sections 2 to 8. Building on the 3D power-of-two cube trilinear PIR
> protocol (`O(n^{1/3})` communication and client work), both servers precompute two aligned 4 KiB-packed
> **telescoping Four-Russians** group-XOR tables along axes 2 and 3. By XORing every group `g`'s table with the
> cyclic neighbor block `X_{(g+1) mod G', 0}` and flipping bit 0, every one of the `2^{s_g}` entries is a distinct
> non-zero linear combination of database bits (zero padding), Gray-code preprocessing uses exactly one XOR gate
> per non-identity stored bit, every read offset is directly the `s_g` query bits (zero address gates and zero
> non-zero masking gates — saving 33.3% of server work over naive Four-Russians), and the cyclic shift cancels
> identically when the `G'` group blocks are XORed.

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). For integers `k ≥ 1`, `T_full(k)` is defined recursively by
`T_full(1) = 1` and `T_full(k) = (0 if k_1 = 1 else T_full(k_1)) + (0 if k_2 = 1 else T_full(k_2)) + 2^k` for
`k_1 = ⌊k / 2⌋`, `k_2 = ⌈k / 2⌉`. For an axis length `L` and group size `b ≥ 2`, write `L = G·b + r` with
`0 ≤ r < b`, `G' = ⌈L / b⌉`, and `B(L, b) = G·2^b + 1[r > 0]·2^r`. All arithmetic on bits is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `k1 ≥ 15`, `k2 ≥ 3`, `k3 ≥ 3`, and `b ≥ 2` be integers. Put `L_1 = 2^{k1}`, `L_2 = 2^{k2}`,
`L_3 = 2^{k3}`, `A = L_1 / w = 2^{k1 − 15} ≥ 1`, `n0 = L_1·L_2·L_3`, and `M = L_1 + L_2 + L_3`. Let
`G'_2 = ⌈L_2 / b⌉`, `B_2 = B(L_2, b)`, `G'_3 = ⌈L_3 / b⌉`, `B_3 = B(L_3, b)`, and suppose `G'_2 ≥ 3` and
`G'_3 ≥ 3`. There is a two-server PIR scheme for databases of `n0` bits, with perfect correctness and perfect
one-server privacy, whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `L_1·(L_2·B_3 + L_3·B_2)` |
| `R_j` (read nodes) | `A·(L_2·G'_3 + L_3·G'_2)` |
| `B_j` (distinct blocks read) | `A·(L_2·G'_3 + L_3·G'_2)` |
| `U_j` (distinct stored bits used) | `L_1·(L_2·G'_3 + L_3·G'_2)` |
| `G_A,j` (answer gates) | `L_1·L_2·(G'_3 + 3) + L_1·L_3·(G'_2 + 1) − M` |
| `G_P,j` (preprocessing gates) | `L_1·(L_2·(B_3 − G'_3) + L_3·(B_2 − G'_2))` |
| `C_q,j`, `C_a,j` (message lengths) | `M`, `M` |

and, for the client,

    G_Q = T_full(k1) + T_full(k2) + T_full(k3) + M,
    G_R = 3·M − 1.

Hence the scored costs are

    W = w·R_j + G_A,j,   S = S_j,   C = 2·M,   L = G_Q + G_R,   P = S_j + G_P,j,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Database view and 4 KiB slice packing.** Index `i ∈ [n0]` splits by wiring into `a = i[0..k1 − 1] ∈ [L_1]`,
`b_idx = i[k1..k1 + k2 − 1] ∈ [L_2]`, and `c_idx = i[k1 + k2..k1 + k2 + k3 − 1] ∈ [L_3]`, with
`x_{a, b_idx, c_idx} = x_i`. Because `L_1 = A·w` (`k1 ≥ 15`), partition `[L_1]` into `A` aligned slices of `w = 32768`
values of `a`: for each `α ∈ [A]`, `b_idx ∈ [L_2]`, `c_idx ∈ [L_3]`, let `X(α, b_idx, c_idx) ∈ {0, 1}^w` denote the
4 KiB vector `(x_{α·w + t, b_idx, c_idx})_{t=0..w−1}`.

**Telescoping group-XOR tables and layout of `DS_1`, `DS_2` (both identical).** Partition `[L_3]` consecutively into
`G'_3` groups `g = 0, …, G'_3 − 1` of sizes `s_g = b` for `g < ⌊L_3 / b⌋` and (if `L_3 mod b > 0`) tail size
`s_{G'_3 − 1} = L_3 mod b`; write `c_g` for the first index of group `g`. Partition `[L_2]` identically into `G'_2`
groups with first indices `b_g`. Both servers store two contiguous tables of aligned 4 KiB blocks:

- **Table 1 (`A·L_2·B_3` blocks, `L_1·L_2·B_3` bits):** For each `(α, b_idx) ∈ [A] × [L_2]` and each axis-3 group
  `g ∈ [G'_3]` of size `s_g`, store `2^{s_g}` consecutive aligned 4 KiB blocks indexed by `m ∈ {0, 1}^{s_g}`:

      T1(α, b_idx, g)[m] = X(α, b_idx, c_{(g+1) mod G'_3})
                           ⊕ (1 ⊕ m_0)·X(α, b_idx, c_g)
                           ⊕ ⊕_{t=1}^{s_g − 1} m_t·X(α, b_idx, c_g + t).

- **Table 2 (`A·L_3·B_2` blocks, `L_1·L_3·B_2` bits):** Immediately following Table 1, for each
  `(α, c_idx) ∈ [A] × [L_3]` and each axis-2 group `g ∈ [G'_2]` of size `s_g`, store `2^{s_g}` consecutive aligned
  4 KiB blocks indexed by `m ∈ {0, 1}^{s_g}`:

      T2(α, c_idx, g)[m] = X(α, b_{(g+1) mod G'_2}, c_idx)
                           ⊕ (1 ⊕ m_0)·X(α, b_g, c_idx)
                           ⊕ ⊕_{t=1}^{s_g − 1} m_t·X(α, b_g + t, c_idx).

Total storage: `S_j = w·A·(L_2·B_3 + L_3·B_2) = L_1·(L_2·B_3 + L_3·B_2)` bits.

**Query.** Identical to 3D cube PIR: decode `a, b_idx, c_idx` to one-hot vectors `st = (e_a, e_b, e_c) ∈ {0, 1}^M`
via three balanced tensor 1-hot decoders `build_full_decoder`, draw `M` fair coins `q_1 = (u, v, w_q) ∈ {0, 1}^M`,
send `q_1` to server 1 and `q_2 = q_1 ⊕ st` to server 2, and keep client state `st`.

**Answer.** Server `j` receives `q_j = (u, v, w_q) ∈ {0, 1}^M`:
- **Pass 1:** For each `(α, b_idx, g) ∈ [A] × [L_2] × [G'_3]`, read the single 4 KiB block `T1(α, b_idx, g)[w_q^{(g)}]`
  using the `s_g` query wires `w_q^{(g)} = (w_q[c_g], …, w_q[c_g + s_g − 1])` directly as the unsigned offset plus
  the hard-wired constant base of group `(α, b_idx, g)`. Bitwise XOR the `G'_3` retrieved blocks to obtain the `w`
  bits `Y(α·w + t, b_idx)` (`t ∈ [w]`). Then compute `U_a = ⊕_{b_idx} (Y(a, b_idx) ∧ v_{b_idx})` for all `a ∈ [L_1]`
  and `V_{b_idx} = ⊕_a (Y(a, b_idx) ∧ u_a)` for all `b_idx ∈ [L_2]`.
- **Pass 2:** For each `(α, c_idx, g) ∈ [A] × [L_3] × [G'_2]`, read `T2(α, c_idx, g)[v^{(g)}]` using `v^{(g)}`
  directly as offset plus hard-wired constant base. Bitwise XOR the `G'_2` retrieved blocks to obtain
  `Z(α·w + t, c_idx)`, and compute `W_{c_idx} = ⊕_a (Z(a, c_idx) ∧ u_a)` for all `c_idx ∈ [L_3]`.
- Return `a_j = (U, V, W) ∈ {0, 1}^M`.

**Reconstruction.** Output `⊕_{t=0}^{M−1} st_t ∧ (a_{1,t} ⊕ a_{2,t})`.

## 2. Correctness

**Lemma 1 (Telescoping identity).** For any `(α, b_idx)` and any `w_q ∈ {0, 1}^{L_3}`,

    ⊕_{g=0}^{G'_3 − 1} T1(α, b_idx, g)[w_q^{(g)}] = ⊕_{c=0}^{L_3 − 1} w_q[c]·X(α, b_idx, c).

*Proof.* Expanding the definition of `T1` and grouping the `m_0 = 0` offset terms gives

    ⊕_{g=0}^{G'_3 − 1} (X(α, b_idx, c_{(g+1) mod G'_3}) ⊕ X(α, b_idx, c_g))
    ⊕ ⊕_{g=0}^{G'_3 − 1} ⊕_{t=0}^{s_g − 1} w_q[c_g + t]·X(α, b_idx, c_g + t).

In the first sum, each `X(α, b_idx, c_g)` appears twice (once as `g` and once as `(g − 1) mod G'_3`), so the cyclic
sum vanishes identically over F₂, leaving `Y(α·w + t, b_idx) = ⊕_{c} x_{α·w+t, b_idx, c}·w_q[c]`. ∎

By symmetry, Pass 2 computes `Z(a, c_idx) = ⊕_{b} x_{a, b, c_idx}·v_b`. Hence server `j` returns the exact `M`
first partial derivatives `(U, V, W)` of the trilinear polynomial `F(u, v, w_q) = ⊕_{a,b,c} x_{a,b,c} u_a v_b w_{q,c}`
at `q_j`. As in the 3D finite-difference identity over F₂ (`4·F(q_j) = 0`), the client reconstructs
`⊕_t st_t ∧ (a_{1,t} ⊕ a_{2,t}) = x_{a*, b*, c*} = x_i` on every database, index, and coin string: `ε_c = 0` (perfect).

## 3. Privacy

`DS_j` depends only on `x`, and `Answer_j` is deterministic with no server coins. Both `q_1` and `q_2 = q_1 ⊕ st`
are exactly uniform on `{0, 1}^M` for every index `i`: `ε_p = 0` (perfect).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = L_1·(L_2·(B_3 − G'_3) + L_3·(B_2 − G'_2))`, `S_j = L_1·(L_2·B_3 + L_3·B_2)`

For each `(α, b_idx, g)` of Table 1 (group size `s_g`), traverse all `2^{s_g}` indices `m ∈ {0, 1}^{s_g}` in the
shifted binary reflected Gray code `m(k) = (k ⊕ (k >> 1)) ⊕ 1` (`k = 0, …, 2^{s_g} − 1`):
- At `k = 0`, `m(0) = (1, 0, …, 0)`, so `T1(α, b_idx, g)[m(0)] = X(α, b_idx, c_{(g+1) mod G'_3})` is pure wiring (`0` gates).
- For each step `k = 1, …, 2^{s_g} − 1`, `m(k)` differs from `m(k − 1)` in a single bit position `t_k ∈ [s_g]`, so
  `T1[m(k)] = T1[m(k − 1)] ⊕ X(α, b_idx, c_g + t_k)`: exactly `1` XOR gate per bit (`w` gates per block).

**Exactness and absence of gate merging (why `G'_2, G'_3 ≥ 3`).** Every entry `T1(α, b_idx, g)[m]` is the XOR of
`X(α, b_idx, c_{(g+1) mod G'_3})` plus a distinct subset of `{X(α, b_idx, c_g + t) : t ∈ [s_g]}`. Because
`c_{(g+1) mod G'_3}` lies outside group `g`, no entry is ever constant zero. Because `G'_3 ≥ 3`, the directed
neighbor pairs `(g, (g + 1) mod G'_3)` have pairwise distinct unordered endpoints `{c_g, c_{(g+1) mod G'_3}}`, so
no two groups share any two-input XOR gate (whereas `G' = 2` would share `X_{0,0} ⊕ X_{1,0}` between groups `0`
and `1`). Table 1 XORs bits sharing `b_idx` (differing in `c`), whereas Table 2 XORs bits sharing `c_idx`
(differing in `b`), so Table 1 and Table 2 share zero gates. Summing `2^{s_g} − 1` XOR gates per bit across all
groups gives `B_3 − G'_3` per `(a, b_idx)` in Table 1 and `B_2 − G'_2` per `(a, c_idx)` in Table 2, totaling
`G_P,j = L_1·(L_2·(B_3 − G'_3) + L_3·(B_2 − G'_2))`. Every stored block is read when `w_q^{(g)} = m` (or
`v^{(g)} = m`) and feeds `Answer_j`, so no stored bit is padding.

### 4.2 Answer: `G_A,j = L_1·L_2·(G'_3 + 3) + L_1·L_3·(G'_2 + 1) − M`, `R_j = B_j = A·(L_2·G'_3 + L_3·G'_2)`

- **Reads:** Pass 1 has `A·L_2·G'_3` read nodes and Pass 2 has `A·L_3·G'_2` read nodes, each with offset wired
  directly from `s_g` query bits (`0` address gates) and hard-wired constant base in a disjoint block range of `DS_j`.
  Thus `R_j = B_j = A·(L_2·G'_3 + L_3·G'_2)` (no static duplicate reads) and `U_j = w·R_j = L_1·(L_2·G'_3 + L_3·G'_2)`.
- **Gates:**
  1. Pass 1 group accumulation: for each `(a, b_idx)`, XOR the `G'_3` retrieved bits: `L_1·L_2·(G'_3 − 1)` XOR gates.
  2. Computing `U_a`: `L_1·(2·L_2 − 1) = 2·L_1·L_2 − L_1` gates.
  3. Computing `V_{b_idx}`: `L_2·(2·L_1 − 1) = 2·L_1·L_2 − L_2` gates.
  4. Pass 2 group accumulation: for each `(a, c_idx)`, XOR the `G'_2` retrieved bits: `L_1·L_3·(G'_2 − 1)` XOR gates.
  5. Computing `W_{c_idx}`: `L_3·(2·L_1 − 1) = 2·L_1·L_3 − L_3` gates.
  Summing terms 1–5 gives `G_A,j = L_1·L_2·(G'_3 + 3) + L_1·L_3·(G'_2 + 1) − M` gates, all distinct and non-constant.

### 4.3 Query and 4.4 Reconstruction: `G_Q = T_full(k1) + T_full(k2) + T_full(k3) + M`, `G_R = 3·M − 1`

Identical to 3D power-of-two cube PIR: three ODC-irredundant balanced tensor 1-hot decoders `build_full_decoder`
plus `M` XORs for `q_2`, and XOR-first inner-product reconstruction `⊕_t st_t ∧ (a_{1,t} ⊕ a_{2,t})` in `3·M − 1` gates.

**Small-case verification.** `costs.small_case_test()` explicitly constructs the Gray-code `Preprocess`,
`Answer`, `Query`, and `Reconstruct` circuits on `(4×8×8, b=2)`, `(4×8×8, b=3)` (exercising tail group size `2`),
`(4×16×16, b=4)`, and `(4×16×16, b=5)` (tail group size `1`), confirming exact gate counts against all closed-form
expressions and verifying full end-to-end PIR recovery.

## 5. The cost theorem and headline point at `n = 10^15`

Collecting §4 yields the theorem of §0. At `n = 10^15`, taking `(k1, k2, k3, b) = (16, 17, 17, 12)`
(`L_1 = 65,536`, `A = 2`, `L_2 = L_3 = 131,072 = 10,922·12 + 8`, `G'_2 = G'_3 = 10,923`,
`B_2 = B_3 = 10,922·4096 + 256 = 44,736,768`, `n0 = 2^{50} = 1,125,899,906,842,624 ≥ 10^{15}`, `M = 327,680`,
padded to `10^{15}`):
- `R_j = B_j = 2·(2·131,072·10,923) = 5,726,797,824` (`w·R_j = 187,655,711,096,832`)
- `G_A,j = 65,536·131,072·(10,926 + 10,924) − 327,680 = 187,690,070,507,520`
- `W = 375,345,781,604,352` (`3.753 × 10^{14}`)
- `S = 65,536·(2·131,072·44,736,768) = 768,571,821,954,957,312` (`768.57 n ≤ 1000 n`)
- `C = 2·327,680 = 655,360` bits
- `L = 657,744 + 983,039 = 1,640,783` gates
- `P = S + G_P,j = 768,571,821,954,957,312 + 768,384,166,243,860,480 = 1,536,955,988,198,817,792`

Joint products: `W·C = 2.460 × 10^{20}` (`226×` lower than starter, `15×` lower than unpreprocessed 3D cube),
`W·L = 6.159 × 10^{20}` (`360×` lower than starter, `15×` lower than unpreprocessed 3D cube).

## 6. Native points

`costs.py` declares 8 native points across `k = 15..24` and `b ∈ {4, 8, 12}`, with headline `c_16_17_17_b12` at
`n = 10^15`. No direct sums are nominated.

## 7. Relation to published work

- **Source.** Combines 3D cube two-server `O(n^{1/3})` PIR (CGKS 1995 / BIK 2002 / WY 2005) with Method of Four
  Russians / group-XOR preprocessing (Arlazarov et al. 1970; Beimel–Ishai–Malkin CRYPTO 2000).
- **What is new here.** The cyclic telescoping Four-Russians table `T_g[m] = X_{(g+1) mod G', 0} ⊕ (1 ⊕ m_0) X_{g,0} ⊕ …`
  packed into 4 KiB axis-1 slices, which eliminates all zero blocks (zero §5 padding), all read-address arithmetic
  gates, and all server-side non-zero masking gates (cutting server work per block read from `3w` to `2w`, a `33.3%`
  reduction over naive Four-Russians), together with exact `1`-gate-per-entry Gray-code preprocessing proved
  merge-free for `G' ≥ 3`.
