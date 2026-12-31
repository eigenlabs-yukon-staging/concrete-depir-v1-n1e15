# Antipodal Even-Odd Hadamard Two-Server PIR over One's-Complement Rings (`aeh4-1c-4KiB`)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every power-of-two lane width `B ≥ 4` dividing the
> 4 KiB block size `w = 32768` (`m_w = w / B = 2^d ≥ 1` parallel lanes per block), we encode 4 database records of
> `m_w·(B − 1)` bits each into the one's-complement ring `Z_{2^B − 1}^{m_w}`, where `2` is invertible (`2^{−1} = 2^{B − 1}`
> is a zero-gate cyclic bit shift!) and antipodal folding `{s, −s}` on the 16 sign vectors `s ∈ {−1, +1}^4` halves
> both servers' storage to **4 blocks (`S = 4w ≈ 1.000n`)** with **1 block read per server (`R = 1`, `W ≈ 0.250n`)**
> and **zero online server gates (`G_A,j = 0`)**. Combined via a tiny direct sum (`0.098%` of `n`) with the
> `split_download` primitive (`S = 0.5n, W = 0.5n`) to fit strictly inside `S ≤ 1.000000n`, `ds_aeh4_B4096_sd_1n`
> achieves `W = 250,183,060,815,872` within `S ≤ 1.0n` at `n = 10^{15}` — **`33.29%` lower `W`, `33.28%` lower `C`,
> and `24.95%` lower `L`** than our validated `eoh_k3 + eoh_k1` record (`5e8a0ce`, `W = 375.01T`), and **`2.00×`
> lower `W`** than Split-Download!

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
   | `G_P,j` (preprocessing gates) | `m_w · (52 · B − 54)` |
   | `C_q,j`, `C_a,j` (message lengths) | `2`, `w` |

   and, for the client,

       G_Q = 2,
       G_R = 6 · w + 6 · B − 5.

2. **Split Half-Download (`split_download`):** There is a two-server PIR scheme for databases of `n_0 = 2 · w` bits,
   with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits have, for each
   server `j ∈ {1, 2}` (both identical):
   `S_j = w`, `R_j = B_j = 1`, `U_j = w`, `G_A,j = G_P,j = 0`, `C_q,j = 0`, `C_a,j = w`, and for the client
   `G_Q = 0`, `G_R = 6 · w − 3`.

Every gate count is an exact closed-form integer formula with zero procedure-defined counts and zero §5 padding.

## 1. The scheme

### 1.1 `aeh4_B{B}` (Antipodal Even-Odd Hadamard over `Z_{2^B − 1}`)

**Database layout and index decomposition (`0` gates).**
Partition the `n_0 = 4 · m_w · (B − 1)` database bits into `m_w` independent lanes `ℓ ∈ [m_w]`, each holding four
`(B − 1)`-bit unsigned integers `x^{(ℓ)}_0, x^{(ℓ)}_1, x^{(ℓ)}_2, x^{(ℓ)}_3 ∈ {0, …, 2^{B − 1} − 1} ⊂ Z_M`
(`M = 2^B − 1`). Specifically, index `i ∈ [0, n_0)` decomposes by pure wiring (`0` gates, since `m_w = 2^d` is a
power of two) into:
- `r' = (r'_1, r'_0) = (i_1, i_0) ∈ {0, 1, 2, 3}`, naming record `k = 3 − r' ∈ {0, 1, 2, 3}` (`r' = 11 ↦ x_0`,
  `10 ↦ x_1`, `01 ↦ x_2`, `00 ↦ x_3`),
- `ℓ = (i >> 2) mod m_w ∈ [m_w]` (`d = log_2 m_w` bits), naming the lane,
- `pos = i >> (2 + d) ∈ [0, B − 1)`, naming bit `pos` of `x^{(ℓ)}_{3 − r'}`.

**One's-complement representation of `Z_M`.**
Every `B`-bit string `u = (u_0, …, u_{B − 1}) ∈ {0, 1}^B` represents the residue `val(u) = (Σ_{j=0}^{B − 1} u_j 2^j) mod M`.
Every nonzero element of `Z_M` has a unique `B`-bit representation; `0 mod M` has two representations (`0^B` and `1^B`).
Bitwise complement satisfies `val(¬u) ≡ −val(u) (mod M)` (since `u + ¬u = 2^B − 1 = M ≡ 0`), and cyclic right shift
by one bit satisfies `val(rotR_1(u)) ≡ 2^{−1} · val(u) (mod M)` (since `2 · rotR_1(u) = u` if `u_0 = 0`, and
`2 · rotR_1(u) = (u − 1) + 2^B = u + M ≡ u` if `u_0 = 1`).

**Stored structures (`S_1 = S_2 = 4w`).**
Across the `16` sign vectors `s = (s_0, s_1, s_2, s_3) ∈ {−1, +1}^4`, even parity (`∏ s_k = +1`) and odd parity
(`∏ s_k = −1`) are both preserved under negation `s ↦ −s` (since `(−1)^4 = +1`). Fixing `s_0 = +1` picks one
canonical representative per antipodal pair `{s, −s}`:
- **Server 1** stores 4 blocks `A_{00}, A_{01}, A_{10}, A_{11} ∈ {0, 1}^w` (one 4 KiB block each), where lane `ℓ` of
  block `A_{u_1, u_0}` holds a `B`-bit one's-complement representation of:
  - `A_{00}^{(ℓ)} ≡ +x_0^{(ℓ)} + x_1^{(ℓ)} + x_2^{(ℓ)} + x_3^{(ℓ)} (mod M)`
  - `A_{01}^{(ℓ)} ≡ +x_0^{(ℓ)} + x_1^{(ℓ)} − x_2^{(ℓ)} − x_3^{(ℓ)} (mod M)`
  - `A_{10}^{(ℓ)} ≡ +x_0^{(ℓ)} − x_1^{(ℓ)} + x_2^{(ℓ)} − x_3^{(ℓ)} (mod M)`
  - `A_{11}^{(ℓ)} ≡ +x_0^{(ℓ)} − x_1^{(ℓ)} − x_2^{(ℓ)} + x_3^{(ℓ)} (mod M)`
  i.e., `A_{u_1, u_0}^{(ℓ)} ≡ x_0 + (−1)^{u_1} x_1 + (−1)^{u_0} x_2 + (−1)^{u_1 ⊕ u_0} x_3 (mod M)`.
- **Server 2** stores 4 blocks `B_{00}, B_{01}, B_{10}, B_{11} ∈ {0, 1}^w` (one 4 KiB block each), where lane `ℓ` of
  block `B_{v_1, v_0}` holds a `B`-bit one's-complement representation of:
  - `B_{00}^{(ℓ)} ≡ +x_0^{(ℓ)} + x_1^{(ℓ)} + x_2^{(ℓ)} − x_3^{(ℓ)} (mod M)`
  - `B_{01}^{(ℓ)} ≡ +x_0^{(ℓ)} + x_1^{(ℓ)} − x_2^{(ℓ)} + x_3^{(ℓ)} (mod M)`
  - `B_{10}^{(ℓ)} ≡ +x_0^{(ℓ)} − x_1^{(ℓ)} + x_2^{(ℓ)} + x_3^{(ℓ)} (mod M)`
  - `B_{11}^{(ℓ)} ≡ +x_0^{(ℓ)} − x_1^{(ℓ)} − x_2^{(ℓ)} − x_3^{(ℓ)} (mod M)`
  i.e., `B_{v_1, v_0}^{(ℓ)} ≡ x_0 + (−1)^{v_1} x_1 + (−1)^{v_0} x_2 − (−1)^{v_1 ⊕ v_0} x_3 (mod M)`.

**Query (`C_q,1 = C_q,2 = 2`, `G_Q = 2`).**
The client draws two independent uniform coins `u = (u_1, u_0) ∈ {0, 1}^2`, sets `v = u ⊕ r'`
(`v_0 = u_0 ⊕ r'_0`, `v_1 = u_1 ⊕ r'_1`), sends `q_1 = (u_0, u_1)` to server 1 and `q_2 = (v_0, v_1)` to server 2,
and keeps `(r', ℓ, pos, u)`.

**Answer (`R_j = B_j = 1`, `U_j = w`, `G_A,j = 0`, `C_a,j = w`).**
Server 1 reads block `A_{q_1}` directly (addressed by the 2 query bits `q_1` with zero address gates) and returns it.
Server 2 reads block `B_{q_2}` directly (addressed by `q_2` with zero address gates) and returns it.

**Reconstruction (`G_R = 6w + 6B − 5`).**
The client selects lane `ℓ` from `A_{u}` and `B_{v}` to obtain `B`-bit words `Aw, Bw`, forms the control bits
`add_flag = r'_1 ∧ r'_0`, `neg_flag = (u_1 ∧ ¬r'_0) ⊕ (u_0 ∧ ¬r'_1)`, `flip_B = neg_flag XNOR add_flag`, flips
`Ap = Aw ⊕ neg_flag^B` and `Bp = Bw ⊕ flip_B^B`, computes their `B`-bit sum `t` and carry-out `cy` (`Ap + Bp = t + 2^B cy`),
computes `S_0 = t_0 ⊕ cy` and `S_{1..B − 1} = t_{1..B − 1} + cy` (end-around carry starting at bit 1 with `d_1 = cy`),
selects `sel = S_{pos + 1}` via a `(B − 1)`-to-1 MUX tree on `pos`, and outputs `sel ∧ ¬S_0`.

### 1.2 `split_download` (`n_0 = 2w`)

Database `x ∈ {0, 1}^{2w}` splits into two `w`-bit blocks `X_0 = x[0..w − 1]` (stored on Server 1) and
`X_1 = x[w..2w − 1]` (stored on Server 2). Index `i ∈ [2w)` splits by pure wiring (`0` gates, since `w = 2^{15}`)
into `r = ⌊i / w⌋ ∈ {0, 1}` and `pos = i mod w ∈ [w]`.
Servers receive empty queries (`C_q,j = 0`, `G_Q = 0`), read their single stored block (`R_j = B_j = 1`, `U_j = w`,
`G_A,j = G_P,j = 0`), and return it (`C_a,j = w`). Reconstruction selects bit `pos` of `A_1` (`3(w − 1)` gates) and
bit `pos` of `A_2` (`3(w − 1)` gates), and outputs `MUX(r, b_1, b_2)` (`3` gates), totaling `6w − 3` gates.

## 2. Correctness (`ε_c = 0`)

For `split_download`, `MUX(r, X_0[pos], X_1[pos]) = X_r[pos]` identically.

For `aeh4_B{B}`, fix any database `x`, lane `ℓ`, target `r' = (r'_1, r'_0)`, bit position `pos ∈ [0, B − 1)`, and
coins `u = (u_1, u_0)`. Let `v = u ⊕ r'`, `A = val(Aw)`, and `B_v = val(Bw)` in `Z_M`. Checking all 4 values of `r'`:
- `r' = 11` (`k = 0`, `v = (¬u_1, ¬u_0)`, `add_flag = 1, neg_flag = 0, flip_B = 0`):
  `A + B_v ≡ (x_0 + (−1)^{u_1} x_1 + (−1)^{u_0} x_2 + (−1)^{u_1 ⊕ u_0} x_3) + (x_0 − (−1)^{u_1} x_1 − (−1)^{u_0} x_2 − (−1)^{u_1 ⊕ u_0} x_3) = 2 x_0 (mod M)`.
  Here `Ap = Aw`, `Bp = Bw`, so `val(Ap) + val(Bp) ≡ +2 x_0 (mod M)`.
- `r' = 10` (`k = 1`, `v = (¬u_1, u_0)`, `add_flag = 0, neg_flag = u_1, flip_B = ¬u_1`):
  `A − B_v ≡ 2(−1)^{u_1} x_1 (mod M)`, so `(−1)^{u_1}(A − B_v) = (−1)^{u_1} A + (−1)^{¬u_1} B_v ≡ 2 x_1 (mod M)`.
  Here `val(Ap) ≡ (−1)^{u_1} A` and `val(Bp) ≡ (−1)^{¬u_1} B_v`, so `val(Ap) + val(Bp) ≡ 2 x_1 (mod M)`.
- `r' = 01` (`k = 2`, `v = (u_1, ¬u_0)`, `add_flag = 0, neg_flag = u_0, flip_B = ¬u_0`):
  `A − B_v ≡ 2(−1)^{u_0} x_2 (mod M)`, so `val(Ap) + val(Bp) ≡ (−1)^{u_0} A + (−1)^{¬u_0} B_v ≡ 2 x_2 (mod M)`.
- `r' = 00` (`k = 3`, `v = (u_1, u_0)`, `add_flag = 0, neg_flag = u_1 ⊕ u_0, flip_B = ¬(u_1 ⊕ u_0)`):
  `A − B_v ≡ 2(−1)^{u_1 ⊕ u_0} x_3 (mod M)`, so `val(Ap) + val(Bp) ≡ (−1)^{u_1 ⊕ u_0} A + (−1)^{¬(u_1 ⊕ u_0)} B_v ≡ 2 x_3 (mod M)`.

Thus in all cases `Ap + Bp = t + 2^B cy` satisfies `t + cy ≡ 2 x_k (mod M)` with `0 ≤ 2 x_k ≤ 2^B − 2 < M` and
`0 ≤ Ap + Bp ≤ 2(2^B − 1) = 2^{B + 1} − 2`. Exhaustive case analysis on `x_k ∈ {0, …, 2^{B − 1} − 1}`:
1. **Case `x_k > 0` (`2 x_k ∈ {2, 4, …, 2^B − 2}`):**
   - If `cy = 0`: `Ap + Bp = 2 x_k` is even, so `t = 2 x_k`, `t_0 = 0`, `S_0 = 0 ⊕ 0 = 0`, `d_1 = cy = 0`,
     `S_{1..B−1} = t_{1..B−1} = x_k[0..B−2]`, and `sel ∧ ¬S_0 = x_k[pos]`.
   - If `cy = 1`: `2^B ≤ Ap + Bp ≤ 2^{B+1} − 2` and `Ap + Bp ≡ 2 x_k (mod 2^B − 1)` uniquely force
     `Ap + Bp = 2^B + (2 x_k − 1)`, so `t = 2 x_k − 1` is **odd** (`t_0 = 1`), `S_0 = 1 ⊕ 1 = 0`,
     `d_1 = cy = 1` equals the carry out of bit 0 (`t_0 ∧ cy = 1`), `S_{1..B−1} = t_{1..B−1} + 1 = (2 x_k)[1..B−1] = x_k[0..B−2]`
     (with zero carry out of bit `B − 1` since `2 x_k ≤ 2^B − 2`), and `sel ∧ ¬S_0 = x_k[pos]`.
2. **Case `x_k = 0` (`Ap + Bp ≡ 0 (mod 2^B − 1)`):**
   Then `Ap + Bp ∈ {0, 2^B − 1, 2^{B+1} − 2}`:
   - If `Ap + Bp = 0`: `cy = 0, t = 0^B, S_0 = 0, S_{1..B−1} = 0^{B−1}`, so `sel ∧ ¬S_0 = 0 = x_k[pos]`.
   - If `Ap + Bp = 2^B − 1`: `cy = 0, t = 1^B, t_0 = 1`, so `S_0 = 1 ⊕ 0 = 1` and `sel ∧ ¬S_0 = sel ∧ 0 = 0 = x_k[pos]`.
   - If `Ap + Bp = 2^{B+1} − 2`: `cy = 1, t = 2^B − 2, t_0 = 0`, so `S_0 = 0 ⊕ 1 = 1` and `sel ∧ ¬S_0 = sel ∧ 0 = 0 = x_k[pos]`.

In every case without exception, the output bit equals `x_k[pos]` with probability `1` (`ε_c = 0`). ∎

## 3. Privacy (`ε_p = 0`)

- For `split_download`, both queries are empty (`C_q,1 = C_q,2 = 0`), trivially independent of `i`.
- For `aeh4_B{B}`, `u ∈ {0, 1}^2` is drawn uniformly and independently of `i`. Hence `q_1 = u` is uniform on `{0, 1}^2`,
  and for every fixed `r' ∈ {0, 1}^2`, the map `u ↦ u ⊕ r'` is a bijection on `{0, 1}^2`, so `q_2 = u ⊕ r'` is also
  uniform on `{0, 1}^2`. Both servers' single-server views are identically distributed for every `i ∈ [n_0)` (`ε_p = 0`). ∎

## 4. Circuits and exact gate counts

All circuits are constructed using the standard 2-input gate basis (`Circuit.gate`: any 2-input Boolean function costs 1;
wires, fan-out, and constants are free).

### 4.1 Preprocessing: `G_P,1 = G_P,2 = m_w · (52 · B − 54)` (for `aeh4_B{B}`), `0` (for `split_download`)

For `aeh4_B{B}`, each of the `m_w` lanes is preprocessed independently by a two-stage 4-point Walsh-Hadamard
butterfly over `Z_M`:
- **Stage 1 (pairwise sums and differences on `(B − 1)`-bit unsigned inputs `x_0, x_1, x_2, x_3`):**
  - `p_{12} = x_0 + x_1` and `p_{34} = x_2 + x_3` (`add_unsigned`): since `0 ≤ x_a + x_b ≤ 2^B − 2 < M`, no end-around
    carry is needed. Bit 0 uses a half-adder (`2` gates); bits `1..B − 2` use `B − 2` five-gate full adders
    (`p = a ⊕ b`, `s = p ⊕ cy`, `cy' = (a ∧ b) ∨ (p ∧ cy)`); bit `B − 1` is `cy_{B − 1}` (`0` gates). Exact gates per
    adder: `5(B − 1) − 3 = 5B − 8`. Across both pairs: **`10B − 16` gates**.
  - `m_{12} = (x_0 − x_1) mod M` and `m_{34} = (x_2 − x_3) mod M` (`sub_unsigned_1c`): writing `−x_b ≡ 2^{B−1} + ¬(x_b[0..B−2])`,
    bits `0..B − 2` add `x_a + ¬x_b` (`t_0 = x_{a,0} XNOR x_{b,0}`, `cy_1 = x_{a,0} ∧ ¬x_{b,0}`, and `B − 2` five-gate
    full-subtractor cells using `XNOR` and `a ∧ ¬b`, totaling `5B − 8` gates). At bit `B − 1`, `0 + 1 + cy_{B − 1}`
    gives sum bit `¬cy_{B − 1}` and carry-out `c_out = cy_{B − 1}`. Adding `c_out = cy_{B − 1}` back into `t[0..B − 2]`
    cannot overflow bit `B − 2` (since `cy_{B − 1} = 1 ⇔ x_a > x_b`, in which case `t[0..B − 2] = x_a − x_b − 1 ≤ 2^{B − 1} − 2`),
    so the end-around carry chain stops at bit `B − 2` (`2(B − 1) − 1 = 2B − 3` gates: half-adder at bit 0, `B − 3`
    two-gate half-adders, and one final XOR at bit `B − 2`), and bit `B − 1` is tracked as the signed literal
    `(cy_{B − 1}, 1)` (`0` standalone NOT gate, absorbed into Stage 2!). Exact gates per subtractor:
    `(5B − 8) + (2B − 3) = 7B − 11`. Across both pairs: **`14B − 22` gates**.
- **Stage 2 (four `B`-bit one's-complement adders/subtractors `add_1c_lit`):**
  - Server 1 computes `A_{00} = p_{12} + p_{34}`, `A_{01} = p_{12} − p_{34}`, `A_{10} = m_{12} + m_{34}`, `A_{11} = m_{12} − m_{34}`.
  - Server 2 computes `B_{00} = p_{12} + m_{34}`, `B_{01} = p_{12} − m_{34}`, `B_{10} = m_{12} + p_{34}`, `B_{11} = m_{12} − p_{34}`.
  Each `add_1c_lit` absorbs input literal polarities directly into its 2-input truth tables (`lgate_pos`), runs a
  `B`-bit ripple adder (`5B − 3` gates) producing `(t[0..B − 1], c_out)`, and adds `c_out` back into `t[0..B − 1]`
  (`2B − 1` gates; since `u + v ≤ 2(2^B − 1) = 2^{B+1} − 2`, `c_out = 1` and `t = 1^B` cannot occur simultaneously, so
  no carry out of bit `B − 1` occurs). Exact gates per `add_1c_lit`: `7B − 4`. Since `a ⊕ b` and `a XNOR b` are
  distinct truth tables and each server's four pairs use distinct `(operand, sign)` combinations, zero gates merge
  between the four `add_1c_lit` calls. Across all 4 calls: **`28B − 16` gates**.

Total per lane (both servers identical): `(10B − 16) + (14B − 22) + (28B − 16) = 52B − 54` gates.
Across `m_w` disjoint lanes: **`G_P,1 = G_P,2 = m_w · (52B − 54)` gates**.

**Non-removability (§5 kind 3) of `Preprocess`:** Every gate in Stage 1 (`p_{12}, m_{12}, p_{34}, m_{34}`) and Stage 2
(`A_u` or `B_v`) is a standard ripple-adder / end-around-carry gate whose inputs take all four Boolean pairs `(0, 0),
(0, 1), (1, 0), (1, 1)` on valid database inputs `x ∈ {0, 1}^{4(B − 1)}` while remaining observable at the stored
outputs (indeed setting `x_2 = x_3 = 0` exposes `p_{12}` and `m_{12}` directly through `A_{00}` and `A_{10}`, and
setting `x_0 = x_1 = 0` exposes `p_{34}` and `m_{34}`; within each ripple adder, choosing bit `j` inputs while setting
lower bits to propagate or kill carry separates every XOR, XNOR, AND, `a ∧ ¬b`, and OR gate from all six replacements
`{0, 1, a, ¬a, b, ¬b}`). Moreover, `sub_unsigned_1c` emits zero standalone `NOT` gates (absorbing `¬cy_{B − 1}` into
Stage 2). Exhaustive `checkers/odc_scan.py` (`full=False`) over all `4,096` databases at `B = 4` confirmed **`0`
ODC-removable gates and `0` absorbable NOTs** on both Server 1 (`154` gates) and Server 2 (`154` gates).

### 4.2 Query: `G_Q = 2` (`aeh4_B{B}`), `0` (`split_download`)

`build_aeh4_query` computes `v_0 = u_0 ⊕ r'_0` and `v_1 = u_1 ⊕ r'_1` (`2` XOR gates). Both inputs vary independently
over `{0, 1}^2` across valid `(r', u)`, separating both XOR gates from `{0, 1, a, ¬a, b, ¬b}`.

### 4.3 Answer: `R_j = B_j = 1`, `U_j = w`, `G_A,j = 0`

Each server reads the single 4 KiB block addressed directly by its query (`q_j ∈ {0, 1}^2` for `aeh4_B{B}`, constant
block `0` for `split_download`) and returns all `w` bits verbatim (`0` answer gates; every stored bit of the read block
is transmitted and enters `Reconstruct`, so `U_j = w`).

### 4.4 Reconstruction: `G_R = 6w + 6B − 5` (`aeh4_B{B}`), `6w − 3` (`split_download`)

For `aeh4_B{B}`, `build_aeh4_reconstruct(m_w, B)` consists of five disjoint stages:
1. **Lane selection (`6(m_w − 1)B` gates):** For each bit `j ∈ [B]`, select `Aw[j]` from `{A[ℓB + j] : ℓ ∈ [m_w]}`
   via an `m_w`-to-1 MUX tree (`3(m_w − 1)` gates) and `Bw[j]` from `{B[ℓB + j] : ℓ ∈ [m_w]}` (`3(m_w − 1)` gates).
   Total: `6(m_w − 1)B = 6w − 6B` gates (`0` when `m_w = 1`).
2. **Control flags (`5` gates):** `add_flag = r'_1 ∧ r'_0` (`1`), `t_a = u_1 ∧ ¬r'_0` (`1`), `t_b = u_0 ∧ ¬r'_1` (`1`),
   `neg_flag = t_a ⊕ t_b` (`1`), `flip_B = neg_flag XNOR add_flag` (`1`).
3. **Conditional one's-complement negation (`2B` gates):** `Ap[j] = Aw[j] ⊕ neg_flag` (`B` XORs), `Bp[j] = Bw[j] ⊕ flip_B`
   (`B` XORs).
4. **One's-complement sum + cyclic shift (`7B − 5` gates):**
   - `B`-bit ripple adder `Ap + Bp → (t[0..B − 1], cy)`: `5B − 3` gates.
   - Zero-representation flag `S_0 = t_0 ⊕ cy`: `1` gate.
   - End-around carry on bits `1..B − 1` starting with `d_1 = cy`: `B − 2` two-gate half-adders (`s_j = t_j ⊕ d_j`,
     `d_{j+1} = t_j ∧ d_j` for `j = 1..B − 2`, `2B − 4` gates) and final XOR `S_{B − 1} = t_{B − 1} ⊕ d_{B − 1}` (`1`
     gate): total `2B − 3` gates.
   Subtotal: `(5B − 3) + 1 + (2B − 3) = 7B − 5` gates.
5. **Bit selection and de-canonicalization (`3(B − 2) + 1 = 3B − 5` gates):**
   - `(B − 1)`-to-1 MUX tree `mux_tree(S[1..B − 1], pos_bits)`: every merge of two subtrees uses 1 MUX (`3` gates),
     and every singleton subtree uses `0` gates, so a tree on `M = B − 1` leaves uses `3(M − 1) = 3(B − 2)` gates.
   - Final de-canonicalization `out = sel ∧ ¬S_0`: `1` gate.

Total: `(6w − 6B) + 5 + 2B + (7B − 5) + (3B − 5) = 6w + 6B − 5` gates.

**Jointly valid-execution non-removability (§5 kind 3) for every `m_w = 2^d ≥ 1, B ≥ 4`:**
Every gate in `build_aeh4_reconstruct(m_w, B)` is separated from all six replacements `{0, 1, a, ¬a, b, ¬b}` by explicit
jointly valid executions `(x, r', ℓ, pos, u)`:
- **Lane MUXes and bit MUXes:** Fixing `r' = 11, u = 00` (`A_{00} = x_0 + x_1 + x_2 + x_3`, `B_{11} = x_0 − x_1 − x_2 − x_3`)
  and setting `x_1 = x_2 = x_3 = 0` makes `Aw = Bw = x_0` independently in every lane `ℓ` and bit `pos` (with `S_0 = 0`
  whenever `x_0 > 0`), so every MUX selector and data input varies independently over `{0, 1}^3` while feeding the
  unique output bit.
- **Control flags (`add_flag, t_a, t_b, neg_flag, flip_B`):** Varying `(r', u) ∈ {0, 1}^4` with `x_k = 1` (`k = 3 − r'`)
  and all other `x_{k'} = 0` (so `x_k[0] = 1` at `pos = 0`) visits all 4 input pairs of each flag gate while flipping
  `neg_flag` or `flip_B` negates `Ap` or `Bp` mod `M`, changing `out` from `1` to `0` (or vice versa).
- **`Ap[j], Bp[j]` XORs, `B`-bit ripple adder, and end-around carry (`j = 1..B − 1`):** For any fixed `(r', u)`, choosing
  `x_0, x_1, x_2, x_3` freely makes `(val(Ap), val(Bp))` achieve EVERY pair `(a, b) ∈ Z_M^2` whose sum is `2 x_k` (for
  any target `x_k ∈ {0, …, 2^{B−1} − 1}` and arbitrary mask `a = val(Ap) ∈ Z_M`, set `x_0 = x_k`, and choose `x_1, x_2, x_3`
  so `x_1 + x_2 + x_3 ≡ a − x_k (mod M)` — always solvable since `0 ≤ x_1 + x_2 + x_3 ≤ 3(2^{B−1} − 1) > M`!). Thus
  `Ap` and `Bp = (2 x_k − Ap) mod M` achieve every pair of bit values at every bit position `j` (both with `cy = 0` and
  `cy = 1`), separating every `Ap[j], Bp[j]`, half-adder, full-adder, and end-around-carry gate from `{0, 1, a, ¬a, b, ¬b}`
  at `pos = j − 1` (or `pos = j` for carries).
- **`S_0 = t_0 ⊕ cy` and `out = sel ∧ ¬S_0`:** On valid executions, `(t_0, cy)` takes all three reachable pairs:
  `(0, 0)` (e.g., `x_k = 1, Ap = 1, Bp = 1 ⇒ t = 2, cy = 0, S_0 = 0, sel = 1, out = 1`),
  `(1, 1)` (e.g., `x_k = 1, Ap = M − 1, Bp = 2 ⇒ t = 1, cy = 1, S_0 = 0, sel = 1, out = 1`),
  `(1, 0)` (e.g., `x_k = 0, Ap = 1, Bp = M − 1 ⇒ t = 1^B, cy = 0, S_0 = 1, sel = 1, out = 0`), and
  `(0, 1)` (e.g., `x = (0, 0, 0, 0), r' = 11, u = 11 ⇒ Ap = Bp = 1^B ⇒ t = 2^B − 2, cy = 1, S_0 = 1, sel = 1, out = 0`).
  All 4 input combinations of `S_0 = t_0 ⊕ cy` occur at observable executions (`sel = 1`), and `(sel, S_0)` takes all
  four combinations `(0, 0), (1, 0), (0, 1), (1, 1)` at `out = sel ∧ ¬S_0`!
- Exhaustive `checkers/odc_scan.py` (`full=False`) confirmed **`0` ODC-removable gates and `0` absorbable NOTs** on
  the complete single-bit `build_aeh4_reconstruct(1, 4)` (`43` gates across all `196,608` valid executions) and
  `build_aeh4_reconstruct(2, 4)` (`67` gates across `24,000` valid executions).

## 5. Exact cost expressions and headline direct sum at `n = 10^{15}`

For `aeh4_B4096` (`B = 4096, m_w = 8, w = 32768`):
- `n_0 = 4 · 8 · 4095 = 131,040` bits
- `S_j = 4 · 32768 = 131,072` bits
- `R_j = B_j = 1`, `U_j = 32,768`, `G_A,j = 0`
- `G_P,j = 8 · (52 · 4096 − 54) = 1,703,504` gates
- `C_q,j = 2`, `C_a,j = 32,768`
- `G_Q = 2`, `G_R = 6 · 32768 + 6 · 4096 − 5 = 221,179` gates.

For `split_download` (`w = 32768`):
- `n_0 = 65,536` bits, `S_j = 32,768`, `R_j = B_j = 1`, `U_j = 32,768`, `G_A,j = G_P,j = 0`, `C_q,j = 0`, `C_a,j = 32,768`,
  `G_Q = 0`, `G_R = 196,605` gates.

**Headline direct sum `ds_aeh4_B4096_sd_1n` (`rules.md` §6.1):**
Take `a = 7,627,532,340` copies of `aeh4_B4096` and `b = 7,448,764` copies of `split_download` (`a + b = 7,634,981,104`
blocks read per server):
- Coverage: `a · 131,040 + b · 65,536 = 999,511,837,833,600 + 488,162,197,504 = 1,000,000,000,031,104 ≥ 10^{15}` bits.
- `S = a · 131,072 + b · 32,768 = 999,755,918,868,480 + 244,081,098,752 = 999,999,999,967,232 ≤ 10^{15}` (`0.999999999967 n`).
- `R = a + b = 7,634,981,104`, `G_A = 0` ⇒ **`W = 32,768 · (a + b) = 250,183,060,815,872`**.
- `C_q = C_q(X) + C_q(Y) = 2 + 0 = 2` (query shared across copies per `rules.md` §6.1), `C_a = 32,768 · (a + b) = 250,183,060,815,872` ⇒ **`C = 250,183,060,815,874`**.
- `G_Q = G_Q(X) + G_Q(Y) = 2`, and applying the exact `rules.md` §6.1 direct-sum conversion formula (verified by `checkers/depir_point.py`) gives **`L = 1,501,098,364,921,068`**.
- `G_P = a · 1,703,504 = 12,993,531,851,319,360` ⇒ **`P = S + G_P = 13,993,531,851,286,592`**.
