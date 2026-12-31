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

**Jointly valid-execution non-removability (§5 kind 3) for `aeh4_B4096` (`m_w = 8, B = 4096`) and every `(m_w = 2^d ≥ 1, B ≥ 4)`:**
Let `H = 2^{B−1}` and `M = 2^B − 1`. Every bit of `Aw` and `Bw` is individually observable at both polarities (`0 → 1` and `1 → 0`) on valid `Preprocess`-generated executions:
- *At `x = (0, 0, 0, 0), r' = 00, u = 00`* (`v = 00, neg_flag = 0, flip_B = 1`): `Preprocess(0, 0, 0, 0)` outputs `A_{00} = 0^B, B_{00} = 1^B`, so `Ap = Bw ⊕ 1^B = 0^B` and `S = 0`. Flipping any single bit `j ∈ [B]` of `Ap` or `Bp` from `0` to `1` yields `Ap + Bp = 2^j`, giving `S = 1 ≠ 0` when `j = 0` (`t_0 = 1 ⇒ d_1 = 1`) and `S = 2^{j−1} ≠ 0` when `j ≥ 1`.
- *At `x = (0, 0, 0, 0), r' = 11, u = 01`* (`v = 10, neg_flag = 0, flip_B = 0`): `Preprocess(0, 0, 0, 0)` outputs `A_{01} = 1^B, B_{10} = 1^B`, so `Ap = Bp = 1^B` and `S = 0`. Flipping any single bit `j ∈ [B]` of `Ap` or `Bp` from `1` to `0` yields `Ap + Bp = 2M − 2^j`, giving `S = H − 1 ≠ 0` (`j = 0`), `S = H − 2^{j−1} ≠ 0` (`1 ≤ j ≤ B − 2`), and `S = H/2 − 1 ≠ 0` (`j = B − 1`).
1. **Lane MUXes (`m_w = 8`) and bit MUX (`B − 1 = 4095`):** Because lanes are preprocessed independently and every bit of `Aw, Bw` is observable in both polarities at `(0, 0, 0, 0)` (`Ap = Bp = 0^B` vs `Ap = Bp = 1^B`), placing contrasting lane contents `(0, 0, 0, 0)` and `(H − 1, 0, 0, 0)` across lanes separates every gate of all `2B` `m_w`-to-1 lane MUX trees from `{0, 1, w, ¬w}`. Similarly, setting `r' = 11, u = 00` and `x = (x_0, 0, 0, 0)` gives `S_{1..B−1} = x_0` for arbitrary `x_0 ∈ [0, H − 1]`, separating every gate of the `(B − 1)`-to-1 bit MUX tree.
2. **Control flags (`5` gates) and conditional-negation XORs (`2B` gates):** Varying `(r', u) ∈ {0, 1}^4` across databases `(0, 0, 0, 0)`, `(1, 0, 0, 0)`, `(0, 1, 0, 0)`, `(0, 0, 1, 0)`, `(0, 0, 0, 1)` visits all 4 truth-table rows of `add_flag = r'_1 ∧ r'_0`, `t_a = u_1 ∧ ¬r'_0`, `t_b = u_0 ∧ ¬r'_1`, `neg_flag = t_a ⊕ t_b`, and `flip_B = neg_flag XNOR add_flag`, and all 4 pairs `(Aw_j, neg_flag)` and `(Bw_j, flip_B)` at observable executions.
3. **Truncated adder (`5B − 6` gates), unified round-up carry `d_1 = t_0 ∨ (Ap_{B−1} ∧ Bp_{B−1})` (`2` gates), and incrementer (`2B − 3` gates):**
   - For any `x_0 ∈ [0, H − 1]` and any `a ∈ [0, M − 1]`, the system `x_1 + x_2 + x_3 ≡ a − x_0 (mod M)` with `x_1, x_2, x_3 ∈ [0, H − 1]` always has a solution (since `3(H − 1) = 3·2^{B−1} − 3 > M`), so `(Ap, Bp)` at `r' = 11, u = 00` realizes every pair with `Ap + Bp ≡ 2 x_0 (mod M)`. In particular, for every bit `j ∈ [1, B − 2]`, the carry-chain databases `(2^j − 1, 1, 2^j, 0)`, `(2^j, 2^j − 1, 1, 0)`, `(H − 1, 2^j, 2^j − 1, 0)`, `(H − 1, 2^j − 1, 2^j, 0)` exercise all 4 input pairs of every full-adder and incrementer gate at observable executions.
   - For `d_1 = t_0 ∨ g_{B−1}` (`g_{B−1} = Ap_{B−1} ∧ Bp_{B−1}`), four explicit valid `Preprocess`-generated executions for every `B ≥ 4` visit all 4 input tuples `(t_0, g_{B−1}) ∈ {0, 1}^2` with flipping `d_1` changing `S[1]` (`pos = 0`):
     - `(0, 0)`: `x = (0, 0, 0, 0), r' = 00, u = 00 ⇒ Ap = 0^B, Bp = 0^B, d_1 = 0` (`S = 0` vs `1`);
     - `(0, 1)`: `x = (0, 0, 0, 0), r' = 11, u = 01 ⇒ Ap = 1^B, Bp = 1^B, d_1 = 1` (`S = 0` vs `H − 1`);
     - `(1, 0)`: `x = (0, 0, 0, 0), r' = 00, u = 10 ⇒ Ap = 0^B, Bp = 1^B, d_1 = 1` (`S = 0` vs `H − 1`);
     - `(1, 1)`: `x = (1, H − 1, H − 1, 0), r' = 01, u = 00 ⇒ Ap = 1^B, Bp = M − 1, d_1 = 1` (`S = H − 1` vs `H − 2`).
4. **Executable `full=True` single-gate replacement verification inside `costs.py` (`small_case_test`):** Running `{"mode": "small_case_test"}` directly executes an exact bit-sliced single-gate replacement scan (`_full_odc_check`, testing `{0, 1, w, ¬w}` for every non-descendant existing wire `w` plus absorbable `NOT`s) across `Preprocess` on both servers at `B = 4` (exhaustive over all `4,096` databases) and `B = 8` (explicit carry-chain + seeded databases), `Query` (exhaustive over all `16` inputs), `Reconstruct` at `(m_w = 1, B = 4)` and `(m_w = 2, B = 4)` (real `Preprocess`-generated valid executions), and `split_download` `Reconstruct` (`w_s = 4`), asserting **`0` removable gates** in every case.

## 5. Exact cost expressions and headline direct sum at `n = 10^{15}`

For `aeh4_B4096` (`B = 4096, m_w = 8, w = 32768`): `n_0 = 131,040`, `S_j = 131,072`, `R_j = B_j = 1`, `U_j = 32,768`,
`G_A,j = 0`, `G_P,j = 8 · (48 · 4096 − 52) = 1,572,448`, `C_q,j = 2`, `C_a,j = 32,768`, `G_Q = 2`,
`G_R = 6 · 32768 + 6 · 4096 − 8 = 221,176`.
For `split_download` (`w = 32768`): `n_0 = 65,536`, `S_j = 32,768`, `R_j = B_j = 1`, `U_j = 32,768`, `G_A,j = G_P,j = 0`,
`C_q,j = 0`, `C_a,j = 32,768`, `G_Q = 0`, `G_R = 196,605`.

**Headline direct sum `7,627,532,340 · aeh4_B4096 + 7,448,764 · split_download` (`rules.md` §6.1):**
- Coverage: `7,627,532,340 · 131,040 + 7,448,764 · 65,536 = 1,000,000,000,031,104 ≥ 10^{15}`.
- `S = 7,627,532,340 · 131,072 + 7,448,764 · 32,768 = 999,999,999,967,232 ≤ 10^{15}` (`1.000000n`).
- `W = 32,768 · (7,627,532,340 + 7,448,764) = 250,183,060,815,872`.
- `C = 2 + 250,183,060,815,872 = 250,183,060,815,874`.
- `L = 1,501,098,364,921,065` (exact `rules.md` §6.1 direct-sum conversion, verified by `checkers/depir_point.py`).
- `P = 999,999,999,967,232 + 7,627,532,340 · 1,572,448 = 12,993,897,972,935,552`.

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
