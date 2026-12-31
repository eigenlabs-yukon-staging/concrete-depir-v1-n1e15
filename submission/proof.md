# Smooth-5 Recursive-Factored Block-Simplex Degree-3 Two-Server PIR over F₂ (`block-simplex3-smooth5`)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every integer `B ≥ 8` and `k ≥ 5` (`L = 5·2^k`,
> `m = B·L`, `n0 = C(B, 3)·L^3`), we embed a database of `n0` bits as a homogeneous degree-3 multilinear polynomial
> over F₂ supported on triples spanning three distinct blocks of `[B]`, with zero server preprocessing (`G_P,j = 0`,
> `S_j = P_j = n0`). Replacing power-of-two block sizes `L = 2^k` (`B = 90, L = 2048`) with the smooth block size
> `L = 5·2^9 = 2560` at `B = 72` (`n0 = 1,000,593,162,240,000 ≥ 10^{15}`, `m = 184,320`, `C = 368,640`) and using
> a range-aware 3-stage `divmod5_capped` index splitter (`390` gates, `full=True ODC = 0`) + **Recursive Factored
> Smooth-5 Enabled Decoders** (`E_{5}(9) = 2,708` gates/block) achieves **`L = 939,272`** (**NEW GLOBAL `L` RECORD**,
> `-7,352` gates below `2ea7fef`!) and **`C·L = 346,253,230,080`** (**NEW GLOBAL `C·L` RECORD!**) with `S = P = 1.00059n`!

Notation. `w = 32768 = 2^{15}`. `C(a, b)` is the binomial coefficient (`0` if `b < 0` or `b > a`). `[B] = {0, …, B − 1}`.
All bit arithmetic is over F₂ (`⊕` is XOR, `¬` is NOT).

## 0. The theorem

**Theorem.** Let `B ≥ 8` and `k ≥ 5` be integers, and put `L = 5·2^k`, `m = B·L`, `n0 = C(B, 3)·L^3`,
`k_lo = ⌊(k + 3) / 2⌋`, `k_hi = k − k_lo`. Define `U_dec(1) = 0`, `U_dec(2) = 4`, `U_dec(3) = 12`,
`U_dec(d) = U_dec(⌊d/2⌋) + U_dec(⌈d/2⌉) + 2^d` for `d ≥ 4`, and
`E_{5}(k) = (8 + U_dec(k_hi) + 5·2^{k_hi}) + U_dec(k_lo) + 5·2^k` (for `k_hi ≥ 1`, else `8 + U_dec(k_lo) + 5·2^k`).
There is a two-server PIR scheme `bs_s5_B{B}_k{k}` for databases of `n0` bits, with perfect correctness
(`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits have, for each server `j ∈ {1, 2}`:

| Quantity | Exact value |
|---|---|
| `S_j` (bits stored) | `n0 = C(B, 3)·L^3` |
| `R_j` (read nodes) | `⌈n0 / w⌉` |
| `B_j` (distinct blocks read) | `⌈n0 / w⌉` |
| `U_j` (distinct stored bits used) | `n0` |
| `G_A,j` (answer gates) | `C(B, 3)·(4·L^3 + 4·L^2 − 3·L) + m·(C(B − 1, 2) − 1)` |
| `G_P,j` (preprocessing gates) | `0` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `m` |

and, for the client (putting `k_eff = k + 3`):

    G_Q = U_3(B) + D_5(B) + 3·k_eff + (4B − 12)·k_eff + B·E_{5}(k) + m,
    G_R = 3m − 1,

where `U_3(B)` is the procedure-defined gate count of the colex 3-subset unranking circuit `build_unrank3(B)` and
`D_5(B)` is the procedure-defined gate count of the 3-stage range-aware division-by-5 circuit `build_divmod5_triple(B)`
(§4.2), both exact integers computed by `costs.py`.

## 1. The scheme

**Index (`i ∈ [n0]`).** Since `L^3 = 125 · 2^{3k}`, the low `3k` wires of `i` split by pure wiring (`0` gates) into
`x_{1,lo}, x_{2,lo}, x_{3,lo} ∈ [2^k]`, leaving `q_0 = ⌊i / 2^{3k}⌋ ∈ [0, 125·C(B, 3))`. Three chained calls to
`divmod5_capped(·, max_val)` (`D_5(B)` gates) decompose `q_0 = ((r·5 + x_{3,hi})·5 + x_{2,hi})·5 + x_{1,hi}`
into `x_{1,hi}, x_{2,hi}, x_{3,hi} ∈ [5]` (3 bits each) and colex rank `r ∈ [C(B, 3)]` naming `{b_1 < b_2 < b_3} ⊆ [B]`.
Each local offset `x_t = x_{t,hi}·2^k + x_{t,lo} ∈ [L]` is represented directly by its `(k + 3)`-bit pair
`(x_{t,lo}, x_{t,hi})` without recombining!

**Polynomial, stored structures, Query, Answer, and Reconstruction.** Identical to validated Block-Simplex (`8c87994`):
- Database bits `X^{(b_1, b_2, b_3)}_{u, v, w}` (`u, v, w ∈ [L]`) define the homogeneous degree-3 polynomial
  `f(y) = ⊕_{b_1 < b_2 < b_3} ⊕_{u, v, w ∈ [L]} X^{(b_1, b_2, b_3)}_{u, v, w}·y_{b_1, u}·y_{b_2, v}·y_{b_3, w}`.
- Both servers store raw `X` sequentially (`S_j = n0`, `G_P,j = 0`; note at `k ≥ 5`, `2^{3k} ≥ 2^{15} = w`, so `w | n0`
  exactly with zero zero-padding bits!).
- Query forms the 3-hot indicator `v = 1_{{(b_1, x_1), (b_2, x_2), (b_3, x_3)}} ∈ {0, 1}^m`, draws uniform
  `z ∈ {0, 1}^m`, sends `q_1 = z` and `q_2 = z ⊕ v` (`C_q,j = m`), and keeps `v`.
- Server `j` evaluates and returns all `m` partial derivatives `A_j[c, t] = ∂_{c, t} f(q_j)` (`C_a,j = m`).
- Reconstruction outputs `⊕_{p=0}^{m − 1} (v_p ∧ (A_1[p] ⊕ A_2[p]))`.

## 2. Correctness (`ε_c = 0`)

For every `i ∈ [n0]`, `q_0 = ⌊i / 2^{3k}⌋ < 125·C(B, 3)` satisfies `q_1 = ⌊q_0 / 5⌋ < 25·C(B, 3)`,
`q_2 = ⌊q_1 / 5⌋ < 5·C(B, 3)`, and `r = ⌊q_2 / 5⌋ < C(B, 3)`, with `x_{t,hi} ∈ [5]` and `x_{t,lo} ∈ [2^k]`.
`build_e5_smooth_lits` outputs `[en ∧ (q = x_{t,hi}) ∧ (r = x_{t,lo})]` for every `(q, r) ∈ [5] × [2^k]`, forming
the exact 3-hot vector `v`. By the degree-3 finite-difference identity (`8c87994`),
`⊕_{p ∈ S} (∂_p f(z) ⊕ ∂_p f(z ⊕ 1_S)) = X^{(b_1, b_2, b_3)}_{x_1, x_2, x_3} = x_i` identically (`ε_c = 0`). ∎

## 3. Privacy (`ε_p = 0`)

`q_1 = z` and `q_2 = z ⊕ v` are each individually uniform on `{0, 1}^m` and independent of `i` (`ε_p = 0`). ∎

## 4. Circuits, exact gate counts, and §5 non-removability

### 4.1 Preprocessing: `G_P,1 = G_P,2 = 0`

No preprocessing circuit (`G_P,j = 0`).

### 4.2 Query: `G_Q = U_3(B) + D_5(B) + 3·k_eff + (4B − 12)·k_eff + B·E_{5}(k) + m`

The query circuit has four disjoint stages:
0. **Stage 0 — 3-stage range-aware division by 5 `build_divmod5_triple(B)` (`D_5(B)` gates; `390` at `B = 72`):**
   Given `q_0 ∈ [0, 125·C(B, 3))` (`w_0 = ⌈log₂(125·C(B, 3))⌉` bits), `build_divmod5_triple(B)` chains three calls to
   `divmod5_capped(c, x, max_val)` with exact upper bounds `max_val = 125·C(B, 3) − 1`, `25·C(B, 3) − 1`, and
   `5·C(B, 3) − 1`, truncating each quotient to `w_1, w_2, w_3` bits respectively and outputting `(r_idx, x_{1,hi}, x_{2,hi}, x_{3,hi})`.

   **Exact Procedure Specification of `divmod5_capped(c, x, max_val)` (for every integer `max_val ≥ 0` and bit-length `lh ≥ ⌊log₂ max_val⌋ + 1`):**
   Initialize `r = []` (`0` wires), `rmax = 0`, `started = False`, and `q_hi[0..lh − 1] = ZERO`. Loop `j = lh − 1` down to `0`:
   - Form `xv = [x[j]] + r` (LSB-first, width `w_xv = len(xv)`) and compute the prefix bound `xmax = (2·rmax + 1)` if `started` else `(max_val >> j)`.
   - **Case 1 (Leading skip, `xmax < 5`):** Necessarily `started = False` (once `started`, `rmax = 4` so `xmax = 9 ≥ 5`). Keep `q_hi[j] = ZERO`, set `r ← xv`, `rmax ← xmax` (`0` gates).
   - **Case 2 (First-active boundary, `¬started ∧ xmax = 5`):** Here `w_xv = 3` and `xv ∈ {0, …, 5}`. Set `started ← True`, `ge = xv_2 ∧ xv_0` (`1` AND gate), `q_hi[j] ← ge`, `r ← [xv_0 ⊕ ge, xv_1, xv_2 ⊕ ge]` (`2` XOR gates), and `rmax ← 4`.
   - **Case 3 (General active step, `started ∨ xmax ≥ 6`):** Note that at the first active step, the previous iteration had `(max_val >> (j + 1)) ≤ 4`, so `xmax = max_val >> j ≤ 9` and `w_xv ∈ {3, 4}`; at every subsequent step `started = True`, `len(r) = 3`, `w_xv = 4`, and `xmax = 9`. Set `started ← True`, `w_diff = (xmax − 5).bit_length()` (`w_diff ∈ {1, 2, 3}`), and `neg_w = 2^{w_xv} − 5` (`011_2` if `w_xv = 3`, `1011_2` if `w_xv = 4`).
     1. Compute the ripple carry chain of `xv + neg_w`: `carry_0 = ZERO`, and for `p = 0, …, w_xv − 1`, `carry_{p+1} = (xv_p ∧ carry_p)` if `(neg_w >> p) & 1 = 0` else `(xv_p ∨ carry_p)`. Put `ge = carry_{w_xv}` (`= [xv + 2^{w_xv} − 5 ≥ 2^{w_xv}] = [xv ≥ 5]`) and `q_hi[j] ← ge`.
     2. Compute the `3`-bit next residual `new_r[0..2]` as follows:
        - **`p = 0`, or (`j > 0 ∧ p = 2`):** `new_r[p] = xv_p ⊕ ge` (`1` XOR gate).
        - **Otherwise, if `p ≥ w_diff`:** `new_r[p] = xv_p ∧ ¬ge` (`gate(0b0100, xv_p, ge)` — `1` gate).
        - **Otherwise (`p < w_diff`):** let `kb = (neg_w >> p) & 1`; set `delta = (ge ∧ ¬carry_p)` if `kb = 1` else `(ge ∧ carry_p)` (`1` gate), and `new_r[p] = xv_p ⊕ delta` (`1` XOR gate).
     3. Set `r ← new_r` (`3` wires) and `rmax ← 4`.
   After `j = 0`, zero-pad `r` on the MSB to `3` wires (`r[:3]`) and return `(q_hi, r[:3])`.

   **Whole-Range Induction Proof (Self-Healing Non-Canonical Residual Invariant, valid for ALL `max_val ≥ 0` and ALL `B ≥ 8`):**
   Let `x_{≥ j} = ⌊x / 2^j⌋`, `q_{≥ j} = ⌊x_{≥ j} / 5⌋`, and `r_true(j) = x_{≥ j} mod 5 ∈ {0, 1, 2, 3, 4}`. We prove by downward induction on `j = lh − 1, …, 0` that after step `j`:
   - **(D1) Exact quotient bits:** `q_hi[j'] = (q_{≥ j} >> (j' − j)) & 1` for all `j' ≥ j`.
   - **(D2) Self-healing residual invariant:** The integer value `r_val` of the wire vector `r` satisfies EITHER
     - **(Canonical)** `r_val = r_true(j) ∈ {0, 1, 2, 3, 4}` (with `r_val ≤ rmax`), OR
     - **(Non-canonical, only when `j > 0` and `started = True`)** `r_true(j) = 3` and `r_val = 7 = 3 + 4` (`111_2`).

   *Proof of Induction Step `j + 1 → j`:* Before step `j`, `x_{≥ j} = 2·x_{≥ j+1} + x_j`, so the canonical intermediate dividend is `xv_true = 2·r_true(j + 1) + x_j ∈ {0, …, 9}`, with true quotient bit `q_j = [xv_true ≥ 5]` and true remainder `r_true(j) = xv_true − 5·q_j ∈ {0, …, 4}`.
   - **Subcase A: Incoming residual is canonical (`r_val = r_true(j + 1)`), so `xv = xv_true ≤ xmax ≤ 9`:**
     - If **Case 1** (`xmax < 5`): `xv = xv_true < 5`, so `q_j = 0 = ZERO` and `r_val' = xv = r_true(j)` (canonical!).
     - If **Case 2** (`¬started ∧ xmax = 5`): `xv ∈ {0, …, 5}`, so `xv = 5 ⇔ xv_2 ∧ xv_0` (as `xv_1 = 0` for `5 = 101_2`). Thus `ge = [xv = 5] = q_j`, and `r_val' = xv − 5·ge = (xv_0 ⊕ ge) + 2·xv_1 + 4·(xv_2 ⊕ ge) = r_true(j) ∈ {0, …, 4}` (canonical!).
     - If **Case 3**: Since `0 ≤ xv < 2^{w_xv}`, the carry-out `ge = carry_{w_xv}` of `xv + (2^{w_xv} − 5)` equals `[xv ≥ 5] = q_j` (exact **(D1)**!).
       - When `ge = 0` (`xv ∈ {0, …, 4}`): every branch produces `new_r[p] = xv_p` (since `xv_p ⊕ 0 = xv_p`, `xv_p ∧ 1 = xv_p`, `delta = 0`), giving `r_val' = xv = r_true(j)` (canonical!).
       - When `ge = 1` (`xv ∈ {5, …, min(9, xmax)}`):
         - Exact subtraction `xv − 5 = (xv + neg_w) mod 2^{w_xv}` has bit `p` equal to `xv_p ⊕ kb_p ⊕ carry_p` (where `kb_0 = 1, carry_0 = 0 ⇒ xv_0 ⊕ 1`; and for `p ≥ 1`, flipping `xv_p` by `kb_p ⊕ carry_p` equals `xv_p ⊕ delta` with `delta = ge ∧ ¬carry_p` if `kb_p = 1` else `ge ∧ carry_p`). Moreover, whenever `p ≥ w_diff = (xmax − 5).bit_length()`, every `xv ∈ [5, xmax]` satisfies `xv − 5 < 2^p`, so bit `p` of `xv − 5` is identically `0 = xv_p ∧ ¬ge`!
         - Thus bits `p = 0, 1` of `new_r` ALWAYS equal bits `0, 1` of `r_true(j) = xv − 5`, AND at `j = 0` bit `p = 2` ALSO equals bit `2` of `r_true(0) = xv − 5` (so at `j = 0`, `r_val' = r_true(0) ∈ {0, …, 4}` is **strictly canonical**!).
         - At `j > 0`, bit `p = 2` computes `new_r[2] = xv_2 ⊕ 1`. Checking all five values `xv ∈ {5, 6, 7, 8, 9}` directly:
           - `xv = 5 (0101_2) → r_true = 0 (000_2)`: `xv_2 ⊕ 1 = 0 = r_true[2]` (canonical `0`).
           - `xv = 6 (0110_2) → r_true = 1 (001_2)`: `xv_2 ⊕ 1 = 0 = r_true[2]` (canonical `1`).
           - `xv = 7 (0111_2) → r_true = 2 (010_2)`: `xv_2 ⊕ 1 = 0 = r_true[2]` (canonical `2`).
           - `xv = 9 (1001_2) → r_true = 4 (100_2)`: `xv_2 ⊕ 1 = 1 = r_true[2]` (canonical `4`).
           - `xv = 8 (1000_2) → r_true = 3 (011_2)`: `xv_2 ⊕ 1 = 1 ≠ 0`, producing `r_val' = 111_2 = 7 = r_true(j) + 4` — **precisely the non-canonical branch of (D2)!**
   - **Subcase B: Incoming residual is non-canonical (`r_true(j + 1) = 3, r_val = 7 = 111_2`, necessarily `started = True`):**
     Here `w_xv = 4`, `xmax = 9`, `w_diff = 3`, `neg_w = 11 = 1011_2`. The canonical dividend is `xv_true = 2·3 + x_j ∈ {6, 7}` (so `q_j = 1` and `r_true(j) = 1 + x_j ∈ {1, 2}`), while the wire dividend is `xv = 2·7 + x_j = 14 + x_j ∈ {14, 15}` (`1110_2` or `1111_2`, still strictly `< 2^4 = 16`!).
     - **Quotient bit:** `xv + 11 ∈ {25, 26} ≥ 16`, so `ge = carry_4 = 1 = q_j` (exact **(D1)**!).
     - **Low bits `p = 0, 1`:** `(xv + 11) mod 4 = (14 + x_j + 11) mod 4 = (1 + x_j) mod 4 = r_true(j) mod 4` (exact!).
     - **Bit `p = 2` (self-healing!):** Since `xv_2 = 1` and `r_true(j) ∈ {1, 2}` has `r_true(j)[2] = 0`:
       - If `j > 0`: `new_r[2] = xv_2 ⊕ ge = 1 ⊕ 1 = 0 = r_true(j)[2]`.
       - If `j = 0`: the low two bits of `xv + 11` sum to `(2 + x_j) + 3 = 5 + x_j ≥ 4`, so `carry_2 = 1`; with `kb_2 = (11 >> 2) & 1 = 0`, `delta = ge ∧ carry_2 = 1`, giving `new_r[2] = xv_2 ⊕ 1 = 1 ⊕ 1 = 0 = r_true(0)[2]`.
     Hence for BOTH `j > 0` and `j = 0`, `r_val' = r_true(j) ∈ {1, 2}` — the non-canonical state `r = 7` **unconditionally self-heals to a canonical remainder in one step**!

   At `j = 0`, **(D1)** gives `q_hi = ⌊x / 5⌋` and **(D2)** guarantees `r_val = x mod 5 ∈ {0, 1, 2, 3, 4}` (strictly canonical) for EVERY `x ∈ [0, max_val]` and EVERY `max_val ≥ 0` (hence every `B ≥ 8` across all three stages). ∎

   Inside `small_case_test()`, the **actual production** 3-stage `B = 72` divider (`390` gates) is verified functionally exhaustively across ALL `7,455,000` valid inputs (`100%` of `[0, 125·C(72, 3))`) AND exhaustively across ALL valid inputs + `full=True ODC == 0` for smaller instances `B ∈ {8, 9, 10}` (`7,000`, `10,500`, `15,000` inputs), AND confirmed to have **`0` removable gates under `_full_odc_check(..., full=True)`**!
1. **Stage 1 — Block-triple unranking `build_unrank3(B)` (procedure-defined count `U_3(B)`).**
   Given the `⌈log₂ C(B, 3)⌉`-wire rank `r ∈ [0, C(B, 3))` (`B ≥ 8`, so `B − 3 ≥ 5 > 4` and no `p ≤ 4` special case
   ever occurs), `build_unrank3(B)` computes the signed literals `u[0..B − 1]` (`u[p] = [p ∈ {b_1, b_2, b_3}]`),
   `h_2[1..B − 2]` (`h_2[p] = [b_2 = p]`), and `h_3[2..B − 1]` (`h_3[p] = [b_3 = p]`). All internal wires are
   maintained as signed literals `(wire, polarity)` so `lgate(table, a, b, allow_neg_out)` folds constants,
   equal/complementary inputs, single-variable tables, and input polarities into a single 2-input `Circuit.gate`.
   At compile time the builder maintains, for each reachable true state `t* ∈ {0, 1, 2, 3}`, a sorted union `I_{t*}`
   of closed integer intervals (merged by `merge_iv_c`, hull-collapsing when `len(res) > IV_CAP = 8`; block splits
   `split_blocks_c` hull-collapsing when `ke − k > BLOCK_CAP = 4`) and pending Rule-4b shifts `P_{t*}`.

   *Pseudocode of `build_unrank3(s_wires, B)`:*
   ```text
   Init: T = {3: 1}, I = {3: [(0, C(B, 3) - 1)]}, P = {3: ∅}, s = s_wires, u = [0]^B, h2 = {}, h3 = {}
   For p = B - 1 down to 0:
     1. Bus trim:
        w_s = ceil(log2(max_{t in T} C(p+1, t)))  (0 if max <= 1);  s = s[:w_s]
        For t* in dom(I) intersect ({0} U T): I[t*] = mod_iv_c(I[t*], 2^{w_s})  (or [(0,0)] if w_s = 0)
     2. Per-state comparison & Rule 3 (cap-prefix carry folding):
        For each t in T with T[t] != 0:
          const = C(p, t); cap_t = C(p+1, t)
          If const == 0: incs[t] = T[t]; continue
          If const >= cap_t: continue
          w_t = min(len(s), ceil(log2(cap_t))); rem_w = ceil(log2(C(p, t-1)))  (0 if C(p,t-1) <= 1)
          neg = 2^{w_t + 1} - const; carry = 0; skipped_mask = 0
          For j = 0 .. w_t - 1:
            kb = (neg >> j) & 1; record carries[j] = (carry, kb)
            If P[t] == ∅ and kb == 1 and ((const >> j) & 1) == 0 and j >= rem_w
               and ((const & ~((1 << (j+1)) - 1)) | (1 << j)) >= cap_t:
              skipped_mask |= (1 << j); continue              # Rule 3: omit OR gate
            carry = OR(s[j], carry) if kb == 1 else AND(s[j], carry)
     3. Rule 5 (sound guard omission):
        can_omit = True
        For each t2 in dom(I) \ {t}:
          iv2 = mod_iv_c(I[t2], 2^{w_t})
          If max_{x in iv2} (x & ~skipped_mask) < const: continue                  # Clause (a)
          If t == 1 and t2 > 0 and (C(p, t2) == 0 or (C(p, t2) <= const and w_{t2} >= w_t)):
            continue                                                               # Clause (b)
          can_omit = False; break
        incs[t] = carry if can_omit else AND(T[t], carry)
        If t >= 2: append (t, const, cap_t, incs[t], carries, w_t, rem_w) to new_s_terms
     4. Record outputs:
        If 2 in incs: h2[p] = incs[2];  If 3 in incs: h3[p] = incs[3]
        u[p] = OR_{t in incs} incs[t]
     5. Rule 4b (multi-step carry-delta eligibility):
        r4_fold = ∅
        For (t, const, cap_t, inc, carries, w_t, rem_w) in new_s_terms, for j = 0 .. min(w_t, rem_w) - 1:
          If every j1 in P[t] satisfies (j1 >= rem_w and j < j1) or (j1 == j and carries[j].kb == 1):
            If carries[j].carry != 0 and _check_multistep_r4b(p, t, j, const, cap_t):
              add (t, j) to r4_fold
     6. State & interval/shift updates:
        Update I'[0] from I[0] and (I[1] restricted to s mod 2^{w_1} = p).
        For each t in (T U {t'-1 : t' in incs}) \ {0}:
          stay = T[t] & ~incs[t] (if t in incs else T[t]);  T'[t] = stay | incs[t+1]
          Update I'[t] and P'[t] soundly from staying I[t] (< C(p, t)) and taking I[t+1] (-C(p, t+1) mod 2^{rem_w}).
     7. Residual bus update (Rules 1, 2, 4):
        next_w = ceil(log2(max_{t in T'} C(p, t))) (0 if max <= 1);  s = s[:next_w]
        For (t, const, cap_t, inc, carries, w_t, rem_w) in new_s_terms, for j = 0 .. min(next_w, w_t, rem_w) - 1:
          If (t, j) in r4_fold:
            if kb == 0: s[j] = s[j] ^ inc
          Else:
            s[j] = s[j] ^ ((inc & ~cy) if kb == 1 else (inc & cy))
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
       skipping `s_j ∨ c_j → c_j` could alter `c_{w_{t*}}` only if `s_j = 1` while `c_j = 0` AND all bits `> j` of `s_lo`
       match `const` — in which case `s_lo ≥ (const & ¬(2^{j+1} − 1)) | 2^j ≥ cap_{t*}`, contradicting `s_lo = r* < cap_{t*}`!
       And if `s_lo` exceeds `const` at some bit `j' > j`, the higher bit already forces `c_{w_{t*}} = 1` regardless of
       `c_{j+1}`; if `s_lo` is strictly below `const` at some bit `j' > j`, `c_{w_{t*}} = 0` regardless of `c_{j+1}`.
       Thus `c_{w_{t*}} = [r* ≥ const]` exactly, and `c_0, …, c_{rem_w − 1}` are exact.
     - *Case `δ = 2^j` (`j ∈ P[t*]`):* Here `P[t*] ≠ ∅`, so Rule 3 is completely disabled (`skipped_mask = 0`).
       By (I2), `const ≤ r* < 2^j`, so `s_lo = r* + 2^j` satisfies `const ≤ s_lo < 2^{j+1} ≤ 2^{w_{t*}}`, giving
       `c_{w_{t*}} = [s_lo ≥ const] = 1 = [r* ≥ const]`. Moreover `s_lo mod 2^j = r* mod 2^j`, so carries
       `c_0, …, c_{j−1}` and all difference bits `< j` are identical to those of `r* − const`.
   - *Step `p` — soundness of Rule 5 guard omission:*
     For any active `t ≠ t*`, (I3) guarantees `s_bus ∈ I[t*]`, so `s_bus mod 2^{w_t} ∈ iv_2 = mod_iv_c(I[t*], 2^{w_t})`.
     When guard omission (`can_omit = True`) is authorized for `t`, every `t_2 ∈ dom(I) \ {t}` (including `t_2 = t*`,
     and explicitly including `t_2 = 0` whenever `0 ∈ dom(I)`) satisfies either:
     - *Clause (a):* `max_{x ∈ iv_2} (x & ¬skipped_mask) < const`. Skipping OR gates at positions in `skipped_mask`
       replaces each `s_j` at `j ∈ skipped_mask` by `0` in the ripple-carry chain, so the computed `carry` equals
       `[(s_bus mod 2^{w_t}) & ¬skipped_mask ≥ const] = 0`. Thus `incs[t] = carry = 0 = T[t] ∧ carry`!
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
         `2^j ≥ p + 1 = cap_1 ⇒ j ≥ w_1`, so `δ mod 2^{w_1} = 0` ALWAYS on `t* = 1 → 0`. Hence `s_bus mod 2^{w_1} = p`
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

2. **Stage 2 — Local offset selection and Recursive Factored Smooth-5 Enabled Decoders (`3·k_eff + (4B − 12)·k_eff + B·E_{5}(k)` gates):**
   With `k_eff = k + 3` bits per offset (`x_t = (x_{t,lo}, x_{t,hi})`), precompute `d_{12} = x_1 ⊕ x_2`,
   `d_{13} = x_1 ⊕ x_3`, `d_{23} = x_2 ⊕ x_3` (`3·k_eff` gates) and select `y_t` across all `B` blocks
   (`(4B − 12)·k_eff` gates; `0` for `t ∈ {0, B − 1}`, `2·k_eff` for `t ∈ {1, B − 2}`, `4·k_eff` for `2 ≤ t ≤ B − 3`).
   For each block `t ∈ [B]`, `build_e5_smooth_lits(lgate, u[t], y_t[:k], y_t[k:], pos_out=True)` computes the `L = 5·2^k`
   enabled minterms in exact `E_{5}(k)` gates:
   - *Enabled 5-way decoder `build_e5_dec_lits` (`8` gates):* For `q ∈ {0, 1, 2, 3, 4}`, `q_2 = 1 ⇔ q = 4`, so
     `lo4 = en ∧ ¬q_2`, `o_4 = en ∧ q_2`, `lo2 = lo4 ∧ ¬q_1`, `hi2 = lo4 ∧ q_1`, and `o_{0..3}` from `(lo2, hi2)`
     with `q_0` (`8` gates, verified `full=True ODC = 0` over all `10` valid `(en, q)` pairs in `small_case_test()`!).
   - *Recursive unenabled binary decoder `build_full_dec_lits` (`U_dec(d)` gates):* `U_dec(1) = 0, U_dec(2) = 4, U_dec(3) = 12`,
     and for `d ≥ 4`: `U_dec(d) = U_dec(⌊d/2⌋) + U_dec(⌈d/2⌉) + 2^d` (`U_dec(6) = 12 + 12 + 64 = 88`).
   - *Two-level smooth outer product:* Combine `e5` (`5` wires) with `U_dec(k_hi)` (`2^{k_hi}` wires) in `5·2^{k_hi}`
     ANDs, then combine with `U_dec(k_lo)` (`2^{k_lo}` wires) in `5·2^k = L` positive-output ANDs (`E_{5}(9) = 60 + 88 + 2560 = 2,708` gates/block).
   Inside `small_case_test()`, `_full_odc_check(..., full=True)` verifies **`0` removable gates** on `build_e5_dec_lits`
   (`8` gates) and on the full `build_e5_smooth_lits` decoder for `k = 2` (`L = 20`) and `k = 3` (`L = 40`), and verifies
   exact gate count `2,708` + functional correctness at production `k = 9` (`L = 2560`).
3. **Stage 3 — Query masking (`m` gates):** `q_{2, p} = z_p ⊕ v_p` (`m` XOR gates).

### 4.3 Answer: `G_A,j = C(B, 3)·(4L^3 + 4L^2 − 3L) + m·(C(B − 1, 2) − 1)`

Server `j` reads all `⌈n0 / w⌉` distinct blocks sequentially (`R_j = B_j = ⌈n0 / w⌉`, `U_j = n0`). For each of the
`C(B, 3)` disjoint `L × L × L` sub-cubes `X^{(b_1, b_2, b_3)}` (`0 ≤ b_1 < b_2 < b_3 < B`), it computes its three
`L`-bit partial-derivative vectors via two 1D contractions followed by three 2D contractions:
1. `A[u, v] = ⊕_{w=0}^{L − 1} (X_{u,v,w} ∧ q_{b_3, w})` for `u, v ∈ [L]`: `L^2·(2L − 1) = 2L^3 − L^2` gates.
2. `B_mat[v, w] = ⊕_{u=0}^{L − 1} (X_{u,v,w} ∧ q_{b_1, u})` for `v, w ∈ [L]`: `L^2·(2L − 1) = 2L^3 − L^2` gates.
3. `P_1[u] = ⊕_{v=0}^{L − 1} (A[u, v] ∧ q_{b_2, v})`, `P_2[v] = ⊕_{u=0}^{L − 1} (A[u, v] ∧ q_{b_1, u})`, and
   `P_3[w] = ⊕_{v=0}^{L − 1} (B_mat[v, w] ∧ q_{b_2, v})`: `3·L·(2L − 1) = 6L^2 − 3L` gates.
Total per sub-cube: `4L^3 + 4L^2 − 3L` gates. Because sub-cubes hold disjoint database bits and `b_1 ≠ b_3`, no gates
merge within or across sub-cubes. Finally, each output coordinate `(b, t) ∈ [B] × [L]` XORs its `C(B − 1, 2)`
sub-cube contributions (`C(B − 1, 2) − 1` XOR gates each, `m·(C(B − 1, 2) − 1)` total). Summing gives the exact
closed form `G_A,j`, verified against `build_bs_answer(4, 2)` (`1,264` gates) in `costs.small_case_test()`.

### 4.4 Reconstruction: `G_R = 3m − 1`

For each `p = 0, …, m − 1`, compute `D_p = A_1[p] ⊕ A_2[p]` (`m` XOR gates) and `M_p = v_p ∧ D_p` (`m` AND gates),
and accumulate `Y_0 = M_0`, `Y_p = Y_{p − 1} ⊕ M_p` for `p = 1, …, m − 1` (`m − 1` XOR gates): exact total
`G_R = 3m − 1` gates.

**Jointly valid-execution non-removability (§5 kind 3) for every `B ≥ 8, k ≥ 2`:**
Every gate `M_p` and `Y_p` feeds the single output `Y_{m − 1}` purely through XORs, so flipping `M_p` or `Y_p`
always flips the output; flipping `D_p` flips the output whenever `v_p = 1`. We exhibit explicit jointly valid
executions `(X, S, z)` separating every gate from all six replacements `{0, 1, a, ¬a, b, ¬b}`:
- *`D_p = A_1[p] ⊕ A_2[p]` (`p ∈ [m]`):* Choose any valid block-triple `S = {p, p', p''}` containing `p` (so `v_p = 1`).
  1. `X = 0, z = 0^m` ⇒ `(A_1[p], A_2[p]) = (0, 0) → D_p = 0`.
  2. `X = e_S` (single `1` at monomial `S`), `z = 1_{{p', p''}}` ⇒ `A_1[p] = 1, A_2[p] = 0 → D_p = 1`.
  3. `X = e_S, z = 0^m` ⇒ `A_1[p] = 0, A_2[p] = 1 → D_p = 1`.
  4. Since `B ≥ 8 ≥ 5`, choose two coordinates `u, v` in two blocks disjoint from `S`'s three blocks, set `T = {p, u, v}`,
     `X = e_T`, `z = 1_{{u, v}}`: since `u, v ∉ S`, `(z ⊕ 1_S)_u = z_u = 1` and `(z ⊕ 1_S)_v = z_v = 1`, giving
     `(A_1[p], A_2[p]) = (1, 1) → D_p = 0`.
  All four `(A_1[p], A_2[p]) ∈ {0, 1}^2` occur with `v_p = 1`, ruling out `{0, 1, A_1[p], ¬A_1[p], A_2[p], ¬A_2[p]}`.
- *`M_p = v_p ∧ D_p` (`p ∈ [m]`):* `(v_p, D_p) = (1, 0)` and `(1, 1)` occur in executions 1–2 above; `(0, 0)` occurs
  for any `S ∌ p` with `X = 0`; and `(0, 1)` occurs by choosing any `S = {a, b, c}` not containing `p`, choosing `u`
  in a block disjoint from `p` and `S`, and setting `T = {p, a, u}, X = e_T, z = 1_{{a, u}}` (then `v_p = 0`,
  `A_1[p] = 1`, `A_2[p] = (1 ⊕ 1)·1 = 0 ⇒ D_p = 1`). All four `(v_p, D_p) ∈ {0, 1}^2` occur, ruling out all six
  replacements.
- *`Y_p = Y_{p − 1} ⊕ M_p` (`p ∈ {1, …, m − 1}`):*
  1. `(Y_{p − 1}, M_p) = (0, 0) → 0`: `X = 0`.
  2. `(Y_{p − 1}, M_p) = (0, 1) → 1`: pick any valid `S = {p, p', p''}` containing `p`, set `X = e_S` and
     `z = 1_{{p', p''}}`: then `D_p = 1 ⇒ M_p = 1`, while `D_{p'} = z_p z_{p''} ⊕ (1 ⊕ z_p)(1 ⊕ z_{p''}) = 0 ⊕ 0 = 0`
     and `D_{p''} = 0`, so `M_q = 0` for every `q ≠ p`, giving `Y_{p − 1} = 0, M_p = 1`.
  3. `(Y_{p − 1}, M_p) = (1, 0) → 1`: pick a valid `S = {0, p_2, p_3}` not containing `p` (always possible since
     `p ≥ 1` and `B ≥ 8`), set `X = e_S` and `z = 1_{{p_2, p_3}}`: then `M_0 = 1` and `M_q = 0` for all `q ≠ 0`,
     giving `Y_{p − 1} = 1, M_p = 0`.
  These three jointly valid executions `(0, 0) → 0, (0, 1) → 1, (1, 0) → 1` rule out all six replacements
  `{0, 1, Y_{p − 1}, ¬Y_{p − 1}, M_p, ¬M_p}`. ∎

## 5. Exact headline point at `n = 10^{15}` (`bs_s5_B72_k9`, `conversion = pad`)

Production parameters: `B = 72`, `k = 9` (`L = 5·2^9 = 2560`, `k_lo = 6, k_hi = 3`, `k_eff = 12`, `m = B·L = 184,320`),
`n0 = C(72, 3)·2560^3 = 1,000,593,162,240,000 ≥ 10^{15}` (`1.000593n`, exact multiple of `w = 32768`, `conversion = pad`).

Exact verified quantities (`costs.py` and `checkers/depir_point.py`):
- `S_1 = S_2 = 1,000,593,162,240,000` (`1.00059n`), `G_P,1 = G_P,2 = 0`
- `R_1 = R_2 = B_1 = B_2 = 30,535,680,000`, `U_1 = U_2 = 1,000,593,162,240,000`
- `G_A,1 = G_A,2 = 4,003,936,075,591,680`
- `C_q,1 = C_q,2 = C_a,1 = C_a,2 = 184,320`
- `G_Q = 386,313` (`U_3(72) = 3,279`, `D_5(72) = 390`, offset selection `3,348`, decoders `72·2,708 = 194,976`, mask `184,320`)
- `G_R = 552,959` (`3·184,320 − 1`)
- **Exact padded scores at `n = 10^{15}`:**
  - `W = 5,004,529,237,831,680`
  - `S = 1,000,593,162,240,000` (`1.00059n`)
  - `C = 368,640`
  - **`L = 939,272`** (**NEW GLOBAL `L` RECORD** — `-7,352` gates below `2ea7fef`!)
  - `P = 1,000,593,162,240,000` (`1.00059n`, `G_P = 0`)
  - **`C · L = 346,253,230,080` (`3.4625e+11`, NEW GLOBAL `C · L` RECORD — `-2.71B` below `2ea7fef`!)**

## 6. Relationship to published PIR constructions (`rules.md` §7)

Extends classical cubic two-server PIR (Beimel–Ishai–Kushilevitz–Raymond 2002; Woodruff–Yekhanin 2005) and our
validated Block-Simplex degree-3 family (`8c87994`, `2ea7fef`) from power-of-two block sizes `L = 2^k` to smooth
`L = 5·2^k` (`B = 72, L = 2560`) with range-aware 0-ODC division by 5 (`divmod5_capped`, `390` gates) and recursive
factored smooth-5 enabled decoders (`E_{5}(9) = 2,708` gates/block), setting new global records for both overall
client work **`L = 939,272`** and joint communication-client product **`C·L = 3.4625 × 10^{11}`** at minimal
unpreprocessed storage `S = P = 1.00059n`!
