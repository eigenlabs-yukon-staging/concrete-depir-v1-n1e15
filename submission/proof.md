# Split full-download two-server PIR with 2D tensor-matrix selection

> Written against `rules.md` revision 6.4, sections 2 to 8. The scheme partitions an even-length database equally
> across the two servers (`S_1 = S_2 = n0 / 2`), achieving the exact information-theoretic lower bound on both
> per-server storage `S` and preprocessing `P`, zero server answer gates, and asymptotically optimal `2·n0 + O(√n0)`
> client reconstruction gates via a 2D tensor-matrix selector (saving 33.3% of `L` compared to a `3·(n0 − 1)` binary
> multiplexer tree). Every cost below is exact in closed form for the circuits described.

Notation. `w = 32768` (one 4 KiB block). For an integer `k ≥ 1`, define `T_full(k)` recursively by `T_full(1) = 1`
and, for `k ≥ 2` with `k_1 = ⌊k / 2⌋` and `k_2 = ⌈k / 2⌉ = k − k_1`,

    T_full(k) = (0 if k_1 = 1 else T_full(k_1)) + (0 if k_2 = 1 else T_full(k_2)) + 2^k.

(First values: `T_full(2) = 4`, `T_full(3) = 12`, `T_full(4) = 24`, `T_full(5) = 48`, `T_full(6) = 88`,
`T_full(25) = 33,567,148`.) All arithmetic on bits is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `n0 = 2h` be an even integer and `kr ≥ 2` an integer with `2^kr < n0`. Put `R_row = 2^kr` and
`C_col = ⌈n0 / R_row⌉ ≥ 2`. There is a two-server PIR scheme for databases of `n0` bits, with perfect correctness
and perfect one-server privacy, whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `h` |
| `R_j` (read nodes) | `⌈h / w⌉` |
| `B_j` (distinct blocks read) | `⌈h / w⌉` |
| `U_j` (distinct stored bits used) | `h` |
| `G_A,j` (answer gates) | `0` |
| `G_P,j` (preprocessing gates) | `0` |
| `C_q,j`, `C_a,j` (message lengths) | `0`, `h` |

and, for the client,

    G_Q = 0,
    G_R = T_full(kr) + 2·n0 + 2·C_col − 3.

Hence the scored costs are

    W = w·⌈h / w⌉,     S = h,     C = h,     L = T_full(kr) + 2·n0 + 2·C_col − 3,     P = h,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Database split and layout of `DS_1`, `DS_2`.** Write the database `x ∈ {0, 1}^{n0}` as `x = (x_0, …, x_{2h−1})`.
- `DS_1 ∈ {0, 1}^h` stores the first half: bit position `t ∈ {0, …, h−1}` of `DS_1` holds `x_t`.
- `DS_2 ∈ {0, 1}^h` stores the second half: bit position `t ∈ {0, …, h−1}` of `DS_2` holds `x_{h + t}`.

Thus each `DS_j` occupies `R_j = ⌈h / w⌉` blocks: for `b ∈ {0, …, R_j − 2}`, block `b` holds bits `[b·w, (b+1)·w)` of
`DS_j`; the final block `b = R_j − 1` holds bits `[(R_j − 1)·w, h)` in its low positions, and positions `≥ h` read as
constant zeros and are not stored (`rules.md` §3).

**Query.** The client receives `i ∈ {0, …, n0 − 1}` as `ℓ = ⌈log₂ n0⌉` binary wires (LSB first). It uses no coins,
performs no gates, sends empty queries `q_1 = q_2 = ε` (`0` bits each), and keeps `i` as its client state.

**Answer.** Server `j ∈ {1, 2}` ignores the empty query, evaluates `R_j = ⌈h / w⌉` read nodes at fixed constant
addresses `0, 1, …, R_j − 1` (constant base, empty offset), and outputs the first `h` bits of their concatenated
outputs as `a_j ∈ {0, 1}^h` (omitting the unused tail positions `≥ h` of block `R_j − 1` by wiring).

**Reconstruction.** The client concatenates `a_1` and `a_2` by wiring to obtain `x = (x_0, …, x_{n0 − 1})` and
selects `x_i` using the 2D tensor-matrix selector of §4.4: splitting `i` by wiring into row `r = i mod 2^kr` (low `kr`
wires) and column `c = ⌊i / 2^kr⌋` (high `ℓ − kr` wires), decoding `r` to a `2^kr`-bit one-hot vector `e`, computing
for each column `c ∈ {0, …, C_col − 1}` the inner product `y_c = ⊕_{u=0}^{m_c − 1} (e_u ∧ x_{c·R_row + u})` (where
`m_c = min(R_row, n0 − c·R_row)`), and selecting `y_{col}` with an `M(C_col, 1)` binary multiplexer tree driven by
`col`.

## 2. Correctness

Fix any database `x ∈ {0, 1}^{n0}` and any index `i ∈ {0, …, n0 − 1}`.
- By the layout of `DS_1` and `DS_2`, `a_1 = (x_0, …, x_{h−1})` and `a_2 = (x_h, …, x_{2h−1})`, so `a_1 || a_2 = x`.
- Write `i = c*·R_row + r*` with `r* = i mod 2^kr ∈ [0, R_row)` and `c* = ⌊i / 2^kr⌋ ∈ [0, C_col)`.
- Stage 1 computes `e_u = [u = r*]` for every `u ∈ [0, R_row)`.
- For column `c*`, we have `0 ≤ r* < m_{c*}`, so `e_{r*} = 1` and `e_u = 0` for all `u ≠ r*`. Hence
  `y_{c*} = ⊕_{u=0}^{m_{c*} − 1} (e_u ∧ x_{c*·R_row + u}) = x_{c*·R_row + r*} = x_i`.
- Stage 3 (`M(C_col, 1)` multiplexer tree) selects `y_{c*}` on input `col = c* < C_col`, outputting `x_i`.

There are no random coins and no failure events: correctness is perfect (`ε_c = 0`).

## 3. Privacy

For each server `j ∈ {1, 2}`, the query `q_j` is the fixed empty string `ε` of length `0` for every index
`i ∈ {0, …, n0 − 1}`. Both servers are deterministic and their data structures `DS_j` depend only on `x`. Hence the
statistical distance between server `j`'s complete views for any two indices `i, i'` is identically `0`: privacy is
perfect (`ε_p = 0`).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = 0`, `S_j = h`

`Preprocess_1` wires database inputs `x_0, …, x_{h−1}` directly to `DS_1`, and `Preprocess_2` wires `x_h, …, x_{2h−1}`
directly to `DS_2`. Zero gates are used (`G_P,1 = G_P,2 = 0`), and `S_1 = S_2 = h` bits are stored on each server.

### 4.2 Answer: `G_A,j = 0`, `R_j = B_j = ⌈h / w⌉`, `U_j = h`, `C_q,j = 0`, `C_a,j = h`

Server `j` has `R_j = ⌈h / w⌉` read nodes with hard-wired constant addresses `0, 1, …, R_j − 1` (each strictly below
`⌈S_j / w⌉ = R_j`), requiring `0` address gates. The addresses are pairwise distinct on every execution, so
`B_j = R_j = ⌈h / w⌉` and there are no static duplicate reads. Outputting the `h` bits `[0, h)` of the read outputs
is wiring (`G_A,j = 0`, `C_a,j = h`). Every stored bit `t ∈ [0, h)` of `DS_j` enters `a_j` and feeds a gate in
`Reconstruct`, so `U_j = h = S_j`; no stored bit or answer bit is padding.

### 4.3 Query: `G_Q = 0`

`Query` forwards the `ℓ` wires of `i` as client state and emits empty queries `q_1, q_2` (`G_Q = 0`, `C_q,1 = C_q,2 = 0`).

### 4.4 Reconstruction: `G_R = T_full(kr) + 2·n0 + 2·C_col − 3`

Let `R_row = 2^kr` and `C_col = ⌈n0 / R_row⌉`. Because `n0 = 2h` is even and `R_row = 2^kr` is even (`kr ≥ 2`), the
number of entries in the final column is `m_{C_col − 1} = n0 − (C_col − 1)·R_row ∈ {2, 4, …, R_row}`, which is always
at least `2`. All earlier columns have `m_c = R_row ≥ 4` entries. The circuit has three stages:

- **Stage 1 — Balanced tensor 1-hot decoder `build_full_decoder(row)` (`T_full(kr)` gates).**
  Given `k` input wires `b_0, …, b_{k−1}` (LSB first):
  - For `k = 1`, return the signed literals `[(b_0, 1), (b_0, 0)]` (representing `¬b_0` and `b_0` without emitting a
    standalone NOT gate).
  - For `k ≥ 2`, split into `lo = b[0..k_1 − 1]` (`k_1 = ⌊k / 2⌋`) and `hi = b[k_1..k − 1]` (`k_2 = k − k_1`),
    recursively build `2^{k_1}` literals `L` and `2^{k_2}` literals `H`, and for each `(v, u) ∈ [2^{k_2}] × [2^{k_1}]`
    emit one two-input gate computing `(L[u] ∧ H[v])` with any leaf negations from `k_1 = 1` or `k_2 = 1` absorbed
    directly into the 4-bit truth table of that gate (outputting positive literal `(wire, 0)`).

  *Exact gate count:* By induction on `k ≥ 2`, every literal returned for `k ≥ 2` is a fresh positive gate wire on a
  distinct pair of input wires `(wl, wh)` (from disjoint input subsets `lo` and `hi`), no two gates merge, no
  standalone NOT gate is ever emitted, and the gate count is exactly `T_full(k) = (0 if k_1 = 1 else T_full(k_1)) +
  (0 if k_2 = 1 else T_full(k_2)) + 2^k`. Because `R_row = 2^kr < n0`, every value `r ∈ [0, 2^kr)` occurs for valid
  indices `i ∈ [0, n0)` (in fact `i = r < n0`), so every gate in Stage 1 is non-constant and output-level
  ODC-irredundant over `[0, n0)`.

- **Stage 2 — Column inner products (`2·n0 − C_col` gates).**
  For each column `c ∈ {0, …, C_col − 1}`, let `m_c = min(R_row, n0 − c·R_row) ≥ 2`. Compute
  `p_{c, u} = e_u ∧ x_{c·R_row + u}` for `u = 0, …, m_c − 1` (`m_c` AND gates), and combine them via a chain of
  `m_c − 1` XOR gates: `acc_0 = p_{c, 0}`, `acc_u = acc_{u−1} ⊕ p_{c, u}` (`u = 1, …, m_c − 1`), setting `y_c = acc_{m_c − 1}`.
  Across all `C_col` columns, Stage 2 uses `Σ_c m_c = n0` AND gates and `Σ_c (m_c − 1) = n0 − C_col` XOR gates, for
  `2·n0 − C_col` gates total. Because `m_c ≥ 2` for every column (including the last column, since both `n0` and
  `2^kr` are even), when `col = c` the row index `r` takes at least two distinct values (`0` and `1`), so every
  `e_u` takes both `0` and `1` on column `c` and every `x_{c·R_row + u}` is an independent database input. No gate
  collapses to a constant or an input wire.

- **Stage 3 — Column multiplexer tree `M(C_col, 1)` (`3·(C_col − 1)` gates).**
  Apply the reference binary multiplexer tree `build_mux_tree` on `(y_0, …, y_{C_col − 1})` with selector wires
  `col = i[kr..ℓ − 1]`. Each of the `C_col − 1` two-way multiplexers `a ⊕ (sel ∧ (a ⊕ b))` uses `3` gates, for
  `3·(C_col − 1)` gates total. Every subtree pair combined at level `t` has non-empty left and right index sets inside
  `[0, C_col)`, so both selector values `0` and `1` occur on valid indices `i ∈ [0, n0)`, and the `y_c` are
  independent across databases.

Combining Stages 1–3 gives exact gate count

    G_R = T_full(kr) + (2·n0 − C_col) + 3·(C_col − 1) = T_full(kr) + 2·n0 + 2·C_col − 3.

**Small-case hand check and exhaustive verification.**
- Smallest valid parameter `(n0, kr) = (6, 2)`: `h = 3`, `R_row = 4`, `C_col = 2` (`m_0 = 4, m_1 = 2`), `T_full(2) = 4`
  (the four gates `¬i_0 ∧ ¬i_1`, `i_0 ∧ ¬i_1`, `¬i_0 ∧ i_1`, `i_0 ∧ i_1`), Stage 2 uses `6` ANDs + `(3 + 1) = 4` XORs
  (`10` gates), Stage 3 uses `1` MUX (`3` gates): total `4 + 10 + 3 = 17 = 4 + 12 + 4 − 3`.
- Next step `(n0, kr) = (10, 3)`: `R_row = 8`, `C_col = 2` (`m_0 = 8, m_1 = 2`), `T_full(3) = 12`, Stage 2 uses
  `10 + 8 = 18` gates, Stage 3 uses `3` gates: total `12 + 18 + 3 = 33 = 12 + 20 + 4 − 3`.
- `costs.small_case_test()` explicitly constructs `build_full_decoder` (for `k = 2..14`) and `build_reconstruct`
  (for 17 small cases covering odd/even `kr`, `n0 mod 2^kr = 0`, `= 2`, and `> 2`), confirms exact gate counts, and
  exhaustively evaluates ALL `n0 · 2^{n0}` `(index, database)` inputs on 8 small cases up to `n0 = 16`. Moreover,
  `checkers/odc_scan.py` verified `0` single-gate ODC-removable gates across all valid `(i, x)` vectors on `(6, 2)`,
  `(8, 2)`, `(10, 2)`, `(12, 2)`, and `(10, 3)`.

## 5. The cost theorem

Collecting §4, for any even `n0 = 2h` and `kr ≥ 2` with `2^kr < n0`, both servers are identical with `S_j = h`,
`R_j = B_j = ⌈h / w⌉`, `U_j = h`, `G_A,j = 0`, `G_P,j = 0`, `C_q,j = 0`, `C_a,j = h`, and the client has `G_Q = 0`,
`G_R = T_full(kr) + 2·n0 + 2·⌈n0 / 2^kr⌉ − 3`, with perfect correctness and perfect privacy.

At `n = 10^15` with `n0 = 10^15` (`h = 500,000,000,000,000`) and optimal `kr = 25` (`R_row = 33,554,432`,
`C_col = 29,802,323`, `T_full(25) = 33,567,148`):
- `R_j = B_j = ⌈500,000,000,000,000 / 32768⌉ = 15,258,789,063`
- `W = 32768 · 15,258,789,063 = 500,000,000,016,384`
- `S = 500,000,000,000,000` (exact information-theoretic lower bound `⌈n / 2⌉`)
- `C = 500,000,000,000,000`
- `L = 33,567,148 + 2,000,000,000,000,000 + 59,604,646 − 3 = 2,000,000,093,171,791`
- `P = 500,000,000,000,000` (exact information-theoretic lower bound `⌈n / 2⌉`)

## 6. Native points

`costs.py` declares 16 native points, one at each grid size `n0 = 10^k` (`k = 9, …, 24`) with the exact
client-work-minimizing `kr = optimal_kr(10^k)`. At `n = 10^15`, `n1e15_kr25` (`n0 = 10^15, kr = 25`) pads trivially
with zero overhead and achieves the exact global minimum on both `S` and `P`. No direct sums are nominated.

## 7. Relation to published work

- **Source.** Trivial full-download PIR split equally across two servers achieves the information-theoretic storage
  floor `S_1 + S_2 = n` (Chor–Goldreich–Kushilevitz–Sudan 1995 baseline; noted in `rules.md` §4.2–§4.3). The
  `2n + O(√n)` Boolean multiplexer upper bound over `B_2` follows the classical Lupanov / Red'kin / Paul matrix-selection
  construction (improving over the `3(n − 1)` binary multiplexer tree by 33.3%).
- **What is new here.** Exact concrete circuit specification in the rev 6.4 4 KiB block + `B_2` gate model, absorbing
  leaf negations in the balanced tensor 1-hot decoder `build_full_decoder` and exploiting the evenness of `n0 = 2h`
  and `2^kr` so that every column has `≥ 2` entries and the entire circuit is provably and mechanically 0-ODC
  irredundant with an exact closed-form gate count.
