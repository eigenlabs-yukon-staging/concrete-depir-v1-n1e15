# Symmetrized Even-Odd Hadamard Two-Server PIR (`eoh-4KiB`)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every parameter `k ∈ {1, 3} ∪ {2^d : d ≥ 2}` and
> block size `w = 32768` (4 KiB records), we construct a perfectly correct, perfectly private two-server PIR scheme
> on `n0 = 2·k·w` bits storing `(2^k − 1)·w` bits per server and making only `R = 2` block reads per server (`R = 1`
> for `k = 1`). Every circuit (`Preprocess`, `Query`, `Answer`, `Reconstruct`) has an exact closed-form gate count
> with zero procedure-defined counts and zero §5 padding.

Notation. `w = 32768 = 2^{15}`. `[m] = {0, …, m − 1}`. All bit arithmetic is over F₂ (`⊕` is XOR, `¬` is NOT). For
`u ∈ {0, 1}^{k − 1}`, `int(u) = Σ_{t=0}^{k − 2} u_t 2^t` and `parity(u) = ⊕_{t=0}^{k − 2} u_t`.

## 0. The theorem

**Theorem.** Let `k ∈ {1, 3} ∪ {2^d : d ≥ 2}` and `w = 32768`. There is a two-server PIR scheme for databases of
`n0 = 2·k·w` bits, with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits
have exact costs:

- **Case `k = 1` (split half-download primitive, `n0 = 2w`):**
  For each server `j ∈ {1, 2}`: `S_j = w`, `R_j = B_j = 1`, `U_j = w`, `G_A,j = G_P,j = C_q,j = 0`, `C_a,j = w`;
  and for the client: `G_Q = 0`, `G_R = 6w − 3`.

- **Case `k ∈ {3} ∪ {2^d : d ≥ 2}` (`n0 = 2·k·w`):**
  For each server `j ∈ {1, 2}`:

| Quantity | Exact value |
|---|---|
| `S_j` (bits stored) | `(2^k − 1)·w` |
| `R_j` (read nodes) | `2` |
| `B_j` (distinct blocks read) | `2` |
| `U_j` (distinct stored bits used) | `2w` |
| `G_A,j` (answer gates) | `2k − 3` |
| `G_P,j` (preprocessing gates) | `(5·2^{k − 2} − k − 2)·w` |
| `C_q,j`, `C_a,j` (message lengths) | `2(k − 1)`, `2w` |

and, for the client,

    G_Q = 6k − 9,
    G_R = 10w + 2k − 1.

## 1. The scheme

### 1.1 Case `k = 1` (`n0 = 2w`)

Split the database into two `w`-bit blocks `X_0` (stored on server 1, `S_1 = w`) and `Y_0` (stored on server 2,
`S_2 = w`). The index `i ∈ [2w]` arrives as 16 wires: `c = i[0..14] ∈ [w]` and `b = i[15] ∈ {0, 1}`. The client
sends empty queries (`C_q,j = 0`, `G_Q = 0`). Server 1 reads and sends `X_0`; server 2 reads and sends `Y_0`
(`R_j = B_j = 1`, `U_j = C_a,j = w`, `G_A,j = G_P,j = 0`). The client selects bit `c` from `X_0` and `Y_0` and
multiplexes by `b` to output `x_i`.

### 1.2 Case `k ∈ {3} ∪ {2^d : d ≥ 2}` (`n0 = 2·k·w`)

**Index.** Since `2w = 2^{16}`, the index `i ∈ [2·k·w]` decomposes by pure wiring (`0` gates) into:
- `c = i[0..14] ∈ [w]` (bit offset inside a 4 KiB block),
- `b = i[15] ∈ {0, 1}` (half selector: `b = 0` for Half A, `b = 1` for Half B),
- `r = i[16 .. 16 + d − 1] ∈ [k]` where `d = ⌈log₂ k⌉` (block index within the half).

Partition the database into `2k` blocks of `w` bits: Half A consists of `X_0, …, X_{k − 1} ∈ {0, 1}^w` (indices
with `b = 0`, where bit `c` of `X_r` is `x_{2wr + c}`), and Half B consists of `Y_0, …, Y_{k − 1} ∈ {0, 1}^w`
(indices with `b = 1`, where bit `c` of `Y_r` is `x_{2wr + w + c}`).

**Stored structures (`S_1 = S_2 = (2^k − 1)·w`).** Every even-weight vector `u ∈ {0, 1}^k` is determined uniquely by
its low `k − 1` bits `u_lo ∈ {0, 1}^{k − 1}` via `u_{k − 1} = parity(u_lo)`, and `u = 0^k ⇔ u_lo = 0^{k − 1}`.
Every odd-weight vector `v ∈ {0, 1}^k` is determined uniquely by its low `k − 1` bits `v_lo ∈ {0, 1}^{k − 1}` via
`v_{k − 1} = 1 ⊕ parity(v_lo)` (all `2^{k − 1}` odd-weight vectors are non-zero).

- **Server 1** stores `(2^{k − 1} − 1) + 2^{k − 1} = 2^k − 1` blocks (`S_1 = (2^k − 1)·w` bits):
  - *Table `A_1`* (blocks `0, …, 2^{k − 1} − 2`): for each non-zero `u_lo ∈ {0, 1}^{k − 1} \ {0^{k − 1}}`, store the
    even-weight XOR `E_X(u_lo) = (⊕_{t=0}^{k − 2} u_t X_t) ⊕ (parity(u_lo)·X_{k − 1})` at block address
    `int(¬u_lo) = (2^{k − 1} − 1) − int(u_lo) ∈ [0, 2^{k − 1} − 2]`.
  - *Table `B_1`* (blocks `2^{k − 1} − 1, …, 2^k − 2`): for each `v_lo ∈ {0, 1}^{k − 1}`, store the odd-weight XOR
    `O_Y(v_lo) = (⊕_{t=0}^{k − 2} v_t Y_t) ⊕ ((1 ⊕ parity(v_lo))·Y_{k − 1})` at block address
    `(2^{k − 1} − 1) + int(v_lo)`.
- **Server 2** stores the exact role-swapped layout (`S_2 = (2^k − 1)·w` bits):
  - *Table `A_2`* (blocks `0, …, 2^{k − 1} − 1`): odd-weight XOR `O_X(u_lo)` at block address `int(u_lo)`.
  - *Table `B_2`* (blocks `2^{k − 1}, …, 2^k − 2`): non-zero even-weight XOR `E_Y(v_lo)` at block address
    `2^{k − 1} + int(¬v_lo)`.

**Query.** Let `e_r ∈ {0, 1}^{k − 1}` be the indicator vector with `(e_r)_t = [r = t]` for `t ∈ {0, …, k − 2}` (so
`e_{k − 1} = 0^{k − 1}`). The client draws `2(k − 1)` independent fair coins `u_lo, v_lo ∈ {0, 1}^{k − 1}`, computes
- `u_lo^{(2)} = u_lo ⊕ ((1 ⊕ b)·e_r)`,
- `v_lo^{(1)} = v_lo ⊕ (b·e_r)`,

sends `q_1 = (u_lo, v_lo^{(1)})` to server 1 and `q_2 = (u_lo^{(2)}, v_lo)` to server 2 (`C_q,1 = C_q,2 = 2(k − 1)`
bits), and keeps `(b, c, u_lo, v_lo)`.

**Answer.**
- Server 1 computes `nz = ∨_{t=0}^{k − 2} u_t` and `addr_t = (¬u_t) ∧ nz` for `t = 0, …, k − 2`. It reads block
  `int(addr)` from Table `A_1` (base `0`) and block `int(v_lo^{(1)})` from Table `B_1` (base `2^{k − 1} − 1`), and
  returns both blocks (`A_1, B_1`, `2w` bits).
- Server 2 reads block `int(u_lo^{(2)})` from Table `A_2` (base `0`), computes `nz = ∨_{t=0}^{k − 2} v_t` and
  `addr_t = (¬v_t) ∧ nz`, reads block `int(addr)` from Table `B_2` (base `2^{k − 1}`), and returns both blocks
  (`A_2, B_2`, `2w` bits).

**Reconstruction.** The client computes `nz_u = ∨_{t=0}^{k − 2} u_t`, `nz_v = ∨_{t=0}^{k − 2} v_t`, extracts bit `c`
from each of the four received blocks (`a_1 = A_1[c], a_2 = A_2[c], b_1 = B_1[c], b_2 = B_2[c]`), selects
`ev = b ? b_2 : a_1`, `od = b ? b_1 : a_2`, `nz = b ? nz_v : nz_u`, and outputs `od ⊕ (nz ∧ ev)`.

## 2. Correctness

Case `k = 1` is immediate (`b ? Y_0[c] : X_0[c] = x_i`). Now fix `k ∈ {3} ∪ {2^d : d ≥ 2}`, any database `(X, Y)`,
any index `(b, r, c)`, and any coins `(u_lo, v_lo)`.

**Lemma 1 (Address validity and even-table read).** For any `u_lo ∈ {0, 1}^{k − 1}`, let `nz = ∨_{t=0}^{k − 2} u_t`
and `addr_t = (¬u_t) ∧ nz`. If `u_lo ≠ 0^{k − 1}`, then `nz = 1`, `addr = ¬u_lo`, and
`int(addr) = (2^{k − 1} − 1) − int(u_lo) ∈ [0, 2^{k − 1} − 2]`, so Table `A_1` returns `E_X(u_lo)`. If
`u_lo = 0^{k − 1}`, then `nz = 0` and `int(addr) = 0 ∈ [0, 2^{k − 1} − 2]` (a valid block of Table `A_1`, since
`2^{k − 1} − 1 ≥ 3`), and `nz ∧ A_1[c] = 0 = E_X(0^{k − 1})[c]`. Thus in **every** case, `nz_u ∧ A_1[c] = E_X(u_lo)[c]`,
and symmetrically `nz_v ∧ B_2[c] = E_Y(v_lo)[c]`. ∎

**Lemma 2 (Bit recovery).** Suppose `b = 0` (target `X_r[c]`). Then `ev = A_1[c]`, `od = A_2[c] = O_X(u_lo ⊕ e_r)[c]`,
and `nz = nz_u`. Let `u^{(1)} = (u_lo, parity(u_lo))` (even weight) and
`u^{(2)} = (u_lo ⊕ e_r, 1 ⊕ parity(u_lo ⊕ e_r))` (odd weight).
- If `r < k − 1`: `e_r` has Hamming weight `1`, so `parity(u_lo ⊕ e_r) = 1 ⊕ parity(u_lo)`, hence
  `1 ⊕ parity(u_lo ⊕ e_r) = parity(u_lo)`. Thus `u^{(1)} ⊕ u^{(2)} = (e_r, 0) = 1_{{r}}` in `{0, 1}^k`.
- If `r = k − 1`: `e_r = 0^{k − 1}`, so `u^{(2)} = (u_lo, 1 ⊕ parity(u_lo))`, hence
  `u^{(1)} ⊕ u^{(2)} = (0^{k − 1}, 1) = 1_{{k − 1}}` in `{0, 1}^k`.
In both cases, by Lemma 1 and linearity over F₂:
`od ⊕ (nz ∧ ev) = O_X(u_lo ⊕ e_r)[c] ⊕ E_X(u_lo)[c] = (⊕_{t: u^{(2)}_t = 1} X_t[c]) ⊕ (⊕_{t: u^{(1)}_t = 1} X_t[c]) = X_r[c]`.
The case `b = 1` is identical with `(Y, v_lo, B_2, B_1)` in place of `(X, u_lo, A_1, A_2)`, yielding `Y_r[c]`. Thus
correctness is perfect (`ε_c = 0`). ∎

## 3. Privacy

For `k = 1`, queries are empty, so privacy is trivial. For `k ∈ {3} ∪ {2^d : d ≥ 2}` and any fixed `(b, r)`:
- Server 1 sees `q_1 = (u_lo, v_lo ⊕ (b·e_r))`. Since `(u_lo, v_lo)` is uniform on `{0, 1}^{2(k − 1)}` and `b·e_r` is
  a fixed vector in `{0, 1}^{k − 1}`, `q_1` is strictly uniform on `{0, 1}^{2(k − 1)}`.
- Server 2 sees `q_2 = (u_lo ⊕ ((1 ⊕ b)·e_r), v_lo)`, which is likewise strictly uniform on `{0, 1}^{2(k − 1)}`.
Since servers use no coins and answers are deterministic functions of `(DS_j, q_j)`, each server's view has the exact
same distribution for every index `i`: privacy is perfect (`ε_p = 0`).

## 4. Circuits, exact gate counts, and absence of §5 padding

Every gate has at most two inputs (cost 1); wires, fan-out, constants, and constant read bases are free.

### 4.1 Helper: Full binary decoder `T_full(d) = 2^{d + 1} − 4` (`d ≥ 2`)

Given `d ≥ 2` input wires `x_0, …, x_{d − 1}`: level 2 forms the 4 minterms `¬x_1 ∧ ¬x_0`, `¬x_1 ∧ x_0`,
`x_1 ∧ ¬x_0`, `x_1 ∧ x_0` (`4` gates, no standalone NOTs). Each subsequent level `ℓ = 2, …, d − 1` multiplies each of
the `2^ℓ` current minterms `m` by `¬x_ℓ` (table `0b0100`) and `x_ℓ` (AND), using `2^{ℓ + 1}` gates. Total gates:
`4 + 8 + … + 2^d = 2^{d + 1} − 4`. Every gate computes a distinct non-constant minterm on `{0, 1}^d` and is
output-level ODC-irredundant.

### 4.2 Preprocessing: `G_P,j = (5·2^{k − 2} − k − 2)·w` (`0` for `k = 1`)

For `k = 1`, each server stores raw input bits (`G_P,j = 0`). For `k ∈ {3} ∪ {2^d : d ≥ 2}`, the `w` bit positions
are preprocessed identically and independently. On one bit-slice `(X_0, …, X_{k − 1}, Y_0, …, Y_{k − 1})`:
- **Even table (`2^{k − 1} − 1` gates):** For each non-empty even subset `S ⊆ [k]` in increasing order of `|S|`:
  if `|S| = 2`, compute `X_a ⊕ X_b` (`1` XOR gate); if `|S| ≥ 4` with largest two elements `a < b`, compute
  `E[S \ {a, b}] ⊕ E[{a, b}]` (`1` XOR gate, where both inputs are already-computed even subsets). Exactly `1` gate
  per output: `2^{k − 1} − 1` gates.
- **Odd table (`3·2^{k − 2} − k − 1` gates):** Build all `2^{k − 1} − 1` non-empty subsets `S ⊆ [k − 1]` of
  `Y_0, …, Y_{k − 2}`: singletons are input wires (`0` gates); each `|S| ≥ 2` computes `sub[S \ {max S}] ⊕ Y_{max S}`
  (`1` XOR gate), giving `(2^{k − 1} − 1) − (k − 1) = 2^{k − 1} − k` gates. Output `Y_{k − 1}` (`0` gates), every
  odd-sized `sub[S]` (`0` extra gates), and `sub[S] ⊕ Y_{k − 1}` for each of the `2^{k − 2} − 1` non-empty even-sized
  `S ⊆ [k − 1]` (`2^{k − 2} − 1` gates). Total: `(2^{k − 1} − k) + (2^{k − 2} − 1) = 3·2^{k − 2} − k − 1` gates.

Sum per bit-slice: `(2^{k − 1} − 1) + (3·2^{k − 2} − k − 1) = 5·2^{k − 2} − k − 2` XOR gates, times `w` copies gives
`G_P,j = (5·2^{k − 2} − k − 2)·w`. Every gate computes a distinct linear combination of inputs and feeds at least one
distinct stored output bit; every stored block is non-zero and read with probability `≥ 2^{1 − k}` on every query
(no §5 padding).

### 4.3 Query: `G_Q = 6k − 9` (`0` for `k = 1`)

For `k = 1`, `G_Q = 0`. For `k ∈ {3} ∪ {2^d : d ≥ 2}`:
- **Index indicator `e_r[0..k − 2]` (`2k − 5` gates):**
  - When `k = 3`, `r ∈ {0, 1, 2}` has 2 wires `(r_0, r_1)` with `(1, 1)` unreachable, so `e_r[0] = ¬r_1 ∧ ¬r_0` (`1` NOR
    gate) and `e_r[1] = r_0` (`0` gates, pure wire): `1 = 2·3 − 5` gate.
  - When `k = 2^d` (`d ≥ 2`), build `T_full(d)` (`2^{d + 1} − 4` gates) on `r_0, …, r_{d − 1}` and omit only the single
    final leaf `2^d − 1` (its parent `1^{d − 1}` still feeds leaf `2^d − 2 = k − 2`, so every earlier gate remains live):
    `2^{d + 1} − 5 = 2k − 5` gates.
- **Masking and one-time-pad XOR (`4(k − 1)` gates):** For each `t = 0, …, k − 2`, compute
  `m_{u,t} = e_r[t] ∧ ¬b` (table `0b0100`, `1` gate), `m_{v,t} = b ∧ e_r[t]` (`1` AND gate),
  `u_t^{(2)} = u_t ⊕ m_{u,t}` (`1` XOR gate), and `v_t^{(1)} = v_t ⊕ m_{v,t}` (`1` XOR gate): `4(k − 1)` gates.

Total: `(2k − 5) + 4(k − 1) = 6k − 9` gates. Every output bit of `q_1` and `q_2` is an independent uniform bit (no
duplicate message bits).

### 4.4 Answer: `G_A,j = 2k − 3`, `R_j = B_j = 2`, `U_j = 2w` (`0, 1, 1, w` for `k = 1`)

For `k = 1`, each server performs one constant-address read (`G_A,j = 0, R_j = B_j = 1, U_j = w`). For
`k ∈ {3} ∪ {2^d : d ≥ 2}`, the even-table address circuit computes `nz = u_0 ∨ u_1 ∨ … ∨ u_{k − 2}` (`k − 2` OR gates)
and `addr_t = nz ∧ ¬u_t` (table `0b0100`, `k − 1` gates), totaling `2k − 3` gates; the odd-table read uses the raw
query bits with a constant base (`0` gates). Because the even and odd tables occupy disjoint block ranges, the two
reads always target distinct blocks (`B_j = R_j = 2`), and every returned bit is used on valid executions (`U_j = 2w`).

### 4.5 Reconstruction: `G_R = 10w + 2k − 1` (`6w − 3` for `k = 1`)

- **Case `k = 1`:** Decode `c ∈ [w]` (`15` bits) via `T_full(15) = 2w − 4` gates, select bit `c` from `X_0` and `Y_0`
  via `∨_{t=0}^{w − 1} (e_c[t] ∧ X_0[t])` (`2w − 1` gates each), and multiplex by `b` (`3` gates):
  `(2w − 4) + 2(2w − 1) + 3 = 6w − 3` gates.
- **Case `k ∈ {3} ∪ {2^d : d ≥ 2}`:**
  - `nz_u = ∨_{t=0}^{k − 2} u_t` (`k − 2` OR gates) and `nz_v = ∨_{t=0}^{k − 2} v_t` (`k − 2` OR gates): `2k − 4` gates.
  - Decode `c ∈ [w]` via `T_full(15) = 2w − 4` gates.
  - Select bit `c` from each of `A_1, A_2, B_1, B_2` via `∨_{t=0}^{w − 1} (e_c[t] ∧ blk[t])`: `4·(2w − 1) = 8w − 4` gates.
  - Three 3-gate multiplexers `ev = MUX(b, a_1, b_2)`, `od = MUX(b, a_2, b_1)`, `nz = MUX(b, nz_u, nz_v)` (`9` gates),
    followed by `od ⊕ (nz ∧ ev)` (`2` gates): `11` gates.
  Total: `(2k − 4) + (2w − 4) + (8w − 4) + 11 = 10w + 2k − 1` gates.

**Small-case & ODC verification (`rules.md` §5, §8.5).** `costs.small_case_test()` builds all four circuits explicitly,
verifies every closed-form gate count at `k ∈ {1, 3, 4, 8}` (`w ∈ {4, 8}`), and exhaustively verifies end-to-end PIR
correctness and exact 1-server query uniformity over all `(b, r, c)` and all `(u_lo, v_lo)` at `k ∈ {1, 3, 4}` (`w = 4`).
In addition, `checkers/odc_scan.py` verified `0` ODC-removable gates and `0` absorbable NOTs on `Preprocess`, `Query`,
and `Answer` exhaustively at `k = 3, 4`, and on `Reconstruct` (`k = 3, w = 4`) across `8,192` random input vectors.

## 5. Cost theorem and headline records at `n = 10^{15}`

Collecting §4 establishes the exact theorem of §0. At `n = 10^{15}`, `eoh-4KiB` sets new low-storage records across
all three tight storage budgets `S ≤ 2n`, `S ≤ 1.1n`, and `S ≤ 1.0n`:

1. **`S ≤ 2n` (headline candidate: `copies` of `eoh_k4`, `k_copies = ⌈10^{15} / 262144⌉ = 3,814,697,266`):**
   - `W = 250,019,073,510,906` (`2.500 × 10^{14}`, `2.00×` lower than Split Full-Download!)
   - `S = 1,875,000,000,184,320` (`1.875 n ≤ 2 n`)
   - `C = 250,000,000,024,582` (`2.00×` lower than Split Full-Download)
   - `L = 1,250,038,147,095,552` (`1.60×` lower than Split Full-Download)
   - `P = 3,625,000,000,356,352` (`3.625 n`)
2. **`S ≤ 1.1n` (nominated direct sum `4,577,636,718 * eoh_k3 + 1,525,878,909 * eoh_k1`):**
   - `W = 350,013,732,951,114` (`30.0%` lower than Split Full-Download), `S = 1,099,999,999,918,080` (`1.100 n ≤ 1.1 n`),
     `C = 350,000,000,040,964`, `L = 1,800,036,621,388,890`, `P = 1,849,999,999,795,200`.
3. **`S ≤ 1.0n` (nominated direct sum `3,814,697,265 * eoh_k3 + 3,814,697,268 * eoh_k1`):**
   - `W = 375,011,444,128,659` (`25.0%` lower than Split Full-Download), `S = 999,999,999,934,464` (`1.000 n ≤ 1.0 n`),
     `C = 375,000,000,036,868`, `L = 2,000,030,517,840,500`, `P = 1,624,999,999,832,064`.

## 6. Native points and nominated direct sums

`costs.py` declares the 4 native points `eoh_k1`, `eoh_k3`, `eoh_k4`, and `eoh_k8`, and nominates the `S ≤ 1.1n` and
`S ≤ 1.0n` direct sums for `k = 15` in `NOMINATED_DIRECT_SUMS` and in the `"direct_sums"` output of `mode = "size"`.

## 7. Relation to published work

- **Source.** Classical Chor–Goldreich–Kushilevitz–Sudan (1995) linear two-server PIR stores the full Hadamard table
  (`2^k` blocks on each server, `S/n = 2^k/k`). Coded-database PIR (Fazeli–Vardy–Yaakobi 2015; Blackburn–Etzion 2017)
  studied storage-work trade-offs via partitioning linear combinations across servers.
- **What is new here.** An exact, concrete, zero-padding two-server symmetrized even-odd Hadamard construction at
  4 KiB block granularity that eliminates the zero vector completely via the `(2k − 3)`-gate complement-masked address
  circuit (`addr_t = nz ∧ ¬u_t`), eliminates query overhead for coordinate `k − 1` by using parity flips on the final
  coordinate, gives an exact closed-form `(5·2^{k − 2} − k − 2)·w` preprocessing circuit and `(6k − 9)`-gate query
  circuit across `k ∈ {3} ∪ {2^d : d ≥ 2}`, and achieves exact `2.00×` (`S ≤ 2n`), `30.0%` (`S ≤ 1.1n`), and `25.0%`
  (`S ≤ 1.0n`) server-work reductions below split full-download at `n = 10^{15}`.
