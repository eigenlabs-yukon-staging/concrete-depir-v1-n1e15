# Part A: Antipodal One's-Complement Finite Differences (`afd_m19D9`)

# Antipodal One's-Complement Finite-Difference Two-Server PIR (`antipodal-fd-1c-4KiB`) — `afd_m19D9` Component at `n = 10^{15}`

> Written against `rules.md` revision 6.4, sections 2 to 8.
> By replacing binary `F_2` subset-zeta evaluation on `{0, 1}^m` with signed homogeneous degree-`D` multilinear
> polynomial evaluation on `{-1, +1}^m` over the odd-modulus one's-complement ring `Z_{2^B − 1}` (`B = w = 32768`,
> `w_eff = B − 1 = 32767` payload bits per 4 KiB record), odd-degree antipodal symmetry `F(−y) = −F(y) (mod 2^B − 1)`
> **halves per-server storage (`S_j = w · 2^{m − 1}`) for every odd-degree `(m, D)` (`3 ≤ D ≤ (m − 1)/2`)** at `99.997%`
> binary packing efficiency and zero-gate cyclic-shift division by `2^D`, while keeping the exact same `V(m, (D − 1)/2)`
> Hamming-ball read count as binary finite differences.
> Every cost below is exact for the circuits constructed in `costs.py`.

Notation. `w = B = 32768 = 2^{15}`, `w_eff = B − 1 = 32767`, `M = 2^B − 1`. `C(a, b)` is the binomial coefficient
(`0` when `b < 0` or `b > a`), `V(m, r) = Σ_{s=0..r} C(m, s)`, `[m] = {0, …, m − 1}`. All gate counts use the
standard 2-input Boolean gate basis (cost 1 per gate; wires, fan-out, and constants are free).

## 0. The theorem

**Theorem.** Let `m, D` be integers with `D` odd and `3 ≤ D ≤ (m − 1)/2`, put `r = (D − 1)/2`, and let `B = w = 32768`.
There is a two-server PIR scheme `afd_m{m}D{D}` for databases of `n_0 = (B − 1) · C(m, D)` bits, with perfect
correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits have, for each server `j ∈ {1, 2}`:

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `w · 2^{m − 1}` |
| `R_j` (read nodes) | `V(m, r)` |
| `B_j` (distinct blocks read) | `V(m, r)` |
| `U_j` (distinct stored bits used) | `w · V(m, r)` |
| `G_A,j` (answer gates) | `m − 1` |
| `G_P,j` (preprocessing gates) | `(11B − 18)·n_{11} + (13B − 15)·(n_{12} + n_{21}) + (13B − 8)·n_{22}` |
| `C_q,j`, `C_a,j` (message lengths) | `m − 1`, `w · V(m, r)` |

and, for the client:

    G_Q = Q_afd(m, D, B),
    G_R = Σ_{s=2..r} C(m, s) + (2m − 2) + (18 · V(m, r) − 6) · B − 8 · V(m, r) − 5,

where `(n_{11}, n_{12}, n_{21}, n_{22})` are the exact Pascal-triangle butterfly counts of §4.1 and
`Q_afd(m, D, B)` is the exact gate count of the uniform query circuit `build_afd_query(m, D, B)` of §4.3
(`divmod_constant(i, B − 1)` + `build_unrank(s, m, D)` + `2(m − 1)` antipodal-shift XORs), computed deterministically
by `costs.py`.

## 1. The scheme

**Index.** Input `i ∈ [0, n_0)` (`l = ⌈log_2 n_0⌉` wires) is divided by `B − 1 = 32767` via `divmod_constant` to
obtain the colex subset rank `s = ⌊i / (B − 1)⌋ ∈ [0, C(m, D))` and payload bit position `c = i mod (B − 1) ∈ [0, B − 2]`.
Rank `s` names the `s`-th `D`-subset `S ⊆ [m]` in colex order.

**Polynomial over `Z_M`.** Pack the database as `C(m, D)` unsigned `(B − 1)`-bit integers `x_T ∈ [0, 2^{B − 1} − 1] ⊂ Z_M`
(bit `c` of `x_T` is `x_{(B − 1)·rank(T) + c}`), and define the homogeneous degree-`D` multilinear polynomial

    F(y_0, y_1, …, y_{m − 1}) = Σ_{|T| = D} x_T · Π_{p ∈ T} y_p  (mod M),    y ∈ {-1, +1}^m.

Because `D` is odd, `F(−y) = (−1)^D F(y) = −F(y) (mod M)`.

**Stored structure (both servers identical, `S_j = w · 2^{m − 1}`).** Each server stores `F(+1, y_1, …, y_{m − 1})`
for every `(y_1, …, y_{m − 1}) ∈ {-1, +1}^{m − 1}` (`2^{m − 1}` blocks of `B = w = 32768` bits). Indexing
`addr ∈ {0, 1}^{m − 1}` maps bit `q = p − 1` (`p ∈ {1, …, m − 1}`) to `y_p = (−1)^{addr_q}`. Any full vector
`q ∈ {0, 1}^m` (representing `y_p = (−1)^{q_p}`) has normalized `(m − 1)`-bit address
`norm(q) = (q_1 ⊕ q_0, …, q_{m − 1} ⊕ q_0)` and satisfies `F(y(q)) ≡ (−1)^{q_0} · Table[norm(q)] (mod M)`.

**Query.** The client computes `(s, c)` from `i`, unranks `s` to `v = 1_S ∈ {0, 1}^m`, samples `m − 1` uniform fair
coins `z = (z_1, …, z_{m − 1}) ∈ {0, 1}^{m − 1}` (fixing `z_0 = 0` without loss of generality), sets
`q_1 = z` (`m − 1` bits) and `q_2 = norm((0, z) ⊕ v)` with bit `p − 1` equal to `z_p ⊕ v_p ⊕ v_0` (`p = 1..m − 1`),
and keeps client state `(v, z, c)`.

**Answer.** Server `j` receives `q_j ∈ {0, 1}^{m − 1}`. For each `E ⊆ [m]` with `|E| ≤ r` in canonical
size-then-lexicographic order, it reads block `Table[q_j ⊕ mask(E)]`, where `mask(E) = 1_{E \ {0}}` if `0 ∉ E`
and `mask(E) = 1_{{1, …, m − 1} \ E}` if `0 ∈ E`. All `V(m, r)` blocks are concatenated (`C_a,j = w · V(m, r)`).

**Reconstruction.** Let `z_S = ⊕_{p=1}^{m − 1} (v_p ∧ z_p)`, `s_{1,base} = z_S`, and `s_{2,base} = z_S XNOR v_0`.
For each `E` (`|E| ≤ r`), let `π_E = [E ⊆ S]` and `pf(E) = (|E| ⊕ [0 ∈ E]) mod 2`. Using `sw_1(E) = s_{1,base}` and
`sw_2(E) = s_{1,base}` if `0 ∈ E` else `s_{2,base}`, the client forms the `2 · V(m, r)` signed-and-masked `B`-bit
words `w_{j,E} = ((A_{j,E} ⊕ (sw_j(E) ⊕ pf(E))^B) ∧ π_E^B)` (omitting `∧ π_∅` since `π_∅ = 1`), reduces them to two
`B`-bit words `(U, W)` via a balanced binary tree of one's-complement adders `_add_1c` (with leaf `(Server 1, ∅)` at
index `0` in the left half and leaf `(Server 2, ∅)` at index `2V − 1` in the right half), cyclically right-shifts
`(U, W)` by `(D − 1) mod B` (zero gates) to `(U', W')`, computes `x_S[0..B − 2]` via `_final_add_2x(U', W')`, and
outputs bit `c` via an exact `(B − 1)`-to-1 binary MUX tree.

## 2. Correctness (`ε_c = 0`)

Fix any database `x`, target `S` (`|S| = D`), `c ∈ [0, B − 2]`, and coins `z ∈ {0, 1}^{m − 1}` (with `z_0 = 0`).

**Lemma 1 (Signed finite difference over `Z_M`).**
`Σ_{U ⊆ S} (−1)^{|U|} F(y((0, z) ⊕ 1_U)) ≡ (−1)^{z_S} · 2^D · x_S (mod M)`.

*Proof.* By linearity it suffices to check one monomial `g(y) = Π_{p ∈ T} y_p` (`|T| = D`). At `y((0, z) ⊕ 1_U)`,
`g(y) = (Π_{p ∈ T} (−1)^{z_p}) · (−1)^{|U ∩ T|}`. Summing `(−1)^{|U| + |U ∩ T|}` over `U ⊆ S` factors as
`Π_{p ∈ S} (1 + (−1)^{1 + [p ∈ T]})`, which vanishes whenever some `p ∈ S \ T`, and equals `2^D` when `T = S`
(since `|S| = |T| = D`). Multiplying by `Π_{p ∈ S} (−1)^{z_p} = (−1)^{z_S}` (as `z_0 = 0`) yields
`(−1)^{z_S} · 2^D · x_S (mod M)`. ∎

**Lemma 2 (Exact coverage, sign alignment, and distinct read addresses).**
1. *Distinctness:* For any `E_1, E_2 ⊆ [m]` with `|E_1|, |E_2| ≤ r`, `mask(E_1) = mask(E_2)` iff `E_1 = E_2` or
   `E_2 = [m] \ E_1`. Since `|E_1| + |E_2| ≤ 2r = D − 1 < m`, the second case is impossible; all `V(m, r)` read
   addresses on each server are pairwise distinct (`B_j = V(m, r)`).
2. *Coverage and signs:* For Server 1 (`q_1 = z`, `U = E`), `norm((0, z) ⊕ 1_E) = q_1 ⊕ mask(E)` and bit 0 is `[0 ∈ E]`,
   so `(−1)^{z_S + |E|} F(y((0, z) ⊕ 1_E)) ≡ (−1)^{z_S ⊕ (|E| ⊕ [0 ∈ E])} Table[q_1 ⊕ mask(E)] = (−1)^{sw_1(E) ⊕ pf(E)} A_{1,E} (mod M)`.
   For Server 2 (`q_2 = norm((0, z) ⊕ 1_S)`, `U = S \ E`, `|U| = D − |E| ≡ 1 ⊕ |E| (mod 2)`), `norm((0, z) ⊕ 1_{S \ E}) = q_2 ⊕ mask(E)`
   and bit 0 is `v_0 ⊕ [0 ∈ E]`. Thus the required sign exponent is `z_S ⊕ 1 ⊕ v_0 ⊕ |E| ⊕ [0 ∈ E] = (z_S XNOR v_0) ⊕ pf(E)`.
   Whenever `0 ∈ E` and `π_E = 1`, we necessarily have `0 ∈ S` (`v_0 = 1`), so `z_S XNOR 1 = z_S = s_{1,base} = sw_2(E)`!
   Since `D = 2r + 1`, every `U ⊆ S` appears exactly once (on Server 1 if `|U| ≤ r`, on Server 2 via `E = S \ U` if `|U| ≥ r + 1`),
   and every inactive term (`π_E = 0`) contributes `0^B`.
   In one's-complement arithmetic, bitwise complement satisfies `¬a ≡ −a (mod M)`, so the `2 · V(m, r)` words satisfy
   `Σ w_{j,E} ≡ 2^D · x_S (mod M)`. ∎

**Lemma 3 (One's-complement adder tree and 5-case final recovery).**
For any `a, b ∈ {0, 1}^B`, `_add_1c(a, b)` computes `s = (a + b) mod 2^B` with carry-out `cy_B = ⌊(a + b)/2^B⌋`,
then outputs `(s + cy_B) mod 2^B` (note `a + b ≤ 2^{B+1} − 2`, so `cy_B = 1 ⇒ s ≤ 2^B − 2` and `s + cy_B` never
overflows bit `B − 1`). Thus `val(_add_1c(a, b)) ≡ val(a) + val(b) (mod M)` identically. By induction over the balanced
binary adder tree, the two root halves `(U, W)` satisfy `U + W ≡ Σ w_{j,E} ≡ 2^D · x_S (mod M)`. Cyclically shifting
`(U, W)` right by `(D − 1) mod B` (multiplication by `2^{−(D − 1)} mod M`) yields `(U', W') ∈ {0, 1}^B × {0, 1}^B`
with `U' + W' ≡ 2 · x_S (mod M)` (`0 ≤ 2 x_S ≤ 2^B − 2`). Put `t = (U' + W') mod 2^B` and
`d_1 = t_0 ∨ (U'_{B−1} ∧ W'_{B−1})`. Checking all 5 cases of `res = (t_{1..B−1} + d_1) mod 2^{B−1}`:
1. `x_S > 0, U' + W' < 2^B`: `U' + W' = 2 x_S` (`t_0 = 0`, `U'_{B−1} ∧ W'_{B−1} = 0`, `d_1 = 0`, `res = x_S`).
2. `x_S > 0, U' + W' ≥ 2^B`: `U' + W' = 2^B + (2 x_S − 1)` (`t_0 = 1`, `d_1 = 1`, `res = (x_S − 1) + 1 = x_S`).
3. `x_S = 0, U' + W' = 0`: `U' = W' = 0^B` (`t_0 = 0`, `U'_{B−1} ∧ W'_{B−1} = 0`, `d_1 = 0`, `res = 0^{B−1} = x_S`).
4. `x_S = 0, U' + W' = 2^B − 1`: `t = 1^B` (`t_0 = 1`, `d_1 = 1`, `res = (1^{B−1} + 1) mod 2^{B−1} = 0^{B−1} = x_S`).
5. `x_S = 0, U' + W' = 2^{B+1} − 2`: `U' = W' = 1^B`, `t = 2^B − 2` (`U'_{B−1} ∧ W'_{B−1} = 1`, `d_1 = 1`, `res = (1^{B−1} + 1) mod 2^{B−1} = 0^{B−1} = x_S`).
Thus `_final_add_2x(U', W')` recovers `x_S[0..B − 2]` identically across all inputs (`ε_c = 0`). ∎

## 3. Privacy (`ε_p = 0`)

The coin string `z ∈ {0, 1}^{m − 1}` is uniform and independent of `i`. Server 1 receives `q_1 = z` (uniform on
`{0, 1}^{m − 1}`). For every fixed `v = 1_S`, Server 2 receives `q_2 = z ⊕ (v_1 ⊕ v_0, …, v_{m − 1} ⊕ v_0)`
(a fixed XOR shift of `z`, hence also uniform on `{0, 1}^{m − 1}`). Thus `ε_p = 0`. ∎

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,1 = G_P,2 = (11B − 18)·n_{11} + (13B − 15)·(n_{12} + n_{21}) + (13B − 8)·n_{22}`

Both servers store the identical table `Table[addr] = F(+1, (−1)^{addr_0}, …, (−1)^{addr_{m − 2}})` computed by
a sparse `(m − 1)`-stage signed Walsh-Hadamard transform over `Z_M`:
- Initialize `state[addr]` at each `addr` of weight `D − 1` (for `S ∋ 0`) or `D` (for `S ∌ 0`) with the single signed
  `(B − 1)`-bit unsigned input `("u", +1, x_S)` (MSB implicitly `0`), and `None` (`0`) elsewhere.
- For stage `q = 0, …, m − 2` and every pair `(addr, addr | 2^q)` with bit `q = 0`:
  - `(None, None)`: skip (`0` gates).
  - `(a_0, None)`: copy `a_0` to both entries (`0` gates).
  - `(None, a_1)`: copy `a_1` to `addr` and negate `a_1` (`0` gates via sign flag on `"u"` or literal polarity flip on `"f"`).
  - **Both non-empty (`a_0` holds `c_0` monomials, `a_1` holds `c_1` monomials):**
    Before stage `q`, an entry at `addr` with `t = popcount(addr >> q)` active upper bits above `q` aggregates all
    `D`-subsets `T` agreeing with `addr` on `{q + 1, …, m − 1}` and choosing the remaining `D − t` elements from
    `{0, 1, …, q}`, so `c_0 = C(q + 1, D − t)` and `c_1 = C(q + 1, D − t − 1)`. Across `C(m − 2 − q, t) · 2^q` such
    pairs per `(q, t)`:
    - *`c_0 = c_1 = 1` (`n_{11}` pairs):* `butterfly_11` (`11B − 18` gates).
    - *Exactly one of `c_0, c_1` is `1` (`n_{12} + n_{21}` pairs):* `butterfly_fu(u, v)` (`13B − 15` gates; on `u + v`,
      `cy_out = 1 ⇒ 2^B ≤ u + v ≤ 2^B + 2^{B−1} − 2 ⇒ t[0..B − 2] ≤ 2^{B−1} − 2`, so EAC cannot reach bit `B − 1`).
    - *`c_0 ≥ 2` and `c_1 ≥ 2` (`n_{22}` pairs):* `butterfly_22` (`13B − 8` gates).
- At the final stage `q = m − 2`, every pair has `c_0 = C(m − 1, D) ≥ 2` and `c_1 = C(m − 1, D − 1) ≥ 2`, so every
  output bit is emitted with positive literal polarity (`nb = 0`), incurring `0` trailing `NOT` gates.

**Non-removability (§5 kind 3) of `Preprocess`:** All pairwise parity wires `p_j` are shared across each `(+, −)` pair,
all intermediate negations are absorbed into 2-input truth tables (`_lgate_pos`), and `butterfly_fu` omits the unreachable
MSB EAC increment on `u + v`. Every butterfly receives two sums over disjoint sets of `(B − 1)`-bit database inputs
(with at least one independent unsigned input in each operand, and for `butterfly_fu`/`butterfly_22`, `≥ 2`–`3` inputs
spanning `Z_M` at every bit position `j`), so every adder/EAC gate visits all 4 input tuples at observable executions
for every `B ≥ 4`. Inside `costs.small_case_test()`, `_full_odc_check(..., full=True)` directly verifies **`0` removable
gates** (`0` const, `0` input-wire, `0` other-wire, `0` absorbable NOT) across all `2,656` gates of `AFD(6, 3, B = 4)`.

### 4.2 Answer: `G_A,j = m − 1`, `R_j = B_j = V(m, r)`, `U_j = w · V(m, r)`

Server `j` computes `¬q_{j,p}` once for each `p ∈ {1, …, m − 1}` (`m − 1` NOT gates; every coordinate is flipped in
at least one `E` with `|E| = 1 ≤ r`) and wires all `V(m, r)` distinct read addresses directly from `{q_{j,p}, ¬q_{j,p}}`.

### 4.3 Query: `G_Q = Q_afd(m, D, B)`

`build_afd_query(m, D, B)` chains three uniform components:
1. **Constant division `divmod_constant(c, idx_bits, B − 1)` (`rc.D(n_0, B − 1)` gates):** Verbatim reference divider
   from `checkers/reference_circuits.py`, outputting `(s, c) = (⌊i / (B − 1)⌋, i mod (B − 1))` in exact closed form
   `(2k − 1) + (⌈log_2 n_0⌉ − k)(3k − 1)` gates (`k = 15` at `B = 32768`), verified `0` findings under `full=True` ODC
   in `small_case_test()`.
2. **Colex unranking `build_unrank(c, s_bits, m, D)` (verbatim starter construction):** Because both nominated pairs
   satisfy `3 ≤ D ≤ (m − 1)/2`, the exact starter unranking circuit and its complete downward-induction proof apply verbatim:

- **Unranking (uniform structural construction for all `(m, D)`).** Keep physical state flags `τ_1, …, τ_D`
  only for the non-zero remaining counts `t ∈ {1, …, D}` (initially `τ_D = 1`; the absorbing done state `t = 0`
  emits no gate and is tracked only at compile time) and a residual bus `s` on `b = ⌈log₂ C(m, D)⌉` wires.
  All internal wires are tracked as signed literals `(wire, polarity)` so every internal negation is absorbed into
  the 4-bit truth table of its consuming two-input gate (and outputs `v_p` are emitted non-negated, producing zero
  absorbable standalone NOT gates). At compile time the builder maintains, for each reachable *true* remaining
  count `t* ∈ {0, 1, …, D}`:
  - a union `I_{t*}` of closed integer intervals (merged via `merge_iv_c`, collapsing to the enclosing hull
    `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`, i.e., at least nine disjoint merged intervals;
    block splits via `split_blocks_c` over `width`-bit blocks collapse soundly to the enclosing block hull
    `[(k << width, ((ke + 1) << width) - 1)]` whenever the first and last block indices `k = a >> width`,
    `ke = b >> width` satisfy `ke − k > BLOCK_CAP = 4`, i.e., at least six blocks),
  - a set `P_{t*}` of bit indices `j` where a Rule-4b shift `+2^j` may currently be pending, and
  - an optional flag `msb_only[t*] = (w_{t*} − 1, C(p, t*))` recording when `t*` was entered solely via a 1-step
    Rule-4b shift that placed `[r* ≥ C(p, t*)]` directly on wire `s_{w_{t*} − 1}`.

  At each step `p = m − 1` down to `0`, the builder executes five uniform structural rules:
  - **Per-step bus trim.** Truncate `s` to `b_p = ⌈log₂ max_{t ∈ T} C(p + 1, t)⌉` wires (`0` if the maximum is `1`),
    and replace each `I_{t*}` (`t* ∈ {0} ∪ T`) by `I_{t*} mod 2^{b_p}`.
  - **Per-state comparison and Rule 3 (cap-prefix carry folding).** For each active `t ∈ T` (`t ≥ 1`):
    - If `C(p, t) = 0` (`p < t`), set `ι_t = τ_t`.
    - If `C(p, t) ≥ C(p + 1, t)`, element `p` is never taken at state `t`.
    - Otherwise let `w_t = min(b_p, ⌈log₂ C(p + 1, t)⌉)` and `r_t = ⌈log₂ C(p, t − 1)⌉` (`0` if `C(p, t − 1) ≤ 1`),
      and form the ripple carry chain of `s[:w_t] + (2^{w_t + 1} − C(p, t))`: `c_0 = 0`, `c_{j+1} = s_j ∨ c_j` if
      `k_j = 1` else `s_j ∧ c_j`, where `k_j` is bit `j` of `2^{w_t + 1} − C(p, t)`.
      - *Rule 3 (cap-prefix carry folding):* For `j ≥ r_t`, `c_{j+1}` feeds only `c_{w_t}`. If
        `msb_only[t] = (w_t − 1, C(p, t))`, omit all carry gates for `j ≥ r_t` and set `c_{w_t} = s_{w_t − 1}`.
        Otherwise, whenever `j ≥ r_t`, `P_t = ∅` (no pending Rule-4b shift), `k_j = 1`, bit `j` of `C(p, t)` is `0`,
        and `(C(p, t) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t)`, omit the OR gate (`c_{j+1} = c_j`) and set bit `j` in
        `M_skip`.
  - **Rule 5 (sound guard omission and `p ≤ 4` stay folding).**
    - *State-guard omission:* Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state
      `t' ∈ dom(I) \ {t}` (explicitly including `t' = 0` whenever `0 ∈ dom(I)`), either:
      (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)` (or `max(I_{t'} mod 2^{w_t}) < 2^{w_t − 1}` when
          `msb_only[t]` holds), or
      (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
      Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
    - *Membership and state update:* Set `v_p = ∨_{t ∈ T} ι_t`. Update each `t ∈ {1, …, D}` reachable at `p − 1` by
      `τ'_t = stay_t ∨ ι_{t+1}` where normally `stay_t = τ_t ∧ ¬ι_t` (no `τ_0` wire is built). When `t = 1`,
      `0 ∉ dom(I)`, and `p ≤ 4` (which, since `D ≥ 3` is odd and `m ≥ 2D ⇒ m − D ≥ D`, holds iff
      `(m, D) ∈ {(6, 3), (7, 3)}` at `p = m − D`), set `stay_1 = ¬ι_1` and mark `r5b_fired = True` (omitting `∨ ι_2`
      when `ι_1` was guarded by `τ_1`, and omitting `∨ ι_2` at `p = 1` whenever `r5b_fired = True`).
  - **Rules 1, 2, and 4 (carry-delta residual update).** Truncate `s` to `b_{p−1} = ⌈log₂ max_{t ∈ T'} C(p, t)⌉`.
    - *Rule 1 (skip `t = 1`):* State `t = 1` transitions to `t* = 0`, which never reads `s` again; emit zero
      residual-update gates for `t = 1`.
    - *Rule 2 (no high-bit clearing):* For each `t ≥ 2` with a comparison above, update only bits
      `j < min(b_{p−1}, w_t, r_t)`.
    - *Rule 4 (multi-step carry-delta / MSB observability folding):* Normally bit `j < r_t` updates as
      `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))` (one gate for `ι_t ∧ ¬c_j` when `k_j = 1`). Rule 4b is eligible at
      `(p, t, j)` only when every pending shift `j_1 ∈ P_t` satisfies either `(j_1 ≥ r_t ∧ j < j_1)` (the old shift
      `j_1` is strictly above bit `j` and dropped by the `r_t`-bit window at the end of step `p`) or
      `(j_1 = j ∧ k_j = 1)` (same bit `j` with `flip_j = 0`, which preserves the single `+2^j` shift without
      stacking). When eligible, `c_j ≠ 0`, and `low = C(p, t) mod 2^j > 0`, let
      `s_min = (C(p, t) & ¬(2^j − 1)) + 2^j`. (Note `j < r_t ⇒ 2^j < C(p, t − 1)`, so `s_min < C(p + 1, t)` always;
      and for any `j ≤ r_t − 2`, `s_min + 2^j < C(p, t) + 2^{j+1} ≤ C(p, t) + 2^{r_t − 1} < C(p, t) + C(p, t − 1) =
      C(p + 1, t)`, so ONLY `j = r_t − 1` can ever satisfy `s_min + 2^j ≥ C(p + 1, t)` — which together with the
      eligibility guard structurally enforces `|P_t| ≤ 1` for all `(m, D)`.) When `s_min + 2^j ≥ C(p + 1, t)`,
      `c_j = 0` occurs on `[C(p, t), C(p + 1, t))` only on the single block `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`,
      whose true residual `y = s − C(p, t)` lies in `[y_min, y_max]` with `y_min = s_min − C(p, t)` and
      `y_max = min(C(p + 1, t) − 1, s_min + low − 1) − C(p, t)`. Require `y_max < 2^j` and test the forced-take chain
      `(p − k, t − k)` for `k = 1, 2, …` (updating `y_min ← y_min − C(p − k, t − k)`, `y_max ← y_max − C(p − k, t − k)`
      after each step): if at every step `y_min ≥ C(p − k, t − k)` and `y_max < 2^j` until `t − k = 1` or
      `⌈log₂ C(p − k, t − k − 1)⌉ ≤ j` (bit `j` dropped), replace `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` when `k_j = 0`
      (`s_j ← s_j ⊕ ι_t`, 1 gate) and with `0` when `k_j = 1` (0 gates).
- **Whole-range simulation invariant and proof of correctness for all odd `D` (`3 ≤ D ≤ m/2`).**
  For any valid input rank `s_0 ∈ [0, C(m, D))`, let `S ⊆ [m]` be the `s_0`-th `D`-subset in colex order, and at the
  start of step `p` let `(t*, r*)` be the *exact mathematical greedy state*: `t* = |S ∩ {0, …, p}| ∈ {0, …, D}` and
  `r* = Σ_{u=1..t*} C(c_u, u) ∈ [0, C(p + 1, t*))`. Let `s_bus = int(s[:b_p])` be the integer on the physical bus.
  We prove by downward induction on `p = m − 1, …, 0` that every valid input satisfies:
  - **(I1 — State flags):** For every `t ∈ T` with `t ≥ 2`, `τ_t = [t* = t]`. For `1 ∈ T`: if `r5b_fired = False`
    (which holds at every step for all `(m, D) ∉ {(6, 3), (7, 3)}`, and for `p ≥ m − D` on `(6, 3)` and `(7, 3)`),
    `τ_1 = [t* = 1]`; if `r5b_fired = True` (which occurs only for `(m, D) ∈ {(6, 3), (7, 3)}` at steps `p < m − D`,
    i.e., `p ≤ 3`), `τ_1 = 1` when `t* = 1`, `τ_1 = 0` when `t* = 0`, and when `t* ≥ 2`, `τ_1 ∈ {0, 1}` with
    `τ_1 = 1` guaranteed whenever `r* < p`.
  - **(I2 — Residual and pending shift):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`,
    or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract
    (`C(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `r_{t* − k} ≤ j`). Moreover, if
    `msb_only[t*] = (w_{t*} − 1, C(p, t*))`, then `s_{w_{t*} − 1} = [r* ≥ C(p, t*)]`.
  - **(I3 — Sound true-state bus inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}` (indexed by the *true* state `t*`,
    never by a spurious flag).

  *Proof of induction.*
  - *Base (`p = m − 1`):* `t* = D`, `r* = s_0 ∈ [0, C(m, D))`, `τ_D = 1`, `s_bus = s_0 ∈ I_D = {[0, C(m, D) − 1]}`,
    `δ = 0`, `P_D = ∅`, `r5b_fired = False`. Thus (I1)–(I3) hold.
  - *Step `p` comparisons:* If `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`: when `msb_only[t*]` holds this is (I2);
    when `δ = 0`, `r* < C(p + 1, t*)` so every Rule-3 skipped bit `j ≥ r_{t*}` has `r*_j = 0` on the boundary prefix
    above `j`, leaving `c_{w_{t*}}` exact; when `δ = 2^j` (`P_{t*} ≠ ∅`), Rule 3 is disabled (`M_skip = 0`) and (I2)
    guarantees `C(p, t*) ≤ r* < 2^j`, so `s_lo = r* + 2^j ≥ r* ≥ C(p, t*)` (giving `c_{w_{t*}} = 1`) and agrees with
    `r*` on all bits `< j` (giving identical carries `c_0, …, c_{j−1}` and identical low-`j` difference bits).
  - *Step `p` guard omission:* For every active `t ≠ t*`, (I3) ensures `s_bus ∈ I_{t*}`. Under clause (a),
    `s_bus mod 2^{w_t} ∈ I_{t*} mod 2^{w_t}` has masked value `< C(p, t)` (or `< 2^{w_t − 1}` under `msb_only[t]`),
    forcing `c_{w_t} = 0` and hence `ι_t = 0 = τ_t ∧ c_{w_t}`. Under clause (b) (`t = 1`, `t* ≥ 1`), whenever
    `c_{w_1} = 1` we have `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already
    sets `v_p = 1`; `t = 1` does not modify `s` (Rule 1), no `τ_0` wire exists, and `stay_1 = τ_1 ∧ ¬ι_1` is still
    `0` when `τ_1 = 0` (while if `r5b_fired`, `p ≤ 3` and `C(q, t') ≤ C(q, 1) = q` for every `q ≤ 3, t' ≥ 2`, so any
    `τ_1 = 1` during `t* ≥ 2` can fire `ι_1 = 1` only when `ι_{t*} = 1` already fires). Thus `v_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S]`,
    and for every `t ≥ 2`, `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact!
  - *Preservation to `p − 1`:*
    - *(I1):* Exactness of `ι_t` for `t ≥ 2` immediately yields `τ'_t = [t*' = t]` for all `t ≥ 2`. For `t = 1`,
      when `r5b_fired = False` and Rule 5b does not fire, `ι_1` is `1` on `t* = 1` iff `r* ≥ C(p, 1)` and `τ_1 = 0`
      on `t* ≠ 1`, so `τ'_1 = [t*' = 1]`.
      - When Rule 5b fires (`0 ∉ dom(I)`, `p ≤ 4`, i.e., `(m, D) ∈ {(6, 3), (7, 3)}` at `p = m − D`), `stay_1 = ¬ι_1`
        yields `τ'_1 = 1` on `t*' = 1` (`t* = 1, ι_1 = 0` or `t* = 2, ι_2 = 1`), `τ'_1 = 0` on `t*' = 0` (`t* = 1,
        ι_1 = 1, ι_2 = 0`), and on `t*' ≥ 2`: if `ι_1` is guarded (`(7, 3)` at `p = 4`), `t* ≥ 2 ⇒ τ_1 = 0 ⇒ ι_1 = 0
        ⇒ stay_1 = ¬ι_1 = 1` (which also makes `∨ ι_2` redundant since `ι_2 = 1 ⇒ t* = 2 ⇒ stay_1 = 1`); if `ι_1` is
        unguarded (`(6, 3)` at `p = 3`), any `t*' ≥ 2` with `r*' < p − 1 = 2` had either `t* = t*' ≥ 2, r* = r*' < 2 < 3 = C(3, 1)`
        or `t* = 3, r* = r*' + C(3, 3) = r*' + 1 < 3 = C(3, 1)`, so in both cases `s_bus mod 2^{w_1} = r* < 3` (since
        `δ = 0` at `p = 3` on `(6, 3)`), giving `ι_1 = 0` and hence `τ'_1 = stay_1 = 1`.
      - At subsequent steps `p ≤ 3` with `r5b_fired = True` (i.e., `p ∈ {2, 1}` on `(6, 3)` and `p ∈ {3, 2, 1}` on
        `(7, 3)`), whenever `t*' ≥ 2` and `r*' < p − 1`: either `t* = t*' ≥ 2` stayed with `r* = r*' < p − 1 < p`
        (so by the induction hypothesis `τ_1 = 1`, and `s_bus mod 2^{w_1} = r* < p = C(p, 1)` gives `ι_1 = 0`), or
        `t* = t*' + 1 ≥ 3` took `p` (`C(p, t*) = 1` on `p = 3, t* = 3`, the only reachable case) with
        `r* = r*' + 1 < (p − 1) + 1 = p` (so again by the induction hypothesis `τ_1 = 1` and `ι_1 = 0`), yielding
        `τ'_1 = stay_1 = τ_1 ∧ ¬ι_1 = 1`. In particular, at `p = 1`, `t* = 2` implies `r* ∈ [0, C(2, 2)) = {0}`, so
        `r* = 0 < 1 = p` gives `τ_1 = 1` by (I1), and by (I2) the bus LSB satisfies `s_bus[0] = (r* + δ) mod 2 = 0`
        (since `C(1, 2) = 0` and `w_2 = 0`, no shift is active at `p = 1`), giving `ι_1 = τ_1 ∧ s_bus[0] = 0` and
        hence `stay_1 = τ_1 ∧ ¬ι_1 = 1`, making `∨ ι_2` redundant (`stay_1 ∨ ι_2 = stay_1`). (Both `(6, 3)` and `(7, 3)`
        are also verified exhaustively over all ranks and masks, and mechanically for the strengthened (I1), inside
        `costs.small_case_test()`.)
    - *(I2):* Only `ι_{t*}` (when `t* ≥ 2`) can fire among `t ≥ 2`, so `s` is unchanged on `t* ≤ 1` or on non-takes
      (`r* < C(p, t*)`, which by (I2) forces `δ = 0`). When `t* ≥ 2` takes `p`, bits `j < r_{t*}` receive
      `((r* + δ) − C(p, t*)) mod 2^{r_{t*}}` plus `+2^j` if Rule 4b folds bit `j` on `c_j = 0`; any shift bit `≥ r_{t*}`
      is dropped by the `r_{t*}`-bit window, any shift bit `< r_{t*}` is recorded in `P'_{t* − 1}` and continues the
      verified forced-take chain, and if `t*' = t* − 1` is entered exclusively via `j = r_{t*} − 1` with `P_{t*} = ∅`
      and `s_min − C(p, t*) = C(p − 1, t*')`, every `r*' ≥ C(p − 1, t*')` has `s'_{r_{t*} − 1} = 1` and every
      `r*' < C(p − 1, t*')` has `s'_{r_{t*} − 1} = 0`, establishing `msb_only[t*']`.
    - *(I3):* Each true transition into `t*'` is soundly mapped into `I'_{t*'}`: `t* = 0` stays or receives
      `t* = 1` taking `p` (`s_bus mod 2^{w_1} = p`); `t* = t` staying has `δ = 0` and `s_bus mod 2^{w_t} < C(p, t)`;
      `t* = t + 1` taking `p` has `s_bus mod 2^{w_{t+1}} ∈ [C(p, t + 1), C(p + 1, t + 1) − 1]` (or up to
      `2^{w_{t+1}} − 1` when `P_{t+1} ≠ ∅`), subtracts `C(p, t + 1)` mod `2^{r_{t+1}}` while preserving bits `≥ r_{t+1}`,
      and includes `+2^{sj}` for every `sj ∈ P'_{t*'}`. Because `split_blocks_c` (enclosing block hull whenever
      first and last block indices `k, ke` satisfy `ke − k > 4`, i.e., at least six blocks) and `merge_iv_c`
      (enclosing hull whenever `len(res) > 8`, i.e., at least nine disjoint merged intervals) are monotone
      over-approximations and step `p − 1` reduces mod `2^{b_{p−1}}`, `s'_bus ∈ I'_{t*'}` holds universally. ∎

3. **Antipodal shift & masking (`2m − 3` XOR/XNOR gates outside `{(6, 3), (7, 3)}`, `2m − 2` at `{(6, 3), (7, 3)}`):**
   At step `p = 1` of `build_unrank`, whenever Rule 5b does not fire (which holds for every `(m, D) ∉ {(6, 3), (7, 3)}`,
   including both nominated pairs), `build_unrank` has already computed `T[1] = [t_1 = 1] = [v_0 + v_1 = 1] = v_1 ⊕ v_0`
   (as a literal `(t1_w, t1_neg)`). Reusing `T[1]` directly avoids duplicating `v_1 ⊕ v_0`: `q_{2,1} = z_1 ⊕ T[1]`
   (`XOR` or `XNOR` per `t1_neg`), and for `p = 2..m − 1`, `w_p = v_p ⊕ v_0` and `q_{2,p} = z_p ⊕ w_p`, outputting
   `q_2`, `v`, and `c` (`q_1 = z` and client-state copy of `z` are wiring). Since `3 ≤ D ≤ (m − 1)/2`, every pair
   `(v_0, v_p)` attains all four values in `{0, 1}^2` over valid `D`-subsets, no `v_p ⊕ v_0` (`p ≥ 2`) duplicates any
   wire of `build_unrank`, and every `z_p` is independent and uniform, so all `2m − 3` gates are individually non-removable.

**Exhaustive §8.5 functional verification of `build_afd_query`:** `costs.small_case_test()` runs
`verify_afd_query_exhaustive(m, D, B)` directly on the **actual** `build_afd_query(m, D, B)` wrapper across:
- **all 10 `SMALL_CASES`** `[(6, 3), (7, 3), (8, 3), (9, 3), (10, 3), (10, 5), (11, 3), (11, 5), (14, 7), (15, 3)]` at
  `B = 4` (exhaustively testing **every** valid `(i, z) ∈ [0, 3 · C(m, D)) × {0, 1}^{m − 1}` against the exact
  mathematical outputs `(q_2, v, c)`), AND
- **`(6, 3, B = 32768)`** at the exact production width `B = 32768` (exhaustively testing all `655,340 × 32 = 20,970,880`
  valid `(i, z)` pairs),
totaling **`3,742,549,568` exhaustive output-wire comparisons**, alongside mechanical `(I1)–(I3)` invariant verification
and `afd_branch_coverage_report()` measured directly through `build_afd_query` (`branches_covered = true`, `0` uncovered
construction branches between `SMALL_CASES` and `PARAMS`).

### 4.4 Reconstruction: `G_R = Σ_{s=2..r} C(m, s) + (2m − 2) + (18 · V(m, r) − 6) · B − 8 · V(m, r) − 5`

`build_afd_reconstruct(m, D, B)` has five disjoint stages:
1. **Subset predicates `π_E = [E ⊆ S]`:** `1` AND gate per `E` of size `2 ≤ |E| ≤ r` (`Σ_{s=2..r} C(m, s)` gates).
2. **Sign bases `s_{1,base}` and `s_{2,base}`:** `m − 1` AND gates `v_p ∧ z_p`, `m − 2` XOR tree gates for `z_S`,
   and `1` XNOR gate `s_{2,base} = z_S XNOR v_0` (`2m − 2` gates).
3. **Signed & masked words:** `E = ∅` uses `2B` XOR/XNOR gates (`π_∅ = 1`); each of the `V − 1` non-empty `E` uses
   `2B` XOR/XNOR + `2B` AND gates = `4B(V − 1)` gates. Subtotal: `(4V − 2)B` gates. Leaf `(Server 1, ∅)` is placed at
   index `0` (in the left root half `L_left`) and leaf `(Server 2, ∅)` at index `2V − 1` (in the right root half `L_right`).
4. **Balanced binary one's-complement adder tree (`_add_1c`):** `2V − 2` internal adders of `7B − 4` gates each
   (`2 + 5(B − 1) + (2B − 1) = 7B − 4`: bit-0 half-adder, `B − 1` full adders, and `(2B − 1)`-gate end-around carry
   incrementer), totaling `(2V − 2)(7B − 4) = (14V − 14)B − 8V + 8` gates.
5. **Final shifted adder + `(B − 1)`-to-1 MUX:** `_final_add_2x` uses `2 + 5(B − 2) + 2 + 2 + (2B − 3) = 7B − 7` gates
   (including `g_{B−1} = U'_{B−1} ∧ W'_{B−1}` and `d_1 = t_0 ∨ g_{B−1}`), and the exact `(B − 1)`-to-1 MUX tree
   uses `3(B − 2) = 3B − 6` gates.

Total: `Σ_{s=2..r} C(m, s) + (2m − 2) + (18V − 6)B − 8V − 5` gates.

**Jointly valid-execution non-removability (§5 kind 3) for every `(m, D, B)` with odd `D`, `3 ≤ D ≤ (m − 1)/2`, `B ≥ 4` (including `B = 32768`):**

**Lemma 4 (Walsh-Hadamard hyperplane surjectivity over permitted unsigned `(B − 1)`-bit coefficients).**
*Fix any `(m, D, B)` with odd `D`, `3 ≤ D ≤ (m − 1)/2`, `B ≥ 4`, any target `D`-subset `S ⊆ [m]`, and coins `z = 0`.
For any prescribed target value `x_S ∈ [0, 2^{B − 1} − 1]` and any `2^D`-tuple `(f_T)_{T ⊆ S} ∈ (Z_M)^{2^D}`
satisfying the finite-difference coset constraint `Σ_{T ⊆ S} (−1)^{|T|} f_T ≡ 2^D · x_S (mod M)`, there exists a
valid database `x` whose entries ALL lie in the permitted unsigned `(B − 1)`-bit domain `x_M ∈ [0, 2^{B − 1} − 1]`
such that `x_S` has the prescribed value AND `F(y(1_T)) ≡ f_T (mod M)` for ALL `2^D` subsets `T ⊆ S` simultaneously.*

*Proof.* Partition all `D`-subsets `M ≠ S` of `[m]` by their proper intersection `K = M ∩ S ⊂neq S` (`0 ≤ |K| ≤ D − 1`),
putting `M_K = {M ⊆ [m] : |M| = D, M ∩ S = K}`. Because `m ≥ 2D + 1` (`m − D ≥ D + 1`), every proper subset `K ⊂neq S`
(including `K = ∅`!) has cardinality
`|M_K| = C(m − D, D − |K|) ≥ min(C(D + 1, D), C(D + 1, 1)) = D + 1 ≥ 4`.
Since `4(2^{B − 1} − 1) = 2^{B + 1} − 4 > 2^B − 1 = M` for every `B ≥ 4`, the partial sums
`y_K = (Σ_{M ∈ M_K} x_M) mod M` surject **independently onto all of `Z_M`** for all `2^D − 1` proper subsets
`K ⊂neq S` as `(x_M)` ranges over `[0, 2^{B − 1} − 1]^{|M_K|}`. At `z = 0`, for every `T ⊆ S`:
`F(y(1_T)) ≡ x_S (−1)^{|T|} + Σ_{K ⊂neq S} y_K (−1)^{|T ∩ K|} (mod M)`.
Because `2` is invertible modulo `M = 2^B − 1`, the `2^D × 2^D` Walsh-Hadamard transform `H_{2^D}` is invertible over
`Z_M` (`H_{2^D}^{−1} = 2^{−D} H_{2^D}`). Setting `y_S = x_S` (fixed), the unique inverse solution
`y_K = 2^{−D} Σ_{T ⊆ S} f_T (−1)^{|T ∩ K|} (mod M)` satisfies `y_S = 2^{−D} Σ_{T ⊆ S} (−1)^{|T|} f_T ≡ x_S (mod M)`
by the coset hypothesis, and every `y_K` (`K ⊂neq S`) is realized by permitted unsigned `(B − 1)`-bit entries
`x_M ∈ [0, 2^{B − 1} − 1]` in `M_K`. ∎

**Lemma 4B (Exact `B`-bit operand control: unique representation of `[1, M − 1]` and deterministic `1^B`-absorption).**
*In `build_afd_reconstruct(m, D, B)` (`B ≥ 4`, `M = 2^B − 1`), every adder `_add_1c(A, B_in)` computes exact group
addition modulo `M`, and every inactive leaf (`E ⊄ S`) is masked to `0^B`. Consequently:*
1. *(Unique `B`-bit realization of every nonzero residue):* Every nonzero residue `u ∈ [1, M − 1]` has a **unique**
   `B`-bit representation in `{0, 1}^B` (only `0 mod M` has the dual representations `0^B` and `1^B`). Therefore, for
   ANY internal node `N` of the balanced binary tree whose active leaves sum modulo `M` to `u ∈ [1, M − 1]`, the
   physical `B`-bit wire vector output by `N` equals **`u` identically at every bit position**, regardless of whether
   any zero-residue leaves in its subtree happen to be represented as `0^B` or `1^B`!
2. *(Deterministic `1^B`-absorption in any subtree with `≥ 2` active leaves):* For ANY pair of nonzero `B`-bit words
   `a ∈ [1, M − 1]` and `M − a ∈ [1, M − 1]`, their exact integer sum is `a + (M − a) = M = 1^B` (`cy_B = 0`, `s = 1^B`,
   so `_add_1c(a, M − a) = 1^B` identically!). Moreover, `_add_1c(1^B, 0^B) = 1^B` (`s = 1^B, cy_B = 0`) AND
   `_add_1c(1^B, 1^B) = 1^B` (`s = 2^B − 2, cy_B = 1 ⇒ out = 1^B`), so `1^B` is an **absorbing zero** under `_add_1c`.
   Hence, placing `1` on one active leaf, `M − 1` on a second active leaf in the same subtree `N`, and `0 mod M` on all
   other active leaves in `N` forces the physical `B`-bit output of `N` to equal **`1^B` identically**, regardless of
   whether other zero leaves in `N` are `0^B` or `1^B`! ∎

**Lemma 5 (Exact mod-`M` observability through `_final_add_2x` for every nonzero `δ ≢ 0 (mod M)`).**
*Fix any `(m, D, B)` (`B ≥ 4`, `M = 2^B − 1`) and any single-gate fault inside a non-root adder (or leaf word) that shifts
its output modulo `M` by `δ ≢ 0 (mod M)` on a prescribed local input pattern `(u, v)`, while leaving all other subtrees
unchanged (so the unaltered root half-sums `U', W' ∈ [0, M]` satisfy `U' + W' ≡ 2 x_S (mod M)`, and the faulty root
half-sums satisfy `U'_p + W'_p ≡ 2 x_S + δ' (mod M)` where `δ' = 2^{−(D−1)} δ mod M ∈ {1, …, M − 1}` after the cyclic
right shift by `(D − 1) mod B`). There exists an explicit choice of `x_S ∈ [0, 2^{B−1} − 1]` (independent of the local
pattern `(u, v)`, absorbed into the opposite-half `∅`-leaf `T_out = 2^D x_S − (u + v) mod M`) such that the faulty
`_final_add_2x` output `res' ∈ [0, 2^{B−1} − 1]` satisfies `res' ≠ x_S`! Consequently, setting the independent MUX
selector `c` to any bit position `c* ∈ [0, B − 2]` where `res'[c*] ≠ x_S[c*]` flips the 1-bit output of `Reconstruct`.*

*Proof.* First observe what `_final_add_2x(A, B_in)` computes on ANY pair `(A, B_in) ∈ [0, M]^2` with integer sum
`Σ = A + B_in ∈ [0, 2M]`: let `t = Σ mod 2^B`, `t_0 = Σ mod 2`, `g_{B−1} = A_{B−1} ∧ B_{in,B−1}`, and
`d_1 = t_0 ∨ g_{B−1}`. Because `res = (⌊t / 2⌋ + d_1) mod 2^{B−1}`:
- If `Σ ∈ [0, 2^B − 1]`: `g_{B−1} = 0`, so `d_1 = Σ mod 2` and `res = ⌈Σ / 2⌉ mod 2^{B−1}`.
- If `Σ = 2^B`: `t = 0`, `g_{B−1} = 1`, `d_1 = 1`, so `res = 1` (since `2^B ≡ 1 (mod M)`).
- If `Σ ∈ [2^B + 1, 2M]`: `Σ = M + 1 + r` with `r = Σ − 2^B ∈ [1, M − 1]`, `t = r`, and `g_{B−1} = 1` whenever
  `A_{B−1} = B_{in,B−1} = 1`, giving `res = ⌈r / 2⌉` if `g_{B−1} = 0` and `res = ⌊r / 2⌋ + 1` if `g_{B−1} = 1`.
  In particular:
  - **Case 1 (`δ' ∈ {2, …, M − 1}`):** Choose `x_S = 0`. Then `Σ' ≡ δ' ∈ [2, M − 1] (mod M)`. Can `res' = 0`?
    For `Σ' < 2^B`, `Σ' = δ' ∈ [2, M − 1]` gives `res' = ⌈δ' / 2⌉ ∈ [1, 2^{B−1} − 1] ≠ 0`.
    For `Σ' ≥ 2^B`, `Σ' = M + δ' = 2^B + (δ' − 1)` has `t = δ' − 1 ∈ [1, M − 2]` (`⌊t / 2⌋ ∈ [0, 2^{B−1} − 2]`),
    so `⌊t / 2⌋ + d_1 ∈ [0, 2^{B−1} − 1]` can equal `0` ONLY if `⌊t / 2⌋ = 0` and `d_1 = 0`, which forces `t = 0`
    (`δ' = 1`, impossible since `δ' ≥ 2`). Hence `res' ≠ 0 = x_S` unconditionally!
  - **Case 2 (`δ' = 1`):** Here the faulty half-sum `U'_p ∈ [0, M]` is completely determined by `(u, v)` and the fault,
    while the opposite half-sum `W'_p` equals `(2 x_S − U'_p + 1) mod M` (uniquely represented in `[1, M − 1]` whenever
    `2 x_S − U'_p + 1 ≢ 0 (mod M)`):
    - *Subcase 2a (`U'_p ≤ M − 3`):* Pick `x_S = ⌊(U'_p + 2) / 2⌋ ∈ [1, 2^{B−1} − 1]`. Then
      `2 x_S − U'_p + 1 ∈ {2, 3}`, so `W'_p ∈ {2, 3}` (unique representation in `[1, M − 1]`),
      `Σ' = U'_p + W'_p = 2 x_S + 1 ∈ [3, M]`, hence `g_{B−1} = 0`, `t_0 = 1`, `d_1 = 1`, and
      `res' = (x_S + 1) mod 2^{B−1} ≠ x_S`!
    - *Subcase 2b (`U'_p ∈ {M − 2, M − 1, M}`):* Pick `x_S = 2^{B−2}` (`B ≥ 4 ⇒ 2^{B−2} ≥ 4`). Then
      `2 x_S − U'_p + 1 ≡ 2^{B−1} + 1 + (M − U'_p) ∈ {2^{B−1} + 1, 2^{B−1} + 2, 2^{B−1} + 3} (mod M)`, which is
      nonzero mod `M` (`W'_p ∈ [2^{B−1} + 1, 2^{B−1} + 3]` uniquely!), so BOTH `U'_p` and `W'_p` have MSB `1`
      (`g_{B−1} = 1 ⇒ d_1 = 1`), while `Σ' = U'_p + W'_p = M + 2^{B−1} + 1 = 2^B + 2^{B−1}` (identically for all
      three values `U'_p ∈ {M − 2, M − 1, M}`!), giving `t = 2^{B−1}`, `⌊t / 2⌋ = 2^{B−2}`, and
      `res' = 2^{B−2} + 1 ≠ 2^{B−2} = x_S`! ∎

Applying Lemmas 4, 4B, and 5 separates every single gate class of `build_afd_reconstruct(m, D, B)` at every `(m, D, B)`
(`D` odd, `3 ≤ D ≤ (m − 1)/2`, `B ≥ 4`) using **strictly nonzero `B`-bit operands** (plus deterministic `1^B` via
Lemma 4B.2), completely avoiding any `0^B / 1^B` representation ambiguity:
1. **Predicates `π_E` (`2 ≤ |E| ≤ r`) and masking XOR/XNOR/AND gates:**
   - *Active branch (`π_E = 1`, `S ⊇ E`):* For any `E` (`|E| ≤ r`), pick a `D`-subset `S ⊇ E`. By Lemmas 4 and 4B.1
     (choosing `x_S` per Lemma 5 and placing `T_out = (2^D x_S − w_{j,E}) mod M` on an `∅`-leaf in the opposite half
     while setting **every** other active leaf — including every larger-subset consumer `E' = E ∪ F` with
     `∅ ≠ F ⊆ S_{> max E}` — to `0 mod M`), setting the signed leaf value `w_{j,E}` to `1` (`bit 0 = 1`, other bits `0`)
     or `M − 1` (`bit 0 = 0`, other bits `1`) — BOTH strictly in `[1, M − 1]` with unique `B`-bit representations —
     realizes BOTH `0` and `1` at every bit position `b ∈ [0, B − 1]`. Because every larger-subset consumer `E' ⊃ E`
     carries `0 mod M` (masking `0^B` or `1^B` to `0^B` changes `W_root mod M` by `0`), flipping `π_E` from `1` to `0`
     shifts `W_root mod M` by exactly `−w_{1,E} = ∓1 ≢ 0 (mod M)` (and flipping any masking AND gate shifts `W_root mod M`
     by `±2^b ≢ 0 (mod M)`), observable by Lemma 5; toggling `z_p` (`p ∈ S \ E`, non-empty since `|E| ≤ r < D`) flips
     `sw_j(E)` independently of `A_{j,E}[b]`, visiting all 4 input pairs of every XOR/XNOR gate at observable executions.
   - *Inactive branch (`π_E = 0`, `S ⊉ E`) with exact antipodal signs and larger-subset consumer cancellation:*
     Let `E' = E \ {max E}` and `q = max E`. Since `3 ≤ D ≤ (m − 1)/2`, there exist `D`-subsets `S` realizing all
     three remaining input tuples `(π_{E'}, v_q) ∈ {(1, 0), (0, 1), (0, 0)}` for `π_E = π_{E'} ∧ v_q` (each satisfying
     `E ⊄ S`). Fix `a = min(E \ S)`, let `U = {u ∈ S : u > max E}` (`t = |U| ∈ [0, D]`) be the set of indices
     controlling larger-subset consumers `π_{E ∪ F}` (`F ⊆ U, |F| ≤ r − |E|`), and let `W = [m] \ (S ∪ {a})`
     (`|W| = m − D − 1 ≥ D` since `m ≥ 2D + 1`). Note that under antipodal folding (`A_j[E] = F(1, …)` with sign
     `(−1)^{[0 ∈ addr]}`), at `z = 0` a single monomial `M` contributes signed words `t_{1,E}, t_{2,E}` with exact sign
     ratio `t_{2,E} / t_{1,E} = (−1)^{1 + |M ∩ S|}` when `0 ∉ E` and `(−1)^{[0 ∈ S] + |M ∩ S|}` when `0 ∈ E`.
     We construct an explicit valid unsigned database `x` (all entries in `{0, 1, 2} ⊆ [0, 2^{B−1} − 1]`) and mask `z`
     in three exhaustive cases:
     - *Case `t = 0` (`U = ∅`, zero larger-subset consumers):* Set `z = 0` and `x_M = c_0 ∈ {1, 2}` on a single
       `D`-subset `M ∋ a` (`M ≠ S`, so `x_S = 0`) with `|M ∩ S| = 1` (odd) if `0 ∉ E ∨ 0 ∈ S`, else `|M ∩ S| = 0` (even)
       if `0 ∈ E ∧ 0 ∉ S`. Then `t_{1,E} = t_{2,E} = ±c_0` have the **same** sign, so flipping `π_E` shifts `W_root mod M`
       by `δ = ±2 c_0 ≢ 0 (mod M)`; choosing `c_0 ∈ {1, 2}` so `δ' = 2^{−(D−1)} δ mod M ∈ [2, M − 1]` makes the fault
       observable at `x_S = 0` by Lemma 5 Case 1.
     - *Case `1 ≤ t ≤ D − 1`:* Write `U = {u_1, …, u_t}` and pick `t` distinct dummies `d_1, …, d_t ∈ W` avoiding `0`
       whenever `0 ∈ E` (possible since `|W| ≥ D` and `0 ∈ E ⇒ 0 ∉ U`; if `0 ∈ E \ S` then `a = 0 ∉ W`, and if
       `0 ∈ E ∩ S` then `0 ∈ S ⇒ 0 ∉ W`). Set `z_{d_j} = [d_j ∈ E]` and all other `z_p = 0`, so at Server 1's query
       `q_1 ⊕ 1_{E ∪ F}`, every `d_j` has `y_{d_j} = +1` while `y_{u_j} = +1` iff `u_j ∉ F`. Put
       `F_*(y) = c_0 · (∏_{j=1}^t (y_{u_j} + y_{d_j})) · y_a · ∏_{p ∈ Q} y_p` (`c_0 ∈ {1, 2}`), where `Q` has `D − 1 − t`
       variables from `W \ {d_1, …, d_t}` (or one element of `S \ U` plus `D − 2 − t` from `W \ {d_1, …, d_t}` when
       `t ≤ r − |E|`). Every monomial has degree `D` and contains `a ∉ S` (so `x_S = 0`). On Server 1,
       `∏(y_{u_j} + y_{d_j}) = 0` for **every** `∅ ≠ F ⊆ U` (eliminating ALL Server-1 larger-subset consumers!) and
       equals `2^t` at `F = ∅`. On Server 2 (`q_2 ⊕ 1_{E ∪ F}`), every `u_j ∈ U ⊆ S` is flipped relative to `d_j ∉ S`,
       so `∏(y_{u_j} + y_{d_j}) = 0` for every `F ≠ U`! When `t > r − |E|`, `F = U` is unreachable so EVERY Server-2 term
       vanishes identically, leaving exact shift `δ = ±2^t c_0 ≢ 0 (mod M)`; when `t ≤ r − |E|`, choosing `|Q ∩ S| ∈ {0, 1}`
       aligns the single Server-2 term `F = U` with Server 1's `F = ∅` for exact shift `δ = ±2^{t+1} c_0 ≢ 0 (mod M)`
       (both observable at `x_S = 0` via `c_0 ∈ {1, 2}` by Lemma 5 Case 1).
     - *Case `t = D` (`U = S`, so `S ∩ E = ∅`, only on tuple `(0, 0)`):* Here `t = D > r − |E|` strictly. Pick `D`
       distinct dummies `d_1, …, d_D ∈ W` (since `0 ∈ E ⇒ 0 ∈ E \ S ⇒ a = 0 ∉ W`, `0` is automatically excluded from
       `{d_j}`!), set `z_{d_j} = [d_j ∈ E]` (other `z_p = 0`), and put `F_*(y) = ∏_{j=1}^D (y_{u_j} + y_{d_j})`
       (so `x_S = 1`, all coefficients in `{0, 1}`). By the same factorization, every Server-1 consumer `F ≠ ∅` and
       every Server-2 term (`|F| ≤ r − |E| < D`) vanishes identically, leaving exact shift `δ = ±2^D` (`δ' = ±2 mod M`),
       which moves `2 x_S = 2` to `4` or `0 mod M` (`res' ∈ {2, 0} ≠ 1 = x_S`) for every `B ≥ 4`!
     - *Inactive masking AND gates `w_{j,E}[b] = t_{j,E}[b] ∧ π_E`:* Flipping a single masking AND gate affects only leaf
       `(j, E)` (zero larger-subset consumers), shifting `W_root mod M` by `+2^b ≢ 0 (mod M)` whenever `t_{j,E}[b] = 1`;
       a single monomial `M ∋ a` (`x_M = 1`, toggling `|M ∩ E|` or `|M ∩ (S ⊕ E)|` parity) realizes both `+1` (`bit 0 = 1`,
       bits `1..B−1 = 0`) and `−1 = M − 1` (`bit 0 = 0`, bits `1..B−1 = 1`), visiting BOTH `(0, 0)` and `(1, 0)` at every
       bit `b ∈ [0, B − 1]`, observable by Lemma 5.
2. **Sign bases (`v_p ∧ z_p`, `z_S` XOR tree, `s_{2,base}`):**
   - For any `p ∈ {1, …, m − 1}`, pick `S ∋ p` (`v_p = 1`) and `S' ∌ p` (`v_p = 0`), set `x_S = 1` (resp. `x_{S'} = 1`)
     and all other `x_M = 0`, and vary `z_p ∈ {0, 1}` (other `z_q = 0`): this visits all 4 tuples `(v_p, z_p) ∈ {0, 1}^2`.
     Flipping `v_p ∧ z_p` flips `z_S` (hence BOTH `s_{1,base}` and `s_{2,base}`), negating `W_root` from `+2^D` to `−2^D`
     (`U' + W' ≡ M − 2 = 2^B − 3 (mod M)`, odd, giving `res = 2^{B−1} − 1 ≠ 1`, flipping bit `1` at `c = 1`).
   - Every internal XOR gate of the `z_S` tree combines two disjoint non-empty subsets `A, B ⊆ {1, …, m − 1}`; picking
     `S` intersecting both `A` and `B` and toggling `z_a, z_b` (`a ∈ A ∩ S, b ∈ B ∩ S`) visits all 4 input tuples with
     the same observable `z_S` flip.
   - For `s_{2,base} = z_S XNOR v_0`, pick `S ∋ 0` (`v_0 = 1`) and `S' ∌ 0` (`v_0 = 0`) and vary `z_p` (`p ∈ S \ {0}`)
     to visit all 4 tuples `(z_S, v_0) ∈ {0, 1}^2`. Using Lemma 4 to place `+1` on `(Server 2, ∅)`, `2^D x_S − 1 mod M`
     on `(Server 1, ∅)` (choosing `x_S` per Lemma 5 for `δ = −2 ≢ 0 mod M`), and `0 mod M` on all other active leaves,
     flipping `s_{2,base}` alone negates only `(Server 2, ∅)` among nonzero active leaves, shifting `W_root mod M` by
     `−2 ≢ 0 (mod M)` (observable by Lemma 5) across all 4 tuples!
3. **Every non-root internal adder `W = _add_1c(U, V)` (`7B − 4` gates):** Because `(Server 1, ∅)` is leaf `0` in `L_left`
   and `(Server 2, ∅)` is leaf `2V − 1` in `L_right`, every non-root adder `W = _add_1c(U, V)` has disjoint leaf sets
   `L_U, L_V` and excludes at least one `∅`-leaf `T_out ∈ {(Server 1, ∅), (Server 2, ∅)}` in the opposite root half.
   Pick any leaf `T_1 = (j_1, E_1) ∈ L_U` and any leaf `T_2 = (j_2, E_2) ∈ L_V`. Because `|E_1 ∪ E_2| ≤ 2r = D − 1 < D`,
   choose a `D`-subset `S ⊇ E_1 ∪ E_2`. By Lemmas 4 and 4B.1, for ANY **strictly nonzero** pair `(u, v) ∈ [1, M − 1]^2`
   and any `x_S ∈ [0, 2^{B−1} − 1]` (chosen per Lemma 5 for the resulting nonzero shift `δ ≢ 0 (mod M)`), setting
   the signed leaf value of `T_1` to `u`, `T_2` to `v`, `T_out` to `(2^D x_S − u − v) mod M`, and all other active
   leaves `≡ 0 (mod M)` (while all `E ⊄ S` are masked to `0^B`) realizes the **EXACT `B`-bit operand pair `(U, V) = (u, v)`**
   with zero `0^B / 1^B` ambiguity! Every gate of `_add_1c(U, V)` is separated strictly inside `[1, M − 1]^2` for all `B ≥ 4`:
   - *Bit-0 half-adder (`s_0, cy_1`):* `(u, v) ∈ {(2, 2), (2, 1), (1, 2), (1, 1)} ⊂ [1, M − 1]^2` visits all 4 input
     tuples `(U_0, V_0) ∈ {0, 1}^2`; any flip shifts `W mod M` by `±1` or `±2 ≢ 0` (observable by Lemma 5).
   - *Bit-`i` full-adder (`1 ≤ i ≤ B − 1`):* All 8 triples `(U_i, V_i, cy_i) ∈ {0, 1}^3` are realized in `[1, M − 1]^2`:
     - `i = 1`: `cy_1 = 0` via `(4 if U_1=0 else 2, 4 if V_1=0 else 2)`; `cy_1 = 1` via `(1 + 2 U_1, 1 + 2 V_1)`.
     - `2 ≤ i ≤ B − 2`: `cy_i = 0` via `(1 + 2^i U_i, 2 + 2^i V_i)`; `cy_i = 1` via `((2^i − 1) + 2^i U_i, 1 + 2^i V_i)`.
     - `i = B − 1`: `cy_{B−1} = 0` via `(1 + 2^{B−1} U_{B−1}, 2 + 2^{B−1} V_{B−1})`; `cy_{B−1} = 1` via
       `(2^{B−2} + 2^{B−1} U_{B−1}, 2^{B−2} + 2^{B−1} V_{B−1})` (note `3·2^{B−2} ≤ M − 3` for all `B ≥ 4`).
     Thus `p_i, s_i, g_i, pc_i` each visit all 4 input pairs; the mutually-exclusive carry OR `cy_{i+1} = g_i ∨ pc_i`
     (`g_i ∧ pc_i = 0`) visits all 3 reachable tuples `(0, 0), (1, 0), (0, 1)`, separating it from `{0, 1, g_i, ¬g_i, pc_i, ¬pc_i}`
     and every other wire; every flip shifts `W mod M` by `±2^i` or `±2^{i+1} ≢ 0` (at `i = B − 1`, `cy_B` has weight `1 ≡ 2^B mod M`),
     observable by Lemma 5.
   - *End-around carry incrementer (`2B − 1` gates):* Every `(s_i, inc_i)` pair is realized in `[1, M − 1]^2`:
     - `(0, 0)`: `(1, 1)` (`s = 2, cy_B = 0`) for `i ≠ 1`, and `(2, 2)` (`s = 4, cy_B = 0`) for `i = 1`;
     - `(1, 0)`: `(1, 2)` (`i = 0`), `(2^i − 1, 1)` (`1 ≤ i ≤ B − 2`), `(2^{B−2}, 2^{B−2})` (`i = B − 1`);
     - `(0, 1)`: `(2^{B−1} + 2^i − 1, 2^{B−1})` (`0 ≤ i ≤ B − 2`), `(M − 1, 2^{B−1} + 1)` (`i = B − 1`);
     - `(1, 1)` (`0 ≤ i ≤ B − 2`): `(2^{B−1} + 2^{i+1} − 2, 2^{B−1} + 1)`.
     At `i = B − 1`, `s_{B−1} ∧ inc_{B−1} = 0` identically (as `s = 1^B, cy_B = 1` would require `U + V = 2M + 1 > 2M`),
     so `out_{B−1} = s_{B−1} ⊕ inc_{B−1}` visits all 3 reachable tuples `(0, 0), (1, 0), (0, 1)`, separating it
     from `{0, 1, s_{B−1}, ¬s_{B−1}, inc_{B−1}, ¬inc_{B−1}}` and every other wire. Every flip shifts `W mod M`
     by `±2^i` or `±2^{i+1} ≢ 0` (observable by Lemma 5).
4. **Root final adder `_final_add_2x(U', W')` (`7B − 7` gates) and `(B − 1)`-to-1 MUX (`3(B − 2)` gates):**
   Recall that `U' = rot_right(L_left, (D − 1) mod B)` and `W' = rot_right(L_right, (D − 1) mod B)` (multiplying each
   half-sum by `2^{−(D − 1)} mod M`). By Lemmas 4 and 4B.1, for ANY strictly nonzero pair `(u, w) ∈ [1, M − 1]^2`
   whose mod-`M` sum `(u + w) mod M = 2 x_S` is even (`x_S ∈ [0, 2^{B − 1} − 1]`), assigning
   `(2^{D − 1} u) mod M ∈ [1, M − 1]` to leaf `(Server 1, ∅) ∈ L_left`, `(2^{D − 1} w) mod M ∈ [1, M − 1]` to leaf
   `(Server 2, ∅) ∈ L_right`, and `0 mod M` to all other active leaves satisfies the Lemma 4 coset constraint
   `2^{D − 1} u + 2^{D − 1} w ≡ 2^D x_S (mod M)`, forces unique `B`-bit half-sums `L_left = (2^{D − 1} u) mod M` and
   `L_right = (2^{D − 1} w) mod M`, and after cyclic right shift by `(D − 1) mod B` realizes the **EXACT `B`-bit pair
   `(U', W') = (u, w)`** with zero `0^B / 1^B` ambiguity! Moreover, picking `S ⊇ {0} ∪ {m − r, …, m − 1}` (valid since
   `1 + r = (D + 1)/2 < D`) places TWO active leaves `leaves[0] = (Server 1, ∅)` and `leaves[1] = (Server 1, {0})` in
   `L_left`, and TWO active leaves `leaves[2V − 2] = (Server 2, {m − r, …, m − 1})` and `leaves[2V − 1] = (Server 2, ∅)`
   in `L_right`; assigning `(1, M − 1)` to each pair and `0 mod M` elsewhere satisfies `x_S = 0`. In `L_left`, every
   ancestor below the LCA of `leaves[0]` and `leaves[1]` has unique nonzero value `1` or `M − 1` (Lemma 4B.1), so their
   LCA computes `_add_1c(1, M − 1) = 1^B` identically, and every ancestor above it absorbs `0^B / 1^B` siblings to `1^B`
   (Lemma 4B.2), forcing `L_left = 1^B` regardless of tree shape; identically `L_right = 1^B`, and rotating `1^B` by
   `(D − 1) mod B` yields **`(U', W') = (1^B, 1^B)` identically**!
   Explicit valid witnesses separating every gate of `_final_add_2x` for every `B ≥ 4`:
   - *Bit-0 HA (`t_0, cy_1`):* `(2, 2), (1, M − 1), (M − 1, 1), (1, 1)` visit all 4 tuples `(U'_0, W'_0) ∈ {0, 1}^2`.
   - *Bit-`i` FA (`1 ≤ i ≤ B − 2`):* `i = 1`: `(4 if U'_1=0 else 2, 4 if W'_1=0 else 2)` (`cy_1 = 0`) and
     `(1 + 2 U'_1, 1 + 2 W'_1)` (`cy_1 = 1`); `2 ≤ i ≤ B − 2`: `(1 + 2^i U'_i, 1 + 2^i W'_i)` (`cy_i = 0`) and
     `((2^i − 1) + 2^i U'_i, 1 + 2^i W'_i)` (`cy_i = 1`) — all 8 triples with `(U' + W') mod M` even!
   - *Bit-`(B − 1)` (`p_{B−1}, t_{B−1}, g_{B−1}`):* All 8 triples `(U'_{B−1}, W'_{B−1}, cy_{B−1})` via
     `(1, 1), (1, 2^{B−1} + 1), (2^{B−1} + 1, 1), (2^{B−1} + 1, 2^{B−1})` (`cy_{B−1} = 0`) and
     `(2^{B−2}, 2^{B−2}), (2^{B−2} + 1, 3·2^{B−2}), (3·2^{B−2}, 2^{B−2} + 1), (3·2^{B−2} + 1, 3·2^{B−2})` (`cy_{B−1} = 1`).
   - *`d_1 = t_0 ∨ g_{B−1}`:* All 4 input tuples `(t_0, g_{B−1}) ∈ {0, 1}^2`, each flipping `res[0]` (`c = 0`):
     `(0, 0)` at `(1, 1)` (`x_S = 1`); `(0, 1)` at `(1^B, 1^B)` (`x_S = 0`, Lemma 4B.2); `(1, 0)` at `(1, M − 1)`
     (`U' + W' = M = 1^B`, `x_S = 0`, `t_0 = 1`, `g_{B−1} = 0`); `(1, 1)` at `(2^{B−1} + 1, 2^{B−1})` (`x_S = 1`).
   - *Incrementer (`res_j = t_{j+1} ⊕ d_{j+1}`, `d_{j+2} = t_{j+1} ∧ d_{j+1}`, `0 ≤ j ≤ B − 2`):*
     `(0, 0)` via `(1, 1)` (`j ≥ 1`) and `(2, 2)` (`j = 0`); `(1, 0)` via `(2^j, 2^j)`; `(0, 1)` via
     `(2^{B−1} + 2^j, 2^{B−1} + 2^j − 1)` (`t = 2^{j+1} − 1, d_1 = 1`); `(1, 1)` via `(1, M − 1)` (`t = 1^B, d_1 = 1`).
   - *`(B − 1)`-to-1 MUX (`3(B − 2)` gates):* Setting `x_S = 2^c` (`c ∈ [0, B − 2]`) separates every MUX gate.
5. **Executable `full=True` ODC scans inside `costs.small_case_test()`:** `_full_odc_check(..., full=True)` directly
   verifies **`0` removable gates** (`0` const, `0` input-wire, `0` other-wire, `0` absorbable NOT) across BOTH:
   - all `495` gates of `AFD(7, 3, B = 4)` `Reconstruct` on `2,500` real `Preprocess`-generated valid executions, AND
   - all **`4,334` gates of degree-5 `AFD(11, 5, B = 4)` `Reconstruct`** (directly covering all **`55` higher-order
     predicate gates `π_E`**, all `268` masking blocks, all `132` internal `_add_1c` adders, `_final_add_2x`, and
     the MUX tree) on `9,003` real valid executions including an explicit Lemma 4B.2 `(1^B, 1^B)` witness!



---

# Part B: Antipodal Even-Odd Hadamard (`aeh4_B32768`)

# Antipodal Even-Odd Hadamard Two-Server PIR over One's-Complement Rings (`aeh4-1c-4KiB`)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every power-of-two lane width `B ≥ 4` dividing the
> 4 KiB block size `w = 32768` (`m_w = w / B = 2^d ≥ 1` parallel lanes per block), we encode 4 database records of
> `m_w·(B − 1)` bits each into the one's-complement ring `Z_{2^B − 1}^{m_w}`, where `2` is invertible
> (`2^{−1} = 2^{B − 1}` is a zero-gate cyclic bit shift) and antipodal folding `{s, −s}` on the 16 sign vectors
> `s ∈ {−1, +1}^4` halves both servers' storage to **4 blocks (`S = 4w ≈ 1.000n`)** with **1 block read per server
> (`R = 1`, `W ≈ 0.250n`)** and **zero online server gates (`G_A,j = 0`)**. Combined via direct sum with Part A's
> `afd_m19D9` (`S/n = 2.838`, `W/n = 0.0545`), `afd_m19D9 + aeh4_B32768` achieves `W = 143,638,058,884,906` within
> `S ≤ 2.0n` and `W = 239,374,045,474,692` within `S ≤ 1.1n` at `n = 10^{15}`.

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

## 2. Correctness (`ε_c = 0`)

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

For `aeh4_B{B}`, `u ∈ {0, 1}^2` is uniform and independent of `i`, so
`q_1 = u` is uniform on `{0, 1}^2` and, for every fixed `r'`, `q_2 = u ⊕ r'` is uniform on `{0, 1}^2` (`ε_p = 0`). ∎

## 4. Circuits and exact gate counts

All circuits use the standard 2-input gate basis (`Circuit.gate`: any 2-input Boolean function costs 1; wires,
fan-out, and constants are free).

### 4.1 Preprocessing: `G_P,1 = G_P,2 = m_w · (48 · B − 52)` (`aeh4_B{B}`)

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

### 4.2 Query: `G_Q = 2` (`aeh4_B{B}`)

`build_aeh4_query` computes `v_0 = u_0 ⊕ r'_0` and `v_1 = u_1 ⊕ r'_1` (`2` XOR gates).

### 4.3 Answer: `R_j = B_j = 1`, `U_j = w`, `G_A,j = 0`

Direct 1-block lookup indexed by `q_j` (`0` answer gates; all `w` bits returned and used).

### 4.4 Reconstruction: `G_R = 6w + 6B − 8` (`aeh4_B{B}`)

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

**Jointly valid-execution non-removability (§5 kind 3) for `aeh4_B32768` (`m_w = 1, B = 32768`) and every `(m_w = 2^d ≥ 1, B ≥ 4)`:**
Let `H = 2^{B−1}` and `M = 2^B − 1`. Every bit of `Aw` and `Bw` is individually observable at both polarities (`0 → 1` and `1 → 0`) on valid `Preprocess`-generated executions:
- *At `x = (0, 0, 0, 0), r' = 00, u = 00`* (`v = 00, neg_flag = 0, flip_B = 1`): `Preprocess(0, 0, 0, 0)` outputs `A_{00} = 0^B, B_{00} = 1^B`, so `Ap = Bw ⊕ 1^B = 0^B` and `S = 0`. Flipping any single bit `j ∈ [B]` of `Ap` or `Bp` from `0` to `1` yields `Ap + Bp = 2^j`, giving `S = 1 ≠ 0` when `j = 0` (`t_0 = 1 ⇒ d_1 = 1`) and `S = 2^{j−1} ≠ 0` when `j ≥ 1`.
- *At `x = (0, 0, 0, 0), r' = 11, u = 01`* (`v = 10, neg_flag = 0, flip_B = 0`): `Preprocess(0, 0, 0, 0)` outputs `A_{01} = 1^B, B_{10} = 1^B`, so `Ap = Bp = 1^B` and `S = 0`. Flipping any single bit `j ∈ [B]` of `Ap` or `Bp` from `1` to `0` yields `Ap + Bp = 2M − 2^j`, giving `S = H − 1 ≠ 0` (`j = 0`), `S = H − 2^{j−1} ≠ 0` (`1 ≤ j ≤ B − 2`), and `S = H/2 − 1 ≠ 0` (`j = B − 1`).
1. **Lane MUXes (`0` gates at `m_w = 1`) and bit MUX (`B − 1 = 32767`):** Because lanes are preprocessed independently and every bit of `Aw, Bw` is observable in both polarities at `(0, 0, 0, 0)` (`Ap = Bp = 0^B` vs `Ap = Bp = 1^B`), placing contrasting lane contents `(0, 0, 0, 0)` and `(H − 1, 0, 0, 0)` across lanes separates every gate of all `2B` `m_w`-to-1 lane MUX trees from `{0, 1, w, ¬w}`. Similarly, setting `r' = 11, u = 00` and `x = (x_0, 0, 0, 0)` gives `S_{1..B−1} = x_0` for arbitrary `x_0 ∈ [0, H − 1]`, separating every gate of the `(B − 1)`-to-1 bit MUX tree.
2. **Control flags (`5` gates) and conditional-negation XORs (`2B` gates):** Varying `(r', u) ∈ {0, 1}^4` across databases `(0, 0, 0, 0)`, `(1, 0, 0, 0)`, `(0, 1, 0, 0)`, `(0, 0, 1, 0)`, `(0, 0, 0, 1)` visits all 4 truth-table rows of `add_flag = r'_1 ∧ r'_0`, `t_a = u_1 ∧ ¬r'_0`, `t_b = u_0 ∧ ¬r'_1`, `neg_flag = t_a ⊕ t_b`, and `flip_B = neg_flag XNOR add_flag`, and all 4 pairs `(Aw_j, neg_flag)` and `(Bw_j, flip_B)` at observable executions.
3. **Truncated adder (`5B − 6` gates), unified round-up carry `d_1 = t_0 ∨ (Ap_{B−1} ∧ Bp_{B−1})` (`2` gates), and incrementer (`2B − 3` gates):**
   - For any `x_0 ∈ [0, H − 1]` and any `a ∈ [0, M − 1]`, the system `x_1 + x_2 + x_3 ≡ a − x_0 (mod M)` with `x_1, x_2, x_3 ∈ [0, H − 1]` always has a solution (since `3(H − 1) = 3·2^{B−1} − 3 > M`), so `(Ap, Bp)` at `r' = 11, u = 00` realizes every pair with `Ap + Bp ≡ 2 x_0 (mod M)`. In particular, for every bit `j ∈ [1, B − 2]`, the carry-chain databases `(2^j − 1, 1, 2^j, 0)`, `(2^j, 2^j − 1, 1, 0)`, `(H − 1, 2^j, 2^j − 1, 0)`, `(H − 1, 2^j − 1, 2^j, 0)` exercise all 4 input pairs of every full-adder and incrementer gate at observable executions.
   - For `d_1 = t_0 ∨ g_{B−1}` (`g_{B−1} = Ap_{B−1} ∧ Bp_{B−1}`), four explicit valid `Preprocess`-generated executions for every `B ≥ 4` visit all 4 input tuples `(t_0, g_{B−1}) ∈ {0, 1}^2` with flipping `d_1` changing `S[1]` (`pos = 0`):
     - `(0, 0)`: `x = (0, 0, 0, 0), r' = 00, u = 00 ⇒ Ap = 0^B, Bp = 0^B, d_1 = 0` (`S = 0` vs `1`);
     - `(0, 1)`: `x = (0, 0, 0, 0), r' = 11, u = 01 ⇒ Ap = 1^B, Bp = 1^B, d_1 = 1` (`S = 0` vs `H − 1`);
     - `(1, 0)`: `x = (0, 0, 0, 0), r' = 00, u = 10 ⇒ Ap = 0^B, Bp = 1^B, d_1 = 1` (`S = 0` vs `H − 1`);
     - `(1, 1)`: `x = (1, H − 1, H − 1, 0), r' = 01, u = 00 ⇒ Ap = 1^B, Bp = M − 1, d_1 = 1` (`S = H − 1` vs `H − 2`).
4. **Executable `full=True` single-gate replacement verification inside `costs.py` (`small_case_test`):** Running `{"mode": "small_case_test"}` directly executes an exact bit-sliced single-gate replacement scan (`_full_odc_check`, testing `{0, 1, w, ¬w}` for every non-descendant existing wire `w` plus absorbable `NOT`s) across `Preprocess` on both servers at `B = 4` (exhaustive over all `4,096` databases) and `B = 8` (explicit carry-chain + seeded databases), `Query` (exhaustive over all `16` inputs), and `Reconstruct` at `(m_w = 1, B = 4)` and `(m_w = 2, B = 4)` (real `Preprocess`-generated valid executions), asserting **`0` removable gates** in every case.


---

# Part C: Exact Native Points, Nominated Direct Sums at `n = 10^{15}`, and Relationship to Published PIR (`rules.md` §6–§7)

Both native points exported by `costs.py` are perfectly correct (`ε_c = 0`) and perfectly one-server private (`ε_p = 0`), with identical servers (`B = w = 32768`):
- **`afd_m19D9` (`m = 19, D = 9, r = 4`):** `n_0 = 3,026,949,926`, `S_j = 8,589,934,592`,
  `R_j = B_j = 5,036`, `U_j = 165,019,648`, `G_A,j = 18`,
  `G_P,j = 862,488,026,600`, `C_q,j = 18`, `C_a,j = 165,019,648`,
  `G_Q = 2,382`, `G_R = 2,970,121,815`.
- **`aeh4_B32768` (`B = 32768, m_w = 1`):** `n_0 = 131,068`, `S_j = 131,072`,
  `R_j = B_j = 1`, `U_j = 32,768`, `G_A,j = 0`,
  `G_P,j = 1,572,812`, `C_q,j = 2`, `C_a,j = 32,768`,
  `G_Q = 2`, `G_R = 393,208`.

1. **`S ≤ 1.1n` headline direct sum (`17,970 · afd_m19D9 + 7,214,619,204 · aeh4_B32768`):**
   - Coverage: `17,970 · 3,026,949,926 + 7,214,619,204 · 131,068 = 1,000,000,000,000,092 ≥ 10^{15}`.
   - Exact scores: `W = 239,374,045,474,692`, `S = 1,099,995,692,924,928` (`1.099996n`),
     `C = 239,374,045,151,252`, `L = 1,436,246,251,113,628`, `P = 27,946,145,190,408,576`.

## Relationship to published PIR constructions (`rules.md` §7)

Classical two-server PIR schemes include linear/Hadamard schemes (Chor–Goldreich–Kushilevitz–Sudan 1995;
Beimel–Ishai–Malkin 2000; Beimel–Ishai–Kushilevitz–Raymond 2002), low-communication polynomial / matching-vector
schemes (Woodruff–Yekhanin 2005; Dvir–Gopi 2015), and doubly-efficient finite-difference DEPIR (Lin–Mook–Wichs 2023;
Henzinger–Ragavan ePrint 2025/2008). Combining **both** one's-complement antipodal families over `Z_{2^{32768} − 1}` —
`afd_m19D9` (`S/n = 2.838`, `W/n = 0.0545`) and `aeh4_B32768` (`S/n = 1.000`, `W/n = 0.2500`) — yields a steeper
work-vs-storage slope (`ΔW / ΔS = 0.1064`) than combining binary Half-Cube `hc_D13` (`S/n = 3.23`, `W/n = 0.0472`,
slope `0.0910`) with `aeh4_B32768`, cutting `S ≤ 2.0n` server work to `143.64T` (`-33.51%` below `6e3d6bc`) and
`S ≤ 1.1n` server work to `239.37T`!
