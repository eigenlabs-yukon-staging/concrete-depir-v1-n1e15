# Block-Simplex Degree-3 Two-Server PIR over F₂ (`block-simplex3-pow2`)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every integer `B ≥ 8` and `k ≥ 2` (`L = 2^k`,
> `m = B·L`), we embed a database of `n0 = C(B, 3)·L^3` bits as a homogeneous degree-3 multilinear polynomial over F₂
> supported on triples spanning three distinct blocks of `[B]`. Both servers store the raw database without
> preprocessing (`S_j = n0`, `G_P,j = 0`) and return only the `m` partial derivatives `∂_p f(q_j)` (`C = 2m`,
> cancelling `f(q_j)` completely by odd-degree parity). On the client, colex unranking of the block triple
> `{b_1 < b_2 < b_3} ⊆ [B]` drives `B` per-block enabled `k`-bit decoders using `2m − 2B` gates, cutting both
> communication `C` (`364,544` bits, `44.4%` below 3D Cube) and client work `L` (`1,130,630` gates, `31.1%` below
> 3D Cube) at `n = 10^{15}` while strictly dominating 3D Cube on all five axes `(W, S, C, L, P)`.

Notation. `w = 32768`. `C(a, b)` is a binomial coefficient (`0` if `b < 0` or `b > a`). `[B] = {0, …, B − 1}`.
All bit arithmetic is over F₂ (`⊕` is XOR, `¬` is NOT).

## 0. The theorem

**Theorem.** Let `B ≥ 8` and `k ≥ 2` be integers, and put `L = 2^k`, `m = B·L`, and `n0 = C(B, 3)·L^3`. There is a
two-server PIR scheme for databases of `n0` bits, with perfect correctness (`ε_c = 0`) and perfect one-server privacy
(`ε_p = 0`), whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Exact value |
|---|---|
| `S_j` (bits stored) | `n0 = C(B, 3)·L^3` |
| `R_j` (read nodes) | `⌈n0 / w⌉` |
| `B_j` (distinct blocks read) | `⌈n0 / w⌉` |
| `U_j` (distinct stored bits used) | `n0` |
| `G_A,j` (answer gates) | `C(B, 3)·(4·L^3 + 4·L^2 − 3·L) + m·(C(B − 1, 2) − 1)` |
| `G_P,j` (preprocessing gates) | `0` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `m` |

and, for the client,

    G_Q = U_3(B) + 3k + (4B − 12)k + B·(2L − 2) + m,
    G_R = 3m − 1,

where `U_3(B)` is the procedure-defined gate count of the colex 3-subset unranking circuit `build_unrank3(B)` (§4.2),
an exact integer computed by `costs.py`.

## 1. The scheme

**Index.** Since `L^3 = 2^{3k}` is a power of two, the index `i ∈ [n0]` decomposes by pure wiring (`0` gates) into:
- `x_1 = i[0 .. k − 1] ∈ [L]`,
- `x_2 = i[k .. 2k − 1] ∈ [L]`,
- `x_3 = i[2k .. 3k − 1] ∈ [L]`,
- `r = ⌊i / 2^{3k}⌋ ∈ [C(B, 3)]`, the colex rank of a unique 3-subset `{b_1 < b_2 < b_3} ⊆ [B]`.

**Polynomial and stored structures (`S_1 = S_2 = n0`, `G_P,j = 0`).** Partition `[m]` into `B` blocks of `L`
variables `y_{b, t}` (`b ∈ [B], t ∈ [L]`). Each database bit `x_i` is written `X^{(b_1, b_2, b_3)}_{x_1, x_2, x_3}`
and defines the homogeneous degree-3 multilinear polynomial over F₂:

    f(y) = ⊕_{0 ≤ b_1 < b_2 < b_3 < B}  ⊕_{u, v, w ∈ [L]}  X^{(b_1, b_2, b_3)}_{u, v, w} · y_{b_1, u} · y_{b_2, v} · y_{b_3, w}.

Both servers store the raw `n0` bits packed sequentially into `⌈n0 / w⌉` blocks of `w = 32768` bits (no preprocessing,
`G_P,j = 0`).

**Query.** Let `S = {(b_1, x_1), (b_2, x_2), (b_3, x_3)} ⊆ [B] × [L]` (`|S| = 3`) and let `v = 1_S ∈ {0, 1}^m` be its
3-hot indicator vector. The client computes `v` from `(x_1, x_2, x_3, r)`, draws `m` independent fair coins
`z ∈ {0, 1}^m`, sends `q_1 = z` to server 1 and `q_2 = z ⊕ v` to server 2 (`C_q,1 = C_q,2 = m`), and keeps `v`.

**Answer.** Server `j` reads all `⌈n0 / w⌉` blocks sequentially (reading every stored bit once) and computes, for
every `(b, t) ∈ [B] × [L]`, the single-coordinate partial derivative

    A_j[b, t] = ∂_{b, t} f(q_j) = ⊕_{\substack{T = \{(b, t), (b', u'), (b'', u'')\} \\ b, b', b''\text{ distinct}}} X_T · q_{j, b', u'} · q_{j, b'', u''}.

Server `j` returns the `m` bits `(A_j[b, t])_{(b, t) ∈ [B] × [L]}` (`C_a,j = m`). Note that `f(q_j)` itself is NOT
computed or transmitted.

**Reconstruction.** The client computes and outputs

    y_out = ⊕_{p = 0}^{m − 1} (v_p ∧ (A_1[p] ⊕ A_2[p])).

## 2. Correctness

Fix the database `X`, the target `S = {p_1, p_2, p_3} = {(b_1, x_1), (b_2, x_2), (b_3, x_3)}`, and coins `z`.

**Lemma 1 (Partial-derivative cancellation).** `⊕_{p ∈ S} (∂_p f(z) ⊕ ∂_p f(z ⊕ 1_S)) = X_S`.

*Proof.* By linearity over F₂ it suffices to check a single degree-3 monomial `g(y) = y_{u_1} y_{u_2} y_{u_3}` on
`T = {u_1, u_2, u_3}` (`|T| = 3`). Notice `∂_p g(y) = Π_{u ∈ T \ {p}} y_u` if `p ∈ T`, and `0` otherwise. Write
`Δ(g) = ⊕_{p ∈ S ∩ T} (∂_p g(z) ⊕ ∂_p g(z ⊕ 1_S))`:
- **Case `|S ∩ T| = 0`:** The sum is empty, so `Δ(g) = 0`.
- **Case `|S ∩ T| = 1`:** Say `S ∩ T = {p}`. Every `u ∈ T \ {p}` lies outside `S`, so `(z ⊕ 1_S)_u = z_u`, giving
  `∂_p g(z ⊕ 1_S) = ∂_p g(z)` and hence `Δ(g) = 0`.
- **Case `|S ∩ T| = 2`:** Say `S ∩ T = {p, p'}` and `T \ S = {w}`. Then `∂_p g(z) ⊕ ∂_p g(z ⊕ 1_S) = z_{p'} z_w ⊕ (1 ⊕ z_{p'}) z_w = z_w`,
  and symmetrically `∂_{p'} g(z) ⊕ ∂_{p'} g(z ⊕ 1_S) = z_p z_w ⊕ (1 ⊕ z_p) z_w = z_w`. Their XOR is `z_w ⊕ z_w = 0`.
- **Case `|S ∩ T| = 3` (`T = S = {p_1, p_2, p_3}`):** For `p = p_1`,
  `∂_{p_1} g(z) ⊕ ∂_{p_1} g(z ⊕ 1_S) = z_{p_2} z_{p_3} ⊕ (1 ⊕ z_{p_2})(1 ⊕ z_{p_3}) = 1 ⊕ z_{p_2} ⊕ z_{p_3}`.
  Summing cyclically over `p ∈ {p_1, p_2, p_3}` gives `(1 ⊕ 1 ⊕ 1) ⊕ 2·(z_{p_1} ⊕ z_{p_2} ⊕ z_{p_3}) = 1` over F₂.

Hence `⊕_{p=0}^{m-1} (v_p ∧ (A_1[p] ⊕ A_2[p])) = ⊕_{p ∈ S} (∂_p f(z) ⊕ ∂_p f(z ⊕ 1_S)) = X_S = x_i` identically:
correctness is perfect (`ε_c = 0`). ∎

## 3. Privacy

Server 1 receives `q_1 = z`, uniform on `{0, 1}^m`. Server 2 receives `q_2 = z ⊕ v`, which for every fixed `v` is
likewise uniform on `{0, 1}^m`. Both servers use no coins and compute deterministic answers from `(DS_j, q_j)`. Hence
each server's complete view is identically distributed for all indices `i`: privacy is perfect (`ε_p = 0`).

## 4. Circuits, exact gate counts, and absence of §5 padding

### 4.1 Preprocessing: `G_P,j = 0`, `S_j = n0`

Both servers store the `n0` raw database bits directly (`0` preprocessing gates). Every stored bit participates in
three partial-derivative outputs on every execution with non-zero probability (`U_j = n0`, zero padding).

### 4.2 Query: `G_Q = U_3(B) + 3k + (4B − 12)k + B·(2L − 2) + m`

The query circuit has three disjoint stages:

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

   **Universal correctness of `build_unrank3(B)` for every `B ≥ 8`:**
   For any rank `r_0 ∈ [0, C(B, 3))` naming `{b_1 < b_2 < b_3} ⊆ [B]`, let `(t*, r*)` at step `p` be the exact
   greedy state (`t* = |{b_1, b_2, b_3} ∩ {0, …, p}| ∈ {0, 1, 2, 3}`, `r* = Σ_{u=1..t*} C(b_u, u)`). By downward
   induction on `p = B − 1, …, 0`, we maintain:
   - **(I1):** For every `t ∈ T` (`t ∈ {1, 2, 3}`), `τ_t = [t* = t]`.
   - **(I2):** If `t* ≥ 1`, `s_bus mod 2^{w_{t*}} = r* + δ`, where `δ = 0` or `δ = 2^j` (`j ∈ P_{t*}`, `j < w_{t*}`)
     satisfying the forced-take chain `C(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `rem_w ≤ j`.
   - **(I3):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}`.

   *Proof sketch (exact induction):*
   Base `p = B − 1` holds (`t* = 3, r* = r_0, τ_3 = 1, δ = 0, P_3 = ∅`). At step `p`:
   - On `t* ≥ 1`, if `δ = 0`, Rule 3 only skips `kb = 1` OR gates at `j ≥ rem_w` whose prefix `≥ cap_{t*}`, which never
     alters `[r* ≥ C(p, t*)]` or carries `c_0, …, c_{rem_w − 1}`; if `δ = 2^j`, Rule 3 is disabled and `C(p, t*) ≤ r* < 2^j`
     ensures `C(p, t*) ≤ r* + 2^j < 2^{j+1} ≤ 2^{w_{t*}}` (giving `carry = 1`) with identical bits `< j`.
   - On `t ≠ t*`, (I3) ensures `s_bus ∈ I_{t*}`: clause (a) forces masked `s_bus mod 2^{w_t} < C(p, t) ⇒ carry = 0`;
     clause (b) (`t = 1, t* ≥ 2`) fires `incs[1] = 1` only when `incs[t*] = 1` already fires, leaving `u[p] = 1`,
     `stay_1 = 0 ∧ ¬incs[1] = 0`, `s`, `h_2[p]`, and `h_3[p]` completely unaffected.
   - Hence **`incs[3] = [t* = 3 ∧ take] = [b_3 = p]`** and **`incs[2] = [t* = 2 ∧ take] = [b_2 = p]`** are **exact**
     for every `p`, and **`u[p] = [p ∈ {b_1, b_2, b_3}]`** is **exact** for every `p`!
   - Preservation of (I1) follows from exactness of `incs[2], incs[3]` and exactness of `incs[1]` on `t* ∈ {0, 1}`.
   - Preservation of (I2) follows because only `j = rem_w − 1` can satisfy `s_min + 2^j ≥ cap_{t*}`, `_check_multistep_r4b`
     verifies the complete forced-take chain on the unique `c_j = 0` block `[s_min, min(cap_{t*} − 1, s_min + low − 1)]`,
     and the eligibility guard prevents stacking (`|P_t| ≤ 1`).
   - Preservation of (I3) follows by monotonicity of `merge_iv_c` and `split_blocks_c`. ∎

2. **Stage 2 — Local offset selection and per-block enabled decoders (`3k + (4B − 12)k + B·(2L − 2)` gates).**
   Precompute pairwise offset differences `d_{12}[j] = x_1[j] ⊕ x_2[j]`, `d_{13}[j] = x_1[j] ⊕ x_3[j]`, and
   `d_{23}[j] = x_2[j] ⊕ x_3[j]` for `j = 0, …, k − 1`: **`3k` gates**.
   For each block `t ∈ [B]`, define its enable `en_t = u[t]` (`0` gates!) and its `k`-bit local offset `y_t[0..k − 1]`:
   - `t = 0`: only `b_1 = 0` is possible, so `y_0 = x_1` (`0` gates).
   - `t = 1`: when `en_1 = 1`, `b_2 = 1 ⇔ h_2[1] = 1` and `b_1 = 1 ⇔ h_2[1] = 0`, so
     `y_1[j] = x_1[j] ⊕ (h_2[1] ∧ d_{12}[j])` (`2k` gates).
   - `2 ≤ t ≤ B − 3`: when `en_t = 1`, `h_2[t]` and `h_3[t]` are disjoint, with `h_2[t] = h_3[t] = 0 ⇔ b_1 = t`, so
     `y_t[j] = (x_1[j] ⊕ (h_2[t] ∧ d_{12}[j])) ⊕ (h_3[t] ∧ d_{13}[j])` (`4k` gates each, `(4B − 16)k` total).
   - `t = B − 2`: when `en_{B−2} = 1`, `b_3 = B − 2 ⇔ h_3[B − 2] = 1` and `b_2 = B − 2 ⇔ h_3[B − 2] = 0`, so
     `y_{B−2}[j] = x_2[j] ⊕ (h_3[B − 2] ∧ d_{23}[j])` (`2k` gates).
   - `t = B − 1`: only `b_3 = B − 1` is possible, so `y_{B−1} = x_3` (`0` gates).
   Total offset-selection gates: `3k + 2k + (4B − 16)k + 2k = 3k + (4B − 12)k` gates.
   Next, for each block `t ∈ [B]`, build a `k`-bit enabled decoder rooted at `en_t` on `y_t[0..k − 1]`: starting from
   `cur = [en_t]`, level `j = 0, …, k − 1` replaces each `w ∈ cur` by `(w ∧ ¬y_t[j], w ∧ y_t[j])` (`2^{j+1}` gates,
   forcing positive outputs at the final level `j = k − 1`). Each block uses `2 + 4 + … + L = 2L − 2` gates, producing
   `v[t·L + u] = [t ∈ {b_1, b_2, b_3} ∧ u = x_{rank(t)}]` (`B·(2L − 2)` gates across all `B` blocks).

3. **Stage 3 — Query masking (`m` gates).** `q_{2, p} = z_p ⊕ v_p` for `p = 0, …, m − 1` (`m` XOR gates).

Because `x_1, x_2, x_3, z` are disjoint from the rank input wires `s`, no gate merges between Stages 1, 2, and 3,
giving the exact gate count `G_Q = U_3(B) + 3k + (4B − 12)k + B·(2L − 2) + m`.

**Exhaustive small-case, branch-coverage, line-coverage, and ODC verification (`rules.md` §5, §8.5):**
- `costs.small_case_test()` verifies `branch_coverage_report()` (`0` of the 15 firing branches across all 6 listed
  `PARAMS` missed by `SMALL_B = [8, 9, 10, 15]`), mechanically verifies `(I1)–(I3)` and exact `(u, h_2, h_3)` outputs
  for every rank in `[0, C(B, 3))` on all `B ∈ SMALL_B`, verifies exact `G_Q` gate counts at `(8, 2), (9, 2), (10, 2),
  (12, 3), (15, 2)`, and verifies end-to-end PIR correctness at `(B = 8, k = 2)`.
- Source-line coverage (`sys.settrace` over `build_unrank3` + helpers): **279** lines executed by `SMALL_B` vs.
  **277** lines executed by all 6 listed `PARAMS` (**0** missing lines).
- `checkers/odc_scan.py` (`rules.md` §5 kind-3 scanner, `full=False`) exhaustively scanned the **entire**
  `build_bs_query(B, 2)` circuit over all `C(B, 3)·64` valid indices and active coins at `B = 8` (`227` gates, `3,584`
  indices) and `B = 9` (`271` gates, `5,376` indices) and confirmed **`0` ODC-removable gates and `0` absorbable NOTs**.

| Construction branch | Exhaustive firings (`SMALL_B`) | Listed `PARAMS` firings (6 pts) | Exhaustive `B` cases firing it |
|---|---:|---:|---|
| `block_hull_collapse` | 8 | 2,356 | `15`×8 |
| `carry_kb0` | 188 | 13,222 | `8`×22, `9`×31, `10`×41, `15`×94 |
| `carry_kb1` | 180 | 7,653 | `8`×29, `9`×35, `10`×41, `15`×75 |
| `const_zero` | 12 | 18 | `8`×3, `9`×3, `10`×3, `15`×3 |
| `iv_hull_collapse` | 1 | 83 | `15`×1 |
| `rule1_skip_t1` | 30 | 690 | `8`×5, `9`×6, `10`×7, `15`×12 |
| `rule2_trim_rem_w` | 60 | 1,380 | `8`×10, `9`×12, `10`×14, `15`×24 |
| `rule3_cap_prefix_skip` | 13 | 3,492 | `8`×1, `9`×1, `10`×1, `15`×10 |
| `rule4_normal_kb0` | 100 | 6,897 | `8`×11, `9`×16, `10`×21, `15`×52 |
| `rule4_normal_kb1` | 103 | 5,965 | `8`×16, `9`×19, `10`×23, `15`×45 |
| `rule4b_1step_kb0` | 4 | 6 | `8`×1, `9`×1, `10`×1, `15`×1 |
| `rule4b_1step_kb1` | 4 | 6 | `8`×1, `9`×1, `10`×1, `15`×1 |
| `rule5_guarded` | 84 | 2,061 | `8`×13, `9`×16, `10`×20, `15`×35 |
| `rule5_t1_dom` | 4 | 0 | `8`×2, `9`×2 |
| `rule5_unguarded` | 6 | 9 | `8`×2, `9`×2, `10`×1, `15`×1 |

Exact `U_3(B)` values for the 6 listed points:

| `(B, k)` | `L = 2^k` | `m = B·L` | `U_3(B)` | `G_Q` | `G_R` | `L = G_Q + G_R` |
|---|---:|---:|---:|---:|---:|---:|
| `(13, 14)` | 16,384 | 212,992 | 256 | 639,808 | 638,975 | 1,278,783 |
| `(24, 13)` | 8,192 | 196,608 | 696 | 591,603 | 589,823 | 1,181,426 |
| `(46, 12)` | 4,096 | 188,416 | 1,790 | 569,046 | 565,247 | 1,134,293 |
| `(90, 11)` | 2,048 | 184,320 | 4,424 | 561,065 | 552,959 | 1,114,024 |
| `(179, 10)` | 1,024 | 183,296 | 10,670 | 567,270 | 549,887 | 1,117,157 |
| `(356, 9)` | 512 | 182,272 | 24,976 | 583,815 | 546,815 | 1,130,630 |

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

## 5. Cost theorem and headline scores at `n = 10^{15}`

Collecting §4 establishes the exact theorem of §0. At `n = 10^{15}`, padding `bs_B356_k9` (`B = 356, k = 9, L = 512,
m = 182,272, n0 = 1,000,783,751,413,760 ≥ 10^{15}`) achieves exact scored costs:

- `W = 5,011,737,379,944,448` (`5.012 × 10^{15}`, `11.0%` lower than 3D Cube)
- `S = 1,000,783,751,413,760` (`1.001 n`, `11.1%` lower than 3D Cube)
- `C = 364,544` (`44.4%` lower than 3D Cube; `646,809×` lower than starter!)
- `L = 1,130,630` (`31.1%` lower than 3D Cube; `834,197×` lower than starter!)
- `P = 1,000,783,751,413,760` (`1.001 n`, `11.1%` lower than 3D Cube)
- `C·L = 4.122 × 10^{11}` (`2.61×` lower than 3D Cube!)

## 6. Native points

`costs.py` declares 6 native points at `n = 10^{15}`: `(13, 14)`, `(24, 13)`, `(46, 12)`, `(90, 11)`, `(179, 10)`,
and `(356, 9)` (headline). No direct sums are nominated.

## 7. Relation to published work

- **Source.** Woodruff and Yekhanin (*A Geometric Approach to Information-Theoretic Private Information Retrieval*,
  CCC 2005 / SIAM J. Comput. 2007) introduced degree-3 partial-derivative two-server PIR over general fields (`C = O(n^{1/3})`),
  and Chor–Goldreich–Kushilevitz–Sudan (1995) introduced the `3`-dimensional cube (`C = 6 n^{1/3}`).
- **What is new here.** (1) Working over F₂ with a homogeneous degree-3 polynomial where odd-degree parity cancels
  `f(q_1)` and `f(q_2)` completely so servers transmit only the `m` partial derivatives (`C = 2m ≈ 2(6n)^{1/3} ≈ 3.634 n^{1/3}`
  instead of `6 n^{1/3}` — `39.4%` asymptotically below 3D cube and `44.4%` below power-of-two 3D cube); (2) the
  **Block-Simplex** factorization `n0 = C(B, 3)·2^{3k}`, which splits the index into `(x_1, x_2, x_3, r)` with zero
  divmod gates and feeds `u[t], h_2[t], h_3[t]` from colex 3-subset unranking into `B` per-block enabled `k`-bit
  decoders using only `2m − 2B` decoder gates, cutting client work `L` by `31%` and `C·L` by `2.61×` while strictly
  dominating power-of-two 3D Cube on all five axes `(W, S, C, L, P)`.
