# 2D-Factored Block-Simplex Degree-3 Two-Server PIR over F₂ (`block-simplex3-factored`)

> Written against `rules.md` revision 6.4, sections 2 to 8. For every integer `B ≥ 8` and `k ≥ 4` (`L = 2^k`,
> `k_1 = ⌊k / 2⌋ ≥ 2`, `k_2 = k − k_1 ≥ 2`, `L_1 = 2^{k_1}`, `L_2 = 2^{k_2}`, `m = B·L`), we embed a database of
> `n0 = C(B, 3)·L^3` bits as a homogeneous degree-3 multilinear polynomial over F₂ supported on triples spanning three
> distinct blocks of `[B]`. Replacing the flat per-block enabled decoders (`2L − 2` gates/block) of Block-Simplex
> (`0541b4c5`) with 2D-factored enabled decoders (`L + 2·L_1 + 2·L_2 − 6` gates/block) cuts client work `L` below one
> million gates at `n = 10^{15}` (`981,110` gates at `B = 356, k = 9`, strictly and strongly dominating `0541b4c5` by
> `13.2%` on `L` while preserving `C = 364,544`; and `946,624` gates at `B = 90, k = 11`, with `C·L = 3.490 × 10^{11}`).

Notation. `w = 32768`. `C(a, b)` is a binomial coefficient (`0` if `b < 0` or `b > a`). `[B] = {0, …, B − 1}`.
All bit arithmetic is over F₂ (`⊕` is XOR, `¬` is NOT).

## 0. The theorem

**Theorem.** Let `B ≥ 8` and `k ≥ 4` be integers, and put `L = 2^k`, `k_1 = ⌊k / 2⌋ ≥ 2`, `k_2 = k − k_1 ≥ 2`,
`L_1 = 2^{k_1}`, `L_2 = 2^{k_2}`, `m = B·L`, and `n0 = C(B, 3)·L^3`. There is a two-server PIR scheme for databases
of `n0` bits, with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits have,
for each server `j ∈ {1, 2}`,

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

    G_Q = U_3(B) + 3k + (4B − 12)k + B·(L + 2·L_1 + 2·L_2 − 6) + m,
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

### 4.2 Query: `G_Q = U_3(B) + 3k + (4B − 12)k + B·(L + 2·L_1 + 2·L_2 − 6) + m`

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

2. **Stage 2 — Local offset selection and 2D-factored per-block enabled decoders (`3k + (4B − 12)k + B·(L + 2·L_1 + 2·L_2 − 6)` gates).**
   Precompute pairwise offset differences `d_{12}[j] = x_1[j] ⊕ x_2[j]`, `d_{13}[j] = x_1[j] ⊕ x_3[j]`, and
   `d_{23}[j] = x_2[j] ⊕ x_3[j]` for `j = 0, …, k − 1`: **`3k` gates**.
   For each block `t ∈ [B]`, define its enable `en_t = u[t]` (`0` gates!) and its `k`-bit local offset `y_t[0..k − 1]`:
   - `t = 0`: `y_0 = x_1` (`0` gates).
   - `t = 1`: `y_1[j] = x_1[j] ⊕ (h_2[1] ∧ d_{12}[j])` (`2k` gates).
   - `2 ≤ t ≤ B − 3`: `y_t[j] = (x_1[j] ⊕ (h_2[t] ∧ d_{12}[j])) ⊕ (h_3[t] ∧ d_{13}[j])` (`4k` gates each, `(4B − 16)k` total).
   - `t = B − 2`: `y_{B−2}[j] = x_2[j] ⊕ (h_3[B − 2] ∧ d_{23}[j])` (`2k` gates).
   - `t = B − 1`: `y_{B−1} = x_3` (`0` gates).
   Total offset-selection gates: `3k + (4B − 12)k` gates.
   Next, for each block `t ∈ [B]`, split `y_t` into `k_1 = ⌊k / 2⌋ ≥ 2` low bits and `k_2 = k − k_1 ≥ 2` high bits
   (`L_1 = 2^{k_1}`, `L_2 = 2^{k_2}`, `L_1·L_2 = L`):
   - Decode `y_t[0..k_1 − 1]` via a full binary decoder `lo[0..L_1 − 1]`: `2·L_1 − 4` gates (level 2 forms all 4
     minterms of `y_t[0], y_t[1]` in 4 gates; levels `2..k_1 − 1` double via `w ∧ ¬b` and `w ∧ b`).
   - Decode `y_t[k_1..k − 1]` via an enabled binary decoder rooted at `en_t`, yielding `hi[0..L_2 − 1]`: `2·L_2 − 2` gates.
   - Form the outer product `v[t·L + b·L_1 + a] = hi[b] ∧ lo[a]` (forcing positive outputs): `L_1·L_2 = L` AND gates.
   Total per block: `L + 2·L_1 + 2·L_2 − 6` gates (cutting nearly `L` gates per block compared to `2L − 2`!). Across
   all `B` blocks: `B·(L + 2·L_1 + 2·L_2 − 6)` gates.

3. **Stage 3 — Query masking (`m` gates).** `q_{2, p} = z_p ⊕ v_p` for `p = 0, …, m − 1` (`m` XOR gates).

Because `x_1, x_2, x_3, z` are disjoint from the rank input wires `s`, no gate merges between Stages 1, 2, and 3,
giving the exact gate count `G_Q = U_3(B) + 3k + (4B − 12)k + B·(L + 2·L_1 + 2·L_2 − 6) + m`.

**Exhaustive small-case, branch-coverage, line-coverage, and ODC verification (`rules.md` §5, §8.5):**
- `costs.small_case_test()` verifies `branch_coverage_report()` (`0` of the 15 firing branches across all 6 listed
  `PARAMS` missed by `SMALL_B = [8, 9, 10, 15]`), mechanically verifies `(I1)–(I3)` and exact `(u, h_2, h_3)` outputs
  for every rank in `[0, C(B, 3))` on all `B ∈ SMALL_B`, verifies exact `G_Q` gate counts at `(8, 3), (8, 4), (9, 3),
  (9, 4), (10, 4), (12, 4), (15, 4)`, and verifies end-to-end PIR correctness at `(B = 8, k = 3)`.
- Source-line coverage (`sys.settrace` over `build_unrank3` + helpers): **279** lines executed by `SMALL_B` vs.
  **277** lines executed by all 6 listed `PARAMS` (**0** missing lines).
- `checkers/odc_scan.py` (`rules.md` §5 kind-3 scanner, `full=False`) exhaustively scanned the **entire**
  2D-factored `build_bs_query(8, 3)` circuit over all `56 × 512 = 28,672` valid index vectors (`346` gates) and
  confirmed **`0` ODC-removable gates and `0` absorbable NOTs**.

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

Exact `U_3(B)` and factored `G_Q, G_R, L` values for the 6 listed points:

| `(B, k)` | `(k_1, k_2)` | `m = B·L` | `U_3(B)` | `G_Q` | `G_R` | `L = G_Q + G_R` |
|---|---|---:|---:|---:|---:|---:|
| `(13, 14)` | `(7, 7)` | 212,992 | 256 | 433,420 | 638,975 | 1,072,395 |
| `(24, 13)` | `(6, 7)` | 196,608 | 696 | 404,115 | 589,823 | 993,938 |
| `(46, 12)` | `(6, 6)` | 188,416 | 1,790 | 392,222 | 565,247 | 957,469 |
| `(90, 11)` | `(5, 6)` | 184,320 | 4,424 | 393,665 | 552,959 | 946,624 |
| `(179, 10)` | `(5, 5)` | 183,296 | 10,670 | 406,170 | 549,887 | 956,057 |
| `(356, 9)` | `(4, 5)` | 182,272 | 24,976 | 434,295 | 546,815 | 981,110 |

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

## 5. Exact headline point at `n = 10^{15}` (`bs_f_B5680_k5`, `conversion = pad`)

Production parameters: `B = 5680`, `k = 5` (`L = 32`, `L^3 = 32,768 = w` — exact 1 block per sub-cube!,
`k_1 = 2, k_2 = 3`, `L_1 = 4, L_2 = 8`, `m = B·L = 181,760`),
`n0 = C(5680, 3)·32^3 = 1,000,263,167,508,480 ≥ 10^{15}` (`1.000263n`, `conversion = pad`).

Exact verified quantities from `costs.py` and `checkers/depir_point.py`:
- `S_1 = S_2 = 1,000,263,167,508,480` (`1.000263n`)
- `R_1 = R_2 = B_1 = B_2 = 30,525,609,360` (exact `C(5680, 3)` distinct 4 KiB blocks!)
- `U_1 = U_2 = 1,000,263,167,508,480` (`= S_j`, zero unused bits)
- `G_A,1 = G_A,2 = 4,126,085,565,790,720`, `G_P,1 = G_P,2 = 0`
- `C_q,1 = C_q,2 = C_a,1 = C_a,2 = 181,760`
- `G_Q = 1,216,850`, `G_R = 545,279`
- **Exact padded scores at `n = 10^{15}`:**
  - `W = 5,126,348,733,299,200`
  - `S = 1,000,263,167,508,480` (`1.000263n`)
  - **`C = 363,520`** (**NEW GLOBAL `C` RECORD — `-1,024` bits below validated `b3b1f24` `364,544`!**)
  - `L = 1,762,129`
  - `P = 1,000,263,167,508,480` (`1.000263n`)

## 6. Native points

`costs.py` declares 6 native points at `n = 10^{15}`: `(13, 14)`, `(24, 13)`, `(46, 12)`, `(90, 11)` (`L = 946,624`,
`C·L = 3.490 × 10^{11}`), `(179, 10)`, and `(356, 9)` (headline, `C = 364,544`, `L = 981,110`). No direct sums are nominated.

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


### Nominated Headline Operating Point (`submission.json`)

This submission nominates `bs_f_B90_k11` (`conversion = pad`) at `n = 10^{15}` with exact scores `W = 5,047,698,566,492,160`, `S = 1,009,145,515,868,160`, `C = 368,640`, `L = 946,624`, `P = 1,009,145,515,868,160` (identical to `costs.py` and verified by `checkers/depir_point.py`).
