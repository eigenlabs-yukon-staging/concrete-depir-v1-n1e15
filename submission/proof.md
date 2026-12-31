# 4-Component Binary-Prefix Composite QP-WHT + Split-Download (`qp-wht-comp4-split-1c-4KiB`)

> Written against `rules.md` revision 6.4, sections 2 to 8. This submission achieves **strictly sublinear server
> work at literally $S \le 1.000n$ storage** via a two-part direct sum at $n = 10^{15}$ bits:
> - **Part A (`qp_comp4`):** A 4-component binary-prefix internal composite of **Quadratic-Phase Walsh–Hadamard
>   Cone-Delta Two-Server PIR** over the odd-modulus one's-complement ring $\mathbb{Z}_{2^B - 1}$ ($B = w = 32{,}768$,
>   $w_{\mathrm{eff}} = 32{,}767$ payload bits per 4 KiB record), combining `(35, 8)×1 + (31, 7)×12 + (27, 6)×6 + (23, 5)×11`
>   with zero-gate copy-index & intra-copy wiring, shared query prefix chain, and exact deduplicated shared sign logic,
>   covering $n_{0, A} = 999{,}837{,}872{,}947{,}200$ bits (`99.9838%` of $10^{15}$) at rate-$1$ storage
>   $S_A = 999{,}868{,}386{,}508{,}800$ bits (`0.999868n`).
> - **Part B (`split_download`):** The 2-block split full-download scheme ($n_{0, B} = 65{,}536$, $S_B = 32{,}768$,
>   half-rate storage $0.5\times$) covering the tiny `0.0162%` tail (`2,473,863` copies, costing only `81.06 B` bits of
>   storage so the total storage stays strictly below $1.000n$!).
>
> At grid size $n = 10^{15}$ bits, the direct sum `1 * qp_comp4 + 2,473,863 * split_download` achieves
> **$W = 2{,}637{,}294{,}960{,}752$ (`2.637 T`)** at storage **$S = 999{,}949{,}450{,}051{,}584$ (`0.999949n ≤ 1.000n`)**,
> reducing server work by **`98.95%` (`94.8×`)** below the prior `S ≤ 1.0n` record (`250.02 T`) and by **`98.90%` (`90.8×`)**
> below the prior `S ≤ 1.1n` record (`239.37 T`), with **perfect correctness** ($\varepsilon_c = 0$), **perfect one-server
> privacy** ($\varepsilon_p = 0$), and **100% closed-form exact gate counts**.

**Notation.** $w = 32{,}768$ (one 4 KiB block). $C(a, b) = \binom{a}{b}$. $V(m, r) = \sum_{d=0}^r C(m, d)$.
$[m] = \{0, 1, \dots, m - 1\}$. $\langle u, v \rangle = \sum_p u_p v_p \bmod 2$, $\oplus$ is bitwise XOR.
For power-of-two $B = 2^k \ge 4$, $M = 2^B - 1$, and one's-complement arithmetic operates in $\mathbb{Z}_M$ where
$\neg x = M - x \equiv -x \pmod M$ and cyclic shifts $\mathrm{rotL}_e, \mathrm{rotR}_e$ multiply by $2^e, 2^{-e} \pmod M$
at zero gate cost. $D(n, m)$ and $M(k, b)$ denote the exact `rules.md` §5 reference circuits.

## 0. The Theorem

Let $\mathcal{F}$ be the seven-member parameter family `(m, r)` with $m = 4r + 3$ ($r \ge 2$, satisfying
$8 V(m, r) < 2^{m - 1}$ universally across $\mathcal{F}$), integer Krawtchouk cone-delta coefficients
$f = (f_0, \dots, f_r)$, distinct-coefficient groups $G_0, \dots, G_{K-1}$, per-server NAF adder count
$N_{\mathrm{add}}(m, r) = (V(m, r) - K) + \sum_{g=1}^{K-1} \mathrm{naf\_len}(f_g)$, and minimum power-of-two
word width $B_{\min}(m, r)$:

| `(m, r)` | `f = [f_0, ..., f_r]` | Groups `(f_g, weights)` & NAF expansions | `V(m, r)` | `N_add(m, r)` | `B_min` |
|---|---|---|---:|---:|---:|
| `(11, 2)` | `[-2, 1, 1]` | `(+1: {1,2})`, `(-2 = -2^1: {0})` | `67` | `66` | `4` |
| `(15, 3)` | `[-3, -3, 1, 1]` | `(+1: {2,3})`, `(-3 = -2^2+1: {0,1})` | `576` | `576` | `4` |
| `(19, 4)` | `[11, -4, -4, 1, 1]` | `(+1: {3,4})`, `(-4 = -2^2: {1,2})`, `(+11 = 2^4-2^2-1: {0})` | `5,036` | `5,037` | `8` |
| `(23, 5)` | `[16, 16, -5, -5, 1, 1]` | `(+1: {4,5})`, `(-5 = -2^2-1: {2,3})`, `(+16 = 2^4: {0,1})` | `44,552` | `44,552` | `8` |
| `(27, 6)` | `[-62, 22, 22, -6, -6, 1, 1]` | `(+1: {5,6})`, `(-6 = -2^3+2^1: {3,4})`, `(+22 = 2^5-2^3-2^1: {1,2})`, `(-62 = -2^6+2^1: {0})` | `397,594` | `397,597` | `8` |
| `(31, 7)` | `[-91, -91, 29, 29, -7, -7, 1, 1]` | `(+1: {6,7})`, `(-7 = -2^3+1: {4,5})`, `(+29 = 2^5-2^2+1: {2,3})`, `(-91 = -2^7+2^5+2^2+1: {0,1})` | `3,572,224` | `3,572,229` | `8` |
| `(35, 8)` | `[367, -128, -128, 37, 37, -8, -8, 1, 1]` | `(+1: {7,8})`, `(-8 = -2^3: {5,6})`, `(+37 = 2^5+2^2+1: {3,4})`, `(-128 = -2^7: {1,2})`, `(+367 = 2^9-2^7-2^4-1: {0})` | `32,267,668` | `32,267,672` | `16` |

**Theorem (Concrete DEPIR Cost Theorem for `qp_comp4` and `split_download`).**
At block word width $B = w = 32{,}768$ ($w_{\mathrm{eff}} = 32{,}767$):

1. **Part A (`qp_comp4`):** Let $\mathcal{C} = \big((35, 8, 1),\; (31, 7, 12),\; (27, 6, 6),\; (23, 5, 11)\big)$ denote
   the 4-component binary-prefix composite with component parameters $(m_k, r_k, c_k)$ ($k = 0, 1, 2, 3$). There is a
   perfectly correct ($\varepsilon_c = 0$), perfectly one-server private ($\varepsilon_p = 0$) two-server PIR scheme
   for databases of size
   $$n_{0, A} = (B - 1) \sum_{k=0}^3 c_k 2^{m_k - 1} = 32{,}767 \cdot 7{,}275 \cdot 2^{22} = 999{,}837{,}872{,}947{,}200 \text{ bits},$$
   whose Boolean circuits have, for each server $j \in \{1, 2\}$ (identical exact costs):

   | Quantity | Exact Formula | Exact Integer at $B = 32{,}768$ |
   |---|---|---:|
   | $S_j$ | $B \sum_{k=0}^3 c_k 2^{m_k - 1}$ | `999,868,386,508,800` |
   | $R_j = B_j$ | $\sum_{k=0}^3 c_k V(m_k, r_k)$ | `78,009,992` |
   | $U_j = C_{a, j}$ | $B \cdot R_j$ | `2,556,231,417,856` |
   | $G_{A, j} = C_{q, j}$ | $\sum_{k=0}^3 (m_k - 1)$ | `112` |
   | $G_{P, j}$ | $\sum_{k=0}^3 c_k \cdot 2^{m_k - 2}\big((13 m_k - 15) B - (8 m_k + 2)\big)$ | `208,185,421,908,148,224` |

   and for the client (100% closed-form):
   $$G_{Q, A} = D(n_{0, A}, B - 1) + (m_0 - 2) + \sum_{k=0}^3 (2 m_k - 3) = 1{,}569 + 33 + 220 = 1{,}822,$$
   $$G_{R, A} = G_{\sigma,\mathrm{net}} + \sum_{k=0}^3 \Big(\mathbf{1}[c_k > 1]\cdot 6(c_k - 1) B V(m_k, r_k) + G_{R,\mathrm{nosig}}(m_k, r_k, B)\Big) + 11 = 27{,}226{,}036{,}402{,}330,$$
   where
   $$G_{\sigma,\mathrm{net}} = \sum_{d=2}^{r_0} C(m_0 - 1, d) + \sum_{k=0}^3 \sum_{d=1}^{r_k - 1} C(m_k - 1, d) - \sum_{k=0}^2 \sum_{s=0}^{r_k - 5} C(m_{k+1} - 1, s) - 128 = 25{,}211{,}901 + 7{,}916{,}731 - 4{,}901 - 128 = 33{,}123{,}603,$$
   $$G_{R,\mathrm{nosig}}(m, r, B) = (2m - 3) + (8r + 4) + 1 + 2\big(V(m, r) - 1\big) B + 2 N_{\mathrm{add}}(m, r)(7B - 4) + 2B + (7B - 7) + 3(B - 2).$$

2. **Part B (`split_download`):** For any power-of-two $B \ge 2$ ($B = w = 32{,}768$), the 2-block split full-download
   scheme serves $n_{0, B} = 2B = 65{,}536$ bits with $\varepsilon_c = \varepsilon_p = 0$, $S_j = U_j = C_{a, j} = B = 32{,}768$,
   $R_j = B_j = 1$, $G_{A, j} = G_{P, j} = C_{q, j} = G_Q = 0$, and $G_{R, B} = 3(2B - 1) = 196{,}605$.

3. **Exact Scores at $n = 10^{15}$ (`direct_sum`: `1 * qp_comp4 + 2,473,863 * split_download`):**
   Since $1 \cdot n_{0, A} + 2{,}473{,}863 \cdot n_{0, B} = 999{,}837{,}872{,}947{,}200 + 162{,}127{,}085{,}568 = 1{,}000{,}000{,}000{,}032{,}768 \ge 10^{15}$,
   the `rules.md` §5.3 direct sum achieves the exact scored costs:
   - **$W = 2{,}637{,}294{,}960{,}752$** (`2.637 T`, **`-98.95%` (`94.8×`)** below `S ≤ 1.0n`, **`-98.90%` (`90.8×`)** below `S ≤ 1.1n`),
   - **$S = 999{,}949{,}450{,}051{,}584$** (`0.999949n ≤ 1.000n`),
   - **$C = 2{,}637{,}294{,}960{,}752$**,
   - **$L = 27{,}712{,}417{,}660{,}990$**,
   - **$P = 209{,}185{,}371{,}358{,}199{,}808$** (`209.19n`).

## 1. Binary-Prefix Composite Layout (`qp_comp4`) and `split_download`

### 1.1 Single-Component QP-WHT Building Block
For any $(m, r) \in \mathcal{F}$ ($m = 4r + 3$, $N = 2^{m - 1}$) and $B = 2^k \ge B_{\min}(m, r)$ ($M = 2^B - 1$),
each copy holds $N$ records $x(s) \in \{0, \dots, 2^{B - 1} - 1\}$ indexed by $s \in \{0, 1\}^{m - 1}$, mapped
bijectively to the even-weight half-cube $a(s) = (a_0(s), s_0, \dots, s_{m - 2}) \in E_{\mathrm{even}} \subset \{0, 1\}^m$
with $a_0(s) = \bigoplus_{j=0}^{m - 2} s_j$ and quadratic phase $q(s) = \binom{|a(s)|}{2} \bmod 2$.
- **Server 1** stores $T_1(y) \equiv \sum_{s \in \{0, 1\}^{m - 1}} x(s) (-1)^{\langle y, s \rangle} \pmod M$ ($N$ aligned 4 KiB blocks).
- **Server 2** stores $T_2(y) \equiv \sum_{s \in \{0, 1\}^{m - 1}} (-1)^{q(s)} x(s) (-1)^{\langle y, s \rangle} \pmod M$ ($N$ aligned 4 KiB blocks).
Both transforms satisfy exact positive antipodal symmetry $\tilde{T}_j(Y \oplus \mathbf{1}) = \tilde{T}_j(Y)$ on the
$m$-bit lift $\tilde{T}_j(Y) = \sum_s \phi_j(s) x(s) (-1)^{\langle Y, a(s) \rangle}$ because every $a(s)$ has even weight.

### 1.2 Zero-Gate Binary-Prefix Partition of `qp_comp4`
`qp_comp4` packs $7{,}275 \cdot 2^{22} = 30{,}513{,}561{,}600$ records of $B - 1 = 32{,}767$ bits each ($n_{0, A} = 999{,}837{,}872{,}947{,}200$
bits). Given $i \in [0, n_{0, A})$, the client decomposes $i = \mathrm{rec\_id} \cdot (B - 1) + c$ using the exact
`rules.md` §5 reference divider `D(n_{0, A}, B - 1)` ($1{,}569$ gates), obtaining the 35-bit record index
$\mathrm{rec\_id} \in [0, 7{,}275 \cdot 2^{22})$ and the 15-bit in-record bit offset $c \in [0, 32{,}766]$.

Let $\mathrm{blk} = \lfloor \mathrm{rec\_id} / 2^{22} \rfloor = \mathrm{rec\_id}[34:22] \in [0, 7{,}275)$ (13 wires, pure wiring).
Partition $[0, 7{,}275)$ into four binary-aligned ranges matching the four component sizes ($2^{34} = 4096 \cdot 2^{22}$,
$12 \cdot 2^{30} = 3072 \cdot 2^{22}$, $6 \cdot 2^{26} = 96 \cdot 2^{22}$, $11 \cdot 2^{22}$):

| Component $k$ | `(m_k, r_k) × c_k` | `blk` range | Binary prefix test | Copy index `t_k` (pure wiring!) | Intra-copy `s^{(k)}` (pure wiring!) |
|---|---|---|---|---|---|
| `k = 0` | `(35, 8) × 1` | `[0, 4096)` | `blk[12] = 0` | none (`1` copy) | `rec_id[33:0]` (34 wires) |
| `k = 1` | `(31, 7) × 12` | `[4096, 7168)` | `blk[12]=1, (blk[11]&blk[10])=0` | `blk[11:8] ∈ [0, 11]` | `rec_id[29:0]` (30 wires) |
| `k = 2` | `(27, 6) × 6` | `[7168, 7264)` | `blk[12]=blk[11]=blk[10]=1, (blk[6]&blk[5])=0` | `blk[6:4] ∈ [0, 5]` | `rec_id[25:0]` (26 wires) |
| `k = 3` | `(23, 5) × 11` | `[7264, 7275)` | `blk[12]=blk[11]=blk[10]=blk[6]=blk[5]=1` | `blk[3:0] ∈ [0, 10]` | `rec_id[21:0]` (22 wires) |

Notice the crucial alignment property:
1. Every copy index `t_k` (`blk[11:8]`, `blk[6:4]`, `blk[3:0]`) is extracted by **0 gates (pure wiring)** with zero
   subtraction or division!
2. The four intra-copy indices are **nested prefixes** of the single 34-wire vector $\mathrm{base} = \mathrm{rec\_id}[33:0]$:
   $s^{(3)} \subset s^{(2)} \subset s^{(1)} \subset s^{(0)} = \mathrm{base}$!
3. Every copy of every component is stored contiguously on 4 KiB block boundaries (total $7{,}275 \cdot 2^{22}$ aligned
   blocks per server, zero alignment gaps). All $c_k$ copies of component $k$ share one $(m_k - 1)$-bit query $q_j^{(k)}$.

### 1.3 Part B (`split_download`)
For $n_{0, B} = 2B = 65{,}536$: Server 1 stores bits $[0, B)$ verbatim in 1 block (`S_1 = B, G_{P,1} = 0`); Server 2
stores bits $[B, 2B)$ verbatim in 1 block (`S_2 = B, G_{P,2} = 0`). The client sends empty queries (`C_q = G_Q = 0`),
each server reads its single block (`R_j = B_j = 1, G_{A,j} = 0, C_{a,j} = B`), and `Reconstruct` selects bit $i \in [0, 2B)$
from the $2B$ received bits using the exact `M(2B, 1)` binary multiplexer tree ($3(2B - 1) = 196{,}605$ gates).

## 2. Correctness Proof ($\varepsilon_c = 0$)

Correctness of `split_download` is immediate. For each component $k \in \{0, 1, 2, 3\}$ of `qp_comp4` with $(m, r) = (m_k, r_k) \in \mathcal{F}$:

**Lemma 1 (Exact Quadratic Parity Identity on $E_{\mathrm{even}}$).**
For any $a, b \in E_{\mathrm{even}} \subset \{0, 1\}^m$,
$$\binom{|b \oplus a|}{2} \equiv \binom{|b|}{2} + \binom{|a|}{2} + \langle a, b \rangle \pmod 2.$$
*Proof.* $|b \oplus a| = |b| + |a| - 2|a \wedge b| = 2u + 2v - 2w$ where $|b| = 2u, |a| = 2v, |a \wedge b| = w$.
Since $\binom{2t}{2} \equiv t \pmod 2$, $\binom{|b \oplus a|}{2} \equiv u + v - w \equiv \binom{|b|}{2} + \binom{|a|}{2} + \langle a, b \rangle \pmod 2$. $\blacksquare$

**Lemma 2 (Elementary Power-of-Two Krawtchouk Cone-Delta Identity).**
For every $(m, r) \in \mathcal{F}$ ($m = 4r + 3$), the degree-$r$ polynomial
$$P_r(t) = \frac{2^r}{r!} \prod_{j=1}^r (4j - t) = \sum_{d=0}^r f_d K_d(t; m), \qquad K_d(t; m) = \sum_{j=0}^d (-1)^j \binom{t}{j}\binom{m - t}{d - j},$$
has exact integer coefficients $f = (f_0, \dots, f_r)$ (given in §0, verified at all $t \in [0, m]$) and satisfies, for
every even $t = 2u \in \{0, 2, 4, \dots, 4r + 2\}$:
$$\Big(1 + (-1)^{\binom{2u}{2}}\Big) P_r(2u) = \begin{cases} 2^{3r + 1}, & u = 0, \\ 0, & u \in \{1, 2, \dots, 2r + 1\}. \end{cases}$$
*Proof.* $(-1)^{\binom{2u}{2}} = (-1)^u$, so $1 + (-1)^u = 0$ for all odd $u \in \{1, 3, \dots, 2r + 1\}$. For every
positive even $u = 2j$ ($j \in \{1, \dots, r\}$), $2u = 4j$ is a root of $P_r(t)$. At $u = 0$:
$2 P_r(0) = 2 \cdot \frac{2^r}{r!} \cdot 4^r r! = 2^{3r + 1}$. $\blacksquare$

**Protocol Correctness on Component $k$.**
Let $s = s^{(k)} \in \{0, 1\}^{m - 1}$, $a = a(s) \in E_{\mathrm{even}}$, $z = z^{(k)} \in \{0, 1\}^{m - 1}$ uniform,
$w = s \oplus (a_0 \cdot \mathbf{1})$, $q_1 = z$, $q_2 = z \oplus w$. For each $E \in \mathcal{E} = \{E \subseteq [m] : |E| \le r\}$,
let $\tilde{u}(E) \in \{0, 1\}^{m - 1}$ be the normalized offset obtained by taking $1_E \oplus (1_E)_0 \cdot \mathbf{1}$
and dropping bit $0$. Server 1 returns $A_{1, E} = T_1(q_1 \oplus \tilde{u}(E))$ and Server 2 returns
$A_{2, E} = T_2(q_2 \oplus \tilde{u}(E))$ (for all $c_k$ copies; `Reconstruct` selects copy $t_k$'s answers via the
exact binary copy-MUX tree $M(c_k, C_{a, k})$ before decoding). Setting $\sigma_E = \langle a, 1_E \rangle$,
$\zeta = \langle z, s \rangle$, and $\tau = \binom{|a|}{2} \bmod 2$:
- By positive antipodal symmetry, $A_{1, E} = \tilde{T}_1(Z \oplus 1_E)$ and $A_{2, E} = \tilde{T}_2(Z \oplus a \oplus 1_E)$
  where $Z = (0, z_0, \dots, z_{m-2})$.
- Using $\langle Z, a(b) \oplus a \rangle = \zeta + \langle z, b \rangle$ and Lemma 1:
  $$S^{(1)} := \sum_{E \in \mathcal{E}} f_{|E|} (-1)^{\sigma_E} A_{1, E} \equiv (-1)^{\zeta} \sum_{b \in \{0, 1\}^{m - 1}} x(b) P_r(|a(b) \oplus a|) \pmod M,$$
  $$S^{(2)} := \sum_{E \in \mathcal{E}} f_{|E|} (-1)^{\sigma_E} A_{2, E} \equiv (-1)^{\zeta \oplus \tau} \sum_{b \in \{0, 1\}^{m - 1}} (-1)^{\binom{|a(b) \oplus a|}{2}} x(b) P_r(|a(b) \oplus a|) \pmod M.$$
- Applying root sign flips ($U = (-1)^{\zeta} S^{(1)}$, $W_{\mathrm{word}} = (-1)^{\zeta \oplus \tau} S^{(2)}$) and
  zero-gate cyclic right shift by $3r$ bits ($U' = \mathrm{rotR}_{3r}(U)$, $W' = \mathrm{rotR}_{3r}(W_{\mathrm{word}})$):
  $$U' + W' \equiv 2^{-3r} \sum_{b} x(b) \Big(1 + (-1)^{\binom{|a(b) \oplus a|}{2}}\Big) P_r(|a(b) \oplus a|) \equiv 2 x(s) \pmod M.$$

**Lemma 3 (Exact 5-Case Correctness of `final_add_2x`).**
Given any two $B$-bit words $u, v \in \{0, \dots, 2^B - 1\}$ with $u + v \equiv 2x \pmod{2^B - 1}$ and $x \in [0, 2^{B - 1} - 1]$,
let $u + v = 2^B c_B + s_0$ ($s_0 \in [0, 2^B - 1]$), $t_0 = u_0 \oplus v_0$, $g_{B - 1} = u_{B - 1} \wedge v_{B - 1}$,
and $d = t_0 \vee g_{B - 1}$. Then $\big(\lfloor s_0 / 2 \rfloor + d\big) \bmod 2^{B - 1} = x$ identically across all five
possible integer values of $u + v$:
1. $u + v = 2x \in [0, 2^B - 2]$: even ($t_0 = 0$), $< 2^B$ ($g_{B-1} = 0$), so $d = 0$ and $\lfloor s_0 / 2 \rfloor = x$.
2. $u + v = 2^B - 1$ ($x = 0$): odd ($t_0 = 1 \implies d = 1$), $s_0 = 2^B - 1$, $(2^{B-1} - 1 + 1) \bmod 2^{B-1} = 0 = x$.
3. $u + v = 2^B + 2x - 1$ ($x \in [1, 2^{B-1}-1]$): odd ($t_0 = 1 \implies d = 1$), $s_0 = 2x - 1$, $(x - 1) + 1 = x$.
4. $u + v = 2^{B+1} - 2$ ($x = 0$, only when $u = v = 1^B$): $t_0 = 0$, $g_{B-1} = 1 \implies d = 1$, $s_0 = 2^B - 2$, $(2^{B-1} - 1 + 1) \bmod 2^{B-1} = 0 = x$.
5. No other $u + v \in [0, 2^{B+1} - 2]$ satisfies $u + v \equiv 2x \pmod{2^B - 1}$. $\blacksquare$

Selecting bit $c$ from $x(s)$ via the $(B - 1)$-to-$1$ MUX tree produces $b_k$, and the 11-gate `outer_selector`
routes $b_k$ matching $\mathrm{blk}$ to the primary output bit. Hence $\varepsilon_c = 0$.

## 3. Privacy Proof ($\varepsilon_p = 0$)

For `split_download`, both queries are empty (`C_q = 0`), so $\varepsilon_p = 0$.
For `qp_comp4`, the four coin vectors $z^{(0)}, z^{(1)}, z^{(2)}, z^{(3)}$ are independent uniform strings in
$\{0, 1\}^{34} \times \{0, 1\}^{30} \times \{0, 1\}^{26} \times \{0, 1\}^{22}$ ($112$ bits total).
- Server 1 receives $q_1 = (z^{(0)}, z^{(1)}, z^{(2)}, z^{(3)})$, which is **independent of $i$ and uniform on $\{0, 1\}^{112}$**.
- Server 2 receives $q_2 = (z^{(0)} \oplus w^{(0)}, z^{(1)} \oplus w^{(1)}, z^{(2)} \oplus w^{(2)}, z^{(3)} \oplus w^{(3)})$,
  which for every fixed $i$ is a fixed XOR-shift of uniform $(z^{(0)}, \dots, z^{(3)})$, hence **uniform on $\{0, 1\}^{112}$**.
Thus $\varepsilon_p = 0$ (perfect one-server privacy).

## 4. Exact Circuits and 100% Closed-Form Gate Counts

### 4.1 One's-Complement Arithmetic Primitives (exact gate counts)
- `add_1c(u, v)` ($7B - 4$ gates): Pass 1 computes $p_j = u_j \oplus v_j$ ($B$), $g_j = u_j \wedge v_j$ ($B$), $c_1 = g_0$,
  and for $j = 1 \dots B - 1$: $s_{0, j} = p_j \oplus c_j$, $h_j = p_j \wedge c_j$, $c_{j+1} = g_j \vee h_j$ ($3(B - 1)$);
  Pass 2 propagates $k_0 = c_B$ via $out_j = s_{0, j} \oplus k_j$ ($B$) and $k_{j+1} = s_{0, j} \wedge k_j$ ($B - 1$).
  Total: $2B + 3(B - 1) + 2B - 1 = 7B - 4$.
- `final_add_2x(u, v)` ($7B - 7$ gates): computes $t_0, c_1$ ($2$), Pass 1 at $j = 1 \dots B - 2$ ($5(B - 2)$), at $j = B - 1$
  computes $p_{B-1}, g_{B-1}, s_{0, B-1}$ ($3$), $d = t_0 \vee g_{B-1}$ ($1$), Pass 2 at $j = 1 \dots B - 1$ ($2B - 3$).
  Total: $7B - 7$.
- `butterfly_11(u, v, su, sv)` ($11B - 18$ gates): shared-parity $(B - 1)$-bit sum + difference butterfly on raw
  unsigned records $(u, v) \in [0, 2^{B-1}-1]^2$; constant signs $(su, sv)$ are absorbed by swapping/free literal polarity.
- `butterfly_22(u, v)` ($13B - 8$ gates): shared-parity $B$-bit sum + difference butterfly (`add_1c(u, v)` and
  `add_1c(u, ~v)` sharing $p_j = u_j \oplus v_j$): $2(7B - 4) - B = 13B - 8$.

### 4.2 `Preprocess_1`, `Preprocess_2` of `qp_comp4`
Each copy of component $(m, r)$ runs an $(m - 1)$-stage FWHT: stage 0 uses $2^{m - 2}$ instances of `butterfly_11`
($11B - 18$) and stages $1 \dots m - 2$ each use $2^{m - 2}$ instances of `butterfly_22` ($13B - 8$), totaling
$$G_P(m, B) = 2^{m - 2}\big((11B - 18) + (m - 2)(13B - 8)\big) = 2^{m - 2}\big((13m - 15) B - (8m + 2)\big).$$
Summing across the $1 + 12 + 6 + 11 = 30$ copies gives $G_{P, 1} = G_{P, 2} = 208{,}185{,}421{,}908{,}148{,}224$.

### 4.3 `Query` of `qp_comp4` ($1{,}822$ gates)
1. `divmod_constant(i, B - 1)` = $D(n_{0, A}, 32{,}767) = 1{,}569$ gates (outputs $\mathrm{rec\_id}$ and $c$).
2. Shared prefix parity chain on $\mathrm{base} = \mathrm{rec\_id}[33:0]$: $p_0 = \mathrm{base}_0$, $p_j = p_{j - 1} \oplus \mathrm{base}_j$
   for $j = 1 \dots 33$ ($m_0 - 2 = 33$ gates). This produces all four component parities simultaneously:
   $a_0^{(3)} = p_{21}$, $a_0^{(2)} = p_{25}$, $a_0^{(1)} = p_{29}$, $a_0^{(0)} = p_{33}$!
3. For each component $k \in \{0, 1, 2, 3\}$: normalized shift $w_j^{(k)} = \mathrm{base}_j \oplus a_0^{(k)}$ for
   $j = 0 \dots m_k - 3$ ($m_k - 2$ gates; $w_{m_k - 2}^{(k)}$ reuses $p_{m_k - 3}$ directly at 0 gates!) and
   mask $q_{2, j}^{(k)} = z_j^{(k)} \oplus w_j^{(k)}$ for $j = 0 \dots m_k - 2$ ($m_k - 1$ gates):
   $\sum_{k=0}^3 (2 m_k - 3) = 67 + 59 + 51 + 43 = 220$ gates.
Total: $G_{Q, A} = 1{,}569 + 33 + 220 = 1{,}822$ gates. `Query` retains in same-query client state (zero extra gates,
zero communication): $\mathrm{rec\_id}$, $c$, $(z^{(0)}, \dots, z^{(3)})$, the four component parities
$(a_0^{(0)}, \dots, a_0^{(3)})$, the $20$ prefix parities $p_1 \dots p_7$, $p_{17} \dots p_{20}$, $p_{22} \dots p_{24}$,
$p_{26} \dots p_{28}$, $p_{30} \dots p_{32}$, and all $108$ normalized shifts $w_j^{(k)}$ ($0 \le j \le m_k - 3$), so
`Reconstruct` reuses every one of those $128$ wires directly by pure wiring (0 gates) and never recomputes any
wire produced by `Query`!

### 4.4 `Answer_1`, `Answer_2` of `qp_comp4` ($112$ gates, $78{,}009{,}992$ distinct reads)
Each server computes $\neg q_j^{(k)}$ via $m_k - 1$ standalone NOT gates ($\sum (m_k - 1) = 34 + 30 + 26 + 22 = 112$
gates total) feeding read addresses directly. For each component $k$, since $2 r_k < m_k$, all $V(m_k, r_k)$
normalized offsets $\tilde{u}(E)$ ($|E| \le r_k$) are pairwise distinct, so each copy issues $V(m_k, r_k)$ distinct
4 KiB block reads on every execution ($B_j = R_j = 1 \cdot 32{,}267{,}668 + 12 \cdot 3{,}572{,}224 + 6 \cdot 397{,}594 + 11 \cdot 44{,}552 = 78{,}009{,}992$).

### 4.5 `Reconstruct` of `qp_comp4` ($27{,}226{,}036{,}402{,}330$ gates)
1. **Shared Deduplicated Sign Forest `sigma` ($33{,}123{,}603$ gates, reusing all $128$ overlapping `Query` wires):**
   - Subsets $E \subset [m_k]$ with $0 \notin E$ ($2 \le |E| \le r_k$): since $\{0, \dots, m_3 - 2\} \subset \dots \subset \{0, \dots, m_0 - 2\}$
     and $r_3 < \dots < r_0$, all four components share the single base XOR forest on $\mathrm{base}[0..33]$:
     $\sum_{d=2}^8 C(34, d) = 25{,}211{,}901$ gates before Query reuse.
   - Subsets $E \subset [m_k]$ with $0 \in E$ ($2 \le |E| \le r_k$, so $E = \{0\} \cup E'$, $1 \le |E'| \le r_k - 1$):
     built via $a_0^{(k)} \oplus \sigma_{E'}$ in descending order $k = 3, 2, 1, 0$, **deduplicating exact adjacent-component
     linear identities**: whenever $E' = S \cup \{m_{k+1} - 1, \dots, m_k - 2\}$ with $S \subseteq \{0, \dots, m_{k+1} - 2\}$
     and $0 \le |S| \le r_k - 5$, the identity $a_0^{(k)} \oplus \bigoplus_{j = m_{k+1} - 1}^{m_k - 2} \mathrm{base}_j = a_0^{(k+1)}$
     implies $\sigma^{(k)}[E] \equiv \sigma^{(k+1)}[\{0\} \cup S]$ (or $a_0^{(k+1)}$ when $S = \emptyset$)! Every such $E$
     is a leaf of the ascending-order prefix tree (its largest element is $m_k - 1$), so pointing it directly by pure wiring
     (0 gates) saves exactly $\sum_{s=0}^{3} C(30, s) + \sum_{s=0}^{2} C(26, s) + \sum_{s=0}^{1} C(22, s) = 4{,}526 + 352 + 23 = 4{,}901$
     gates!
   - **Exact Same-Query Client-State Wire Reuse (`128` gates saved):** Among the remaining $33{,}123{,}731$ unique linear
     masks, **exactly $128$** are already computed by `Query` and passed directly in same-query client state (0 gates):
     (i) the $7$ low prefix parities $p_1, \dots, p_7 = \sigma[\{1, \dots, j + 1\}]$ ($1 \le j \le 7$);
     (ii) the $13$ high prefix parities $p_{17..20}$ ($k = 3$), $p_{22..24}$ ($k = 2$), $p_{26..28}$ ($k = 1$), and
     $p_{30..32}$ ($k = 0$) equal to $a_0^{(k)} \oplus \bigoplus_{t = j + 1}^{m_k - 2} \mathrm{base}_t = \sigma^{(k)}[\{0, j + 2, \dots, m_k - 1\}]$; and
     (iii) all $108 = 33 + 29 + 25 + 21$ normalized shift wires $w_j^{(k)} = \mathrm{base}_j \oplus a_0^{(k)} = \sigma^{(k)}[\{0, j + 1\}]$ ($0 \le j \le m_k - 3$).
     None of these $128$ wires overlaps the $4{,}901$ adjacent-component deduplications (all $128$ have strictly fewer than
     $4$ contiguous high bits in $\{m_{k + 1} - 1, \dots, m_k - 2\}$), and the remaining $9$ `Query` prefix wires
     $p_8, \dots, p_{16}$ have weights $9 \dots 17 \in (r_0, m_3 - r_3)$ strictly disjoint from every wire of `sigma` and
     `tau_block`. Net total: $25{,}211{,}901 + 7{,}916{,}731 - 4{,}901 - 128 = 33{,}123{,}603$ gates, with **every** wire
     in `Query` $\cup$ `sigma` $\cup$ `tau_block` having a **unique** non-empty 34-bit support vector in $\mathrm{base}[0..33]$!
2. **Per-Component Copy-Answer MUX Trees:** For $k \in \{1, 2, 3\}$ ($c_k \in \{12, 6, 11\}$), the exact binary MUX tree
   $M(c_k, C_{a, k})$ selects the active copy $t_k$'s Server-1 and Server-2 answers: $6(c_k - 1) B V(m_k, r_k)$ gates
   (`7,725,605,978,112` for $k = 1$; `390,850,805,760` for $k = 2$; `87,592,796,160` for $k = 3$).
3. **Per-Component Decoding (`G_{R, nosig}(m_k, r_k, B)` for $k = 0, 1, 2, 3$):**
   - `zeta^{(k)} = <z^{(k)}, s^{(k)}>`: $2 m_k - 3$ gates.
   - `tau_block^{(k)} = C(|a^{(k)}|, 2) mod 2`: 4-block partition of $[4 r_k + 3]$ into four $r_k$-blocks $B_0, B_1, B_2, B_3$
     plus $\{4 r_k, 4 r_k + 1, 4 r_k + 2\}$, reusing block prefixes $\sigma^{(k)}[B_b[:j]]$ (all already in `sigma`!),
     with top-level $(P_0 \vee P_1) \oplus e_2(P_2, P_3, a_{4 r_k}, a_{4 r_k + 1}, a_{4 r_k + 2})$ ($12$ gates) plus
     $4(r_k - 1)$ intra-block `AND+XOR` pairs ($8(r_k - 1)$ gates) = $8 r_k + 4$ gates ($68 + 60 + 52 + 44 = 224$ gates total).
   - `zeta_tau^{(k)} = zeta^{(k)} XOR tau^{(k)}`: $1$ gate.
   - Word sign flips: $2(V(m_k, r_k) - 1) B$ gates.
   - Balanced group-sum trees + NAF folding into the base ($+1$) accumulator: $2 N_{\mathrm{add}}(m_k, r_k)(7B - 4)$ gates.
   - Root sign flips ($2B$), zero-gate `rotR_{3 r_k}`, `final_add_2x` ($7B - 7$), and $(B - 1)$-to-$1$ MUX ($3(B - 2)$).
4. **11-Gate 4-Way `outer_selector`:**
   `sel_23 = blk[6] & blk[5]`, `m_23 = MUX(sel_23, b_2, b_3)` ($4$ gates); `sel_hi = blk[11] & blk[10]`,
   `m_123 = MUX(sel_hi, b_1, m_23)` ($4$ gates); `out = MUX(blk[12], b_0, m_123)` ($3$ gates). Total: $11$ gates.

## 5. No-Padding Proof (`rules.md` §5, Kinds 1–5)

Every component $(m_k, r_k)$ of `qp_comp4` lies in $\mathcal{F}$ with $r_k \ge 5$ and $8 V(m_k, r_k) < 2^{m_k - 1}$:
- $(35, 8)$: $8 \cdot 32{,}267{,}668 = 258{,}141{,}344 < 2^{34} = 17{,}179{,}869{,}184$ ($66.6\times$ margin);
- $(31, 7)$: $8 \cdot 3{,}572{,}224 = 28{,}577{,}792 < 2^{30} = 1{,}073{,}741{,}824$ ($37.6\times$ margin);
- $(27, 6)$: $8 \cdot 397{,}594 = 3{,}180{,}752 < 2^{26} = 67{,}108{,}864$ ($21.1\times$ margin);
- $(23, 5)$: $8 \cdot 44{,}552 = 356{,}416 < 2^{22} = 4{,}194{,}304$ ($11.8\times$ margin);
(and likewise for $(11, 2), (15, 3), (19, 4) \in \mathcal{F}$). Every nonzero coefficient $f_g$ in $\mathcal{F}$ satisfies
$0 < |f_g| < M = 2^B - 1$. All non-padding arguments below are **100% analytic across all production parameters**, with
zero reliance on extrapolating small-case scans.

1. **Kind 1 (stored bits):** In `qp_comp4`, every block of every copy $(k, t)$ is read at $E = \emptyset$ whenever
   $q_j^{(k)} = y$, and every bit feeds `Reconstruct_k` and `final_add_2x` (shifting $U' + W'$ by $\pm 2^{(p - 3r_k)\bmod B} f_0 \not\equiv 0 \pmod M$);
   zero alignment gaps ($B = w = 32{,}768$). In `split_download`, every bit of both 4 KiB blocks is directly selected by `M(2B, 1)`.
2. **Kind 2 (message bits):** In `qp_comp4`, $q_1, q_2$ are uniform on $\{0, 1\}^{112}$; distinct copies store independent
   databases and within each copy distinct offsets $\tilde{u}(E)$ hit all pairs in $\{1, \dots, M - 1\}^2$ by Lemma 4(a),
   so no two answer bits agree on every execution and every answer bit is used. In `split_download`, $C_q = 0$ and the
   $2B$ answer bits are the $2B$ independent database bits.
3. **Kind 4 (static duplicate reads):** Proved in §4.4 ($B_j = R_j = 78{,}009{,}992$ for `qp_comp4`; $B_j = R_j = 1$ for `split_download`).
4. **Kind 5 (error/leakage subcircuits):** $\varepsilon_c = \varepsilon_p = 0$ (perfect).
5. **Kind 3 (no removable gates — complete analytic proof):**

### Lemma 4 (16-Coset / 8-Coset Bounded Subtree Surjectivity and All-Ones Attainability)

Fix any component $(m, r) \in \mathcal{F}$, any $B = 2^k \ge B_{\min}(m, r)$, any active copy $t$, any fixed query state
$(s^*, z) \in \{0, 1\}^{2(m - 1)}$, and let $\mathcal{Y}_j = \{q_j \oplus \tilde{u}(E) : E \in \mathcal{E}\} \subseteq \{0, 1\}^{m - 1}$.

**(a) Joint Bounded Surjectivity of Any Two Transform Coordinates with Zeroed/Fixed Complement.**
For any server $j \in \{1, 2\}$, any distinct $y_L, y_R \in \mathcal{Y}_j$, any $(t_L^*, t_R^*) \in \mathbb{Z}_M^2$,
and any $x^* \in [0, 2^{B - 1} - 1]$, there is a valid bounded copy database $x \in [0, 2^{B - 1} - 1]^N$ such that
$x(s^*) = x^*$, $T_j(y_L) \equiv t_L^* \pmod M$, $T_j(y_R) \equiv t_R^* \pmod M$, and for every $y \in \mathcal{Y}_j \setminus \{y_L, y_R\}$:
$T_1(y) \equiv 0 \pmod M$ (on Server 1) or $T_2(y) \equiv c_0 Q(y) \pmod M$ (on Server 2, where $c_0 = 2^{B - 2} - 1$ if
$x^* = 0$ and $c_0 = 2^{B - 2}$ if $x^* \ge 1$, and $Q(y) = \sum_s (-1)^{q(s) + \langle y, s \rangle} \bmod M$ is fixed).

*Proof.* When $y_L, y_R \neq 0$, because $8 V(m, r) < 2^{m - 1}$ we choose $y_3 \notin \bigcup_{u \in \mathrm{span}(y_L, y_R)} (\mathcal{Y}_j \oplus u)$
and $y_4 \notin \bigcup_{u \in \mathrm{span}(y_L, y_R, y_3)} (\mathcal{Y}_j \oplus u)$ (automatic linear independence since
$y_L \in \mathcal{Y}_j$), ensuring $(\mathrm{span}(y_L, y_R, y_3, y_4) \setminus \mathrm{span}(y_L, y_R)) \cap \mathcal{Y}_j = \emptyset$.
Partition $\{0, 1\}^{m - 1}$ into the 16 cosets $C_{i_1, i_2, i_3, i_4} = \{s : \langle y_L, s \oplus s^* \rangle = i_1, \dots, \langle y_4, s \oplus s^* \rangle = i_4\}$
(each of size $2^{m - 5}$, with $s^* \in C_{0, 0, 0, 0}$).
- *Server 1:* Set $x(s) = c_{i_1, i_2, i_3, i_4} \in [0, 2^{B - 1} - 1]$ with $c_{0, 0, 0, 0} = x^*$. Every
  $y \in \mathcal{Y}_1 \setminus \mathrm{span}(y_L, y_R)$ gives $T_1(y) = 0$. The $4 \times 4$ Hadamard transform on
  $\mathrm{span}(y_L, y_R)$ inverts over $\mathbb{Z}_M$ ($\det = 16 \cdot 2^{4(m - 5)} \in \mathbb{Z}_M^\times$) to set
  $T_1(0) \equiv T_1(y_L \oplus y_R) \equiv 0$, $T_1(y_L) \equiv t_L^*$, $T_1(y_R) \equiv t_R^* \pmod M$ via four coset-group
  sums $S_{i_1, i_2} = \sum_{i_3, i_4} c_{i_1, i_2, i_3, i_4}$. Each $S_{i_1, i_2}$ has at least 3 free entries in
  $[0, 2^{B - 1} - 1]$, covering $3 \cdot 2^{B - 1} - 2 \ge 2^B - 1 = M$ consecutive integers ($B \ge 3$), hitting all of $\mathbb{Z}_M$.
- *Server 2:* Write $x(s) = c_0 + (-1)^{q(s)} \eta(s)$ with $\eta(s) \in [-(2^{B - 2} - 1), 2^{B - 2} - 1]$ (guaranteed
  $x(s) \in [0, 2^{B - 1} - 1]$ for both signs of $(-1)^{q(s)}$ and both choices of $c_0 \in \{2^{B - 2} - 1, 2^{B - 2}\}$!).
  Set $\eta_{0, 0, 0, 0} = (-1)^{q(s^*)}(x^* - c_0) \in [-(2^{B - 2} - 1), 2^{B - 2} - 1]$. Then
  $T_2(y) \equiv c_0 Q(y) + \hat{\eta}(y) \pmod M$; 3 free $\eta$-entries span $3(2^{B - 1} - 2) + 1 = 3 \cdot 2^{B - 1} - 5 \ge M$
  consecutive integers ($B \ge 3$), hitting any $(\hat{\eta}(y_L), \hat{\eta}(y_R)) = (t_L^* - c_0 Q(y_L), t_R^* - c_0 Q(y_R)) \pmod M$
  with $\hat{\eta}(y) \equiv 0 \pmod M$ on all $y \in \mathcal{Y}_2 \setminus \{y_L, y_R\}$.
- *Edge case $0 \in \{y_L, y_R\}$:* Apply the exact same construction on the **8 cosets** of $(y_{\mathrm{nz}}, y_3, y_4)$
  ($4 V(m, r) < 2^{m - 1}$), inverting the $2 \times 2$ Hadamard matrix on $\{0, y_{\mathrm{nz}}\}$ over $\mathbb{Z}_M$.

**(b) Exact Bit-for-Bit Surjectivity of Every `add_1c(L, R)` and `final_add_2x(U', W')`.**
1. At every `add_1c(L, R)` inside a group summation tree (disjoint leaves $y_L \in \mathcal{S}_L, y_R \in \mathcal{S}_R$,
   diagonal map $\mathrm{diag}(\pm 1, \pm 1)$) OR at any NAF-fold step `acc_new = add_1c(acc_old, ±rotL(Y_g, sh))`
   (picking $y_L \in G_0$ from the independent $+1$ base group and $y_R \in G_g$, giving upper-triangular map
   $\begin{pmatrix}\pm 1 & \alpha \\ 0 & \pm 2^{\mathrm{sh}}\end{pmatrix}$ with unit determinant $\pm 2^{\mathrm{sh}} \in \mathbb{Z}_M^\times$
   even on 2nd/3rd/4th NAF terms!), $(L \bmod M, R \bmod M, x(s^*))$ hits ALL of $\mathbb{Z}_M^2 \times [0, 2^{B - 1} - 1]$.
   Since every residue in $\{1, \dots, M - 1\}$ has a **unique** $B$-bit encoding, $(L, R)$ hits every bit-vector pair
   in $\{1, \dots, M - 1\}^2$ bit-for-bit simultaneously with both $x(s^*) = 0$ and $x(s^*) = 2^{B - 1} - 1$.
2. For `final_add_2x(U', W')`: choosing $E_1 \in G_0$ on Server 1 hits every valid pair $(u, v) \in \{1, \dots, M - 1\}^2$
   with $(u + v) \bmod M = 2x^*$ even; and on the all-zero copy database $x = 0^N$ at $(s^*, z) = (0, 0)$, stage 0
   produces $1^B$ words that propagate via `add_1c(0^B/1^B, 1^B) = 1^B` to give $(U', W') = (1^B, 1^B)$ bit-for-bit. $\blacksquare$

### Lemma 5 (All-$B$ Power-of-Two Fault Witnesses, Composite Routing Irredundancy, and Wire Distinctness)

#### 5A. Mod-$M$ Observability & Closed-Form Power-of-Two Fault Tables (`add_1c`, `final_add_2x`, `Preprocess`)
- **Mod-$M$ Observability:** Any fault adding $\delta \not\equiv 0 \pmod M$ to $U'$ (or $W'$) of component $k$ while
  holding local inputs fixed (Lemma 4(b)) flips a decoded bit of `final_add_2x` at $x(s^*) = 0$ (if $\delta \bmod M \ge 2$,
  output $\in \{\lfloor \delta'/2 \rfloor, \lceil \delta'/2 \rceil\} \subseteq [1, 2^{B-1}-1] \neq 0$) or at $x(s^*) = 2^{B - 1} - 1$
  (if $\delta \bmod M = 1$, $2x + 1 = M \equiv 0 \pmod M \implies$ output $= 0 \neq 2^{B-1} - 1$). Routing `blk` into
  component $k$ (and active copy $t_k$) with matching bit selector $c$ flips the primary output bit.
- **`add_1c(u, v)` ($7B - 4$ gates, all $B \ge 4$):** For every bit $j \in [0, B)$, letting $q = (j + 2) \bmod B$, the
  explicit closed-form pairs in $\{1, \dots, M - 1\}^2$ with $(u + v) \bmod M \neq 0$ — namely
  $(2^q, 2^q)$ [or $(2^{(j+1)\bmod B}, 2^{(j+3)\bmod B})$], $(2^j, 2^q)$, $(2^q, 2^j)$, $(2^j, 2^j)$,
  $(2^{j-1}, 2^{j-1})$, $(2^j + 2^{j-1}, 2^{j-1})$, $(2^{B-1} + 2^j - 1, 2^{B-1})$ [or $(2^{B-1}+1, M-1)$ at $j = B - 1$],
  and $(2^{B-1} + 1, 2^{B-1} + 2^{j+1} - 2)$ — sensitize every gate ($p_j, g_j, s_{0, j}, h_j, c_{j+1}, out_j, k_{j+1}$)
  across all 6 replacements $\{0, 1, a, \neg a, b, \neg b\}$ (noting at $out_{B - 1}$ the 3 attainable pairs
  $\{(0, 0), (0, 1), (1, 0)\}$ still exclude all 6 replacements!) with an **exact power-of-two residue fault
  $\delta_g = \pm 2^t \pmod M$** (a unit in $\mathbb{Z}_M^\times$!). Consequently, multiplying by any group coefficient
  $f_g$ ($0 < |f_g| < M$) gives $f_g \delta_g = \pm 2^t f_g \not\equiv 0 \pmod M$ **unconditionally — even when
  $\gcd(f_g, M) > 1$** (such as $f_g = -5, -6, 22$ in components $k = 2, 3$!).
- **`final_add_2x(u, v)` ($7B - 7$ gates, all $B \ge 4$):** The explicit closed-form even-sum pairs in $\{1, \dots, M - 1\}^2$
  plus $(M, M)$ (Lemma 4(b)) sensitize all $7B - 7$ gates across all 6 replacements (in particular $(M, M)$ sensitizes
  `g_last = u_{B-1} & v_{B-1}` at $(1, 1)$ and `d = t_0 | g_last` at $(0, 1)$, flipping $0^{B - 1} \to 1^{B - 1}$!).
- **`Preprocess_1`, `Preprocess_2` (`butterfly_11`, `butterfly_22`):** Stage-0 `butterfly_11` receives unconstrained
  $(u, v) \in [0, 2^{B-1}-1]^2$; stage-$t$ ($t \ge 1$) `butterfly_22` receives independent disjoint $2^t$-sub-block outputs
  surjecting onto $\{1, \dots, M - 1\}^2$ (using $\pm x_0 \pm x_1 \bmod M$ on the first two records of each sub-block).
  Explicit closed-form pairs induce nonzero mod-$M$ faults on `sm` or `df`, which propagate through all subsequent
  invertible stages ($\det = (-2)^{N/2} \in \mathbb{Z}_M^\times$) to change $T_j(y) \bmod M$.

#### 5B. `Query`, `Answer_j`, Deduplicated `sigma`, `zeta`, `tau_block`, Copy-MUX, `outer_selector`, and `split_download`
- **`Query` of `qp_comp4`:** `divmod_constant(i, B - 1)` is the exact `rules.md` §5 reference circuit `D` (explicitly exempt
  from §5 kind-3). Because `blk ∈ [0, 4096)` already hits **all $2^{34}$ values** of $\mathrm{base} = \mathrm{rec\_id}[33:0]$,
  the shared prefix chain $p_1, \dots, p_{33}$ (supports $\{0, \dots, j\}$), shifts $w_j^{(k)}$ ($j \le m_k - 3$, supports
  $\{0, \dots, m_k - 2\} \setminus \{j\}$ of distinct sizes $21, 25, 29, 33$), and masks $q_{2, j}^{(k)} = z_j^{(k)} \oplus w_j^{(k)}$
  are pairwise distinct $\mathbb{F}_2$-linear forms on $\{0, 1\}^{34 + 112}$ with every gate XOR-ing two linearly independent
  forms and propagating linearly to a primary query output $(q_2^{(k)}, a_0^{(k)})$.
- **`Answer_1`, `Answer_2`:** $112$ standalone NOT gates feeding read addresses directly (exempt under §5 kind 3),
  non-constant and distinct since $q_j$ is uniform, and flipping $\neg q_{j, p}^{(k)}$ shifts the read address of
  $E = \{p + 1\}$ from $q_j^{(k)} \oplus e_p$ to $q_j^{(k)}$.
- **Deduplicated `sigma` ($33{,}123{,}603$ gates):** Every gate computes a **unique** non-empty 34-bit linear combination
  of $\mathrm{base}[0..33]$ (all $4{,}901$ adjacent-component overlaps and all $128$ overlapping `Query` wires reused by
  pure wiring from same-query client state!), so no two wires in `Query` $\cup$ `sigma` agree up to negation. For any gate $\sigma^{(k)}[E]$ ($|E| \ge 2$), routing `blk` to component $k$ (where
  $a^{(k)}$ ranges over all of $E_{\mathrm{even}}^{(m_k)}$):
  - if flipping $\sigma^{(k)}[E]$ also flips `tau^{(k)}` (forced for $E = \{0, 1\}$ on all 4 values of $(a_0^{(k)}, a_1^{(k)})$
    by choosing $a_2^{(k)} = 1$), then on the single-point database $x(s) = \delta_{s, s^*}$ we get
    $\widetilde{S}^{(1)} + \widetilde{S}^{(2)} = (2^{3r_k} - 2\Sigma) + (-2^{3r_k} + 2\Sigma) = 0 \not\equiv 2^{3r_k+1} \pmod M$;
  - otherwise $\max(E) \ge 2$, so the $\ge 3$ prefix coordinates $\{0, \dots, \max(E)\}$ cover all 4 residues mod $4$,
    extending every $y \in \{0, 1\}^{m_k - 1 - \max(E)}$ to $|b| \equiv 0 \pmod 4$, and Fourier inversion on single-point
    databases $x(s) = \delta_{s, s_1}$ yields $2^{m_k - 1 - \max(E)} f_{|E|} \not\equiv 0 \pmod M$.
- **`zeta^{(k)}`, `tau_block^{(k)}`, `zeta_tau^{(k)}`:** Flipping `zeta^{(k)}` negates both $U'$ and $W'$ on
  $x(s) = \delta_{s, s^*}$ ($+2 \to -2 \not\equiv 2 \pmod M$); flipping `tau^{(k)}` or `zeta_tau^{(k)}` negates $W'$
  ($+2 \to 0 \neq 2$). Each `tau_block^{(k)}`'s 12 top-level gates are sensitized across all 64 even-parity tuples of
  $(P_0, P_1, P_2, P_3, a_{4r_k}, a_{4r_k+1}, a_{4r_k+2})$, its $8(r_k - 1)$ intra-block gates see independent uniform
  bits on $E_{\mathrm{even}}$, and its 3 linear wires $p_1, p_2, p_3$ have weights $2r_k, 2r_k + 1, 2r_k + 2 \in [10, 18]$
  and complementary weights $\ge 10$ (strictly disjoint from all `sigma` wires, which have weight $\le 8$ or
  component-complement weight $\le 7$, and pairwise distinct across $k = 0, 1, 2, 3$!).
- **Copy-MUX trees $M(c_k, C_{a, k})$, Word/Root Sign-Flips, $(B - 1)$-to-$1$ MUX, and 11-gate `outer_selector`:**
  - $M(12, 1), M(6, 1), M(11, 1)$ are exact `rules.md` §5 reference MUX trees (and every 2-to-1 node is directly
    sensitized on its exact range $[0, c_k)$ because distinct copies have independent databases and every copy index
    $t_k \in [0, c_k)$ occurs).
  - Word/root sign-flips and $(B - 1)$-to-$1$ MUXes are sensitized identically by Lemma 4 + Lemma 5A.
  - `outer_selector` (11 gates): `sel_23 = blk[6] & blk[5]` attains all 4 pairs on `blk ∈ {7168, 7200, 7232, 7264}`
    (routing `m_23` directly to `out`), `sel_hi = blk[11] & blk[10]` attains all 4 pairs on `blk ∈ {4096, 5120, 6144, 7168}`,
    and the three 2-to-1 MUXes receive independent outputs $b_0, b_1, b_2, b_3 \in \{0, 1\}$ from disjoint database slices.
- **`split_download`:** `M(2B, 1)` is the exact `rules.md` §5 reference MUX tree on $2B = 2^{16}$ independent database bits
  and $16$ independent uniform index bits (every node sensitized across all 8 input triples).

#### 5C. Complete Analytic Pairwise Wire Distinctness Across All Non-Descendant Wires ($B = w = 32{,}768$)
No gate wire $g$ in `qp_comp4` or `split_download` evaluates identically to $\{0, 1\}$ or any other non-descendant
wire $w$ or $\neg w$ across all valid executions:
1. **Across distinct components $k \neq k'$ and copies $(k, t) \neq (k, t')$:** Distinct components and distinct copies
   store completely disjoint database slices and receive independent coin vectors $z^{(k)}$; holding one slice fixed
   while varying the other separates all data- and coin-dependent wires across components/copies. All shared linear wires
   in `Query` ($141$ linear gates: $4$ component parities $a_0^{(k)}$, $128$ reused directly in `sigma` via same-query
   client state, and $9$ non-overlapping prefixes $p_8 \dots p_{16}$ of weights $9 \dots 17$), `sigma` ($33{,}123{,}603$
   gates after exact $4{,}901$-gate adjacent-component deduplication and $128$-gate `Query` wire reuse), and `tau_block`
   ($p_1, p_2, p_3$ of weights $10..18$, complement weights $\ge 10$, none starting at $\mathrm{base}_0$) have pairwise
   distinct 34-bit supports on $\mathrm{base}[0..33]$ — verified mechanically across all $141$ `Query` linear wires and by
   `full=True ODC = 0` on the joint `Query + Reconstruct` circuit at $(11, 2, 4)$ in `costs.py`!
2. **Within `Preprocess_1` & `Preprocess_2` of every copy (all stages $t = 0, \dots, m_k - 2$):**
   - *Within one butterfly:* distinct gates have distinct essential input sets, ANF degrees, or satisfying-set sizes.
   - *Different stages $t' < t$ or different `base` blocks:* stage-$t$ butterfly `(base, off)` takes $u$ from left
     $2^t$-record half $X_L$ and $v$ from disjoint right half $X_R$, while any earlier-stage wire lies inside one half
     (or outside $X_L \cup X_R$). Fixing $X_L$ to produce $u \in \{2,\; M - 2\}$ (two slices, holding every wire inside
     $X_L$ bit-for-bit constant) while varying $X_R$ over $v \in \{1, \dots, M - 1\} \setminus \{u, M - u\}$ varies all
     $13B - 8$ gates of `butterfly_22(u, v)` (including `gs_j, gd_j` via $u \in \{2, M - 2\}$, all `cs, ts` via $(2, 1)$
     and $(M - 2, 3)$, and all `ks` via $(M - 2, 1)$ and $(M - 2, 2^{B - 1} + 2)$, and symmetrically for $\neg v$ and
     for fixing $X_R$ at $v \in \{2, M - 2\}$!). Distinct `base` blocks operate on completely disjoint $2^{t+1}$-record
     database slices.
   - *Same stage $t$, same `base`, different frequencies $\mathrm{off}_1 \neq \mathrm{off}_2$:*
     - For **$t \ge 2$**: pick bit $b$ with $(\mathrm{off}_1)_b = 0 \neq 1 = (\mathrm{off}_2)_b$ and $c \neq b$; on
       each of the two disjoint pairs $\{0, e_b\}, \{e_c, e_c \oplus e_b\}$ in $X_L$ (and independently in $X_R$), couple
       entries ($x(s_0) = x(s_0 \oplus e_b) = a$ when $q_j$ agrees, or $x(s_0) + x(s_0 \oplus e_b) = 2^{B-1}-1$ when
       $q_j$ differs) so frequency $\mathrm{off}_2$ receives bit-for-bit constant inputs (`1^B` or $2^{B-1}-1$) at every
       stage up to $t$ — keeping **every** wire of `(base, off_2)` 100% constant — while $(u_{\mathrm{off}_1}, v_{\mathrm{off}_1})$
       sweeps all of $\{1, \dots, M - 1\}^2$.
     - For **$t = 1$** (`off = 0` vs `off = 1` on $(x_0, x_1), (x_2, x_3)$):
       - **Server 1 (same-sign pairs):** holding $(u_1, v_1) = (1, 1)$ or $(1, 2)$ bit-for-bit constant (via
         $x_0 = a + 1, x_1 = a$ and $x_2 = b + 1$ or $b + 2, x_3 = b$) keeps all wires of `off = 1` constant while
         varying all $13B - 11$ gates of `off = 0` outside $(p_0, g_0, gd_0)$; conversely, fixing
         $(x_0, x_1, x_2, x_3) \bmod 2$ to `(0, 0, 0, 0)` or `(1, 0, 0, 0)` keeps $(p_0, g_0, gd_0)$ of `off = 0`
         constant while wrap-around mod odd $M$ varies all $13B - 8$ gates of `off = 1`.
       - **Server 2 (mixed sum/difference pairs — exact all-8-sign proof):** Because $q_2(s) = \lceil |s| / 2 \rceil \bmod 2$
         takes pattern $(p, \bar{p}, \bar{p}, \bar{p})$ (even upper weight) or $(p, p, p, \bar{p})$ (odd upper weight),
         one of $(X_L, X_R)$ is always same-sign (`off = 0`: sum, `off = 1`: diff) and the other is opposite-sign
         (`off = 0`: diff, `off = 1`: sum). Letting $H = 2^{B - 1} - 1$: across the **two slices** $d \in \{1, 2\}$
         setting $(x_a, x_b) = (a + d, a)$ on the same-sign pair and $(x_c, x_d) = (b, H - b)$ on the opposite-sign pair,
         `off = 1` receives bit-for-bit constant $(\pm d, \pm H) \in \{1, \dots, M - 1\}^2$ (holding every wire of
         `off = 1` 100% constant!) while `off = 0` sweeps $\pm(2a + d)$ (both parities) against $\pm(2b - H) \bmod M$
         (both parities via wrap mod odd $M$), varying **all $13B - 8$ gates** of `off = 0`. Symmetrically swapping the
         two couplings holds `off = 0` constant at $(\pm H, \pm d)$ while varying **all $13B - 8$ gates** of `off = 1`
         (verified across all 8 mixed sign configurations at $B = 6$ in `costs.py`).
3. **Exact Bent Value and Within-Forest Separation (Zero-Encoding Safe, fixing $s^{(k)} = 0, z^{(k)} = 0$):**
   Using $\frac{1}{2}(1 + (-1)^k)(-1)^{\binom{k}{2}} = \frac{1}{2}(i^k + (-i)^k)$ gives the exact closed form
   $Q(y) = \mathrm{Re}((1 - i)^{|y|}(1 + i)^{m_k - |y|}) = (-1)^{r_k + 1 + \binom{|y|+1}{2}} 2^{2r_k + 1}$, so for
   $c_0 = 2^{B - 2}$ every $c_0 Q(y) \equiv \pm 2^{2r_k - 1} \in \{1, \dots, M - 1\}$ has a **unique $B$-bit encoding**
   (never `0^B` or `1^B`). Adding $+\delta_{s, 0}$ to Server 1's 16-coset family ($x(s) = \delta_{s, 0} + \tilde{x}(s)$,
   $\tilde{x}(s) \in [0, 2^{B - 1} - 2]$) sets every other leaf $T_1(y) = 1$ (unique `00...01`), and taking $c_0 = 2^{B - 2}$
   on Server 2 sets every other leaf $T_2(y) = \pm 2^{2r_k - 1} \in \{1, \dots, M - 1\}$.
   - *Disjoint subtree:* every leaf feeding the disjoint subtree is 100% bit-for-bit constant while `add_1c(L, R)` sweeps
     all of $\{1, \dots, M - 1\}^2$.
   - *Child subtree (`L` or `R` vs `add_1c(L, R)` when partner varies independently):* For every group-tree adder, every
     1st NAF stage ($t = 1$), and every later NAF stage ($t \ge 2$) against $G_g$'s own summation tree ($Y_g$'s subtree,
     where $y_L \in G_0$ is outside $G_g$), fix the child output at the **two safe nonzero values**
     $L_A = 2^{B - 2} + 2$ and $L_B = M - L_A$ (resp. $R_A, R_B$). Both lie in $[2^{B - 2}, M - 2^{B - 2}]$ (unconditionally
     avoiding $T_j(y) = 0 \bmod M$ since $|B_0|, |Y_0| < 2^{45} \ll 2^{B - 2}$) with $L_A \vee L_B = 1^B$, holding every
     leaf and wire of the child subtree 100% bit-for-bit constant on each slice while varying the partner across
     $\{1, 3, (M - L + 1)\bmod M, (2^{B - 1} + M - L)\bmod M, M - 1, M - 3, M/3, 2M/3\}$ varies **all $7B - 4$ gates**
     of `add_1c(L, R)` (verified directly at $B = 64$ AND production $B = w = 32{,}768$ in `costs.py`!).
   - *Later NAF-Fold Stage ($t \ge 2$, shared input $Y_g$) vs Any Earlier Coefficient-Group Wire $w$:* At any later
     NAF stage $t \ge 2$ of group $G_g$ ($g \ge 1$), `add_1c(L, R)` has $L = (\mathrm{Base} + \alpha Y_g) \bmod M$ and
     $R = (s_t 2^{\mathrm{sh}_t} Y_g) \bmod M$, where $\mathrm{Base}$ accumulates $G_0, \dots, G_{g - 1}$ and
     $\alpha = \sum_{q = 1}^{t - 1} s_q 2^{\mathrm{sh}_q} \neq 0$. Every non-descendant wire $w$ in Server $j$'s forest
     is either in a later group $G_{g''}$ ($g'' > g$, disjoint leaves), in $G_g$'s own tree ($Y_g$, separated by
     $\{R_A, R_B\}$ above), in an earlier NAF stage $t' < t$ of $G_g$ (Cross-Stage NAF Separation below), or in an
     **earlier coefficient group $G_{g'}$ ($g' < g$, or any NAF fold of $G_{g'}$, i.e., inside $\mathrm{Base}$)**. For
     the latter case, hold all leaves of $G_0, \dots, G_{g - 1}$ 100% bit-for-bit constant across the **three explicit
     fixed-$\mathrm{Base}$ slices** $\mathrm{Base}_1 = (2^{B - 1} + s_t \alpha + 2^{\mathrm{sh}_t}) \bmod M$,
     $\mathrm{Base}_2 = 2^{B - 2} + 1$, $\mathrm{Base}_3 = M / 3$ (all in $[2^{B - 2}, M - 2^{B - 2}]$, unconditionally
     nonzero $T_j(y_L)$!) while varying $Y_g$ over the **18 explicit $O(1)$ values**
     $\mathcal{Y}_{18} = \{\pm 1, \pm 2, \pm 3, \pm 5, M/3, 2M/3, M/5, 2M/5, 3M/5, 4M/5, 2^{B-1}\pm 1, \pm(2^{B-2}+1)\} \bmod M$:
     all $7B - 4$ gates of stage $t$ take both `0` and `1` while every wire $w$ in $G_0, \dots, G_{g - 1}$ stays
     100% bit-for-bit constant — verified directly at $B = 64$ **AND production width $B = w = 32{,}768$** across **all**
     later NAF stages of all four `qp_comp4` components in `costs.py`!
   - *Cross-Stage NAF Separation (same multi-term group $G_g$, stage $t' < t$):* Let stage $t'$ compute `add_1c(u', v')`
     with $v' = s_1 2^{\mathrm{sh}_1} Y_g \pmod M$ and stage $t > t'$ compute `add_1c(u, v)` with
     $u = (u' + \Delta Y_g) \bmod M$, $v = s_2 2^{\mathrm{sh}_2} Y_g \pmod M$, $d = \mathrm{sh}_2 - \mathrm{sh}_1 \in [2, 12]$,
     $\sigma = s_1 s_2 \in \{+1, -1\}$, $\Delta = 2^{\mathrm{sh}_1} \Delta_0$ ($\Delta_0$ odd, $s_D = s_1 \Delta_0$
     satisfying $|s_D| \le (2^d - 1)/3$ by NAF non-adjacency, or $s_D = +1$ for $t = t' + 1$). Over the $2B$ slices
     $v' \in \{+2^r, M - 2^r\}$ ($0 \le r < B$), $u' \mapsto u$ is a bijection on the valid restricted domain
     $U(Y_g) = \{u' \in \{1, \dots, M - 1\} : u' + v',\; u,\; u + v \not\equiv 0 \pmod M\}$ (excluding at most **3**
     residues from $\{1, \dots, M - 1\}$). Define for `add_1c(a, b)` on $a \in \{1, \dots, M - 1\} \setminus \{M - b\}$
     the **guaranteed interior non-constancy sets** $\mathcal{I}^\pm(h)$ (indices $r$ with **$\ge 4$ ones AND $\ge 4$ zeros**,
     hence unconditionally non-constant on $U(Y_g)$!) and **guaranteed constancy sets** $\mathcal{Z}^\pm(h)$ (identically
     constant on $\{1, \dots, M - 1\} \setminus \{M - b\}$, hence unconditionally constant on $U(Y_g)$!):
     - `p_i, s_i, out_i`: $([B], \emptyset, [B], \emptyset)$; `g_i`: $(\{i\}, [B]\setminus\{i\}, [B]\setminus\{i\}, \{i\})$;
     - `t_i` ($1 \le i \le B - 1$): $([\max(0, i + 4 - B), i),\; [i, B) \cup (\{0\}\text{ if }i=B-1),\; [B]\setminus\mathcal{Z}^-,\; \{0\}\text{ if }i=1\text{ else }\emptyset)$;
     - `c_{i+1}` ($1 \le i \le B - 1$): $\mathcal{I}^+ = [\max(0, i+4-B), i+1)$, $\mathcal{Z}^+ = [i+1, B) \cup (\{0\}\text{ if }i=B-1)$;
       $\mathcal{I}^- = [B]$ ($i \le B-4$), $[0, B-2)$ ($i=B-3$), $[1, B-1)$ ($i=B-2$), $[3, B)$ ($i=B-1$);
       $\mathcal{Z}^- = \emptyset$ ($i \le B-3$), $\{B-1\}$ ($i=B-2$), $\{0\}$ ($i=B-1$);
     - `k_i` ($1 \le i \le B - 1$): $\mathcal{I}^+ = [i+3, B)$, $\mathcal{Z}^+ = [0, i+1)$,
       $\mathcal{I}^- = \{r : \lfloor(2^B - 2 - 2^r)/2^i\rfloor \ge 4\}$, $\mathcal{Z}^- = \{B-1\}\text{ if }i=B-1\text{ else }\emptyset$.
     Stage $t$'s sets shift by $-d \bmod B$ (and swap $+ \leftrightarrow -$ when $\sigma = -1$), and $h_1 \in \{h_2, \neg h_2\}$
     forces $\mathcal{I}^\pm(h_1) \cap \mathcal{Z}^\pm(h_2) = \emptyset$ and $\mathcal{I}^\pm(h_2) \cap \mathcal{Z}^\pm(h_1) = \emptyset$
     (verified exhaustively at $B = 8$ in `costs.py`). Because every $\mathcal{I}^\pm, \mathcal{Z}^\pm$ is a cyclic interval
     (or singleton/complement) whose endpoints depend linearly on the gate index and $B$, for **every** $B \ge 64$
     (including production $B = w = 32{,}768$), $d \in [2, 12]$, and $\sigma \in \{+1, -1\}$, interval-intersection leaves
     outside $\{p, s, \mathrm{out}\}^2$ **exact 7 closed-form families `F0..F6`** (verified complete at $B = 64$):
     - **`F0` — $(g_i, g'_{(i-d)\bmod B})$ ($\sigma = +1$):** Fix $v' = +2^j$ ($j = (i - d) \bmod B$), pick
       $m \in \{(j + 20) \bmod B, (j + 21) \bmod B\} \setminus \{i\}$ and $u^{(0)} \in \{2^m, 2^m \mid 2^{(i-1)\bmod B}\}$
       keeping $(u^{(0)} - D)_j = ((u^{(0)} \mid 2^i) - D)_j$; then $u'^{(0)} = (u^{(0)} - D) \bmod M$ vs
       $u'^{(1)} = ((u^{(0)} \mid 2^i) - D) \bmod M$ flips $g_i$ while fixing $g'_j$.
     - **`F1` — Extreme `k`-pairs $(k_a, k'_b)$ ($a, b \in \{B-3, B-2, B-1\}$ for $\sigma = +1$; $\{B-2, B-1\}$ for $\sigma = -1$):**
       Choose $Y_g$ so **$v' = M - 2^{10}$** (valid for **both** signs $s_1 \in \{+1, -1\}$!). On
       $u'^{(0)} = 2^{B - 1} + 2^{10} \in U(Y_g)$, $u'^{(0)} + v' = 2^B + 2^{B - 1} - 1$ gives $k'_b = 1$, while
       $D + v - v' = ((s_1 \Delta_0 - s_1) + s_2 2^d) \cdot (-2^{10}) \not\equiv 0 \pmod{2^{B - 3}}$ gives $k_a = 0$;
       on $u'^{(1)} = 1 \in U(Y_g)$, $u'^{(1)} + v' = 2^B - 2^{10} < 2^B$ gives $k'_b = 0$ and $(u + v)$ even gives $k_a = 0$.
     - **`F2` — Top carry/t pairs** ($(c_B, c'_{B-2})$ for $d = 2, \sigma = -1$; $(t_{B-2..B-1}, c'/t'_{B-4..B-3})$ or
       $(c_B, c'_{B-2})$ for $d \in \{2, 3\}, \sigma = +1$): Fix $v' = +2^{20}$; for $\sigma = -1$ take
       $u' = 2^{22} + 1$ vs $2^{20}$, and for $\sigma = +1$ take $u' = 2^{i_2 + \mathbf{1}[t_2 = \mathrm{t}]} - 2^{20}$ vs $2^5$.
     - **`F3` — $(g_d, t'_1)$ and $(t_1, g'_{B - d})$ ($\sigma = +1$):** On $v' = +1$: $u = 2^{20}$ vs $2^{20} \mid 2^d$;
       on $v' = +2^{B - d}$: $u = 2^{20} \mid 1$ vs $2^{20} \mid 3$.
     - **`F4` — $(g_{d-1}, k'_{B-3..B-2})$ and $(k_{B-3..B-2}, g'_{B-d-1})$ ($\sigma = +1$):** On $v' = +2^{B - 1}$:
       $u = 2^{20}$ vs $2^{20} \mid 2^{d - 1}$; on $v' = +2^{B - d - 1}$: $u' = 2^{20}$ vs $2^{20} \mid 2^{B - d - 1}$.
     - **`F5` — $(c_d / t_d, k'_{B - d - 3..B - d - 1})$ ($\sigma = +1$):** On $v' = +2^{B - d}$: $u = 2^{20} \mid 1$ vs
       $2^{20} \mid (2^{d + 1} - 1)$.
     - **`F6` — $(k_{1..d+1}, c'_{B - d} / t'_{B - d})$ ($\sigma = +1$):** On $v' = +2^{B - d - 1}$ ($b_0 = D \bmod 2$):
       $u' = 2^{20} \mid b_0$ vs $2^{B - d - 1} \mid 2^{B - d} \mid b_0$ (forcing $u + v$ even $\implies k_{i_1} = 0$).
     Every closed-form 2-point witness across `F0..F6` is verified in `costs.py` `small_case_test()` at $B = 64$ **AND
     directly at production width $B = w = 32{,}768$** across all multi-term NAF pairs of $\mathcal{F}$!
     - On $\{p_i, s_i, \mathrm{out}_i\} \times \{p'_j, s'_j, \mathrm{out}'_j\}$: for **$i \neq j$**, fixing $v' = 2^j$
       makes all three $h_2 = \neg u'_j$, while taking $m \in \{(j+20)\bmod B, (j+21)\bmod B\} \setminus \{i\}$ and
       $u^{(0)} \in \{2^m, 2^m \mid 2^{(i-1)\bmod B}\}$, $u^{(1)} = u^{(0)} \oplus 2^i$ flips all three $h_1$ while
       keeping $(u'^{(0)})_j = (u'^{(1)})_j$; for **$i = j$**, setting $m = (j+20)\bmod B$ and $q = 1$ (if $s_D = 1$),
       $q = -s_D$ (if $s_D < 0$), $q = 2^d - s_D$ (if $s_D \ge 3$), the **4 explicit valid points**
       $P_1 = (2^j, 2^m)$, $P_2 = (2^j, 2^m \mid 2^{(j-1)\bmod B})$, $P_3 = (2^{(j-d)\bmod B}, 2^m)$, and
       $P_4 = (2^{(j-d)\bmod B}, (2^m + q \cdot 2^{(j-d)\bmod B}) \bmod M)$ make $h_1 \oplus h_2$ take **both `0` and `1`**
       for every $(h_1, h_2)$ (verified across all actual multi-term NAF pairs of $\mathcal{F}$ at $B = 64$ in `costs.py`).
4. **Server-1 Forest vs Server-2 Forest Separation (Disjoint-Pair Decoupling Lemma):**
   Fixing $s^{(k)} = 0, z^{(k)} = 0$ ($\sigma_E = 0$ for all $E$, $\mathcal{Y}_1 = \mathcal{Y}_2 = \mathcal{Y}$), for any
   gate $g$ in Server 1's pre-root forest (word sign-flip on $y_L$, or `add_1c(L_1, R_1)` with $(y_L, y_R)$) and any
   wire $w$ in Server 2's pre-root forest: choose a $2r_k$-set $F \supseteq \mathrm{supp}(u_L) \cup \mathrm{supp}(u_R)$,
   partition $[4r_k + 2] \setminus F$ into $r_k + 1$ disjoint pairs $d_0, \dots, d_{r_k}$, let
   $H = \{s : \langle s, d_i \rangle = 0\;\forall i = 0..r_k\}$, and set
   $x(s) = 2^{B - 2} + f(s_F)\mathbf{1}[s \in H]$ ($|f| \le 2^{B - 2} - 1$).
   - Since $q(s \oplus d_i) = 1 \oplus q(s)$ on $H$, $T_2[f \mathbf{1}_H](y) \neq 0$ forces $\langle y, d_i \rangle = 1$
     on all $r_k + 1$ disjoint pairs, hence $r_k + 1 \le |y| \le 3r_k + 1$, disjoint from $\mathcal{Y}$. Thus
     $T_2[x](y) \equiv \pm 2^{2r_k - 1} \in \{1, \dots, M - 1\}$ is **100% bit-for-bit constant** for all $y \in \mathcal{Y}$,
     so **every wire $w$ in Server 2's entire forest is constant**.
   - On Server 1, keep $f(s_F)$ **unshifted** so $T_1[2^{B - 2}\mathbf{1}](y) = 2^{4r_k} \delta_{y, 0} = 2^{r_k} \cdot 2^{3r_k} \delta_{y, 0}$
     acts **exclusively** on the single leaf $y = 0$ (never injecting offsets onto weight-$\ge 2$ aliases!). Set $f(s_F) = (a, b, -b, -a)$
     on the 4 cosets of $((y_L)_F, (y_R)_F)$ when $0 \notin \{y_L, y_R\}$, or $(a, b)$ on the 2 cosets of $(y_{\mathrm{nz}})_F$
     when $0 \in \{y_L, y_R\}$ (taking $y_R = 0$ WLOG by $L_1 \leftrightarrow R_1$ symmetry whenever $y = 0$ lies in $L_1$ or $R_1$).
     Tracking the exact $2^{4r_k}$ offset $(c_L, c_R)$ with **zero omitted terms** — $(c_L, c_R) \in \{(0, 0), (0, 1)\}, \alpha' = 0$
     for group-tree adders; $c_L = c_R = 0$ for non-$G_{f_0}$ NAF folds (since $G_{f_0}$ is folded last); and
     $c_R = 1, c_L = \alpha_{\mathrm{prev}} = \sum_{q < t} s_q 2^{e_q}, \alpha' = \alpha_{\mathrm{alias}} + \alpha_{\mathrm{prev}}$
     at the $t$-th NAF fold of $G_{f_0}$ ($|\alpha_{\mathrm{alias}}| < 2^{18}$ absorbing weight-$\ge 2$ aliases in `acc_old`,
     which have zero $2^{4r_k}$ term since $y' \neq 0$) — yields
     $L_1 \equiv 2^{3r_k} (D + \alpha' S + c_L 2^{r_k}) \pmod M$ and $R_1 \equiv s_2 2^{3r_k + e} (S + c_R 2^{r_k}) \pmod M$.
     For each of the **11 explicit closed-form even target pairs** $(K_{\mathrm{tgt}}, S_{\mathrm{tgt}})$ — $(2, 4s_2)$, $(8, 16s_2)$,
     $(-2, -4s_2)$, $(-8, -16s_2)$, $(2, -4s_2)$, $(2^{e+4}, -2^{e+5} s_2)$, $(2^{B - 1 - 3r_k} + 2^{e+1}, -2s_2)$,
     $(2^{B - 3r_k}, -2s_2)$, $(2^{B - 3r_k}, -4s_2)$, $(-2, 4s_2)$, $(-2, 2s_2)$ — solving directly for
     $S = S_{\mathrm{tgt}} - c_R 2^{r_k}$ and $D = K_{\mathrm{tgt}} - \alpha' S - c_L 2^{r_k}$ (both exact even integers!)
     gives $a = (S + D)/2, b = (S - D)/2$ with $|a|, |b| \le 2^{B - 2} - 1$ for all $B \ge 64$ (hence $> 32{,}700$-bit
     margin at $B = w = 32{,}768$), hitting $L_1 \equiv 2^{3r_k} K_{\mathrm{tgt}}, R_1 \equiv s_2 2^{3r_k + e} S_{\mathrm{tgt}} \pmod M$
     **identically** (verified via **real Walsh transforms** $T_1, T_2$ at $(11, 2, 64)$ for group-tree + NAF-fold AND at
     $(15, 3, 64)$ for the 2nd NAF fold of $G_{-3}$ with $c_L = 1, c_R = 1, \alpha' = 5$ inside `costs.py`!) and varying
     all $7B - 4$ gates of `add_1c(L_1, R_1)` (and $f = \pm (-1)^{\langle (y_L)_F, s_F \rangle}$ flips every word sign-flip bit!).
5. **`final_add_2x` ($7B - 7$ gates, $2^{3r_k}$-normalized operands $U' = 2^{-3r_k} S^{(1)} \bmod M,\; W' = 2^{-3r_k} S^{(2)} \bmod M$) vs Server-$j$ forests (fixing $s^{(k)} = 0, z^{(k)} = 0$):**
   - *Against any wire $w$ in Server 1's pre-root forest:* Pick $y_0 \in G_0$ (coefficient $+1$) and $u_0 \in \{0, 1\}^{4r_k + 2}$
     with $|u_0| = 2r_k + 1$ ($u_0 \notin \mathcal{Y} \implies T_1[(-1)^{\langle u_0, \cdot \rangle}](y) = 0\;\forall y \in \mathcal{Y}$).
     Setting $x(s) = 2^{B - 2} + k \delta_{s, 0} + \alpha (-1)^{\langle y_0, s \rangle} + v (-1)^{\langle u_0, s \rangle}$
     gives raw Server-1 sum $S^{(1)} \equiv 2^{3r_k} k + f_0 2^{4r_k} + 2^{4r_k + 2} \alpha \pmod M$, hence exact
     $2^{3r_k}$-normalized operand $U' = 2^{-3r_k} S^{(1)} \equiv k + (f_0 + 4\alpha) 2^{r_k} \pmod M$. Taking
     $\alpha = -\lceil f_0 / 4 \rceil - 1$, $q = -(f_0 + 4\alpha) \in \{4, 5, 6, 7\}$, and the **two slices**
     $k_A = q \cdot 2^{r_k} - 1$ ($U'_A = M - 1 = 2^B - 2$) and $k_B = q \cdot 2^{r_k} - 4$ ($U'_B = M - 4 = 2^B - 5$)
     holds every Server-1 leaf in $\{k, k + 2^{4r_k}, k + 4\alpha 2^{4r_k}\} \subset \{1, \dots, M - 1\}$ (**100%
     bit-for-bit constant!**), while varying $v \in [-(2^{B-2} - 1 - |\alpha|),\; 2^{B-2} - 1 - k - \alpha]$ keeps
     every $x(s) \in [0, 2^{B - 1} - 1]$, sweeps $x(0)$ up to $2^{B - 1} - 1$ and $W' = (2 x(0) - U') \bmod M$
     across the wrap boundary (hitting `W' in {3, 1, M - 1}` on $U'_B = M - 4$ and varying **all $7B - 7$ gates** across
     $U'_A, U'_B$!).
   - *Against any wire $w$ in Server 2's pre-root forest:* Applying Disjoint-Pair Decoupling $x(s) = c_0 + (x_0 - c_0)\mathbf{1}[s \in H]$
     with pure powers of two $c_0 = 2^k \in [1, 2^{B - 2}]$ ($0 \le k \le B - 2$) holds every Server-2 leaf at
     $\pm 2^{k + 2r_k + 1} \in \{1, \dots, M - 1\}$ (**100% bit-for-bit constant!**) and fixes the $2^{3r_k}$-normalized
     Server-2 operand at $W'(c_0) = 2^{-3r_k} S^{(2)} \equiv 2 c_0 - f_0 2^{r_k + 2} c_0 \equiv \mathrm{rot}_k(K_2) \pmod M$,
     where $K_2 = (2 - f_0 2^{r_k + 2}) \bmod M \in [2, M - 2]$ has bit $t_1 = 0$ ($f_0 > 0$) or $1$ ($f_0 < 0$) and bit
     $t_2 = B - 1$ ($f_0 > 0$) or $r_k + 2 + v_2(|f_0|)$ ($f_0 < 0$) equal to `1` — so every bit $j \in [0, B)$ has
     $W'_j = 1$ on some slice $c_0 = 2^k$ while $x_0$ sweeps all of $[0, 2^{B - 1} - 1]$, varying **all $7B - 7$ gates**
     of `final_add_2x` (verified directly through real Walsh transforms $T_1, T_2$ on the actual constructed databases
     at $(11, 2, 64)$ and across all $(m, r) \in \mathcal{F}$ at $B = 64$ in `costs.py`).
   For each component $k$'s $(B - 1)$-to-$1$ MUX tree: every `sel_j = c_0 & d_j` and every level-$\ge 1$ gate depends
   essentially on the independent uniform bit-selector `c`. Its sole `c`-independent gates are the first-level difference
   gates $d_j = x^{(k)}(0)_{2j} \oplus x^{(k)}(0)_{2j + 1}$ ($0 \le j < \lfloor (B - 1)/2 \rfloor$), which are separated
   from: (i) other $d_{j'}$ and `final_add_2x` output gates `out_p = x^{(k)}(0)_p` by toggling a partner bit of
   unconstrained $x^{(k)}(0)$; (ii) `sigma`, `tau_block`, `zeta`, `zeta_tau` by fixing $s^{(k)} = 0, z^{(k)} = 0$;
   (iii) Server-1 & Server-2 pre-root forests via Direction A ($U'_A = M - 1$, $x^{(k)}(0)$ spans $> 2^{B - 1} - 2^{12}$
   consecutive integers) and Direction B ($c_0 = 1$, $x^{(k)}(0)$ spans all $[0, 2^{B - 1} - 1]$); and (iv) all $6B - 6$
   internal gates of `final_add_2x(U', W')` via **Lemma 4(b)(2)** on the two constant-$x^{(k)}(0)$ slices
   $x_0 = 2^{B - 2}$ ($U' \in \{1, 2, 2^j, 2^{B - 2}, 2^{B - 1} + 1\}$ varying all internal gates except `p_{B-1}`) and
   $x_0 = 2^{B - 2} - 1$ ($U' \in \{1, 2^{B - 1} - 1\}$ varying `p_{B-1}`), verified on the exact `final_add_2x` circuit
   at $B = 64$ in `costs.py`! Similarly, copy-MUX first-level difference gates $A_{2t} \oplus A_{2t+1}$ XOR bits of two
   independent copies (separated from all other wires by varying one copy's database while holding the other fixed); and
   `outer_selector` is the sole block combining all four independent component outputs $(b_0, b_1, b_2, b_3)$. $\blacksquare$

## 6. Headline Points, Verification Summary, and Exact Scores at $n = 10^{15}$

`costs.py` emits the two production native points at $B = w = 32{,}768$:
- **`qp_comp4`**: $n_0 = 999{,}837{,}872{,}947{,}200$, $S_j = 999{,}868{,}386{,}508{,}800$, $R_j = B_j = 78{,}009{,}992$,
  $U_j = C_{a, j} = 2{,}556{,}231{,}417{,}856$, $G_{A, j} = C_{q, j} = 112$, $G_{P, j} = 208{,}185{,}421{,}908{,}148{,}224$,
  $G_Q = 1{,}822$, $G_R = 27{,}226{,}036{,}402{,}330$, `kc = "p"`, `kp = "p"`.
- **`split_download`**: $n_0 = 65{,}536$, $S_j = U_j = C_{a, j} = 32{,}768$, $R_j = B_j = 1$,
  $G_{A, j} = G_{P, j} = C_{q, j} = G_Q = 0$, $G_R = 196{,}605$, `kc = "p"`, `kp = "p"`.

Taking `conversion = direct_sum` (`a = 1` of `qp_comp4` + `b = 2,473,863` of `split_download`) at $n = 10^{15}$:

| Cost | Exact Integer at $n = 10^{15}$ | Relative to Prior Frontier |
|---|---:|---|
| **$W$** | **`2,637,294,960,752`** (`2.637 T`) | **`-98.95%` (`94.8×`)** vs `S ≤ 1.0n` (`250.02 T`), **`-98.90%` (`90.8×`)** vs `S ≤ 1.1n` (`239.37 T`) |
| **$S$** | **`999,949,450,051,584`** (`0.999949n`) | Strictly inside `S ≤ 1.000n` |
| **$C$** | **`2,637,294,960,752`** | **`-98.95%`** vs `S ≤ 1.0n` |
| **$L$** | **`27,712,417,660,990`** | **`-96.78%`** vs `S ≤ 1.1n` (`5b5a437d`) |
| **$P$** | **`209,185,371,358,199,808`** (`209.19n`) | 30-copy FWHT over $\mathbb{Z}_{2^{32768}-1}$ |

**Executable Verification (`costs.py` `small_case_test()` & `checkers/depir_point.py`).**
- `costs.py` `small_case_test()` completes in ~10.5 s with `passed: true, checked: 147756`, verifying: (1) all seven
  exact Krawtchouk cone-delta identities in $\mathcal{F}$; (2) exact `divmod_constant` gate count matching `ref_D` at
  $n_{0, A}$; (3) `comp4` shared Query core (`full=True ODC = 0` at $r_3 = 1$, exact $253$ gates at $r_3 = 5$);
  (4) 11-gate `outer_selector` on all $7{,}275$ `blk` values (`full=True ODC = 0`); (5) 4-component `tau_block` zero
  collisions at production $(8, 7, 6, 5)$ (exact $224$ gates); (6) exhaustive `Preprocess_1/2` (`4,096` DBs, `full=True ODC = 0`),
  NAF folding (`-5, -6, -7, 22, 29, 37, -62, -91, 367`), real-`Preprocess` `Reconstruct` at `(11, 2, 4)` (`full=True ODC = 0`),
  and exhaustive `split_download` at $B = 4$; (7) exact deduplicated shared `sigma` uniqueness on `(23, 5) + (19, 4)`,
  `M(12, 1), M(6, 1), M(11, 1)` `full=True ODC = 0` on $[0, c_k)$, Lemma 4 16-coset bounded surjectivity on Server 1 &
  Server 2 at `(11, 2, 4)`, and Lemma 5 closed-form $\pm 2^t \bmod M$ witness tables for `add_1c` at $B = 4, 8$.
- `checkers/depir_point.py` passes (`passed: true`) matching all five exact scores `(W, S, C, L, P)`.

## 7. Relation to Published Work

Building on the one's-complement arithmetic primitives of `c0ba592a` (`antipodal-fd-1c-4KiB`) and the 2-block
`split_download` construction of `3013069c` (`split-download`), we combine our elementary modular-form-free
Quadratic-Phase Walsh–Hadamard Cone-Delta PIR (`qp-wht-even-1c-4KiB`, achieving rate-$1$ storage $S_j / n_0 = 1.0000305$
with $W = O(n^{H_2(1/4)})$) into a 4-component binary-prefix composite `qp_comp4` paired with `split_download` on the
`0.0162%` tail, breaking the $S \le 1.0n$ sublinear-work barrier by **`94.8×`** at $n = 10^{15}$ bits.
