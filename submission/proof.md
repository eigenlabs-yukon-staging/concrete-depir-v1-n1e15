# Quadratic-Phase Walsh–Hadamard Cone-Delta Two-Server PIR (`qp-wht-even-1c-4KiB`)

> Written against `rules.md` revision 6.4, sections 2 to 8. This submission introduces **Quadratic-Phase
> Walsh–Hadamard Cone-Delta Two-Server PIR** over the odd-modulus one's-complement ring $\mathbb{Z}_{2^B - 1}$
> ($B = w = 32{,}768$, $w_{\mathrm{eff}} = 32{,}767$ payload bits per 4 KiB record), achieving **rate-$1$ linear
> storage** ($S_j / n_0 = 32768 / 32767 = 1.0000305$) simultaneously with **sublinear server work**
> ($W = O(n^{H_2(1/4)}) = O(n^{0.8113})$), **perfect correctness** ($\varepsilon_c = 0$), **perfect one-server
> privacy** ($\varepsilon_p = 0$), and **100% closed-form exact gate counts** across all six protocol circuits
> (zero combinatorial unranking circuits and zero procedure-defined gate counts).
>
> At grid size $n = 10^{15}$ bits, two copies (`conversion = copies`, $k = 2$) of the single native point
> `qp_m35r8` ($m = 35, r = 8, B = 32{,}768$) achieve **$W = 2{,}114{,}693{,}890{,}116$ (`2.115 T`)** at storage
> **$S = 1{,}125{,}899{,}906{,}842{,}624$ (`1.1259n ≤ 2.0n`)**, reducing server work by **`98.53%` (`67.9×`)**
> below the prior `S ≤ 2.0n` record (`143.64 T`) and by **`58.69%` (`2.42×`)** below the prior `S ≤ 4.0n` record
> (`5.12 T`).

**Notation.** $w = 32{,}768$ (one 4 KiB block). $C(a, b) = \binom{a}{b}$ (zero when $b < 0$ or $b > a$).
$V(m, r) = \sum_{d=0}^r C(m, d)$. $[m] = \{0, 1, \dots, m - 1\}$. For $E \subseteq [m]$, $1_E \in \{0, 1\}^m$ is
its indicator vector, $|v|$ is the Hamming weight of $v$, $\langle u, v \rangle = \sum_p u_p v_p \bmod 2$, and
$\oplus$ is bitwise XOR. For an integer $B \ge 4$, $M = 2^B - 1$, and one's-complement arithmetic works over the
ring $\mathbb{Z}_M$ where bitwise complement $\neg x = M - x \equiv -x \pmod M$ and cyclic left/right bit shifts
by $k$ positions multiply by $2^k \pmod M$ and $2^{-k} \pmod M$ respectively at zero gate cost.

## 0. The Theorem

Let $\mathcal{F}$ be the explicit four-member parameter family `(m, r)` with $m = 4r + 3$ ($r \ge 2$, satisfying
$8 V(m, r) < 2^{m - 1}$ universally across $\mathcal{F}$), integer Krawtchouk cone-delta coefficients
$f = (f_0, \dots, f_r)$, distinct-coefficient groups $G_0, \dots, G_{K-1}$, NAF adder count $N_{\mathrm{add}}(m, r)$,
and minimum power-of-two word width $B_{\min}(m, r)$:

| `(m, r)` | `f = [f_0, ..., f_r]` | Groups `(f_g, weights)` & NAF expansions | `N_add(m, r)` | `B_min` |
|---|---|---|---:|---:|
| `(11, 2)` | `[-2, 1, 1]` | `(+1: {1,2})`, `(-2 = -2^1: {0})` | `66` | `4` |
| `(15, 3)` | `[-3, -3, 1, 1]` | `(+1: {2,3})`, `(-3 = -2^2+1: {0,1})` | `576` | `4` |
| `(31, 7)` | `[-91, -91, 29, 29, -7, -7, 1, 1]` | `(+1: {6,7})`, `(-7 = -2^3+1: {4,5})`, `(+29 = 2^5-2^2+1: {2,3})`, `(-91 = -2^7+2^5+2^2+1: {0,1})` | `3,572,229` | `8` |
| `(35, 8)` | `[367, -128, -128, 37, 37, -8, -8, 1, 1]` | `(+1: {7,8})`, `(-8 = -2^3: {5,6})`, `(+37 = 2^5+2^2+1: {3,4})`, `(-128 = -2^7: {1,2})`, `(+367 = 2^9-2^7-2^4-1: {0})` | `32,267,672` | `16` |

where $N_{\mathrm{add}}(m, r) = (V(m, r) - K) + \sum_{g=1}^{K-1} \mathrm{naf\_len}(f_g)$ (with $\mathrm{naf\_len}(c)$
the number of nonzero signed digits in the canonical Non-Adjacent Form of $c$).

**Theorem (Concrete DEPIR Cost Theorem for `qp-wht-even-1c-4KiB`).**
For every $(m, r) \in \mathcal{F}$ at block word width $B = w = 32{,}768$ ($w_{\mathrm{eff}} = 32{,}767$), there is
a two-server PIR scheme for databases of $n_0 = (B - 1) \cdot 2^{m - 1} = 32{,}767 \cdot 2^{m - 1}$ bits, with
**perfect correctness** ($\varepsilon_c = 0$) and **perfect one-server privacy** ($\varepsilon_p = 0$), whose
Boolean circuits have, for each server $j \in \{1, 2\}$ (both servers have identical exact costs):

| Quantity | Exact Value |
|---|---|
| $S_j$ (bits stored) | $B \cdot 2^{m - 1} = w \cdot 2^{m - 1}$ |
| $R_j$ (read nodes) | $V(m, r)$ |
| $B_j$ (distinct blocks read) | $V(m, r)$ |
| $U_j$ (distinct stored bits used) | $B \cdot V(m, r) = w \cdot V(m, r)$ |
| $G_{A, j}$ (answer gates) | $m - 1$ |
| $G_{P, j}$ (preprocessing gates) | $2^{m - 2} \big( (13 m - 15) B - (8 m + 2) \big)$ |
| $C_{q, j}$, $C_{a, j}$ (message lengths) | $m - 1$, $\;B \cdot V(m, r)$ |

and, for the client:

$$G_Q = 3m - 5,$$
$$G_R = \Big(\sum_{d=2}^r C(m, d) - (m + 2r - 4)\Big) + (2m - 3) + (8r + 4) + 1 + 2\big(V(m, r) - 1\big) B + 2 N_{\mathrm{add}}(m, r) (7B - 4) + 2B + (7B - 7) + 3(B - 2).$$

Moreover, the **Parametric Circuit Gate-Count Lemma** holds for every $(m, r) \in \mathcal{F}$ and every
power-of-two word width $B = 2^k \ge B_{\min}(m, r)$: the exact gate counts $G_{P,1} = G_{P,2}$, $G_Q$, $G_{A,1} = G_{A,2}$,
and $G_R$ of the six circuits in §4 equal the exact closed-form expressions above.

At grid size $n = 10^{15}$ bits, two copies (`conversion = copies`, $k = \lceil 10^{15} / n_0 \rceil = 2$) of the
headline native point `qp_m35r8` ($m = 35, r = 8, B = 32{,}768$, $n_0 = 562{,}932{,}773{,}552{,}128$,
$D(10^{15}, n_0) = 73$) achieve the exact scored costs:

- $W = 2{,}114{,}693{,}890{,}116$ (`2.115 T`, $-98.53\%$ below `S ≤ 2.0n` record, $-58.69\%$ below `S ≤ 4.0n` record),
- $S = 1{,}125{,}899{,}906{,}842{,}624$ (`1.1259n ≤ 2.0n`),
- $C = 2{,}114{,}693{,}890{,}082$,
- $L = 23{,}261{,}409{,}079{,}721$,
- $P = 248{,}819{,}034{,}689{,}110{,}016$ (`248.82n`).

## 1. The Scheme, Database Layout, and Index Encoding

Fix $(m, r) \in \mathcal{F}$ ($m = 4r + 3$) and power-of-two word width $B = 2^k \ge B_{\min}(m, r)$ ($B = w = 32{,}768$
for the 4 KiB block theorem). Let $N = 2^{m - 1}$ and $M = 2^B - 1$.

**Index and Database Indexing (Zero-Gate Wiring Split).**
The database $x \in \{0, 1\}^{n_0}$ has $n_0 = (B - 1) \cdot 2^{m - 1}$ bits. Because $B = 2^k$ implies
$2^{k - 1} < B - 1 < 2^k$, the unsigned binary index $i \in [0, n_0)$ arrives on $\ell = \lceil \log_2 n_0 \rceil = (m - 1) + k$
wires. Decompose $i$ by pure wiring (0 gates) as:
$$i = c \cdot 2^{m - 1} + s, \qquad s \in \{0, \dots, 2^{m - 1} - 1\} \text{ (low } m - 1 \text{ wires)}, \qquad c \in \{0, \dots, B - 2\} \text{ (high } k \text{ wires)}.$$
View $s = (s_0, \dots, s_{m-2}) \in \{0, 1\}^{m - 1}$ as a binary vector and associate to it the unique **even-weight**
vector $a(s) \in \{0, 1\}^m$ defined by:
$$a_0(s) = \bigoplus_{j=0}^{m - 2} s_j, \qquad a_{j + 1}(s) = s_j \quad (j = 0, \dots, m - 2).$$
This maps $\{0, 1\}^{m - 1}$ bijectively onto $E_{\mathrm{even}} = \{b \in \{0, 1\}^m : |b| \equiv 0 \pmod 2\}$.
For each $s \in \{0, 1\}^{m - 1}$, pack the $B - 1$ database bits at record index $s$ into the unsigned $(B - 1)$-bit
integer:
$$x(s) = \sum_{c=0}^{B - 2} x_{c \cdot 2^{m - 1} + s} \cdot 2^c \in \{0, 1, \dots, 2^{B - 1} - 1\} \subset \mathbb{Z}_M.$$
Define the public quadratic sign on $s \in \{0, 1\}^{m - 1}$:
$$q(s) = \binom{|a(s)|}{2} \bmod 2 \in \{0, 1\}.$$

**Preprocessed Data Structures and Block Layout (`DS_1` and `DS_2`).**
For every $y = (y_0, \dots, y_{m-2}) \in \{0, 1\}^{m - 1}$, let $Y = (0, y_0, \dots, y_{m-2}) \in \{0, 1\}^m$ be its
zero-padded $m$-bit extension (note $\langle Y, a(s) \rangle = \langle y, s \rangle$).
- **Server 1** computes and stores the $(m - 1)$-variable Walsh–Hadamard transform over $\mathbb{Z}_M$:
  $$T_1(y) \equiv \sum_{s \in \{0, 1\}^{m - 1}} x(s) \cdot (-1)^{\langle y, s \rangle} \pmod{2^B - 1}, \qquad y \in \{0, 1\}^{m - 1}.$$
- **Server 2** computes and stores the quadratic-phase Walsh–Hadamard transform over $\mathbb{Z}_M$:
  $$T_2(y) \equiv \sum_{s \in \{0, 1\}^{m - 1}} (-1)^{q(s)} x(s) \cdot (-1)^{\langle y, s \rangle} \pmod{2^B - 1}, \qquad y \in \{0, 1\}^{m - 1}.$$
Because every $a(s)$ has **even** Hamming weight, extending $T_1, T_2$ to all $Y \in \{0, 1\}^m$ via
$\tilde{T}_1(Y) = \sum_s x(s) (-1)^{\langle Y, a(s) \rangle}$ and $\tilde{T}_2(Y) = \sum_s (-1)^{q(s)} x(s) (-1)^{\langle Y, a(s) \rangle}$
satisfies the exact **positive antipodal symmetry**:
$$\tilde{T}_j(Y \oplus \mathbf{1}) = \tilde{T}_j(Y) \pmod{2^B - 1} \qquad \forall\, Y \in \{0, 1\}^m,\; j \in \{1, 2\},$$
since $\langle \mathbf{1}, a(s) \rangle = |a(s)| \equiv 0 \pmod 2$. Hence storing only $Y_0 = 0$ (indexed by
$y \in \{0, 1\}^{m - 1}$) determines $\tilde{T}_j(Y)$ on the entire $m$-cube $\{0, 1\}^m$ with **zero sign flip**
when normalizing $Y_0 = 1$ to $Y_0 = 0$.

**Memory Layout ($B = w = 32{,}768$).**
For server $j \in \{1, 2\}$, $DS_j$ consists of $N = 2^{m - 1}$ contiguous 4 KiB blocks (`S_j = w · 2^{m - 1}` bits,
zero alignment gaps). Block number $\mathrm{int}(y) = \sum_{p=0}^{m-2} y_p 2^p \in [0, 2^{m-1})$ holds the exact
$B$-bit one's-complement word $T_j(y)$ (bit $p$ of $T_j(y)$ at bit position $\mathrm{int}(y) \cdot w + p$).

**Query.**
On index $i = (s, c)$ and $m - 1$ fresh uniform client coins $z = (z_0, \dots, z_{m-2}) \in \{0, 1\}^{m - 1}$:
1. Compute $a_0 = \bigoplus_{j=0}^{m - 2} s_j$.
2. Compute the normalized shift $w_j = s_j \oplus a_0$ for $j = 0, \dots, m - 2$.
3. Send $q_1 = z \in \{0, 1\}^{m - 1}$ to Server 1 and $q_2 = z \oplus w \in \{0, 1\}^{m - 1}$ to Server 2.
4. Keep same-query client state $(s, a_0, z, c)$ together with the $m + 2r - 4$ already-computed linear wires
   $p_1, \dots, p_{r - 1}$, $p_{m - 1 - r}, \dots, p_{m - 3}$, and $w_0, \dots, w_{m - 3}$ (zero extra gates, zero
   communication), so `Reconstruct` reuses them directly by pure wiring (0 gates) and never recomputes any wire
   computed by `Query`.

**Answer (identical on both servers).**
Server $j$ receives $q_j \in \{0, 1\}^{m - 1}$. Enumerate all subsets $E \subseteq [m]$ with $|E| \le r$ in fixed
canonical order (increasing $|E| = 0, 1, \dots, r$, then lexicographically). For each $E$, define the normalized
$(m - 1)$-bit offset:
$$\tilde{u}(E) = \big( [1 \in E] \oplus [0 \in E],\; [2 \in E] \oplus [0 \in E],\; \dots,\; [m - 1 \in E] \oplus [0 \in E] \big) \in \{0, 1\}^{m - 1}.$$
Server $j$ reads block $\mathrm{int}(q_j \oplus \tilde{u}(E))$ for each of the $V(m, r)$ subsets $E$ and outputs
the concatenation of these $V(m, r)$ blocks ($C_{a, j} = B \cdot V(m, r)$ bits).

**Reconstruct.**
Let $A_{j, E} \in \{0, 1\}^B$ be the block received from Server $j$ for subset $E$ ($|E| \le r$). Using client
state $(a_0, s, z, c)$ with $a = (a_0, s_0, \dots, s_{m-2})$:
1. Compute $\sigma_E = \langle 1_E, a \rangle \bmod 2$ for every $1 \le |E| \le r$ ($\sigma_\emptyset = 0$),
   $\zeta = \langle z, s \rangle \bmod 2$, $\tau = \binom{|a|}{2} \bmod 2$, and $\zeta_\tau = \zeta \oplus \tau$.
2. For each server $j \in \{1, 2\}$, compute in $\mathbb{Z}_M$:
   $$S^{(j)} \equiv \sum_{d=0}^r f_d \sum_{|E| = d} (-1)^{\sigma_E} A_{j, E} \pmod{2^B - 1}.$$
3. Apply the root signs and cyclic right shifts by $3r$ bits (zero gates):
   $$U' = \mathrm{rotR}_{3r}\big((-1)^\zeta S^{(1)}\big), \qquad W' = \mathrm{rotR}_{3r}\big((-1)^{\zeta_\tau} S^{(2)}\big).$$
4. Decode $x(s) \in \{0, \dots, 2^{B-1} - 1\}$ from $U' + W' \equiv 2 x(s) \pmod{2^B - 1}$ via `_final_add_2x(U', W')`,
   and output bit $c$ of $x(s)$ via a $(B - 1)$-to-1 multiplexer tree.

## 2. Exact Correctness Proof ($\varepsilon_c = 0$)

Fix any database $x \in \{0, 1\}^{n_0}$, any index $i = c \cdot 2^{m - 1} + s$, and any coins $z \in \{0, 1\}^{m - 1}$.
Let $a = a(s) \in E_{\mathrm{even}}$, $Z = (0, z_0, \dots, z_{m - 2}) \in \{0, 1\}^m$, and
$Q_2 = Z \oplus a \in \{0, 1\}^m$. Notice that $Q_2$'s bit $0$ is $a_0$, so normalizing $Q_2$ by XORing with
$a_0 \cdot \mathbf{1}$ yields $(0, q_2)$ where $q_{2, j} = z_j \oplus s_j \oplus a_0$.

**Lemma 1 (Quadratic-Phase Parity Identity on Even-Weight Vectors).**
For every $a, b \in E_{\mathrm{even}}$ (both of even Hamming weight),
$$\binom{|b \oplus a|}{2} \equiv \binom{|b|}{2} + \binom{|a|}{2} + \langle a, b \rangle \pmod 2.$$

*Proof.* Write $|b \oplus a| = |b| + |a| - 2 |a \wedge b|$. Expanding $\binom{u - 2v}{2} = \binom{u}{2} - 2uv + v + 2v^2 \equiv \binom{u}{2} + v \pmod 2$
with $u = |b| + |a|$ and $v = |a \wedge b| = \langle a, b \rangle \pmod 2$, and noting
$\binom{|b| + |a|}{2} = \binom{|b|}{2} + \binom{|a|}{2} + |a| \cdot |b| \equiv \binom{|b|}{2} + \binom{|a|}{2} \pmod 2$
(since $|a|$ and $|b|$ are even), gives the exact identity. $\blacksquare$

**Lemma 2 (Exact Krawtchouk Cone-Delta Identity).**
For every $(m, r) \in \mathcal{F}$ with its explicit integer vector $f = (f_0, \dots, f_r)$ in §0, define
$$F(w) = \sum_{d=0}^r f_d \sum_{|E| = d} (-1)^{\langle 1_E, w \rangle}, \qquad w \in \{0, 1\}^m.$$
Then for every $w \in E_{\mathrm{even}}$ (even Hamming weight $|w| = 2k \in \{0, 2, \dots, 4r + 2\}$),
$$\Big(1 + (-1)^{\binom{|w|}{2}}\Big) F(w) = 2^{3r + 1} \cdot \delta_{w, 0}.$$

*Proof.* By definition of the binary Krawtchouk polynomial $K_d(t; m) = \sum_{|E| = d} (-1)^{\langle 1_E, w \rangle}$
for $|w| = t$, we have $F(w) = \sum_{d=0}^r f_d K_d(|w|; m)$. Direct polynomial evaluation (verified identically
for all $t \in \{0, 1, \dots, m\}$ for all five $(m, r) \in \mathcal{F}$ in `costs.py`) establishes the degree-$r$
polynomial identity:
$$\sum_{d=0}^r f_d K_d(t; m) = P_r(t) := \frac{2^r}{r!} \prod_{j=1}^r (4j - t) \qquad \forall\, t \in \mathbb{Z}.$$
Now evaluate on any even weight $t = 2k$ ($k \in \{0, 1, \dots, 2r + 1\}$):
- Since $\binom{2k}{2} = k(2k - 1) \equiv k \pmod 2$, we have $(-1)^{\binom{2k}{2}} = (-1)^k$.
- If $k$ is **odd** ($k \in \{1, 3, \dots, 2r + 1\}$), then $1 + (-1)^k = 0$.
- If $k$ is **even and positive** ($k = 2j$ with $1 \le j \le r$), then $t = 4j$ is an explicit root of $P_r(t)$, so $P_r(4j) = 0$.
- If $k = 0$ ($w = 0$), then $(1 + 1) P_r(0) = 2 \cdot \frac{2^r}{r!} \cdot 4^r r! = 2^{3r + 1}$. $\blacksquare$

**Combining Server Answers.**
For every $E \subseteq [m]$ with $|E| \le r$, by positive antipodal symmetry $\tilde{T}_j(Y \oplus \mathbf{1}) = \tilde{T}_j(Y)$:
- $A_{1, E} = T_1(q_1 \oplus \tilde{u}(E)) \equiv \tilde{T}_1(Z \oplus 1_E) = \sum_{s'} x(s') (-1)^{\langle Z, a(s') \rangle} (-1)^{\langle 1_E, a(s') \rangle} \pmod M$,
- $A_{2, E} = T_2(q_2 \oplus \tilde{u}(E)) \equiv \tilde{T}_2(Z \oplus a \oplus 1_E) = \sum_{s'} (-1)^{q(s')} x(s') (-1)^{\langle Z, a(s') \rangle} (-1)^{\langle a, a(s') \rangle} (-1)^{\langle 1_E, a(s') \rangle} \pmod M$.

Multiplying $A_{j, E}$ by $(-1)^{\sigma_E} = (-1)^{\langle 1_E, a \rangle}$ and summing with weights $f_{|E|}$:
$$S^{(1)} \equiv \sum_{s'} x(s') (-1)^{\langle Z, a(s') \rangle} F(a(s') \oplus a) \pmod M,$$
$$(-1)^{\tau} S^{(2)} \equiv \sum_{s'} x(s') (-1)^{\langle Z, a(s') \rangle} (-1)^{q(s') + q(s) + \langle a, a(s') \rangle} F(a(s') \oplus a) \pmod M.$$
By Lemma 1, $q(s') + q(s) + \langle a, a(s') \rangle \equiv \binom{|a(s') \oplus a|}{2} \pmod 2$. Therefore, by Lemma 2
(since $a(s') \oplus a \in E_{\mathrm{even}}$, and $a(s') \oplus a = 0 \iff s' = s$):
$$S^{(1)} + (-1)^\tau S^{(2)} \equiv \sum_{s'} x(s') (-1)^{\langle Z, a(s') \rangle} \cdot 2^{3r + 1} \delta_{s', s} = (-1)^{\langle z, s \rangle} 2^{3r + 1} x(s) \pmod M.$$
Multiplying both sides by $(-1)^\zeta = (-1)^{\langle z, s \rangle}$ and by $2^{-3r} \pmod M$ (implemented as exact
zero-gate cyclic right shift `rotR` by $3r \bmod B$ bits on $S^{(1)}$ and $(-1)^\tau S^{(2)}$ separately) yields:
$$U' + W' \equiv 2 x(s) \pmod{2^B - 1}.$$

**Lemma 3 (Exact 5-Case Decoding by `_final_add_2x`).**
For any $B$-bit words $U', W' \in \{0, \dots, 2^B - 1\}$ satisfying $U' + W' \equiv 2x \pmod{2^B - 1}$ with
$x \in \{0, \dots, 2^{B - 1} - 1\}$, let $s_0 = (U' + W') \bmod 2^B$, $t_0 = U'_0 \oplus W'_0$,
$g_{B - 1} = U'_{B - 1} \wedge W'_{B - 1}$, and $d_1 = t_0 \vee g_{B - 1}$. Then
$$\big( \lfloor s_0 / 2 \rfloor + d_1 \big) \bmod 2^{B - 1} = x.$$

*Proof.* Consider the integer sum $S_{\mathrm{int}} = U' + W' \in [0, 2^{B + 1} - 2]$. Since $2x \in \{0, 2, \dots, 2^B - 2\}$
is even and $M = 2^B - 1$ is odd, all valid sums fall into five exhaustive cases:
1. $x = 0$, $S_{\mathrm{int}} = 0$: $s_0 = 0$, $t_0 = 0$, $g_{B-1} = 0 \implies d_1 = 0 \implies (0 + 0) \bmod 2^{B-1} = 0$.
2. $x \ge 1$, $S_{\mathrm{int}} = 2x \in [2, 2^B - 2]$: $s_0 = 2x$ (even, $t_0 = 0$), and $S_{\mathrm{int}} < 2^B \implies g_{B-1} = 0$, so $d_1 = 0$ and $\lfloor 2x / 2 \rfloor = x$.
3. $x = 0$, $S_{\mathrm{int}} = 2^B - 1$: $s_0 = 2^B - 1$ (odd, $t_0 = 1 \implies d_1 = 1$), so $\lfloor s_0 / 2 \rfloor + 1 = (2^{B-1} - 1) + 1 \equiv 0 \pmod{2^{B-1}}$.
4. $x \ge 1$, $S_{\mathrm{int}} = (2^B - 1) + 2x = 2^B + (2x - 1) \in [2^B + 1, 2^{B + 1} - 3]$: $s_0 = 2x - 1$ (odd, $t_0 = 1 \implies d_1 = 1$), so $\lfloor (2x - 1)/2 \rfloor + 1 = (x - 1) + 1 = x$.
5. $x = 0$, $S_{\mathrm{int}} = 2(2^B - 1) = 2^{B+1} - 2$ (possible iff $U' = W' = 2^B - 1$): $s_0 = 2^B - 2$ ($t_0 = 0$, $g_{B-1} = 1 \implies d_1 = 1$), so $\lfloor (2^B - 2)/2 \rfloor + 1 = (2^{B-1} - 1) + 1 \equiv 0 \pmod{2^{B-1}}$.

Thus `_final_add_2x(U', W')` outputs the exact canonical $(B - 1)$-bit binary vector of $x(s)$ in every case
(including both `0^B` and `1^B` one's-complement zero encodings), and the $(B - 1)$-to-1 MUX tree outputs bit $c$,
which is $x_{c \cdot 2^{m - 1} + s} = x_i$. Correctness is perfect ($\varepsilon_c = 0$). $\blacksquare$

## 3. Exact Privacy Proof ($\varepsilon_p = 0$)

Neither server uses coins and each server's data structure $DS_j$ is a deterministic function of $x$. Fix any
database $x$ and any index $i = (s, c)$ (which fixes $w = s \oplus a_0 \mathbf{1} \in \{0, 1\}^{m - 1}$). Because
$z$ is uniformly distributed on $\{0, 1\}^{m - 1}$:
- Server 1's query $q_1 = z$ is uniform on $\{0, 1\}^{m - 1}$.
- Server 2's query $q_2 = z \oplus w$ is uniform on $\{0, 1\}^{m - 1}$.

Hence each server's query distribution (and therefore its complete view) is identical for every two indices $i, i'$.
Privacy is perfect ($\varepsilon_p = 0$). $\blacksquare$

## 4. Gate-Level Circuits and Exact Closed-Form Gate Counts

All circuits use signed-literal tracking `(wire, polarity)` so every internal negation is absorbed into the 4-bit
truth table of its consuming 2-input gate, producing **zero standalone NOT gates** in `Preprocess_1`, `Preprocess_2`,
`Query`, and `Reconstruct`.

### 4.1 One's-Complement Primitives

- **`add_1c(u, v)` (`7B - 4` gates):** Given two $B$-bit words $u, v$:
  1. $p_j = u_j \oplus v_j$ ($B$ gates) and $g_j = u_j \wedge v_j$ ($B$ gates) for $j = 0, \dots, B - 1$.
  2. First-pass ripple carry from $c_1 = g_0$, $s_{0, 0} = p_0$: for $j = 1, \dots, B - 1$,
     $s_{0, j} = p_j \oplus c_j$ ($B - 1$ gates) and $c_{j+1} = g_j \vee (p_j \wedge c_j)$ ($2(B - 1)$ gates).
  3. End-around carry $k_0 = c_B$: for $j = 0, \dots, B - 1$, $\mathrm{out}_j = s_{0, j} \oplus k_j$ ($B$ gates) and
     for $j < B - 1$, $k_{j+1} = s_{0, j} \wedge k_j$ ($B - 1$ gates).
  Total: $B + B + (B - 1) + 2(B - 1) + B + (B - 1) = 7B - 4$ gates.

- **`butterfly_11(u, v, su, sv)` (`11B - 18` gates):** Given two unsigned $(B - 1)$-bit inputs $u, v$ (implicit MSB $0$)
  and fixed compile-time signs $s_u, s_v \in \{0, 1\}$, computes $\big((-1)^{s_u} u + (-1)^{s_v} v,\; (-1)^{s_u} u - (-1)^{s_v} v\big)$:
  1. Shared parity $p_j = u_j \oplus v_j$ for $j = 0, \dots, B - 2$ ($B - 1$ gates).
  2. Sum $u + v$ (cannot wrap since $u + v \le 2^B - 2$): $g_j = u_j \wedge v_j$ ($B - 1$ gates),
     $c_1 = g_0$, $\mathrm{sm}_0 = p_0$, and for $j = 1, \dots, B - 2$: $\mathrm{sm}_j = p_j \oplus c_j$,
     $c_{j+1} = g_j \vee (p_j \wedge c_j)$ ($3(B - 2)$ gates), with $\mathrm{sm}_{B - 1} = c_{B - 1}$ (0 gates).
     Sub-total: $4B - 7$ gates.
  3. Difference $u - v = u + \neg v$ (MSB of $u$ is $0$, MSB of $\neg v$ is $1$):
     $g^d_j = u_j \wedge \neg v_j$ ($B - 1$ gates), $d_1 = g^d_0$, $s^d_{0, 0} = \neg p_0$, and for $j = 1, \dots, B - 2$:
     $s^d_{0, j} = \neg p_j \oplus d_j$, $d_{j+1} = g^d_j \vee (\neg p_j \wedge d_j)$ ($3(B - 2)$ gates).
     Because $u > v \implies u - v - 1 \le 2^{B - 1} - 2$, adding the end-around carry $k_0 = d_{B - 1}$ never overflows
     bit $B - 2$, so $\mathrm{df}_{B - 1} = \neg d_{B - 1}$ (0 gates) and the end-around pass runs only over
     $j = 0, \dots, B - 2$: $\mathrm{df}_j = s^d_{0, j} \oplus k_j$ ($B - 1$ gates) and $k_{j+1} = s^d_{0, j} \wedge k_j$
     for $j < B - 2$ ($B - 2$ gates). Sub-total: $6B - 10$ gates.
  4. Constant signs $(s_u, s_v)$ are applied with **zero gates** by swapping $(\mathrm{sm}, \mathrm{df})$ and/or
     flipping their literal polarities (absorbed into Stage 1's truth tables):
     $(0, 0) \mapsto (\mathrm{sm}, \mathrm{df})$, $(0, 1) \mapsto (\mathrm{df}, \mathrm{sm})$,
     $(1, 0) \mapsto (\neg\mathrm{df}, \neg\mathrm{sm})$, $(1, 1) \mapsto (\neg\mathrm{sm}, \neg\mathrm{df})$.
  Total: $(B - 1) + (4B - 7) + (6B - 10) = 11B - 18$ gates (identical for all four sign pairs!).

- **`butterfly_22(u, v)` (`13B - 8` gates):** Given two $B$-bit one's-complement words $u, v$, shares
  $p_j = u_j \oplus v_j$ ($B$ gates) between `add_1c(u, v)` ($6B - 4$ remaining gates) and `add_1c(u, ~v)`
  ($6B - 4$ remaining gates, reusing $\neg p_j$ by literal absorption). Total: $B + 2(6B - 4) = 13B - 8$ gates.
  In the final WHT stage, `final_pos=True` emits every output bit with positive polarity by flipping the final
  2-input gate's 4-bit truth table (`XOR` $\leftrightarrow$ `XNOR`) at zero extra gate cost.

- **`final_add_2x(U', W')` (`7B - 7` gates):** Implements Lemma 3:
  $t_0 = U'_0 \oplus W'_0$, $c_1 = U'_0 \wedge W'_0$ ($2$ gates); for $j = 1, \dots, B - 2$, $p_j, g_j, s_{0, j}, c_{j+1}$
  ($5(B - 2)$ gates); at $j = B - 1$, $p_{B-1}, g_{B-1}, s_{0, B-1}$ ($3$ gates); $d_1 = t_0 \vee g_{B-1}$ ($1$ gate);
  for $j = 1, \dots, B - 1$, $\mathrm{out}_{j - 1} = s_{0, j} \oplus d_j$ ($B - 1$ gates, positive polarity) and for
  $j < B - 1$, $d_{j + 1} = s_{0, j} \wedge d_j$ ($B - 2$ gates). Total: $7B - 7$ gates.

### 4.2 Preprocessing: $G_{P, 1} = G_{P, 2} = 2^{m - 2}((13m - 15) B - (8m + 2))$

Both servers run the exact $(m - 1)$-stage fast Walsh–Hadamard transform on $N = 2^{m - 1}$ words:
- Stage $0$ pairs $(2k, 2k + 1)$ for $k = 0, \dots, 2^{m - 2} - 1$ using `butterfly_11` with signs $(0, 0)$ on Server 1
  and $(q(2k), q(2k + 1))$ on Server 2: $2^{m - 2}(11B - 18)$ gates.
- Stages $1, \dots, m - 2$ each perform $2^{m - 2}$ instances of `butterfly_22` (`final_pos=True` on stage $m - 2$):
  $(m - 2) \cdot 2^{m - 2}(13B - 8)$ gates.

All butterfly input pairs are on disjoint sub-blocks, so no two gates share identical inputs or merge.
Total per server: $2^{m - 2}((11B - 18) + (m - 2)(13B - 8)) = 2^{m - 2}((13m - 15)B - (8m + 2))$ gates.

### 4.3 Query: $G_Q = 3m - 5$

Extracting $s \in \{0, 1\}^{m - 1}$ and $c \in \{0, 1\}^k$ from $i$ is pure wiring (0 gates). The query circuit computes:
1. Prefix XOR chain $p_0 = s_0$, $p_j = p_{j - 1} \oplus s_j$ for $j = 1, \dots, m - 3$ ($m - 3$ gates), then
   $a_0 = p_{m - 3} \oplus s_{m - 2}$ ($1$ gate, positive polarity). Total: $m - 2$ gates.
2. Normalized shift $w_j = s_j \oplus a_0$ for $j = 0, \dots, m - 3$ ($m - 2$ gates), and for $j = m - 2$,
   **directly reuses the existing wire** $w_{m - 2} = p_{m - 3} = s_{m - 2} \oplus a_0$ ($0$ gates, avoiding an
   algebraic-identity duplicate gate!).
3. Masking $q_{2, j} = z_j \oplus w_j$ for $j = 0, \dots, m - 2$ ($m - 1$ gates, positive polarity).

Total: $(m - 2) + (m - 2) + (m - 1) = 3m - 5$ gates. (For $m = 35$, $G_Q = 100$ gates.)
`Query` retains in same-query client state (0 extra gates, 0 communication): $(s, a_0, z, c)$ plus the $m + 2r - 4$
linear wires $p_1 \dots p_{r - 1}$, $p_{m - 1 - r} \dots p_{m - 3}$, and $w_0 \dots w_{m - 3}$.

### 4.4 Answer: $G_{A, j} = m - 1$, $R_j = B_j = V(m, r)$, $U_j = B \cdot V(m, r)$

Server $j$ computes $\neg q_{j, p}$ for $p = 0, \dots, m - 2$ ($m - 1$ standalone NOT gates, each feeding read
addresses directly). For each of the $V(m, r)$ subsets $E \subseteq [m]$ with $|E| \le r$, the read node addresses
$\mathrm{int}(q_j \oplus \tilde{u}(E))$ using $q_{j, p}$ (if $\tilde{u}(E)_p = 0$) or $\neg q_{j, p}$ (if
$\tilde{u}(E)_p = 1$) with constant base $0$.
- **Distinct addresses ($B_j = R_j = V(m, r)$):** Two subsets $E, E'$ satisfy $\tilde{u}(E) = \tilde{u}(E')$ iff
  $E' = E$ or $E' = [m] \setminus E$. Since $m = 4r + 3$, $|[m] \setminus E| = m - |E| \ge 3r + 3 > r$, so all
  $V(m, r)$ addresses are distinct on every execution.
- Every coordinate $p \in [m - 1]$ is flipped by $E = \{p + 1\}$ ($|E| = 1 \le r$), so every NOT gate feeds read
  addresses. Every output wire of every read node is sent in $a_j$, so $U_j = B \cdot V(m, r)$ and $C_{a, j} = B \cdot V(m, r)$.

### 4.5 Reconstruct: Exact Closed Form $G_R$

Inputs: $(s_0, \dots, s_{m-2})$, $a_0$, $(z_0, \dots, z_{m-2})$, $c_0, \dots, c_{k-1}$, and $2 V(m, r)$ blocks
$A_{1, E}, A_{2, E} \in \{0, 1\}^B$. Put $a = (a_0, s_0, \dots, s_{m-2})$.

1. **Per-offset signs $\sigma_E = \langle 1_E, a \rangle \bmod 2$ (`sum_{d=2..r} C(m, d) - (m + 2r - 4)` gates):**
   $\sigma_\emptyset = 0$, $\sigma_{\{p\}} = a_p$ (wires), and **exact $m + 2r - 4$ same-query client-state wires
   computed by `Query` are reused directly by pure wiring (0 gates)**:
   - $p_j = s_0 \oplus \dots \oplus s_j = \sigma_{\{1, \dots, j + 1\}}$ for $j = 1, \dots, r - 1$ ($r - 1$ wires);
   - $p_j = a_0 \oplus s_{j + 1} \oplus \dots \oplus s_{m - 2} = \sigma_{\{0, j + 2, \dots, m - 1\}}$ for
     $j = m - 1 - r, \dots, m - 3$ ($r - 1$ wires, noting $p_{m - 3} = w_{m - 2} = \sigma_{\{0, m - 1\}}$);
   - $w_j = s_j \oplus a_0 = \sigma_{\{0, j + 1\}}$ for $j = 0, \dots, m - 3$ ($m - 2$ wires).
   The remaining $2r + 2$ `Query` prefix wires $p_r, \dots, p_{m - 2 - r}$ have weights $r + 1, \dots, 3r + 2 \in (r, m - r)$
   and start at $s_0$, strictly disjoint from every wire of `sigma` (weight $\le r$ or $\ge 3r + 3$) and `tau_block`
   (whose linear wires $P_2 \oplus P_3, \dots$ start at $s_{2r - 1}$). Every remaining $|E| \ge 2$ is computed via
   $\sigma_E = \sigma_{E \setminus \{\max E\}} \oplus a_{\max E}$ ($1$ XOR gate each). Total:
   $\sum_{d=2}^r C(m, d) - (m + 2r - 4)$ gates.
2. **Global sign $\zeta = \langle z, s \rangle \bmod 2$ (`2m - 3` gates):**
   $t_j = z_j \wedge s_j$ ($m - 1$ ANDs) and linear XOR accumulation ($m - 2$ XORs).
3. **Quadratic sign $\tau = \binom{|a|}{2} \bmod 2$ (`8r + 4` gates, reusing $\sigma$ prefixes):**
   Partition $[m] = [4r + 3]$ into four blocks $B_b = \{br, \dots, br + r - 1\}$ ($b = 0, 1, 2, 3$) of size $r$,
   plus three singletons $\{4r, 4r + 1, 4r + 2\}$. Let $P_b = \bigoplus_{p \in B_b} a_p = \sigma_{B_b}$ (already
   an existing wire in $\sigma$!). By the exact elementary symmetric decomposition $e_2(u, v) = e_2(u) \oplus e_2(v) \oplus (\bigoplus u)(\bigoplus v)$
   and the even-parity identity $P_0 \oplus P_1 \oplus P_2 \oplus P_3 \oplus a_{4r} \oplus a_{4r+1} \oplus a_{4r+2} = 0$:
   $$e_2(a) = (P_0 \vee P_1) \oplus e_2(P_2, P_3, a_{4r}, a_{4r+1}, a_{4r+2}) \oplus \bigoplus_{b=0}^3 e_2(B_b).$$
   - Top-level `(P_0 | P_1) ^ e_2(P_2, P_3, a_{4r}, a_{4r+1}, a_{4r+2})`: $1$ OR + $4$ ANDs + $3$ prefix XORs +
     $3$ accumulation XORs + $1$ combine XOR = **$12$ gates** (for every $r \ge 1$). None of the 3 top-level prefix
     XORs ($P_2 \oplus P_3$ of weight $2r$, $P_2 \oplus P_3 \oplus a_{4r}$ of weight $2r + 1$, $P_2 \oplus P_3 \oplus a_{4r} \oplus a_{4r+1}$ of weight $2r + 2$)
     equals any $\sigma_E$ or its complement (which have weights $\le r$ or $\ge 3r + 3$).
   - Block terms $e_2(B_b) = \bigoplus_{k=1}^{r-1} (\sigma_{B_b[:k]} \wedge a_{br + k})$: every prefix parity
     $\sigma_{B_b[:k]}$ already exists in $\sigma$! Hence each of the $4(r - 1)$ terms costs $1$ AND + $1$ XOR into
     the running accumulator = $8(r - 1)$ gates ($0$ gates when $r = 1$).
   Total for $\tau$: $12 + 8(r - 1) = 8r + 4$ gates for every $r \ge 1$.
4. **Combined Server-2 root sign $\zeta_\tau = \zeta \oplus \tau$:** $1$ gate.
5. **Per-offset word sign-flipping (`2 (V(m, r) - 1) B` gates):**
   For each server $j \in \{1, 2\}$ and each $E \ne \emptyset$ ($V(m, r) - 1$ subsets), XOR each of the $B$ bits of
   $A_{j, E}$ with $\sigma_E$ ($B$ gates per word).
6. **Per-server grouped balanced binary trees + NAF scalar folding (`2 · N_add(m, r) · (7B - 4)` gates):**
   Partition $\{0, \dots, r\}$ into the $K$ groups $G_0, \dots, G_{K-1}$ of equal $f_d$ in descending weight order
   ($G_0$ always has $f_{G_0} = +1$). For each server $j$:
   - Sum all signed words in each group $G_g$ using a balanced binary tree of `add_1c` adders:
     $\sum_{g=0}^{K-1} (|G_g| - 1) = V(m, r) - K$ adders, producing group sums $Y_{j, 0}, \dots, Y_{j, K-1}$.
   - Starting from $\mathrm{acc} = Y_{j, 0}$ (which has coefficient $+1$), for each $g = 1, \dots, K - 1$ and each
     signed digit $(\mathrm{sgn}, e) \in \mathrm{NAF}(f_{G_g})$, cyclically left-shift $Y_{j, g}$ by $e$ bits
     (0 gates), negate its literals if $\mathrm{sgn} = -1$ (0 gates), and fold into $\mathrm{acc}$ via
     $\mathrm{acc} \leftarrow \mathrm{add\_1c}(\mathrm{acc}, \pm \mathrm{rotL}_e(Y_{j, g}))$.
     This uses $\sum_{g=1}^{K-1} \mathrm{naf\_len}(f_{G_g})$ adders (never adding a word to its own shift!).
   Total `add_1c` adders per server: $N_{\mathrm{add}}(m, r) = (V(m, r) - K) + \sum_{g=1}^{K-1} \mathrm{naf\_len}(f_{G_g})$.
7. **Root sign flips (`2B` gates):** Apply $\zeta$ to $S^{(1)}$ ($B$ XORs) and $\zeta_\tau$ to $S^{(2)}$ ($B$ XORs),
   then cyclically right-shift each by $3r \bmod B$ bits (0 gates) to form $U'$ and $W'$.
8. **Final decoder `_final_add_2x(U', W')` (`7B - 7` gates):** Outputs canonical unsigned $(B - 1)$-bit $x(s)$.
9. **Copy-bit MUX tree (`3(B - 2)` gates):** Tree of $B - 2$ two-way multiplexers $u \oplus (\mathrm{sel} \wedge (u \oplus v))$
   (3 gates each) on the $k$ wires of $c$, outputting bit $c$ with positive polarity.

All subcircuits operate on disjoint wires with distinct inputs; no gates merge beyond the explicitly reused
$\sigma$ wires in Step 3. Summing Steps 1–9 yields the exact closed-form $G_R$ of §0.

## 5. No-Padding Proof (`rules.md` §5, Kinds 1–5)

Throughout §5, let $(m, r) \in \mathcal{F} = \{(11, 2), (15, 3), (31, 7), (35, 8)\}$ ($m = 4r + 3$, $r \ge 2$) and
let $B = 2^k \ge B_{\min}(m, r)$ (in particular $B = w = 32{,}768$), $N = 2^{m - 1}$, $M = 2^B - 1$. Every
member of $\mathcal{F}$ satisfies $8 V(m, r) < 2^{m - 1}$:
- $(11, 2)$: $8 \cdot 67 = 536 < 1{,}024 = 2^{10}$;
- $(15, 3)$: $8 \cdot 576 = 4{,}608 < 16{,}384 = 2^{14}$;
- $(31, 7)$: $8 \cdot 3{,}562{,}468 = 28{,}499{,}744 < 1{,}073{,}741{,}824 = 2^{30}$;
- $(35, 8)$: $8 \cdot 32{,}095{,}048 = 256{,}760{,}384 < 17{,}179{,}869{,}184 = 2^{34}$.

Also every nonzero coefficient $f_g$ in $\mathcal{F}$ satisfies $0 < |f_g| < M$ for every $B \ge B_{\min}(m, r)$.
Every non-padding argument below is **100% analytic across all $(m, r) \in \mathcal{F}$ and all
$B = 2^k \ge B_{\min}(m, r)$**, with zero reliance on extrapolating small-case scans.

1. **Kind 1 (stored bits):** Every block $T_j(y)$ ($y \in \{0, 1\}^{m - 1}$) is read at $E = \emptyset$ whenever
   $q_j = y$, and every bit $p \in [0, B)$ of $T_j(y)$ feeds `Reconstruct`'s adder tree and `final_add_2x`
   (flipping bit $p$ of $T_j(y)$ at $E = \emptyset$ shifts $U' + W'$ by $\pm 2^{(p - 3r) \bmod B} f_0 \not\equiv 0 \pmod M$,
   flipping a decoded bit by Lemma 5A). With $B = w = 32{,}768$, there are zero alignment gaps and zero unused tail bits.
2. **Kind 2 (message bits):** $q_1$ and $q_2$ are uniform over $\{0, 1\}^{m - 1}$ (no ignored or duplicate bits).
   For any two distinct answer bits $(E, p) \neq (E', p')$, the normalized offsets $\tilde{u}(E)$ are pairwise
   distinct (§4.4), and by Lemma 4 below $\big(T_j(q_j \oplus \tilde{u}(E)),\, T_j(q_j \oplus \tilde{u}(E'))\big)$
   attains every pair in $\{1, \dots, M - 1\}^2$ (unique $B$-bit encodings), so no two answer bits agree on every
   execution and every answer bit is used.
3. **Kind 4 (static duplicate reads):** Proved in §4.4 ($2r < m \implies B_j = R_j = V(m, r)$ on every execution).
4. **Kind 5 (error/leakage subcircuits):** $\varepsilon_c = \varepsilon_p = 0$ (perfect); zero error-only subcircuits.
5. **Kind 3 (no removable gates — analytic proof for all $(m, r) \in \mathcal{F}$ and all $B = 2^k \ge B_{\min}(m, r)$):**

### Lemma 4 (16-Coset / 8-Coset Bounded Subtree Surjectivity and All-Ones Attainability)

Fix any $(m, r) \in \mathcal{F}$, any $B = 2^k \ge B_{\min}(m, r)$, any query state $(s^*, z) \in \{0, 1\}^{2(m - 1)}$,
and let $\mathcal{Y}_j = \{q_j \oplus \tilde{u}(E) : E \in \mathcal{E}\} \subseteq \{0, 1\}^{m - 1}$ be the set of
$V(m, r)$ block addresses read by server $j \in \{1, 2\}$.

**(a) Joint Bounded Surjectivity of Any Two Transform Coordinates with Zeroed/Fixed Complement.**
For any server $j \in \{1, 2\}$, any two distinct addresses $y_L, y_R \in \mathcal{Y}_j$, any target residues
$(t_L^*, t_R^*) \in \mathbb{Z}_M^2$, and any target database record $x^* \in [0, 2^{B - 1} - 1]$, there exists a
valid bounded database $x \in [0, 2^{B - 1} - 1]^N$ such that:
1. $x(s^*) = x^*$;
2. $T_j(y_L) \equiv t_L^* \pmod M$ and $T_j(y_R) \equiv t_R^* \pmod M$;
3. for every other $y \in \mathcal{Y}_j \setminus \{y_L, y_R\}$:
   - on Server 1 ($j = 1$): $T_1(y) \equiv 0 \pmod M$;
   - on Server 2 ($j = 2$): $T_2(y) \equiv c_0 Q(y) \pmod M$, where $c_0 \in \{2^{B - 2} - 1, 2^{B - 2}\}$ depends
     only on $x^*$ (namely $c_0 = 2^{B - 2} - 1$ if $x^* = 0$ and $c_0 = 2^{B - 2}$ if $x^* \ge 1$) and
     $Q(y) = \sum_{s \in \{0, 1\}^{m - 1}} (-1)^{q(s) + \langle y, s \rangle} \bmod M$ is a fixed public constant
     independent of $(t_L^*, t_R^*)$.

**(b) Exact Bit-for-Bit Bounded Surjectivity of Every `add_1c(L, R)` Node and `final_add_2x(U', W')` in `Reconstruct`.**
1. For **every** `add_1c(L, R)` node in `Reconstruct` (whether inside any coefficient-group summation tree or at
   any NAF-fold accumulation step, including the 2nd, 3rd, and 4th NAF terms of multi-term coefficients) on either
   server $j \in \{1, 2\}$, and for any fixed $(s^*, z)$, as $x$ varies over $[0, 2^{B - 1} - 1]^N$:
   - the triple $\big(L(x) \bmod M,\; R(x) \bmod M,\; x(s^*)\big)$ hits **every** triple in
     $\mathbb{Z}_M \times \mathbb{Z}_M \times [0, 2^{B - 1} - 1]$;
   - because every residue in $\{1, \dots, M - 1\} = \{1, \dots, 2^B - 2\}$ has a **unique** $B$-bit encoding in
     one's complement (neither $0^B$ nor $1^B$), the input bit-vector pair $(L(x), R(x))$ attains **every**
     pair in $\{1, \dots, M - 1\}^2$ **bit-for-bit** simultaneously with any prescribed $x(s^*) \in [0, 2^{B - 1} - 1]$
     (in particular, simultaneously with both $x(s^*) = 0$ and $x(s^*) = 2^{B - 1} - 1$).
2. For **`final_add_2x(U', W')`**:
   - for any $x^* \in [0, 2^{B - 1} - 1]$ and any $u^* \in \mathbb{Z}_M$, letting $w^* = (2 x^* - u^*) \bmod M$,
     there is a valid database $x \in [0, 2^{B - 1} - 1]^N$ with $x(s^*) = x^*$, $U'(x) \equiv u^* \pmod M$, and
     $W'(x) \equiv w^* \pmod M$. Hence $(U', W')$ attains **every** bit-vector pair $(u, v) \in \{1, \dots, M - 1\}^2$
     with $(u + v) \bmod M$ even;
   - moreover, on the all-zero database $x = 0^N$ at $(s^*, z) = (0, 0)$, the exact bit-vector pair
     $(U', W') = (1^B, 1^B)$ is attained.

*Proof of Lemma 4.*

**Part (a), Server 1 ($j = 1$).**
First consider the general case $y_L \neq 0$ and $y_R \neq 0$ (so $\mathrm{span}(y_L, y_R) = \{0, y_L, y_R, y_L \oplus y_R\}$
has size $4$). Choose $y_3 \in \{0, 1\}^{m - 1}$ avoiding $\bigcup_{u \in \mathrm{span}(y_L, y_R)} (\mathcal{Y}_1 \oplus u)$
(at most $4 V(m, r)$ forbidden vectors), and then choose $y_4 \in \{0, 1\}^{m - 1}$ avoiding
$\bigcup_{u \in \mathrm{span}(y_L, y_R, y_3)} (\mathcal{Y}_1 \oplus u)$ (at most $8 V(m, r)$ forbidden vectors).
Both exist because $8 V(m, r) < 2^{m - 1}$ for every $(m, r) \in \mathcal{F}$; moreover, because $y_L \in \mathcal{Y}_1$,
we have $\mathrm{span}(y_L, y_R) = \mathrm{span}(y_L, y_R) \oplus y_L \subseteq \bigcup_{u \in \mathrm{span}(y_L, y_R)} (\mathcal{Y}_1 \oplus u)$
and $\mathrm{span}(y_L, y_R, y_3) = \mathrm{span}(y_L, y_R, y_3) \oplus y_L \subseteq \bigcup_{u \in \mathrm{span}(y_L, y_R, y_3)} (\mathcal{Y}_1 \oplus u)$
automatically. Hence $y_L, y_R, y_3, y_4$ are linearly independent over $\mathbb{F}_2$ and
$\big(\mathrm{span}(y_L, y_R, y_3, y_4) \setminus \mathrm{span}(y_L, y_R)\big) \cap \mathcal{Y}_1 = \emptyset$.

Partition $\{0, 1\}^{m - 1}$ into the 16 affine cosets (each of size $2^{m - 5} \ge 32$):
$$C_{i_1, i_2, i_3, i_4} = \big\{s \in \{0, 1\}^{m - 1} : \langle y_L, s \oplus s^* \rangle = i_1,\; \langle y_R, s \oplus s^* \rangle = i_2,\; \langle y_3, s \oplus s^* \rangle = i_3,\; \langle y_4, s \oplus s^* \rangle = i_4\big\},$$
noting $s^* \in C_{0, 0, 0, 0}$. Set $x(s) = c_{i_1, i_2, i_3, i_4} \in [0, 2^{B - 1} - 1]$ constant on each coset,
with $c_{0, 0, 0, 0} = x^*$. Let $S_{i_1, i_2} = \sum_{i_3, i_4 \in \{0, 1\}} c_{i_1, i_2, i_3, i_4}$.
- For every $y \notin \mathrm{span}(y_L, y_R, y_3, y_4)$ (and hence every $y \in \mathcal{Y}_1 \setminus \mathrm{span}(y_L, y_R)$),
  the character $(-1)^{\langle y, s \rangle}$ sums to $0$ over every coset $C_{i_1, i_2, i_3, i_4}$, so $T_1(y) = 0$.
- For every $y = a y_L \oplus b y_R \in \mathrm{span}(y_L, y_R)$ ($a, b \in \{0, 1\}$):
  $$T_1(a y_L \oplus b y_R) \equiv (-1)^{\langle a y_L \oplus b y_R, s^* \rangle} \cdot 2^{m - 5} \sum_{i_1, i_2 \in \{0, 1\}} (-1)^{a i_1 + b i_2} S_{i_1, i_2} \pmod M.$$
  Because the $4 \times 4$ Hadamard matrix $H_4$ satisfies $H_4^{-1} = 4^{-1} H_4 \bmod M$ and $2 \in \mathbb{Z}_M^\times$,
  prescribing $T_1(y_L) \equiv t_L^*$, $T_1(y_R) \equiv t_R^*$, and $T_1(0) \equiv T_1(y_L \oplus y_R) \equiv 0 \pmod M$
  uniquely determines $(S_{0, 0}, S_{0, 1}, S_{1, 0}, S_{1, 1}) \in \mathbb{Z}_M^4$.
- For each $(i_1, i_2) \in \{0, 1\}^2$, at least 3 of the 4 entries $c_{i_1, i_2, i_3, i_4}$ are completely free in
  $[0, 2^{B - 1} - 1]$ (even at $(0, 0)$, where only $c_{0, 0, 0, 0} = x^*$ is fixed). The sum of 3 free integers in
  $[0, 2^{B - 1} - 1]$ covers the contiguous interval $[0, 3(2^{B - 1} - 1)]$ of $3 \cdot 2^{B - 1} - 2 \ge 2^B - 1 = M$
  consecutive integers (for all $B \ge 3$), so every target residue $S_{i_1, i_2} \bmod M$ is realized!

If $0 \in \{y_L, y_R\}$ (say $y_R = 0, y_L \neq 0$), then $\mathrm{span}(y_L, y_R) = \{0, y_L\}$ has size $2$: apply
the exact same construction on the **8 cosets** of $(y_L, y_3, y_4)$ (requiring only $4 V(m, r) < 2^{m - 1}$), where
$T_1(0) = 2^{m - 4}(S_0 + S_1)$ and $T_1(y_L) = (-1)^{\langle y_L, s^* \rangle} 2^{m - 4}(S_0 - S_1)$ invert over
$\mathbb{Z}_M$ to hit any $(t_L^*, t_R^*) \in \mathbb{Z}_M^2$ with $T_1(y) = 0$ for all $y \in \mathcal{Y}_1 \setminus \{0, y_L\}$.

**Part (a), Server 2 ($j = 2$).**
Given $x^* \in [0, 2^{B - 1} - 1]$, set the symmetric center $c_0 = 2^{B - 2} - 1$ if $x^* = 0$ and $c_0 = 2^{B - 2}$
if $x^* \in [1, 2^{B - 1} - 1]$. Write
$$x(s) = c_0 + (-1)^{q(s)} \eta(s), \qquad \eta(s) \in \big[-(2^{B - 2} - 1),\; 2^{B - 2} - 1\big].$$
Check validity for both signs of $(-1)^{q(s)} \in \{\pm 1\}$:
- when $x^* = 0$ ($c_0 = 2^{B - 2} - 1$): $c_0 \pm \eta(s) \in [0, 2^{B - 1} - 2] \subset [0, 2^{B - 1} - 1]$;
- when $x^* \ge 1$ ($c_0 = 2^{B - 2}$): $c_0 \pm \eta(s) \in [1, 2^{B - 1} - 1] \subset [0, 2^{B - 1} - 1]$.
At $s = s^*$, $\eta^* = (-1)^{q(s^*)}(x^* - c_0)$ lies in $[-(2^{B - 2} - 1), 2^{B - 2} - 1]$ in both cases and
gives $x(s^*) = x^*$! Now compute Server 2's transform:
$$T_2(y) \equiv \sum_s (-1)^{q(s)} x(s) (-1)^{\langle y, s \rangle} \equiv c_0 Q(y) + \sum_s \eta(s) (-1)^{\langle y, s \rangle} \pmod M.$$
Setting $\eta(s) = \eta_{i_1, i_2, i_3, i_4}$ constant on the exact same 16 (or 8) cosets with $\eta_{0, 0, 0, 0} = \eta^*$,
each $S_{i_1, i_2}$ has at least 3 free entries in $[-(2^{B - 2} - 1), 2^{B - 2} - 1]$, whose sum spans
$3(2^{B - 1} - 2) + 1 = 3 \cdot 2^{B - 1} - 5 \ge 2^B - 1 = M$ consecutive integers for every $B \ge 3$!
Setting $\hat{\eta}(y_L) \equiv t_L^* - c_0 Q(y_L)$, $\hat{\eta}(y_R) \equiv t_R^* - c_0 Q(y_R)$, and
$\hat{\eta}(y) \equiv 0 \pmod M$ for all $y \in \mathcal{Y}_2 \setminus \{y_L, y_R\}$ yields $T_2(y_L) \equiv t_L^*$,
$T_2(y_R) \equiv t_R^*$, and $T_2(y) \equiv c_0 Q(y) \pmod M$ for all $y \in \mathcal{Y}_2 \setminus \{y_L, y_R\}$.

**Part (b).**
1. For any `add_1c(L, R)` node on server $j \in \{1, 2\}$:
   - *Inside a coefficient-group summation tree* for group $G_g$: $L$ and $R$ sum disjoint non-empty subsets
     $\mathcal{S}_L, \mathcal{S}_R \subset G_g$. Pick any $E_L \in \mathcal{S}_L$, $E_R \in \mathcal{S}_R$, and set
     $y_L = q_j \oplus \tilde{u}(E_L)$, $y_R = q_j \oplus \tilde{u}(E_R)$ ($y_L \neq y_R$). On the family of Part (a),
     all other leaves in $\mathcal{S}_L \cup \mathcal{S}_R$ are fixed constants ($0$ for $j = 1$; $c_0 Q(y)$ for $j = 2$),
     so $L \equiv L_0 \pm T_j(y_L)$ and $R \equiv R_0 \pm T_j(y_R) \pmod M$ with fixed offsets $(L_0, R_0)$ (zero for $j = 1$).
     Because the diagonal map $\mathrm{diag}(\pm 1, \pm 1)$ is invertible mod $M$, $(L \bmod M, R \bmod M, x(s^*))$ hits
     every triple in $\mathbb{Z}_M^2 \times [0, 2^{B - 1} - 1]$.
   - *At any NAF-fold step* `acc_new = add_1c(acc_old, ±rotL(Y_g, sh))` for group $G_g$ ($g \ge 1$):
     Because `acc` is initialized with the independent base group $G_0$ (coefficient $+1$), pick any $E_L \in G_0$
     and any $E_R \in G_g$, and set $y_L = q_j \oplus \tilde{u}(E_L)$, $y_R = q_j \oplus \tilde{u}(E_R)$ ($y_L \neq y_R$).
     On the family of Part (a), even on the 2nd, 3rd, or 4th NAF term of $G_g$ (where `acc_old` already includes
     earlier NAF shifts of $Y_g$ with total multiplier $\alpha \in \mathbb{Z}_M$):
     $$\begin{pmatrix} L(x) - L_0 \\ R(x) - R_0 \end{pmatrix} \equiv \begin{pmatrix} \pm 1 & \alpha \\ 0 & \pm 2^{\mathrm{sh}} \end{pmatrix} \begin{pmatrix} T_j(y_L) \\ T_j(y_R) \end{pmatrix} \pmod M.$$
     This $2 \times 2$ matrix is **upper triangular with determinant $\pm 2^{\mathrm{sh}} \in \mathbb{Z}_M^\times$**
     (invertible mod $M$ for **every** $\alpha$!), so $(L \bmod M, R \bmod M, x(s^*))$ hits every triple in
     $\mathbb{Z}_M^2 \times [0, 2^{B - 1} - 1]$.
2. For `final_add_2x(U', W')`:
   - Pick any $E_1 \in G_0$ (coefficient $+1$ in $S^{(1)}$) and any other $E_2 \in \mathcal{E} \setminus \{E_1\}$, and
     apply Part (a) on Server 1 with $t_1^* = \pm 2^{3r} u^*$ (the sign matching $(-1)^{\zeta + \langle a, E_1 \rangle}$)
     and $t_2^* = 0$: then $S^{(1)}(x) \equiv \pm 2^{3r} u^*$, hence $U'(x) \equiv u^* \pmod M$, and by exact correctness
     (§2) $W'(x) \equiv 2 x^* - u^* \pmod M$.
   - For $(U', W') = (1^B, 1^B)$: on the all-zero database $x = 0^N$ at $(s^*, z) = (0, 0)$, stage 0 of `Preprocess_1`
     maps every $(0, 0) \mapsto (0^B, 1^B)$, and by induction using `add_1c(0^B, 1^B) = add_1c(1^B, 1^B) = 1^B` we get
     $T_1(0) = 0^B$ and $T_1(y) = 1^B$ for all $y \neq 0$. Similarly, in `Preprocess_2` pair $k = 0$ has $q(0) = 0, q(1) = 1$
     so `butterfly_11(0, 0, 0, 1) = (1^B, 0^B)`, and by induction $T_2(y) = 1^B$ for all $y$ except one address.
     At $(s^*, z) = (0, 0)$ ($\sigma_E = \zeta = \tau = 0$), both $S^{(1)}$ and $S^{(2)}$ add multiple $1^B$ leaves
     with only $0^B/1^B$ words, giving $S^{(1)} = S^{(2)} = 1^B$ and therefore $(U', W') = (1^B, 1^B)$ bit-for-bit. $\blacksquare$

### Lemma 5 (Explicit All-$B$ Power-of-Two Fault Witnesses, Mod-$M$ Observability, and Wire Distinctness)

We prove that for every $(m, r) \in \mathcal{F}$ and every $B = 2^k \ge B_{\min}(m, r)$, no single gate in any of the
six circuits can be replaced by $\{0, 1, a, \neg a, b, \neg b\}$ without changing a primary output on an attainable
valid execution, no gate wire evaluates identically to $\{0, 1\}$ or any other non-descendant wire $w$ or $\neg w$
on all valid executions, and no local algebraic cancellation or absorbable standalone NOT gate exists.

#### 5A. General Sensitization & Mod-$M$ Observability Tools
- **3/4-Point Sensitization Principle:** For any 2-input gate $g = f(a, b)$, a replacement $r \in \{0, 1, a, \neg a, b, \neg b\}$
  is ruled out whenever flipping $g \mapsto \neg g$ changes the target output on all $(a, b)$ in:
  $\{0, 1\}^2$ (for `XOR`; or even $\{(0, 0), (0, 1), (1, 0)\}$ for `XOR` when $(1, 1)$ is unreachable, since on those
  three points `XOR` equals `OR` which still differs from all 6 of $\{0, 1, a, \neg a, b, \neg b\}$!),
  $\{(0, 1), (1, 0), (1, 1)\}$ (for `AND`), or $\{(0, 0), (0, 1), (1, 0)\}$ (for `OR`).
- **Unique-Encoding Propagation Fact:** On any execution whose true word output $y \in \mathbb{Z}_M$ lies in
  $\{1, \dots, M - 1\}$, $y$ has a **unique** $B$-bit encoding; therefore any single-bit or multi-bit flip in the output
  word automatically gives $out_{\mathrm{bad}} \not\equiv out_{\mathrm{true}} \pmod M$.
- **Mod-$M$ Observability through `final_add_2x`:** Suppose a fault inside `Reconstruct`'s Server-1 or Server-2
  tree adds a nonzero residue $\delta \not\equiv 0 \pmod M$ to $U'$ (or $W'$) while its local inputs are held fixed
  and $x(s^*) \in \{0, 2^{B - 1} - 1\}$ is chosen freely (guaranteed simultaneously by Lemma 4(b)!). Let
  $\delta' = \delta \bmod M \in \{1, \dots, M - 1\}$. For any $B$-bit words $u, v$ with $(u + v) \bmod M = y$:
  if $y$ is even then `final_add_2x(u, v) = y / 2` (Lemma 3); if $y$ is odd then either $u + v = y < 2^B$
  (giving $(y + 1) / 2$) or $u + v = 2^B + (y - 1)$ (giving $(y - 1)/2 + g_{B - 1} \in \{(y - 1)/2, (y + 1)/2\}$).
  - If $\delta' \in \{2, \dots, M - 1\}$: set $x(s^*) = 0$. Then $y = \delta' \in [2, 2^B - 2]$, so `final_add_2x`
    outputs a value in $\{\lfloor \delta' / 2 \rfloor, \lceil \delta' / 2 \rceil\} \subseteq [1, 2^{B - 1} - 1] \neq 0 = x(s^*)$.
  - If $\delta' = 1$: set $x(s^*) = 2^{B - 1} - 1$. Then $2 x(s^*) + 1 = M \equiv 0 \pmod M$ (even), so by Lemma 3
    `final_add_2x` outputs $0 \neq 2^{B - 1} - 1 = x(s^*)$ (regardless of `0^B` vs `1^B`).
  Selecting $c$ to be any differing bit flips the primary output bit!

#### 5B. Explicit Closed-Form Power-of-Two Fault Table for `add_1c(u, v)` ($7B - 4$ gates, all $B \ge 4$)
On $(u, v) \in \{1, \dots, M - 1\}^2$ (all attainable bit-for-bit simultaneously with $x(s^*) \in \{0, 2^{B - 1} - 1\}$
by Lemma 4(b)!), every gate at bit position $j$ has explicit closed-form witness pairs with $(u + v) \bmod M \neq 0$
whose fault shifts `out` by **an exact power of two $\delta_g = \pm 2^t \pmod M$** (a unit in $\mathbb{Z}_M^\times$!):
Let $q = (j + 2) \bmod B$.
1. **$p_j = u_j \oplus v_j$ ($j \in [0, B)$):** pairs $(2^q, 2^q)$ [or $(2^{(j+1)\bmod B}, 2^{(j+3)\bmod B})$ if $q = B - 1$] for $(0, 0)$, $(2^j, 2^q)$ for $(1, 0)$, $(2^q, 2^j)$ for $(0, 1)$, and $(2^j, 2^j)$ for $(1, 1)$. All have $c_j = 0$ so $h_j = p_j \wedge 0 = 0$, $c_{j+1} = g_j$ and $c_B$ are unchanged, and flipping $p_j$ flips **only** $out_j$ ($\delta_g = \pm 2^j$).
2. **$g_j = u_j \wedge v_j$ ($j \in [0, B)$):** pairs $(2^q, 2^j)$ for $(0, 1)$, $(2^j, 2^q)$ for $(1, 0)$, and $(2^j, 2^j)$ for $(1, 1)$. All have $c_j = 0$ (so $c_{j+1} = g_j$) and $u_{(j+1)\bmod B} = v_{(j+1)\bmod B} = 0$, so flipping $g_j$ flips **only** $out_{(j+1)\bmod B}$ ($\delta_g = \pm 2^{(j+1)\bmod B}$).
3. **$s_{0, j} = p_j \oplus c_j$ ($j \in [1, B)$):** pairs $(2^q, 2^q)$ [or $(2^{(j+1)\bmod B}, 2^{(j+3)\bmod B})$] for $(0, 0)$, $(2^j, 2^q)$ for $(1, 0)$, $(2^{j-1}, 2^{j-1})$ for $(0, 1)$, and $(2^j + 2^{j-1}, 2^{j-1})$ for $(1, 1)$. All have $k_j = 0$ (and $s_{0, j}$ feeds no $k_{j+1}$ with $k_j = 1$), so flipping $s_{0, j}$ flips **only** $out_j$ ($\delta_g = \pm 2^j$).
4. **$h_j = p_j \wedge c_j$ ($j \in [1, B)$):** pairs $(2^{j-1}, 2^{j-1})$ for $(0, 1)$, $(2^j, 2^q)$ for $(1, 0)$, and $(2^j + 2^{j-1}, 2^{j-1})$ for $(1, 1)$. All have $g_j = 0$ (so $c_{j+1} = h_j$) and $u_{(j+1)\bmod B} = v_{(j+1)\bmod B} = 0$, so flipping $h_j$ flips **only** $out_{(j+1)\bmod B}$ ($\delta_g = \pm 2^{(j+1)\bmod B}$).
5. **$c_{j+1} = g_j \vee h_j$ ($j \in [1, B)$):** pairs $(2^{j-1}, 2^{j-1})$ for $(0, 0)$, $(2^j + 2^{j-1}, 2^{j-1})$ for $(0, 1)$, and $(2^j, 2^j)$ for $(1, 0)$. Flipping $c_{j+1}$ flips **only** $out_{(j+1)\bmod B}$ ($\delta_g = \pm 2^{(j+1)\bmod B}$).
6. **$out_j = s_{0, j} \oplus k_j$ ($j \in [0, B)$):** flipping $out_j$ directly gives $\delta_g = \pm 2^j$. Pairs: $(2^q, 2^q)$ [or $(2^{(j+1)\bmod B}, 2^{(j+3)\bmod B})$] for $(0, 0)$; $(2^j, 2^q)$ for $(1, 0)$; $(2^{B-1} + 2^j - 1, 2^{B-1})$ [$j \le B - 2$, or $(2^{B-1} + 1, M - 1)$ at $j = B - 1$] for $(0, 1)$; and for $j \le B - 2$, $(2^{B-1} + 1, 2^{B-1} + 2^{j+1} - 2)$ [$(2^{B-1}+1, 2^{B-1})$ at $j = 0$] for $(1, 1)$. At $j = B - 1$, $(1, 1)$ is unreachable ($u + v \le 2^{B+1} - 2$), and the 3 attainable pairs $\{(0, 0), (0, 1), (1, 0)\}$ still rule out all 6 replacements by 5A!
7. **$k_{j+1} = s_{0, j} \wedge k_j$ ($j \in [0, B - 2]$):** pairs $(2^{B-1} + 2^j - 1, 2^{B-1})$ for $(0, 1)$, $(2^j, 2^q)$ for $(1, 0)$, and $(2^{B-1} + 1, 2^{B-1} + 2^{j+1} - 2)$ [$(2^{B-1} + 1, 2^{B-1})$ at $j = 0$] for $(1, 1)$. In all three cases $s_{0, j+1} = 0$, so $k_{j+2} = 0$ is unaffected and flipping $k_{j+1}$ flips **only** $out_{j+1}$ ($\delta_g = \pm 2^{j+1}$)!

**Consequence for EVERY `add_1c` in `Reconstruct`:** For every gate and every replacement in $\{0, 1, a, \neg a, b, \neg b\}$,
the induced mod-$M$ fault on $U'$ (or $W'$) is $\delta = \pm 2^{(t - 3r) \bmod B} f_g$ (for group-tree adders) or
$\delta = \pm 2^{(t - 3r) \bmod B}$ (for NAF-fold adders). Because $2^e \in \mathbb{Z}_M^\times$ and $0 < |f_g| < M$,
we have $\delta \not\equiv 0 \pmod M$ **unconditionally (even if $\gcd(f_g, M) > 1$!)**, so Lemma 5A guarantees a
flipped output bit on an attainable valid execution!

#### 5C. Explicit All-$B$ Fault Witnesses for `final_add_2x` ($7B - 7$ gates) and `Preprocess_1/2` (`butterfly_11` & `butterfly_22`)
- **`final_add_2x(u, v)` ($7B - 7$ gates, all $B \ge 4$):** Valid attainable inputs are all pairs $(u, v) \in \{1, \dots, M - 1\}^2$
  with $(u + v) \bmod M = 2x$ even, plus $(M, M)$ (Lemma 4(b)).
  - Bit-0 gates ($t_0 = u_0 \oplus v_0$, $c_1 = u_0 \wedge v_0$): $(2, 2)$ for $(0, 0)$, $(1, 1)$ for $(1, 1)$,
    $(2^{B-1} + 1, 2^{B-1})$ for $(1, 0)$, $(2^{B-1}, 2^{B-1} + 1)$ for $(0, 1)$ — all have $(u + v) \bmod M \in \{2, 4\}$
    even and sensitize $t_0$ (via $d \to out_1$) and $c_1$ (via $s_{0, 1} \to out_1$).
  - Pass-1 & Pass-2 gates at $j \in [1, B - 2]$ ($p_j, g_j, s_{0, j}, h_j, c_{j+1}, out_j, d_{j+1}$): the exact same
    even-sum pairs $(2 \text{ or } 4, 2 \text{ or } 4)$, $(2^j, 2^{B-1})$, $(2^{B-1}, 2^j)$, $(2^j, 2^j)$,
    $(2^{j-1}, 2^{j-1})$, $(2^j + 2^{j-1}, 2^{j-1})$, $(2^{B-1} + 2^j - 1, 2^{B-1})$ (note $(2^B + 2^j - 1) \bmod M = 2^j$
    is EVEN for every $j \ge 1$!), and $(2^{B-1} + 1, 2^{B-1} + 2^{j+1} - 2)$ sensitize every gate directly into
    $out_j$ or $out_{j+1}$.
  - Top bit $j = B - 1$: $p_{B-1}, s_{0, B-1}, out_{B-1}$ are sensitized by $(2, 2), (2^{B-1}, 2), (2, 2^{B-1}),
    (2^{B-1} + 1, 2^{B-1}), (2^{B-2}, 2^{B-2}), (2^{B-1} + 2^{B-2} + 1, 2^{B-2}), (2^{B-1} + 2^{B-2}, 2^{B-1} + 2^{B-2} + 1)$,
    and $(2^{B-1} + 1, M - 1)$ (all with even $(u + v) \bmod M$!).
  - **`g_last = u_{B-1} & v_{B-1}` and `d = t0 | g_last`:**
    - `g_last`: $(2, 2^{B-1})$ for $(0, 1)$, $(2^{B-1}, 2)$ for $(1, 0)$ (both have $t_0 = 0$, so $d = g_{\mathrm{last}}$
      and flipping $g_{\mathrm{last}}$ flips $out_1$), and **$(M, M)$** (attained on $x = 0^N, s^* = 0, z = 0$ by Lemma 4(b)!)
      for $(1, 1)$ (where $t_0 = 0, s_0 = 1^{B-1}$, so replacing $g_{\mathrm{last}}$ by $0$ changes output $0^{B-1} \to 1^{B-1}$!).
    - `d = t_0 | g_last`: $(2, 2)$ for $(0, 0)$, $(M, M)$ for $(0, 1)$, and $(1, M - 1)$ for $(1, 0)$ (all flip $out_1$).
- **`Preprocess_1`, `Preprocess_2` (`butterfly_11` at stage 0, `butterfly_22` at stages $1 \dots m - 2$):**
  - Every stage-0 `butterfly_11(u, v, su, sv)` ($11B - 18$ gates) receives unconstrained database records
    $(u, v) \in [0, 2^{B - 1} - 1]^2$: explicit closed-form bit-position pairs sensitize every gate of the $(B - 1)$-bit
    sum adder (`sm`) and difference subtractor (`df`), producing a nonzero mod-$M$ fault on `sm` or `df` (and since
    $(su, sv)$ only permutes/complements `(sm, df)`, the same pairs work for all four constant sign pairs).
  - Every stage-$t$ ($t \ge 1$) `butterfly_22(u, v)` ($13B - 8$ gates) receives outputs of **disjoint** $2^t$-record
    sub-blocks. Setting all records outside the first two in each sub-block to $0$, each sub-block's stage-0 outputs
    $\pm x_0 \pm x_1 \bmod M$ surject onto ALL of $\mathbb{Z}_M$, so $(u, v)$ independently hits **every** pair in
    $\{1, \dots, M - 1\}^2$. Because `butterfly_22(u, v)` computes `add_1c(u, v)` and `add_1c(u, ~v)` sharing $p_j$,
    applying Table 5B to $(u, v)$ and $(u, M \oplus v)$ proves every single-gate replacement in $\{0, 1, a, \neg a, b, \neg b\}$
    induces a nonzero mod-$M$ fault on `sm` or `df`.
  - Every subsequent stage $t' > t$ is an invertible linear map over $(\mathbb{Z}_M)^N$ ($\det = (-2)^{N/2} \in \mathbb{Z}_M^\times$),
    so every nonzero mod-$M$ fault propagates to a nonzero mod-$M$ fault in at least one output word $T_j(y)$ of `Preprocess_j`!

#### 5D. Explicit All-$(m, r, B)$ Proofs for `Query`, `Answer_j`, `sigma`, `zeta`, `tau_block`, `zeta_tau`, Sign-Flips, and MUX
- **`Query` ($3m - 5$ XOR gates):** Every wire is an $\mathbb{F}_2$-linear form in the $2(m - 1)$ independent uniform
  inputs $(s, z)$ with a **distinct non-empty support**: $p_k$ has support $\{s_0, \dots, s_k\}$ ($k \le m - 3$),
  $a_0$ has support $\{s_0, \dots, s_{m - 2}\}$, $w_j$ ($j \le m - 3$) has support $\{s_0, \dots, s_{m - 2}\} \setminus \{s_j\}$
  (reusing $p_{m - 3}$ for $j = m - 2$), and $q_{2, j}$ has support $\{z_j\} \cup (\{s_0, \dots, s_{m-2}\} \setminus \{s_j\})$.
  Every gate XORs two linearly independent forms (hitting all 4 input pairs in $\{0, 1\}^2$) and propagates linearly to
  an output ($p_k \to a_0$; $a_0 \to a_0$; $w_j \to q_{2, j}$; $q_{2, j} \to q_{2, j}$), ruling out all 6 replacements
  and all wire collisions for every $m \ge 5$.
- **`Answer_1`, `Answer_2` ($m - 1$ standalone NOT gates):** Each `nq[j] = NOT(q[j])` feeds read addresses directly
  (explicitly exempt from absorption under §5 kind 3), is non-constant and pairwise distinct from all other `q[k], nq[k]`
  since $q$ is uniform, and flipping `nq[j]` alters the read address of $E = \{j + 1\}$ from $q \oplus e_j$ to $q$
  (changing the answer whenever $T_j(q) \neq T_j(q \oplus e_j)$, which holds on valid databases by Lemma 4(a)).
- **`zeta` ($2m - 3$ gates), `tau_block` ($8r + 4$ gates), and `zeta_tau = zeta ^ tau` (1 gate):**
  - On the **single-point database** $x(s) = \delta_{s, s^*}$ ($x(s^*) = 1$, $0$ elsewhere), $S^{(1)} = S^{(2)} = 2^{3r}$
    so $U' = W' = 1$ and $U' + W' = 2$.
  - Flipping `zeta` (which feeds both `U'` and `zeta_tau`) negates both $U'$ and $W'$, changing $U' + W'$ from $+2$
    to $-2 \equiv M - 2 \pmod M$ (decoded value $\in \{2^{B - 1} - 2, 2^{B - 1} - 1\} \neq 1$). Since $(s, z)$ is
    uniform over $\{0, 1\}^{2(m - 1)}$, every AND gate $t_j = z_j \wedge s_j$ and XOR gate $Z_k = Z_{k - 1} \oplus t_k$
    hits all 4 input pairs and flips $\zeta$ directly!
  - Flipping `tau` (or `zeta_tau`) negates $W'$ while leaving $U'$ unchanged, changing $U' + W'$ from $+2$ to
    $1 - 1 = 0 \neq 2$ (decoded value $0 \neq 1$).
  - Inside `tau_block`, the 7 top-level inputs $(P_0, P_1, P_2, P_3, a_{4r}, a_{4r+1}, a_{4r+2})$ are uniformly
    distributed over the 64-point even-parity hyperplane $\bigoplus_{i=0}^6 u_i = 0$ (since $a_0 \oplus \dots \oplus a_{m - 1} = 0$
    is the sole constraint on $a \in E_{\mathrm{even}}$); all 12 top-level gates are sensitized to `tau` across all 6
    replacements on this fixed 64-point hyperplane (independent of $r$ and $B$!). For $r \ge 2$, every intra-block gate
    `land(sigma[B_b[:k]], a[base+k])` ($1 \le k \le r - 1$) and its XOR into `tau` sees two independent uniform bits
    on $E_{\mathrm{even}}$ (hitting all 4 pairs) and flips `tau` directly via the XOR chain.
- **`sigma` ($\sum_{d=2}^r \binom{m}{d} - (m + 2r - 4)$ XOR gates, reusing all $m + 2r - 4$ overlapping `Query` wires):** For any $E \in \mathcal{E}$ with $|E| \ge 2$ not already supplied by `Query`, let
  $\mathcal{D}(E) = \{E' \in \mathcal{E} : E \text{ is a prefix of } E'\}$ and $k = \max(E)$. Because $m \ge 11$,
  $(\sigma_{E[:-1]}, a_k)$ attains all 4 pairs in $\{0, 1\}^2$ on $E_{\mathrm{even}}$. Suppose a gate fault flips $\sigma_E$
  at some $(s^*, z)$:
  - *If the fault also flips `tau`* (which we can force for $E = \{0, 1\}$ on all 4 values of $(a_0, a_1)$ by setting
    $a_2 = 1$ for $r \ge 3$ or $P_1 = 0$ for $r = 2$, since those bits are independent of $(a_0, a_1)$ on $E_{\mathrm{even}}$!):
    on the single-point database $x(s) = \delta_{s, s^*}$, let $\Sigma = \sum_{E' \in \mathcal{D}(E)} f_{|E'|}$.
    Then $\widetilde{S}^{(1)} = 2^{3r} - 2\Sigma$ and $\widetilde{S}^{(2)} = -2^{3r} + 2\Sigma$, so the $\Sigma$ terms
    **cancel identically**, leaving $\widetilde{S}^{(1)} + \widetilde{S}^{(2)} = 0 \not\equiv 2^{3r+1} \pmod M$!
  - *If the fault does not flip `tau`* (then $k = \max(E) \ge 2$): on single-point databases $x(s) = \delta_{s, s_1}$
    with $b = a(s^*) \oplus a(s_1) \in E_{\mathrm{even}}$ and $|b| \equiv 0 \pmod 4$, we have
    $\widetilde{S}(b) - S(b) \equiv -4 (-1)^{\langle b, E \rangle} h(b_{k+1}, \dots, b_{m-1}) \pmod M$, where
    $h(y) = \sum_{T \subseteq \{k+1, \dots, m-1\},\, |T| \le r - |E|} f_{|E|+|T|} (-1)^{\langle y, T \rangle}$.
    Because $k \ge 2$, the $k + 1 \ge 3$ prefix coordinates $\{0, \dots, k\}$ achieve weights $\{0, 1, 2, 3\}$ covering
    all 4 residues mod $4$, so **every** $y \in \{0, 1\}^{m - 1 - k}$ extends to some $b \in E_{\mathrm{even}}$ with
    $|b| \equiv 0 \pmod 4$. If $\widetilde{S}(b) \equiv S(b) \pmod M$ held for all such $b$, then $h(y) \equiv 0 \pmod M$
    for every $y \in \{0, 1\}^{m - 1 - k}$, whence Fourier inversion gives
    $2^{m - 1 - k} f_{|E|} = \sum_y h(y) \equiv 0 \pmod M \implies f_{|E|} \equiv 0 \pmod M$, contradicting $0 < |f_{|E|}| < M$!
- **Word sign-flips (`A_{j, E}[p] XOR sigma_E`), Root sign-flips (`S^{(1)}[p] XOR zeta`, `S^{(2)}[p] XOR zeta_tau`), and MUX tree ($3(B - 2)$ gates):**
  - Word sign-flip at $(j, E, p)$: Lemma 4(a) varies $A_{j, E}[p] \in \{0, 1\}$ independently of $\sigma_E \in \{0, 1\}$
    (as $s^*$ varies) and $x(s^*) \in \{0, 2^{B - 1} - 1\}$; flipping the gate shifts $U'$ or $W'$ by
    $\pm 2^{(p - 3r) \bmod B} f_{|E|} \not\equiv 0 \pmod M$, observable by Lemma 5A!
  - Root sign-flip at $(j, p)$: Lemma 4(b) varies $S^{(j)}[p] \in \{0, 1\}$ independently of $\zeta, \zeta \oplus \tau \in \{0, 1\}$
    and $x(s^*) \in \{0, 2^{B - 1} - 1\}$; flipping shifts $U'$ or $W'$ by $\pm 2^{(p - 3r) \bmod B} \not\equiv 0 \pmod M$, observable by Lemma 5A!
  - $(B - 1)$-to-$1$ MUX tree (`diff = x_0 ^ x_1`, `sel = cb_lvl & diff`, `out = x_0 ^ sel`): `final_add_2x` outputs
    the exact unconstrained $(B - 1)$-bit record $x(s^*) \in \{0, 1\}^{B - 1}$ independently of the uniform selector
    bits `cb`, so routing any node to the root and varying $(x_0, x_1, cb_{\mathrm{lvl}}) \in \{0, 1\}^3$ sensitizes
    all 3 gates across all 6 replacements!

#### 5E. Pairwise Wire Distinctness Across All Non-Descendant Wires (Complete Analytic Proof at $B = w = 32{,}768$)

We prove rigorously that for every $(m, r) \in \mathcal{F}$ at production block width $B = w = 32{,}768$ (in fact for
every $B \ge 64$, with the small cases additionally verified exhaustively by `full=True ODC = 0`), no gate wire $g$ in
any of the six circuits evaluates identically to $\{0, 1\}$ or to any other non-descendant wire $w$ or $\neg w$ across
all valid executions.

1. **`Query` & `Answer_j`:** Proved in 5D (pairwise distinct non-empty $\mathbb{F}_2$-linear supports on uniform $(s, z)$
   and uniform $q_j$).

2. **`Preprocess_1` & `Preprocess_2` (all butterflies across all stages $t = 0, \dots, m - 2$):**
   - *Within a single butterfly (`butterfly_11` or `butterfly_22`):* Every gate has a unique essential input-variable set,
     algebraic degree over $\mathbb{F}_2$, or satisfying-set cardinality over $[0, 2^{B - 1} - 1]^2$ (stage 0) or
     $\{1, \dots, M - 1\}^2$ (stages $t \ge 1$).
   - *Across different stages $t' < t$:* Every stage-$t$ butterfly `(base, off)` takes $u$ from the left $2^t$-record
     sub-block $X_L$ and $v$ from the completely disjoint right $2^t$-record sub-block $X_R$. Every earlier stage-$t'$
     wire $w$ lies entirely inside $X_L$, entirely inside $X_R$, or outside $X_L \cup X_R$. Since every $2^t$-record
     sub-block ($t \ge 1$) attains every residue in $\{1, \dots, M - 1\}$ on frequency `off` (setting records outside
     one pair to $0$ reduces to stage $0$, whose sums cover $[0, M - 1]$ and differences cover $\mathbb{Z}_M$), fixing
     $X_L$ to produce $u \in \{2,\; M - 2\}$ (two choices, holding every wire $w$ inside $X_L$ **100% bit-for-bit
     constant**) while varying $X_R$ so $v$ ranges over $\{1, \dots, M - 1\} \setminus \{u, M - u\}$ varies **every
     single one** of the $13B - 8$ gates of `butterfly_22(u, v)` between `0` and `1`: specifically, `p_j, s0_j, sm_j,
     d0_j, df_j` flip with `v_j`, `gs_j` ($j \neq 1$) equals `v_j` at $u = M - 2$ and `gs_1 = v_1` at $u = 2$ (and
     symmetrically `gd_j` with `~v_j`), all carries `cs_{j+1}, ts_j` are `0` at $(u, v) = (2, 1)$ and `1` at
     $(u, v) = (M - 2, 3)$ (since $(M - 2) + 3 = 2^B$ carries through every bit $1 \dots B - 1$!), and all `ks_j` are
     `0` at $(M - 2, 1)$ and `1` at $(M - 2, 2^{B - 1} + 2)$ (and symmetrically at $\neg v$ for the difference half!).
     By $u \leftrightarrow v$ symmetry, fixing $X_R$ at $v \in \{2, M - 2\}$ and varying $X_L$ separates every gate of
     `(base, off)` from every wire $w$ inside $X_R$.
   - *Same stage $t$, different `base` blocks:* Distinct `base` blocks operate on completely disjoint $2^{t + 1}$-record
     database slices; holding one slice fixed while varying the other separates all their wires.
   - *Same stage $t$, same `base` block, different frequencies $\mathrm{off}_1 \neq \mathrm{off}_2$:*
     - **Stages $t \ge 2$ ($|X_L| = |X_R| = 2^t \ge 4$):** Pick any bit index $b \in \{0, \dots, t - 1\}$ with
       $(\mathrm{off}_1)_b \neq (\mathrm{off}_2)_b$ (WLOG $(\mathrm{off}_1)_b = 0, (\mathrm{off}_2)_b = 1$) and another
       index $c \neq b$. Within $X_L$ (and independently within $X_R$), zero all records outside the two disjoint pairs
       $\{0, e_b\}$ and $\{e_c, e_c \oplus e_b\}$. On each pair $\{s_0, s_0 \oplus e_b\}$, couple the two entries so
       their signed difference in `Preprocess_j` is **bit-for-bit constant**: if $q_j(s_0) = q_j(s_0 \oplus e_b)$ set
       $x(s_0) = x(s_0 \oplus e_b) = a$ (giving exact constant difference `1^B` across all $a \in [0, 2^{B-1}-1]$!),
       and if $q_j(s_0) \neq q_j(s_0 \oplus e_b)$ set $x(s_0) = a,\; x(s_0 \oplus e_b) = (2^{B - 1} - 1) - a$ (giving
       exact constant sum $2^{B - 1} - 1$ across all $a$!). Because every intermediate stage up to $t$ receives
       bit-for-bit identical inputs on frequency $\mathrm{off}_2$, both inputs $(u_{\mathrm{off}_2}, v_{\mathrm{off}_2})$
       and hence **every wire** of butterfly `(base, off_2)` remain **100% bit-for-bit constant**, while the two free
       pairs' signed sums in $X_L$ and $X_R$ independently sweep $(u_{\mathrm{off}_1}, v_{\mathrm{off}_1})$ over all of
       $\{1, \dots, M - 1\}^2$, varying every gate of `(base, off_1)`.
     - **Stage $t = 1$ (the two butterflies `off = 0` and `off = 1` on $X_L = (x_0, x_1),\; X_R = (x_2, x_3)$):**
       - **Server 1 (same-sign pairs: `off = 0` receives $(x_0 + x_1,\; x_2 + x_3)$ and `off = 1` receives
         $(x_0 - x_1 \bmod M,\; x_2 - x_3 \bmod M)$):**
         - *All $13B - 11$ gates of `off = 0` other than $(p_0, g_0, gd_0)$:* Setting $x_0 = a + 1, x_1 = a$ fixes
           $u_1 = 1$ (unique bit-vector `00...01`), and setting either $x_2 = b + 1, x_3 = b$ (fixing $v_1 = 1$) or
           $x_2 = b + 2, x_3 = b$ (fixing $v_1 = 2$) holds **every wire of `off = 1` 100% bit-for-bit constant** while
           $(u_0, v_0)$ ranges over all odd-odd pairs $(2a + 1, 2b + 1)$ or odd-even pairs $(2a + 1, 2b + 2)$ in
           $\{1, \dots, 2^B - 3\}^2$ (note $(2a + 1, 2b + 2)$ has $p_0 = 1$, sweeping $k_1, \dots, k_{B - 1}$ and $hd_1$
           between `0` and `1` as well!). Together these two fixed-$(u_1, v_1)$ slices vary all $13B - 11$ gates of `off = 0`.
         - *The 3 pass-1 bit-0 gates $(p_0, g_0, gd_0)$ of `off = 0` vs every wire $w$ of `off = 1`:* Fixing the low-bit
           parities $(x_0, x_1, x_2, x_3) \bmod 2$ to either `(0, 0, 0, 0)` or `(1, 0, 0, 0)` holds
           $(u_{0, 0}, v_{0, 0}) = (x_{0, 0} \oplus x_{1, 0},\; x_{2, 0} \oplus x_{3, 0})$ — and hence all three gates
           $(p_0, g_0, gd_0)$ of `off = 0` — **100% constant**. Meanwhile, because wrap-around modulo odd $M = 2^B - 1$
           flips bit $0$ whenever $x_0 < x_1$, the differences $u_1 = (x_0 - x_1) \bmod M$ on `(0, 0)` cover all even
           integers in $[2, 2^{B-1}-2]$ and all odd integers in $[2^{B-1}+1, M - 2]$, while on `(1, 0)` they cover all
           odd integers in $[1, 2^{B-1}-1]$ and all even integers in $[2^{B-1}+2, M - 1]$; together with $v_1$ on `(0, 0)`
           these vary **every single one** of the $13B - 8$ gates of `off = 1`!
       - **Server 2 (mixed sum/difference pairs — exact all-8-sign proof):**
         For any stage-1 base block $(s_0, s_0 \oplus e_0, s_0 \oplus e_1, s_0 \oplus e_0 \oplus e_1)$ with upper weight
         $w_0 = |s_0|$, the even-weight quadratic phase $q_2(s) = \lceil |s| / 2 \rceil \bmod 2$ takes the pattern
         $(p, \bar{p}, \bar{p}, \bar{p})$ if $w_0$ is even and $(p, p, p, \bar{p})$ if $w_0$ is odd. Thus **exactly one**
         of the two stage-0 pairs $(X_L, X_R)$ has identical signs (delivering a signed sum to `off = 0` and a signed
         difference to `off = 1`) and the **other** pair has opposite signs (delivering a signed difference to `off = 0`
         and a signed sum to `off = 1`). Letting $H = 2^{B - 1} - 1$:
         - *To hold `off = 1` **100% bit-for-bit constant** while varying **all $13B - 8$ gates** of `off = 0`:*
           Use the two slices indexed by $d \in \{1, 2\}$: on the same-sign pair set $(x_a, x_b) = (a + d,\; a)$
           ($0 \le a \le H - d$), fixing its `off = 1` difference to $\pm d \in \{1, \dots, M - 1\}$ while its `off = 0`
           sum sweeps all $\pm(2a + d)$ (odd for $d = 1$, even for $d = 2$!); simultaneously on the opposite-sign pair set
           $(x_c, x_d) = (b,\; H - b)$ ($0 \le b \le H$), fixing its `off = 1` sum to $\pm H \in \{1, \dots, M - 1\}$
           while its `off = 0` difference sweeps $\pm(2b - H) \bmod M$ across **both** odd values ($2b \ge H$) and even
           values ($2b < H$, wrapping modulo odd $M = 2^B - 1$!). Across $d \in \{1, 2\}$, every wire of `off = 1` stays
           bit-for-bit constant on each slice, while **every single one of the $13B - 8$ gates of `off = 0`** (including
           `p_0, gs_0, gd_0, ts_1, td_1, ks_{B - 1}, kd_{B - 1}`) takes both `0` and `1` on at least one slice!
         - *To hold `off = 0` **100% bit-for-bit constant** while varying **all $13B - 8$ gates** of `off = 1`:*
           Apply the exact symmetric coupling with $d \in \{1, 2\}$: set $(x_a, x_b) = (b,\; H - b)$ on the same-sign
           pair (fixing its `off = 0` sum to $\pm H$) and $(x_c, x_d) = (a + d,\; a)$ on the opposite-sign pair (fixing
           its `off = 0` difference to $\pm d$). Again, all $13B - 8$ gates of `off = 1` take both `0` and `1` across the
           two constant-`off = 0` slices (verified exhaustively across all 8 mixed sign configurations at $B = 4, 5, 6, 8$
           in `costs.py`).

3. **`Reconstruct` — Exact Bent Value Formula and Within-Forest Separation (Zero-Encoding Safe):**
   - **Exact Bent Value of $Q(y)$:** For every $m = 4r + 3$ and $y \in \{0, 1\}^{m - 1}$ (writing $Y = (0, y)$):
     using $\frac{1}{2}(1 + (-1)^k)(-1)^{\binom{k}{2}} = \frac{1}{2}(i^k + (-i)^k)$ and $(1 - i) = -i(1 + i)$,
     $$Q(y) = \sum_{s \in \{0, 1\}^{m - 1}} (-1)^{q(s) + \langle y, s \rangle} = \mathrm{Re}\!\left((1 - i)^{|y|} (1 + i)^{m - |y|}\right) = (-1)^{r + 1 + \binom{|y| + 1}{2}} \cdot 2^{2r + 1} \not\equiv 0 \pmod M.$$
     Hence for $c_0 = 2^{B - 2}$, **$c_0 Q(y) \equiv \pm 2^{2r - 1} \in \{1, \dots, M - 1\}$** is **never $0 \bmod M$**
     (unique $B$-bit encoding, never `0^B` or `1^B`!) for every $y \in \{0, 1\}^{m - 1}$.
   - **Bit-for-bit constancy on disjoint/child subtrees within Server $j$'s forest (fixing $s^* = 0, z = 0$):**
     - On **Server 1**, add the single-point offset $+\delta_{s, 0}$ to the 16-coset (or 8-coset) construction of
       Lemma 4(a): $x(s) = \delta_{s, 0} + \tilde{x}(s)$ with $\tilde{x}(s) \in [0, 2^{B - 1} - 2]$ (3 free entries per
       coset group still span $3(2^{B - 1} - 2) + 1 = 3 \cdot 2^{B - 1} - 5 \ge M$ for all $B \ge 3$!). Then **every**
       leaf $T_1(y)$ for $y \in \mathcal{Y} \setminus \{y_L, y_R\}$ equals **$1 \in \{1, \dots, M - 1\}$** (unique
       $B$-bit encoding `00...01`, never `0^B` or `1^B`!).
     - On **Server 2**, taking $c_0 = 2^{B - 2}$ in Lemma 4(a) makes **every** leaf $T_2(y)$ for
       $y \in \mathcal{Y} \setminus \{y_L, y_R\}$ equal **$c_0 Q(y) \equiv \pm 2^{2r - 1} \in \{1, \dots, M - 1\}$**
       (unique $B$-bit encoding, never `0^B` or `1^B`!).
     - Consequently, for any gate $g$ inside `add_1c(L, R)` on Server $j$:
       - if $w$ lies in a disjoint subtree (not containing $y_L$ or $y_R$), every leaf input to $w$'s subtree is
         **bit-for-bit constant**, so by determinism of Boolean circuits $w$ itself is **100% bit-for-bit constant**
         (regardless of any internal zero representation!) while $(L, R)$ varies over $\{1, \dots, M - 1\}^2$;
       - if $w$ lies in $L$'s (resp. $R$'s) child subtree **and the partner operand varies independently** (which holds
         for **every** group-tree adder and **every** 1st NAF-fold stage $t = 1$, where $L$'s and $R$'s subtrees have
         disjoint leaves, and ALSO for every later NAF stage $t \ge 2$ when $w$ lies inside $G_g$'s own group summation
         tree $Y_g$, since $y_L \in G_0$ is outside $G_g$!), choose the two slices fixing the child output at
         $L_A = 2^{B - 2} + 2$ and $L_B = M - L_A$ (resp. $R_A = 2^{B - 2} + 2, R_B = M - R_A$). Because
         $L_A, L_B \in [2^{B - 2}, M - 2^{B - 2}]$ lie strictly outside the bounded constant-leaf offset range
         $|B_0|, |Y_0| < 2^{45} \ll 2^{B - 2}$ (at $B = w = 32{,}768$; and $\{2, M - 2\}$ or $\{L_A, L_B\}$ works for
         every $B \ge 64$), the controlled leaf $T_j(y_L)$ (resp. $T_j(y_R)$) is unconditionally nonzero mod $M$
         (unique $B$-bit encoding!), holding **every** leaf and hence every wire $w$ of the child subtree **100%
         bit-for-bit constant** on each slice. Meanwhile, because $L_A \vee L_B = 1^B$, varying the partner operand
         across the 8 explicit nonzero residues $\{1, 3, (M - L + 1)\bmod M, (2^{B - 1} + M - L)\bmod M, M - 1, M - 3,
         M / 3, 2 M / 3\} \subset \{1, \dots, M - 1\}$ makes **all $7B - 4$ gates** of `add_1c(L, R)` take both `0`
         and `1` (verified directly at $B = 64$ AND production $B = w = 32{,}768$ in `costs.py`!).
       - **Later NAF-Fold Stage ($t \ge 2$) vs Any Earlier Coefficient-Group Wire $w$ (Shared-Input $Y_g$ Case):**
         At any later NAF-fold stage $t \ge 2$ of a multi-term group $G_g$ ($g \ge 1$, e.g. `-3` in `(15, 3)`, `-7, +29, -91`
         in `(31, 7)`, and `+37, +367` in `(35, 8)`), the adder computes `add_1c(L, R)` with **shared input $Y_g$**:
         $$L = (\mathrm{Base} + \alpha \cdot Y_g) \bmod M, \qquad R = (s_t 2^{\mathrm{sh}_t} Y_g) \bmod M,$$
         where $\mathrm{Base}$ is the accumulated sum of all earlier coefficient groups $G_0, \dots, G_{g - 1}$ (and
         their NAF folds), $\alpha = \sum_{q = 1}^{t - 1} s_q 2^{\mathrm{sh}_q} \neq 0$ is the earlier partial NAF sum
         of $G_g$, $s_t \in \{+1, -1\}$, and $\mathrm{sh}_t \ge 2$. Every non-descendant wire $w$ in Server $j$'s
         pre-root forest falls into one of four exhaustive cases:
         (a) $w$ lies in a later group $G_{g''}$ ($g'' > g$): disjoint leaves (hold $G_{g''}$ constant while varying $G_0, G_g$);
         (b) $w$ lies in $G_g$'s own group summation tree ($Y_g$'s subtree): separated by the $\{R_A, R_B\}$ child-subtree
         sweep above while varying $y_L \in G_0$;
         (c) $w$ lies in an earlier NAF stage $t' < t$ of the **same** group $G_g$: separated by Cross-Stage NAF Separation below;
         (d) **$w$ lies in any earlier coefficient group $G_{g'}$ ($g' < g$, either inside $G_{g'}$'s summation tree or
         inside any NAF fold of $G_{g'}$ — i.e., any wire inside $\mathrm{Base}$):** Using Lemma 4(a) with $y_L \in G_0$
         and $y_R \in G_g$ (all other leaves fixed nonzero at $1$ or $\pm 2^{2r - 1}$), hold **all** leaves of
         $G_0, \dots, G_{g - 1}$ — and hence every wire $w$ inside $\mathrm{Base}$ — **100% bit-for-bit constant** across
         the **three explicit fixed-$\mathrm{Base}$ slices**:
         $$\mathrm{Base}_1 = \big(2^{B - 1} + s_t \alpha + 2^{\mathrm{sh}_t}\big) \bmod M, \qquad \mathrm{Base}_2 = 2^{B - 2} + 1, \qquad \mathrm{Base}_3 = \frac{M}{3} = \mathrm{0x5555\dots 5555}$$
         (since $B$ is even, $3 \mid M = 2^B - 1$ exactly, and all three $\mathrm{Base}_k \in [2^{B - 2},\; M - 2^{B - 2}]$
         lie strictly outside the bounded constant-leaf offset range $|B_0| < 2^{45} \ll 2^{B - 2}$, so $T_j(y_L) \not\equiv 0 \pmod M$
         unconditionally!). On each fixed-$\mathrm{Base}_k$ slice, vary $Y_g$ (via $y_R \in G_g$, keeping $Y_g, L, R, L + R \not\equiv 0 \pmod M$)
         across the **18 explicit $O(1)$ values**
         $$\mathcal{Y}_{18} = \big\{\pm 1, \pm 2, \pm 3, \pm 5,\; \tfrac{M}{3}, \tfrac{2M}{3},\; \tfrac{M}{5}, \tfrac{2M}{5}, \tfrac{3M}{5}, \tfrac{4M}{5},\; 2^{B - 1} \pm 1,\; \pm(2^{B - 2} + 1)\big\} \bmod M$$
         (noting $5 \mid M = 2^B - 1$ since $4 \mid B$, and on $\mathrm{Base}_1$ at $Y_g = -s_t \bmod M$ we have
         $L = 2^{B - 1} + 2^{\mathrm{sh}_t}$ and $R = M - 2^{\mathrm{sh}_t}$, giving exact wrap sum
         $L + R = 2^B + 2^{B - 1} - 1 \implies k_1 = \dots = k_{B - 1} = 1$ simultaneously, while $Y_g = +s_t$ gives
         $L + R < 2^B \implies k_1 = \dots = k_{B - 1} = 0$!). Across these 3 slices and 18 $O(1)$ values of $Y_g$,
         **every single one of the $7B - 4$ gates** of `add_1c(L, R)` takes **both `0` and `1`** while $w$ stays 100%
         bit-for-bit constant — verified directly at **$B = 64$ AND production width $B = w = 32{,}768$** for **all**
         later NAF stages across every $(m, r) \in \mathcal{F}$ (including `(15, 3)`, `(31, 7)`, and `(35, 8)`) inside `costs.py`!
       - **Cross-Stage NAF Separation (same multi-term group $G_g$, stage $t' < t$):**
         Let stage $t'$ compute `add_1c(u', v')` with $v' = s_1 2^{\mathrm{sh}_1} Y_g \pmod M$ and let later stage
         $t > t'$ of the same group $G_g$ compute `add_1c(u, v)` with $u = (u' + \Delta Y_g) \bmod M$ and
         $v = s_2 2^{\mathrm{sh}_2} Y_g \pmod M$, where $s_1, s_2 \in \{+1, -1\}$, $d := \mathrm{sh}_2 - \mathrm{sh}_1
         \in [2, 12]$ (NAF non-adjacency), $\sigma := s_1 s_2 \in \{+1, -1\}$, and $\Delta = \sum_{q = t'}^{t - 1} s_q
         2^{\mathrm{sh}_q} = 2^{\mathrm{sh}_1} \Delta_0$ with $\Delta_0$ **odd** and $s_D := s_1 \Delta_0$ satisfying
         $|s_D| \le (2^d - 1) / 3$ (or $s_D = +1$ for $t = t' + 1$, consecutive stages). By Lemma 4(a), $(u', Y_g)$
         ranges over all valid pairs in $\{1, \dots, M - 1\}^2$ with $u, u' + v', u + v \not\equiv 0 \pmod M$, while
         all other groups' leaves stay bit-for-bit constant. We prove $h_1(u, v) \notin \{h_2(u', v'), \neg h_2(u', v')\}$
         for **every** gate $h_1$ of stage $t$ and **every** gate $h_2$ of stage $t'$ at all $B \ge 64$:
         1. *Restricted-domain guaranteed non-constancy & constancy sets $(\mathcal{I}^\pm, \mathcal{Z}^\pm)$ on $v' \in \{+2^r,\; M - 2^r\}$ ($0 \le r < B$):*
            For any fixed $Y_g$, let $U(Y_g) = \{u' \in \{1, \dots, M - 1\} : u' + v',\; u,\; u + v \not\equiv 0 \pmod M\}$
            (excluding at most **3** residues from $\{1, \dots, M - 1\}$). Because $u' \mapsto u = (u' + \Delta Y_g) \bmod M$
            is a bijection on $U(Y_g)$, define for any gate $h$ of `add_1c(a, b)` on $a \in \{1, \dots, M - 1\} \setminus \{M - b\}$:
            - **Guaranteed non-constancy sets** $\mathcal{I}^+(h)$ (on $b = +2^r$) and $\mathcal{I}^-(h)$ (on $b = M - 2^r$):
              indices $r$ where $h$ has **$\ge 4$ ones AND $\ge 4$ zeros** on $\{1, \dots, M - 1\} \setminus \{M - b\}$ —
              hence $h$ is **unconditionally non-constant on $U(Y_g)$** regardless of which $\le 3$ residues are excluded!
            - **Guaranteed constancy sets** $\mathcal{Z}^+(h)$ and $\mathcal{Z}^-(h)$: indices $r$ where $h$ is identically
              constant on $\{1, \dots, M - 1\} \setminus \{M - b\}$ — hence **unconditionally constant on $U(Y_g)$**!
            Exact closed-form $(\mathcal{I}^+_{\mathrm{raw}}, \mathcal{Z}^+_{\mathrm{raw}}, \mathcal{I}^-_{\mathrm{raw}}, \mathcal{Z}^-_{\mathrm{raw}})$
            for all $B \ge 12$ (machine-verified exhaustively against exact counts at $B = 8$ in `costs.py`):
            - `p_i`, `s_i`, `out_i`: $([B], \emptyset, [B], \emptyset)$;
            - `g_i`: $(\{i\}, [B] \setminus \{i\}, [B] \setminus \{i\}, \{i\})$;
            - `t_i` ($1 \le i \le B - 1$): $([\max(0, i + 4 - B), i),\; [i, B) \cup (\{0\}\text{ if }i=B-1),\; [B]\setminus\mathcal{Z}^-,\; \{0\}\text{ if }i=1\text{ else }\emptyset)$;
            - `c_{i+1}` ($1 \le i \le B - 1$): $\mathcal{I}^+ = [\max(0, i + 4 - B), i + 1)$, $\mathcal{Z}^+ = [i + 1, B) \cup (\{0\}\text{ if }i=B-1)$;
              $\mathcal{I}^- = [B]$ ($i \le B - 4$), $[0, B - 2)$ ($i = B - 3$), $[1, B - 1)$ ($i = B - 2$), $[3, B)$ ($i = B - 1$);
              $\mathcal{Z}^- = \emptyset$ ($i \le B - 3$), $\{B - 1\}$ ($i = B - 2$), $\{0\}$ ($i = B - 1$);
            - `k_i` ($1 \le i \le B - 1$): $\mathcal{I}^+ = [i + 3, B)$, $\mathcal{Z}^+ = [0, i + 1)$,
              $\mathcal{I}^- = \{r : \lfloor (2^B - 2 - 2^r) / 2^i \rfloor \ge 4\}$, $\mathcal{Z}^- = \{B - 1\}\text{ if }i = B - 1\text{ else }\emptyset$.
            Because $v = \sigma 2^d v' \pmod M$, stage $t$'s sets shift cyclically by $-d \bmod B$ (and swap $+ \leftrightarrow -$
            when $\sigma = -1$). Any pair $(h_1, h_2)$ with $h_1 \in \{h_2, \neg h_2\}$ on $U(Y_g)$ must satisfy all four
            disjointness conditions $\mathcal{I}^\pm(h_1) \cap \mathcal{Z}^\pm(h_2) = \emptyset$ and
            $\mathcal{I}^\pm(h_2) \cap \mathcal{Z}^\pm(h_1) = \emptyset$. Because every $\mathcal{I}^\pm, \mathcal{Z}^\pm$
            is a cyclic interval (or singleton/complement) whose endpoints depend linearly on the gate index and $B$,
            for **every** $B \ge 64$ (including production $B = w = 32{,}768$), $d \in [2, 12]$, and $\sigma \in \{+1, -1\}$,
            interval-intersection leaves outside $\{p, s, \mathrm{out}\}^2$ **exact 7 closed-form families `F0..F6`**
            (machine-verified complete at $B = 64, 128$):
            - **`F0` — $(g_i, g'_{(i - d) \bmod B})$ ($\sigma = +1$):** Fix $v' = +2^j$ ($j = (i - d) \bmod B$, so $v = +2^i$).
              Let $m \in \{(j + 20) \bmod B, (j + 21) \bmod B\} \setminus \{i\}$ and $u^{(0)} \in \{2^m, 2^m \mid 2^{(i-1)\bmod B}\}$
              (picking whichever keeps $(u^{(0)} - D)_j = ((u^{(0)} \mid 2^i) - D)_j$): then $u'^{(0)} = (u^{(0)} - D) \bmod M$
              and $u'^{(1)} = ((u^{(0)} \mid 2^i) - D) \bmod M$ lie in $U(Y_g)$, hold $g'_j = u'_j$ fixed, and flip $g_i = u_i$.
            - **`F1` — Extreme `k`-pairs $(k_a, k'_b)$ ($a, b \in \{B - 3, B - 2, B - 1\}$ for $\sigma = +1$; $a, b \in \{B - 2, B - 1\}$ for $\sigma = -1$):**
              Choose $Y_g$ so that **$v' = M - 2^{10}$** (exact complement of $2^{10}$, valid for **both** signs $s_1 \in \{+1, -1\}$!).
              On $u'^{(0)} = 2^{B - 1} + 2^{10} \in U(Y_g)$, $u'^{(0)} + v' = 2^B + 2^{B - 1} - 1$ gives $k'_b = 1$,
              whereas $D + v - v' = ((s_1 \Delta_0 - s_1) + s_2 2^d) \cdot (-2^{10}) \not\equiv 0 \pmod{2^{B - 3}}$
              (nonzero, magnitude $< 2^{25} \ll 2^{B - 3}$ for all $B \ge 64$) prevents $u + v \equiv -1 \pmod{2^{B - 3}}$,
              giving $k_a = 0$. On $u'^{(1)} = 1 \in U(Y_g)$, $u'^{(1)} + v' = 2^B - 2^{10} < 2^B$ gives $k'_b = 0$ and
              $(u + v)$ is even, giving $k_a = 0$.
            - **`F2` — Top carry/t pairs** ($(c_B, c'_{B-2})$ when $d = 2, \sigma = -1$; and $(t_{B-2..B-1}, c'/t'_{B-4..B-3})$
              or $(c_B, c'_{B-2})$ when $d \in \{2, 3\}, \sigma = +1$): Fix $v' = +2^{20}$. For $\sigma = -1$ ($d = 2, s_D = +1$),
              $u'^{(0)} = 2^{22} + 1$ gives $(c_B, c'_{B-2}) = (1, 0)$ while $u'^{(1)} = 2^{20}$ gives $(0, 0)$. For $\sigma = +1$,
              $u'^{(0)} = 2^{i_2 + \mathbf{1}[t_2 = \mathrm{t}]} - 2^{20}$ gives $(h_1, h_2) = (0, 1)$ while $u'^{(1)} = 2^5$ gives $(0, 0)$.
            - **`F3` — $(g_d, t'_1)$ and $(t_1, g'_{B - d})$ ($\sigma = +1$):** For $(g_d, t'_1)$, fix $v' = +1$ ($v = +2^d$):
              $u = 2^{20}$ vs $2^{20} \mid 2^d$ flips $g_d = u_d$ while bits $0, 1$ of $u' = (u - D) \bmod M$ (hence $t'_1$) stay identical.
              For $(t_1, g'_{B - d})$, fix $v' = +2^{B - d}$ ($v = +1$): $u = 2^{20} \mid 1$ vs $2^{20} \mid 3$ flips $t_1$ while bit $B - d$
              of $u'$ (hence $g'_{B - d}$) stays identical.
            - **`F4` — $(g_{d - 1}, k'_{B - 3..B - 2})$ and $(k_{B - 3..B - 2}, g'_{B - d - 1})$ ($\sigma = +1$):**
              For $(g_{d-1}, k'_b)$, fix $v' = +2^{B - 1}$ ($v = +2^{d - 1}$): $u = 2^{20}$ vs $2^{20} \mid 2^{d - 1}$ keeps $k'_b = 0$
              and flips $g_{d - 1}$. For $(k_a, g'_{B - d - 1})$, fix $v' = +2^{B - d - 1}$ ($v = +2^{B - 1}$):
              $u' = 2^{20}$ vs $2^{20} \mid 2^{B - d - 1}$ keeps $k_a = 0$ and flips $g'_{B - d - 1}$.
            - **`F5` — $(c_d / t_d, k'_{B - d - 3..B - d - 1})$ ($\sigma = +1$):** Fix $v' = +2^{B - d}$ ($v = +1$):
              $u = 2^{20} \mid 1$ vs $2^{20} \mid (2^{d + 1} - 1)$ keeps $k'_{i_2} = 0$ and flips $c_d, t_d$ from `0` to `1`.
            - **`F6` — $(k_{1..d + 1}, c'_{B - d} / t'_{B - d})$ ($\sigma = +1$):** Fix $v' = +2^{B - d - 1}$ ($v = +2^{B - 1}$, bit $0 = 0$)
              and let $b_0 = D \bmod 2$: $u'^{(0)} = 2^{20} \mid b_0$ vs $u'^{(1)} = 2^{B - d - 1} \mid 2^{B - d} \mid b_0$
              both force $(u + v)$ even (hence $k_{i_1} = 0$ unconditionally!) while flipping $c'_{B - d}, t'_{B - d}$ from `0` to `1`.
            Every single closed-form 2-point witness across `F0..F6` is verified in `costs.py` `small_case_test()` at $B = 64$
            **AND directly at production width $B = w = 32{,}768$** across all multi-term NAF pairs of $\mathcal{F}$!
         2. *Remaining block $\{p_i, s_i, \mathrm{out}_i\} \times \{p'_j, s'_j, \mathrm{out}'_j\}$:*
            - **Case $i \neq j$:** Fix $v' = +2^j$, so **all three** $h_2 \in \{p'_j, s'_j, \mathrm{out}'_j\}$ equal
              $\neg u'_j$ identically. Let $m \in \{(j + 20) \bmod B,\; (j + 21) \bmod B\} \setminus \{i\}$ and set
              $u^{(0)} \in \{2^m,\; 2^m \mid 2^{(i - 1) \bmod B}\}$ (choosing whichever gives no carry from $i$ to $j$
              in $u'^{(0)} + 2^i$, guaranteed since $D = s_1 \Delta_0 2^j \bmod M$ has active width $\le d + 1 \le 13$!)
              and $u^{(1)} = u^{(0)} \oplus 2^i$. Since $(u^{(0)})_i = 0$ and $u^{(1)} = u^{(0)} + 2^i$ has zero carry
              out of bit $i$, **all three** $h_1 \in \{p_i, s_i, \mathrm{out}_i\}$ flip between $u^{(0)}$ and $u^{(1)}$
              while $(u'^{(0)})_j = (u'^{(1)})_j$ holds $h_2 = \neg u'_j$ constant!
            - **Case $i = j$:** Let $m = (j + 20) \bmod B$ and let $q = 1$ if $s_D = 1$, $q = -s_D$ if $s_D < 0$, and
              $q = 2^d - s_D$ if $s_D \ge 3$ (so $1 \le q < 2^d$ and $(q + 1) < 2^d$ whenever $s_D \neq 1$, by NAF
              non-adjacency $|s_D| \le (2^d - 1)/3$). Consider the **4 explicit valid points**:
              $P_1 = (v' = 2^j,\; u' = 2^m)$, $P_2 = (v' = 2^j,\; u' = 2^m \mid 2^{(j - 1) \bmod B})$,
              $P_3 = (v' = 2^{(j - d) \bmod B},\; u' = 2^m)$, and
              $P_4 = (v' = 2^{(j - d) \bmod B},\; u' = (2^m + q \cdot 2^{(j - d) \bmod B}) \bmod M)$.
              - When $s_D \neq 1$, on $(P_3, P_4)$ (where $v = \sigma 2^j$), $u' + v'$ has zero carry into bit $j$ so
                all three $h_2$ stay `0`, whereas $u = u' + s_D 2^{(j - d) \bmod B} \bmod M$ flips bit $u_j$ between
                $P_3$ and $P_4$ (with $P_1, P_2$ resolving any $c_j$-cancellation on $s_j$ when $\sigma = -1$ and
                $1 \le j < d$).
              - When $s_D = +1$ (consecutive stages), between $P_1$ and $P_3$ the bit $h_2$ flips (`1 -> 0`), $u_j$
                flips (`1 -> 0`), and $v_j$ flips (from $(1 - \sigma)/2$ to $(1 + \sigma)/2$), flipping $h_1 \oplus h_2$
                (and when $\sigma = -1$, $P_1$ vs $P_2$ flips $c_j$ and hence $s_j$ while holding $h_2 = \neg u'_j = 1$
                constant!).
              Thus $h_1 \oplus h_2$ takes **both `0` and `1`** on $\{P_1, P_2, P_3, P_4\}$ for every $(h_1, h_2)$
              (machine-verified across all actual NAF pairs of $\mathcal{F}$ inside `costs.py`).

4. **`Reconstruct` — Server-1 Forest vs Server-2 Forest Separation (Disjoint-Pair Decoupling Lemma):**
   Fix $s^* = 0, z = 0$ (so $\sigma_E(0) = 0$ for every $E \in \mathcal{E}$ and $\mathcal{Y}_1 = \mathcal{Y}_2 = \mathcal{Y}$).
   Let $g$ be any gate in Server 1's pre-root forest (a word sign-flip on $y_L \in \mathcal{Y}$, or any gate inside
   `add_1c(L_1, R_1)` with leaves $y_L, y_R \in \mathcal{Y}$ as in Lemma 4(b)), and let $w$ be **any** wire in Server 2's
   pre-root forest. Let $u_L, u_R \in \{0, 1\}^{4r + 2}$ be the low-weight representatives of $y_L, y_R$ ($|u_L| \le r, |u_R| \le r$).
   Because $|\mathrm{supp}(u_L) \cup \mathrm{supp}(u_R)| \le 2r$, choose a $2r$-element coordinate set
   $F \supseteq \mathrm{supp}(u_L) \cup \mathrm{supp}(u_R)$ and partition the remaining $2r + 2$ coordinates
   $[4r + 2] \setminus F$ into **$r + 1$ disjoint 2-element pairs** $d_0, d_1, \dots, d_r$. Let
   $D = \mathrm{span}(d_0, \dots, d_r)$ and $H = \{s \in \{0, 1\}^{4r + 2} : \langle s, d_i \rangle = 0\;\forall i = 0..r\}$.
   Consider bounded databases of the form
   $$x(s) = 2^{B - 2} + f(s_F) \cdot \mathbf{1}[s \in H], \qquad f: \{0, 1\}^{2r} \to \big[-(2^{B - 2} - 1),\; 2^{B - 2} - 1\big].$$
   - **Server 2 is 100% bit-for-bit constant:** For every $i \in \{0, \dots, r\}$, $|d_i| = 2 \implies q(d_i) = 1$, so by
     Lemma 1 $q(s \oplus d_i) = q(s) \oplus 1 \oplus \langle s, d_i \rangle = 1 \oplus q(s)$ on $H$, while
     $f((s \oplus d_i)_F) = f(s_F)$. Pairing $s$ with $s \oplus d_i$ gives $T_2[f \cdot \mathbf{1}_H](y) = 0$ whenever
     $\langle y, d_i \rangle = 0$ for any $i$. Thus $T_2[f \cdot \mathbf{1}_H](y) \neq 0$ requires
     $\langle y, d_i \rangle = 1$ for **all** $r + 1$ disjoint pairs $d_0, \dots, d_r$, forcing $y$ to have at least one
     `1` and one `0` in each pair, hence $r + 1 \le |y| \le 3r + 1$ — **completely disjoint from $\mathcal{Y}$**
     (whose elements satisfy $|y| \le r$ or $|y| \ge 3r + 3$)! Therefore, for **every** $f$ and **every** $y \in \mathcal{Y}$,
     $$T_2[x](y) \equiv 2^{B - 2} Q(y) \equiv \pm 2^{2r - 1} \in \{1, \dots, M - 1\},$$
     a **unique fixed $B$-bit vector** independent of $f$. Hence **every wire $w$ in Server 2's entire pre-root forest
     is 100% bit-for-bit constant** across the entire family!
   - **Every gate $g$ in Server 1's pre-root forest takes BOTH `0` and `1`:**
     Every $d_i$ is disjoint from $\mathrm{supp}(u_L) \cup \mathrm{supp}(u_R)$, so $\langle y_L, d_i \rangle = \langle y_R, d_i \rangle = 0$
     for all $i$ (regardless of whether $0 \in E_L, E_R$!), and $(y_L)_F \neq (y_R)_F$ always (if one has $0 \notin E$
     and the other has $0 \in E$, their weights on $F$ are $\le r$ and $\ge r + 1$). Moreover,
     $T_1[f \cdot \mathbf{1}_H](y) = 2^{r + 1} \widehat{f}(y_F)$ for $y \in D^\perp$ and $0$ otherwise.
     - *For any word sign-flip `A_{1, E}[p] XOR sigma_E`:* taking $f(s_F) = \pm (-1)^{\langle (y_L)_F, s_F \rangle}$
       sets $T_1[x](y_L) = \pm 2^{3r + 1} \pmod M$ (or $2^{4r} \pm 2^{3r + 1}$ if $y_L = 0$; cancelling $2^{4r}$ via
       constant shift $-2^{r - 1}$), whose two values $+2^{3r + 1}$ and $M - 2^{3r + 1}$ are bitwise complements and
       hence flip **every** bit $p \in [0, B)$!
     - *For any `add_1c(L_1, R_1)` node:* Keep $f(s_F)$ **unshifted** so $T_1[2^{B - 2} \mathbf{1}](y) = 2^{4r} \delta_{y, 0}
       = 2^r \cdot 2^{3r} \delta_{y, 0}$ acts **exclusively** on the single leaf $y = 0$ (and never injects offsets onto
       weight-$\ge 2$ aliases!). Set $f(s_F)$ constant on the 4 cosets of $((y_L)_F, (y_R)_F)$ with values
       $(a, b, -b, -a)$ when $0 \notin \{y_L, y_R\}$, or on the 2 cosets of $(y_{\mathrm{nz}})_F$ with values $(a, b)$
       when $0 \in \{y_L, y_R\}$ (choosing $y_L = 0$ or $y_R = 0$ whenever $y = 0$ lies in $L_1$'s or $R_1$'s subtree,
       by $L_1 \leftrightarrow R_1$ symmetry taking $y_R = 0$ WLOG when $0$ is present). Then $\widehat{f}(v)$ is nonzero
       **only** at $v = (y_L)_F$ (giving $T_1[f \cdot \mathbf{1}_H](y_L) = 2^{3r}(a - b) = 2^{3r} D$) and $v = (y_R)_F$
       (giving $T_1[f \cdot \mathbf{1}_H](y_R) = 2^{3r}(a + b) = 2^{3r} S$). Any alias $y' \in \mathcal{Y} \cap D^\perp$
       with $y'_F \in \{(y_L)_F, (y_R)_F\}$ must be `11` on $k \ge 1$ pairs outside $F$, increasing its weight by $2k \ge 2$ —
       strictly outside $G_g$ (whose weights differ by at most $1$) and strictly outside $\mathcal{Y}$ for $y_L \in G_0$
       (weight $r$), contributing **only** a bounded integer multiple $\alpha_{\mathrm{alias}} \cdot 2^{3r} S$
       ($|\alpha_{\mathrm{alias}}| < 2^{18}$) to `acc_old` at NAF folds (with zero $2^{4r}$ term because $y' \neq 0$!).
       Tracking the exact $T_1[2^{B - 2}\mathbf{1}](0) = 2^r \cdot 2^{3r}$ contribution on $y = 0$ with **zero omitted terms**:
       - *Group-tree adder:* $\alpha' = 0$ and $(c_L, c_R) \in \{(0, 0), (0, 1)\}$ (with $c_R = 1$ iff $y_R = 0$).
       - *NAF fold of any non-$G_{f_0}$ group:* since groups fold in descending weight order, $G_{f_0}$ (containing $y = 0$)
         is always folded last, so $c_L = c_R = 0$ and $\alpha' = \alpha_{\mathrm{alias}} + \alpha_{\mathrm{prev}}$.
       - *$t$-th NAF fold of $G_{f_0}$ ($Y_{f_0} = 2^{3r}(S + 2^r)$):* $c_R = 1$, $c_L = \alpha_{\mathrm{prev}} = \sum_{q < t} s_q 2^{e_q}$
         (equal to $0$ on the 1st NAF term), and $\alpha' = \alpha_{\mathrm{alias}} + \alpha_{\mathrm{prev}}$.
       Hence in **every** case,
       $$L_1(x) \equiv 2^{3r} (D + \alpha' S + c_L 2^r) \pmod M, \qquad R_1(x) \equiv s_2 2^{3r + e} (S + c_R 2^r) \pmod M.$$
       Given each of the **11 explicit closed-form even target pairs** $(K_{\mathrm{tgt}}, S_{\mathrm{tgt}})$ — namely
       $(2, 4 s_2)$, $(8, 16 s_2)$ [hitting `0` on all $7B - 4$ gates], $(-2, -4 s_2)$, $(-8, -16 s_2)$
       [hitting $g_j = c_{j+1} = 1$ for all $j$], $(2, -4 s_2)$, $(2^{e+4}, -2^{e+5} s_2)$ [hitting $p_j = s_{0, j} = out_j = 1$
       for all $j$], $(2^{B - 1 - 3r} + 2^{e+1}, -2 s_2)$ [hitting $u + v = 2^B + 2^{B - 1} - 1 \implies k_1 = \dots = k_{B - 1} = 1$
       simultaneously!], and $(2^{B - 3r}, -2 s_2)$, $(2^{B - 3r}, -4 s_2)$, $(-2, 4 s_2)$, $(-2, 2 s_2)$ [hitting
       $h_j = 1$ for all $j \in [1, B - 1]$] — solve directly for
       $$S = S_{\mathrm{tgt}} - c_R 2^r, \qquad D = K_{\mathrm{tgt}} - \alpha' S - c_L 2^r, \qquad a = \frac{S + D}{2}, \qquad b = \frac{S - D}{2}.$$
       Because $r \ge 2$ makes $2^r$ even, both $S$ and $D$ are **exact even integers** with
       $|a|, |b| \le 2^{B - 2} - 1$ for all $B \ge 64$ (giving $> 32{,}700$ bits of headroom at $B = w = 32{,}768$!),
       yielding $L_1(x) \equiv 2^{3r} K_{\mathrm{tgt}} \pmod M$ and $R_1(x) \equiv s_2 2^{3r + e} S_{\mathrm{tgt}} \pmod M$
       **identically** (verified directly through **real Walsh transforms** $T_1, T_2$ at $(11, 2, 64)$ for both
       group-tree and NAF-fold AND at $(15, 3, 64)$ for the 2nd NAF fold of $G_{-3}$ with $c_L = 1, c_R = 1, \alpha' = 5$
       inside `costs.py`!). Thus every single gate $g$ of `add_1c(L_1, R_1)` takes **both `0` and `1`** while $w$ stays
       bit-for-bit constant, proving $g \not\equiv w$ and $g \not\equiv \neg w$.

5. **`Reconstruct` — Across Other Functional Blocks (`sigma`, `tau_block`, `zeta`, `final_add_2x`, MUX):**
   `sigma`/`tau_block` depend only on $s$ (constant when $s = 0$ while all other blocks vary); `zeta`/`zeta_tau` depend
   on $z$ (no $x$, constant when $s = 0, z = 0$ while all data-dependent blocks vary); every linear wire in `Query` $\cup$
   `sigma` $\cup$ `tau_block` has a **unique** non-empty $(m - 1)$-bit support on $s$ (all $m + 2r - 4$ `Query` wires
   occurring in `sigma` are reused directly from same-query client state with 0 recomputed gates; the remaining $2r + 2$
   `Query` prefix wires $p_r \dots p_{m - 2 - r}$ start at $s_0$ with weights $r + 1 \dots 3r + 2$, strictly disjoint from
   `sigma` and from `tau_block`'s 3 linear wires $P_2 \oplus P_3, \dots$ which start at $s_{2r - 1}$ — verified by
   `full=True ODC = 0` on the joint `Query + Reconstruct` circuit at $(11, 2, 4)$ in `costs.py`!), every quadratic wire
   of `tau_block` has degree 2 with a unique homogeneous quadratic part on $E_{\mathrm{even}}$, and every gate in `zeta`
   has a distinct support in $(s, z)$.
   For `final_add_2x(U', W')` ($7B - 7$ gates, where $U' = 2^{-3r} S^{(1)} \bmod M$ and $W' = 2^{-3r} S^{(2)} \bmod M$
   are the $2^{3r}$-normalized decoder operands satisfying $U' + W' \equiv 2 x(0) \pmod M$) versus any wire $w$ in
   Server 1's or Server 2's pre-root forest (fixing $s^* = 0, z = 0$):
   - *Against any wire $w$ in Server 1's pre-root forest:* Pick $y_0 \in G_0$ (coefficient $+1$) and $u_0 \in \{0, 1\}^{4r + 2}$
     of weight $|u_0| = 2r + 1$ ($u_0 \notin \mathcal{Y} \implies T_1[(-1)^{\langle u_0, \cdot \rangle}](y) = 0\;\forall y \in \mathcal{Y}$).
     Set $x(s) = 2^{B - 2} + k \delta_{s, 0} + \alpha (-1)^{\langle y_0, s \rangle} + v (-1)^{\langle u_0, s \rangle}$.
     Because $T_1[\delta_0](y) = 1\;\forall y \implies S^{(1)}[\delta_0] = 2^{3r}$, $T_1[2^{B-2}\mathbf{1}](y) = 2^{4r}\delta_{y,0}$,
     and $T_1[(-1)^{\langle y_0, \cdot \rangle}](y) = 2^{4r + 2}\delta_{y, y_0}$, the raw Server-1 root is
     $S^{(1)} = 2^{3r} k + f_0 2^{4r} + 2^{4r + 2} \alpha \pmod M$, so the **$2^{3r}$-normalized decoder operand** is
     $$U' = 2^{-3r} S^{(1)} \equiv k + (f_0 + 4\alpha) \cdot 2^r \pmod M.$$
     Choosing $\alpha = -\lceil f_0 / 4 \rceil - 1$, $q = -(f_0 + 4\alpha) \in \{4, 5, 6, 7\}$, and the **two slices**
     $k_A = q \cdot 2^r - 1$ (giving $U'_A = M - 1 = 2^B - 2$ identically!) and $k_B = q \cdot 2^r - 4$ (giving
     $U'_B = M - 4 = 2^B - 5$ identically!): for all $(m, r) \in \mathcal{F}$ and $B \ge 64$, $|\alpha| \le 100$ and
     $2|\alpha| \le k_A, k_B \le 7 \cdot 2^r < 2^{11} \ll 2^{B - 4}$, so **every** Server-1 leaf takes a nonzero constant
     value in $\{k, k + 2^{4r}, k + 4\alpha 2^{4r}\} \subset \{1, \dots, M - 1\}$, holding every wire $w$ in Server 1's
     entire pre-root forest **100% bit-for-bit constant** on each slice. Meanwhile, as $v$ varies over
     $[-(2^{B - 2} - 1 - |\alpha|),\; 2^{B - 2} - 1 - k - \alpha]$, every database entry $x(s)$ lies in
     $[0, 2^{B - 1} - 1]$ and $x(0) = 2^{B - 2} + k + \alpha + v$ ranges over $[k + \alpha + |\alpha| + 1,\; 2^{B - 1} - 1]$,
     sweeping $W' = (2 x(0) - U') \bmod M$ across the wrap boundary (on $U'_B = M - 4$: $x(0) = 2^{B - 1} - 1,
     2^{B - 1} - 2, 2^{B - 1} - 3$ give $W' = 3, 1, M - 1$, varying `t_0, g_0, tt_1, car_2, g_last, d_1`; and across
     $U'_A = M - 1$ and $U'_B = M - 4$, whose bitwise OR is `1^B`, **every single one of the $7B - 7$ gates** of
     `final_add_2x` takes both `0` and `1`!).
   - *Against any wire $w$ in Server 2's pre-root forest:* Apply the Disjoint-Pair Decoupling construction of 5E(4)
     with $x(s) = c_0 + (x_0 - c_0) \mathbf{1}[s \in H]$ for pure powers of two $c_0 = 2^k \in [1, 2^{B - 2}]$
     ($0 \le k \le B - 2$). For every fixed $c_0 = 2^k$, **every** Server-2 leaf equals
     $2^k Q(y) \equiv \pm 2^{k + 2r + 1} \in \{1, \dots, M - 1\}$ (unique nonzero $B$-bit vector), holding every wire
     $w$ in Server 2's entire pre-root forest **100% bit-for-bit constant**. Since on the constant database $c_0 \mathbf{1}$
     the raw Server-1 sum is $f_0 2^{4r + 2} c_0$, its $2^{3r}$-normalized value is $U'[c_0 \mathbf{1}] = f_0 2^{r + 2} c_0$,
     fixing the **$2^{3r}$-normalized Server-2 decoder operand** at
     $$W'(c_0) = 2^{-3r} S^{(2)} \equiv 2 c_0 - U'[c_0 \mathbf{1}] \equiv c_0 \cdot (2 - f_0 \cdot 2^{r + 2}) \equiv \mathrm{rot}_k(K_2) \pmod M,$$
     where $K_2 = (2 - f_0 \cdot 2^{r + 2}) \bmod M \in [2, M - 2]$ has bit $t_1 = 0$ (if $f_0 > 0$) or $t_1 = 1$ (if
     $f_0 < 0$) and bit $t_2 = B - 1$ (if $f_0 > 0$) or $t_2 = r + 2 + v_2(|f_0|)$ (if $f_0 < 0$) equal to `1`. Thus
     every bit position $j \in [0, B)$ has $W'_j = 1$ on some slice $c_0 = 2^k$, while $x_0 = x(0)$ sweeps **all** of
     $[0, 2^{B - 1} - 1]$ (making $U' = (2 x_0 - W') \bmod M$ hit both parities and every bit value at every bit $j$),
     varying **every single one of the $7B - 7$ gates** of `final_add_2x`. Both Direction A and Direction B are verified
     directly through the real Walsh transforms $T_1, T_2$ on the constructed databases at $(11, 2, 64)$ and across all
     $(m, r) \in \mathcal{F}$ at $B = 64$ in `costs.py`.
   Finally, for the $(B - 1)$-to-$1$ MUX tree: every `sel_k = cb_0 & d_k` and every level-$\ge 1$ MUX gate depends
   essentially on the independent uniform bit-selector `cb` (and hence is separated from all `cb`-independent wires by
   holding $x, s^*, z$ fixed and varying `cb`). The sole `cb`-independent gates in the MUX tree are the first-level
   difference gates $d_k = x(0)_{2k} \oplus x(0)_{2k + 1}$ ($0 \le k < \lfloor (B - 1) / 2 \rfloor$), which are
   separated explicitly from every other wire in `Reconstruct` as follows:
   - *vs other $d_{k'}$ ($k' \neq k$) and `final_add_2x` output gates `out_j = x(0)_j`:* distinct $d_k, d_{k'}$ depend on
     disjoint bits of the unconstrained record $x(0) \in \{0, 1\}^{B - 1}$; $d_k$ differs from `out_j` (and `~out_j`) by
     holding bit $j$ fixed and flipping a partner bit in $\{2k, 2k + 1\} \setminus \{j\}$.
   - *vs `sigma`, `tau_block`, `zeta`, `zeta_tau`:* fix $s^* = 0, z = 0$ (constant) and flip bit $2k$ of $x(0)$.
   - *vs Server-1 and Server-2 pre-root forests:* on the Direction-A slice ($U'_A = M - 1$, every Server-1 wire constant),
     $x(0)$ ranges over $[k_A + \alpha + |\alpha| + 1,\; 2^{B - 1} - 1]$ (an interval of width $> 2^{B - 1} - 2^{12}$),
     and on the Direction-B slice ($c_0 = 1$, every Server-2 wire constant), $x(0)$ ranges over all of $[0, 2^{B - 1} - 1]$ —
     in both cases flipping bit $2k$ while holding bit $2k + 1$ fixed varies every $d_k$ between `0` and `1`!
   - *vs all $6B - 6$ internal gates of `final_add_2x(U', W')`:* by **Lemma 4(b)(2)** (at $s^* = 0, z = 0$), holding
     $x(0) = x_0$ **100% constant** (so **every** $d_k$ is constant!) still allows $(U', W') = (U', (2 x_0 - U') \bmod M)$
     to attain **every** valid bit-vector pair with $U' \in \{1, \dots, M - 1\} \setminus \{2 x_0\}$. Across just **two**
     fixed-$x(0)$ slices, explicit closed-form $U'$ witnesses vary **all $6B - 6$ internal gates** for every $B \ge 8$
     (including $B = w = 32{,}768$):
     - *Slice 1 ($x_0 = 2^{B - 2}$, so $2 x_0 = 2^{B - 1}$):* $U' = 2^{B - 2}$ hits `0` on `t0, c1, p_j, h_j, c_{j+1}, g_{B-1}, d_1..d_{B-1}, s0_1..s0_{B-2}` and `1` on `s0_{B-1}`; $U' = 1$ ($W' = 2^{B-1}-1$) hits `1` on `c1, p_j, h_j, c_{j+1}` ($1 \le j \le B - 2$) and `0` on `g_1..g_{B-1}`; $U' = 2^j$ ($1 \le j \le B - 2$) hits `g_j = 1`; $U' = 2^{B - 1} + 1$ ($W' = M - 1$, wrap sum $2^B + 2^{B - 1} - 1$) hits `1` on `t0, g_{B-1}, d_1..d_{B-1}, s0_1..s0_{B-2}` and `0` on `s0_{B-1}, p_{B-1}`!
     - *Slice 2 ($x_0 = 2^{B - 2} - 1$, so $2 x_0 = 2^{B - 1} - 2$):* $U' = 1$ gives `p_{B-1} = 0` while $U' = 2^{B - 1} - 1$ ($W' = M - 1$) has $U'_{B - 1} = 0, W'_{B - 1} = 1$, giving `p_{B - 1} = 1`!
     (Verified on the exact `final_add_2x` circuit at $B = 64$ in `costs.py`, and realized via Lemma 4(b)(2) for every $(m, r) \in \mathcal{F}$ and $B \ge 8$!) $\blacksquare$

## 6. Headline Points, Verification Summary, and Exact Scores at $n = 10^{15}$

`costs.py` emits the two production native points at $B = w = 32{,}768$:
- **`qp_m35r8`** ($m = 35, r = 8$): $n_0 = 562{,}932{,}773{,}552{,}128$, $S_j = 562{,}949{,}953{,}421{,}312$,
  $R_j = B_j = 32{,}267{,}668$, $U_j = C_{a, j} = 1{,}057{,}346{,}945{,}024$, $G_{A, j} = C_{q, j} = 34$,
  $G_{P, j} = 123{,}846{,}567{,}391{,}133{,}696$, $G_Q = 100$, $G_R = 16{,}917{,}327{,}409{,}404$.
- **`qp_m31r7`** ($m = 31, r = 7$): $n_0 = 35{,}183{,}298{,}347{,}008$, $S_j = 35{,}184{,}372{,}088{,}832$,
  $R_j = B_j = 3{,}572{,}224$, $U_j = C_{a, j} = 117{,}054{,}636{,}032$, $G_{A, j} = C_{q, j} = 30$,
  $G_{P, j} = 6{,}825{,}633{,}967{,}505{,}408$, $G_Q = 88$, $G_R = 1{,}872{,}851{,}792{,}378$.

Taking `conversion = copies` ($k = 2$) of `qp_m35r8` at $n = 10^{15}$ ($D(10^{15}, n_0) = 73$,
$\mathrm{Sel}(\mathrm{qp\_m35r8}, 2) = \min(G_R + 6 C_a,\; 2 G_R + 3) = G_R + 6 C_a = 23{,}261{,}409{,}079{,}548$) gives:

| Cost | Exact Integer at $n = 10^{15}$ (`2 * qp_m35r8`) | Relative to Prior Frontier |
|---|---:|---|
| **$W$** | **`2,114,693,890,116`** (`2.115 T`) | **`-98.53%` (`67.9×` better)** vs `S ≤ 2.0n` (`143.64 T`), **`-58.69%` (`2.42×`)** vs `S ≤ 4.0n` (`5.12 T`) |
| **$S$** | **`1,125,899,906,842,624`** (`1.1259n`) | Strictly inside `S ≤ 2.0n` |
| **$C$** | **`2,114,693,890,082`** | **`-98.53%`** vs `S ≤ 2.0n` |
| **$L$** | **`23,261,409,079,721`** | **`-97.30%`** vs `S ≤ 2.0n` |
| **$P$** | **`248,819,034,689,110,016`** (`248.82n`) | Full 34-stage WHT over $\mathbb{Z}_{2^{32768}-1}$ |

**Executable Verification (`costs.py` `small_case_test()` & `checkers/depir_point.py`).**
- `costs.py` `small_case_test()` completes in ~10.9 s with `passed: true, checked: 116568`, verifying: (1) the exact
  Krawtchouk cone-delta identity at all $t \in [0, m]$ for all four `(m, r) ∈ FAMILY_SPECS`; (2) exhaustive
  functional and gate-count checks of `butterfly_11` (all 4 sign pairs), `final_add_2x`, `Preprocess_1/2` (all
  4,096 DBs at `(3, 4)` with `full=True` ODC `= 0`), `Query` (all 256 and 4,096 `(s, z)` pairs at `m = 5, 7` with
  `full=True` ODC `= 0`), `Answer` address distinctness; (3) `full=True` ODC `= 0` on NAF folding `R + c*Y` for all
  headline coefficients `(-3, -7, 29, 37, -91, 367)` at `B = 6` (exhaustive) and `B = 10` (unwrapped); (4) exact
  gate counts, end-to-end correctness on real `Preprocess` outputs, and real-execution `full=True` ODC `= 0` on the
  complete `Reconstruct` circuit at `(11, 2, 4)` (plus functional & gate-count verification at `(15, 3, 4)`
  exercising multi-term NAF folding `-3 = -4 + 1`); and (5) explicit machine-verification of Lemma 4 (16-coset
  bounded surjectivity on Server 1 & Server 2 at `(11, 2, 4)`), Lemma 5B/5C (closed-form $\pm 2^t \bmod M$ witness
  tables for `add_1c` and `final_add_2x` at $B = 4, 8$), and Lemma 5D (all 12 `tau_block` top-level gates across all
  64 even-parity 7-bit tuples).
- `checkers/depir_point.py` passes (`passed: true`) matching all five exact scores `(W, S, C, L, P)`.

## 7. Relation to Published Work

- **Context.** Henzinger and Ragavan (*Two-Server Private Information Retrieval in Sublinear Time and Quasilinear
  Space*, EUROCRYPT 2026 / ePrint 2025/2008) achieved $O(n\sqrt{\log n})$ storage and $n^{0.82}$ server time using
  binary finite differences; their subsequent work (*Doubly-Efficient Private Information Retrieval from Modular Forms*,
  arXiv:2611.11859) introduced Fourier-sparse cone-delta functions with quadratic phases to push storage to linear
  ($n + 1$ bits) with $n^{0.82}$ server time. Prior submissions `7f8967c6` (`aeh4-1c-4KiB`) and `c0ba592a`
  (`antipodal-fd-1c-4KiB`) introduced one's-complement $\mathbb{Z}_{2^B - 1}$ antipodal folding and shared-parity
  butterfly / final-adder primitives.
- **What is new here.** We give a completely elementary, modular-form-free construction of exact symmetric
  Krawtchouk cone-delta functions on the even-weight half-cube $E_{\mathrm{even}} \subset \{0, 1\}^{4r + 3}$ with
  quadratic phase $q(b) = \binom{|b|}{2} \bmod 2$ over $\mathbb{Z}_{2^B - 1}$, whose normalization constant is an
  **exact power of two** ($2^{3r + 1}$, zero-gate cyclic shift inversion) and whose asymptotic work exponent is
  $H_2(1/4) = 0.8113$ at literal rate-$1$ storage ($S_j / n_0 = 1.00003$). Because the database fills the entire
  even-parity half-cube, index decoding requires zero unranking circuits (`G_Q = 3m - 5`), yielding 100% closed-form,
  zero-ODC Boolean circuits that cut server work at `S ≤ 2.0n` by `67.9×` (and at `S ≤ 4.0n` by `2.42×`).
