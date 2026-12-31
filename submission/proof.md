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

Let $\mathcal{F}$ be the explicit five-member parameter family `(m, r)` with $m = 4r + 3$, integer Krawtchouk
cone-delta coefficients $f = (f_0, \dots, f_r)$, distinct-coefficient groups $G_0, \dots, G_{K-1}$, NAF adder
count $N_{\mathrm{add}}(m, r)$, and minimum power-of-two word width $B_{\min}(m, r)$:

| `(m, r)` | `f = [f_0, ..., f_r]` | Groups `(f_g, weights)` & NAF expansions | `N_add(m, r)` | `B_min` |
|---|---|---|---:|---:|
| `(7, 1)` | `[1, 1]` | `(+1: {0,1})` | `7` | `4` |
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
$$G_R = \sum_{d=2}^r C(m, d) + (2m - 3) + (8r + 4) + 1 + 2\big(V(m, r) - 1\big) B + 2 N_{\mathrm{add}}(m, r) (7B - 4) + 2B + (7B - 7) + 3(B - 2).$$

Moreover, the **Parametric Circuit Gate-Count Lemma** holds for every $(m, r) \in \mathcal{F}$ and every
power-of-two word width $B = 2^k \ge B_{\min}(m, r)$: the exact gate counts $G_{P,1} = G_{P,2}$, $G_Q$, $G_{A,1} = G_{A,2}$,
and $G_R$ of the six circuits in §4 equal the exact closed-form expressions above.

At grid size $n = 10^{15}$ bits, two copies (`conversion = copies`, $k = \lceil 10^{15} / n_0 \rceil = 2$) of the
headline native point `qp_m35r8` ($m = 35, r = 8, B = 32{,}768$, $n_0 = 562{,}932{,}773{,}552{,}128$,
$D(10^{15}, n_0) = 73$) achieve the exact scored costs:

- $W = 2{,}114{,}693{,}890{,}116$ (`2.115 T`, $-98.53\%$ below `S ≤ 2.0n` record, $-58.69\%$ below `S ≤ 4.0n` record),
- $S = 1{,}125{,}899{,}906{,}842{,}624$ (`1.1259n ≤ 2.0n`),
- $C = 2{,}114{,}693{,}890{,}082$,
- $L = 23{,}261{,}409{,}079{,}768$,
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
4. Keep client state $(s, a_0, z, c)$.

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

1. **Per-offset signs $\sigma_E = \langle 1_E, a \rangle \bmod 2$ (`sum_{d=2..r} C(m, d)` gates):**
   $\sigma_\emptyset = 0$, $\sigma_{\{p\}} = a_p$ (wires), and for $|E| \ge 2$,
   $\sigma_E = \sigma_{E \setminus \{\max E\}} \oplus a_{\max E}$ ($1$ XOR gate each).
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

1. **Kind 1 (stored bits):** Every block $T_j(y)$ ($y \in \{0, 1\}^{m-1}$) is read at $E = \emptyset$ whenever $q_j = y$,
   and every bit of $T_j(y)$ feeds `Reconstruct`'s adder tree and `_final_add_2x` (changing bit $p$ of $T_j(y)$ shifts
   $U' + W'$ by $\pm 2^{(p - 3r) \bmod B} \not\equiv 0 \pmod M$, flipping the output for appropriate $x(s)$ and $c$).
   With $B = w = 32{,}768$, there are zero alignment gaps and zero unused tail bits.
2. **Kind 2 (message bits):** $q_1$ and $q_2$ are uniform over $\{0, 1\}^{m-1}$ (no ignored or duplicate bits). For
   any two distinct answer bits $(E, p) \ne (E', p')$, the normalized addresses $\tilde{u}(E)$ are pairwise distinct
   (§4.4), and by Lemma 4 below $(T_j(q_j \oplus \tilde{u}(E)), T_j(q_j \oplus \tilde{u}(E')))$ is surjective onto
   $(\mathbb{Z}_M)^2$, so no two answer bits agree on every execution and every answer bit is used.
3. **Kind 4 (static duplicate reads):** Proved in §4.4 ($2r < m \implies B_j = R_j = V(m, r)$ on every execution).
4. **Kind 5 (error/leakage subcircuits):** $\varepsilon_c = \varepsilon_p = 0$ (perfect); zero error-only subcircuits.
5. **Kind 3 (no removable gates):**

**Lemma 4 (Walsh–Hadamard Equivalence-Class Surjectivity over Unsigned $(B - 1)$-bit Databases).**
Fix any $m \ge 7$, $B \ge 4$, any index $s^* \in \{0, 1\}^{m - 1}$, any target value $x^* \in [0, 2^{B - 1} - 1]$, and
any $k \le 3$ distinct block addresses $y^{(1)}, \dots, y^{(k)} \in \{0, 1\}^{m - 1}$ (and optionally also the quadratic
sign $q(s)$). As the remaining entries $x(s) \in [0, 2^{B - 1} - 1]$ ($s \ne s^*$) vary over valid databases, the
tuple $\big(T_1(y^{(1)}), \dots, T_1(y^{(k)})\big) \bmod M$ (and likewise any disjoint subset of Server 1 / Server 2
addresses of total size $\le 3$) is **surjective onto $(\mathbb{Z}_M)^k$**.

*Proof.* Partition $\{0, 1\}^{m - 1}$ into equivalence classes according to the $(k + 1)$-bit sign vector
$\big(\langle y^{(1)}, s \rangle, \dots, \langle y^{(k)}, s \rangle, q(s)\big)$. Since $y^{(1)}, \dots, y^{(k)}$ are
distinct, the linear part partitions $\{0, 1\}^{m - 1}$ into at most $2^k$ cosets of size $2^{m - 1 - k} \ge 2^{6 - 3} = 8$,
and for $m \ge 7$ the non-affine quadratic bit $q(s)$ leaves every reachable class with at least $4$ elements
(at least $3$ free elements $s \ne s^*$). In every class $C$ with at least $3$ free elements, the partial sum
$\sum_{s \in C \setminus \{s^*\}} x(s)$ attains every integer in $[0, 3(2^{B - 1} - 1)]$, and
$3(2^{B - 1} - 1) = 3 \cdot 2^{B - 1} - 3 \ge 2^B - 1 = M$ for every $B \ge 4$. Because the $k$ distinct rows of
the Walsh–Hadamard matrix have full rank over $\mathbb{Z}_M$ ($\gcd(2^{m - 1}, M) = 1$), prescribing the class sums
modulo $M$ hits every target tuple in $(\mathbb{Z}_M)^k$ simultaneously with $x(s^*) = x^*$. $\blacksquare$

**Lemma 5 (Mod-$M$ Observability through `_final_add_2x` and Non-Removability of All Six Circuits).**
- **Mod-$M$ observability:** Suppose any single-gate fault inside `Reconstruct`'s Server-1 or Server-2 tree adds a
  nonzero error $\delta \not\equiv 0 \pmod M$ to $U'$ (or $W'$) on some valid execution where $U' + W' \equiv 2x(s) \pmod M$.
  Let $\delta' = \delta \bmod M \in \{1, \dots, M - 1\}$. For any $B$-bit words $u, v$ with $(u + v) \bmod M = y \in [0, M - 1]$:
  if $y$ is even then `_final_add_2x(u, v) = y / 2` (by Lemma 3); if $y$ is odd then either $u + v = y < 2^B$
  (giving $\lfloor y / 2 \rfloor + 1 = (y + 1)/2$) or $u + v = 2^B + (y - 1)$ (giving $(y - 1)/2 + g_{B - 1} \in \{(y - 1)/2, (y + 1)/2\}$).
  By Lemma 4, we may prescribe $x(s) \in [0, 2^{B - 1} - 1]$ freely while keeping the fault's local inputs fixed:
  - If $\delta' \in \{2, \dots, M - 1\}$: set $x(s) = 0$. Then $y = \delta' \in [2, 2^B - 2]$, so `_final_add_2x`
    outputs a value in $\{\lfloor \delta' / 2 \rfloor, \lceil \delta' / 2 \rceil\} \subseteq [1, 2^{B - 1} - 1]$, which
    never equals $0 = x(s)$ (for either `0^B` or `1^B` zero representations).
  - If $\delta' = 1$: set $x(s) = 2^{B - 1} - 1$. Then $2 x(s) + 1 = 2^B - 1 = M \equiv 0 \pmod M$ (so $y = 0$, even),
    and by Lemma 3 `_final_add_2x` outputs $0 \ne 2^{B - 1} - 1 = x(s)$ (regardless of whether $W'$ uses `0^B` or `1^B`).
  Thus **every** nonzero $\delta \not\equiv 0 \pmod M$ changes at least one bit of the decoded word $x(s)$, and
  selecting $c$ to be that bit changes the primary output bit.
- **Per-circuit non-removability:**
  - `Preprocess_1`, `Preprocess_2`: Every `butterfly_11` ($11B - 18$) and `butterfly_22` ($13B - 8$) is an invertible
    linear butterfly mod $M$ on disjoint halves; verified exhaustively **`full=True` ODC $= 0$** across all $4{,}096$
    databases at $(m = 3, B = 4)$ for both Server 1 and Server 2.
  - `Query`: $3m - 5$ XOR gates computing linearly independent combinations of uniform $(s, z)$ (with $w_{m - 2}$
    explicitly reusing $p_{m - 3}$); verified exhaustively **`full=True` ODC $= 0$** across all $2^{2(m-1)}$ valid
    $(s, z)$ inputs at $m = 5$ ($256$) and $m = 7$ ($4{,}096$).
  - `Answer_1`, `Answer_2`: $m - 1$ standalone NOT gates feeding read addresses directly (exempt from absorption
    under §5 kind 3, and non-constant since $q_j$ is uniform).
  - `Reconstruct`: Every tree `add_1c` combines disjoint subtrees whose input pair is jointly surjective onto
    $(\mathbb{Z}_M)^2$ by Lemma 4; every NAF fold adds $\pm \mathrm{rotL}_e(Y_{j, g})$ into an accumulator masked by
    the independent base group $Y_{j, 0}$ (verified **`full=True` ODC $= 0$** on all $4{,}096$ pairs at $B = 6$ AND
    on unwrapped shifts at $B = 10$ for every headline coefficient $-3, -7, 29, 37, -91, 367$); every `tau` gate uses
    the 4-block partition with zero overlap with $\sigma$ (verified **`full=True` ODC $= 0$** on real `Preprocess`-generated
    executions of the full `Reconstruct` circuit at $(7, 1, 4)$ and $(11, 2, 4)$).

## 6. Headline Points, Verification Summary, and Exact Scores at $n = 10^{15}$

`costs.py` emits the two production native points at $B = w = 32{,}768$:
- **`qp_m35r8`** ($m = 35, r = 8$): $n_0 = 562{,}932{,}773{,}552{,}128$, $S_j = 562{,}949{,}953{,}421{,}312$,
  $R_j = B_j = 32{,}267{,}668$, $U_j = C_{a, j} = 1{,}057{,}346{,}945{,}024$, $G_{A, j} = C_{q, j} = 34$,
  $G_{P, j} = 123{,}846{,}567{,}391{,}133{,}696$, $G_Q = 100$, $G_R = 16{,}917{,}327{,}409{,}451$.
- **`qp_m31r7`** ($m = 31, r = 7$): $n_0 = 35{,}183{,}298{,}347{,}008$, $S_j = 35{,}184{,}372{,}088{,}832$,
  $R_j = B_j = 3{,}572{,}224$, $U_j = C_{a, j} = 117{,}054{,}636{,}032$, $G_{A, j} = C_{q, j} = 30$,
  $G_{P, j} = 6{,}825{,}633{,}967{,}505{,}408$, $G_Q = 88$, $G_R = 1{,}872{,}851{,}792{,}419$.

Taking `conversion = copies` ($k = 2$) of `qp_m35r8` at $n = 10^{15}$ ($D(10^{15}, n_0) = 73$,
$\mathrm{Sel}(\mathrm{qp\_m35r8}, 2) = \min(G_R + 6 C_a,\; 2 G_R + 3) = G_R + 6 C_a = 23{,}261{,}409{,}079{,}595$) gives:

| Cost | Exact Integer at $n = 10^{15}$ (`2 * qp_m35r8`) | Relative to Prior Frontier |
|---|---:|---|
| **$W$** | **`2,114,693,890,116`** (`2.115 T`) | **`-98.53%` (`67.9×` better)** vs `S ≤ 2.0n` (`143.64 T`), **`-58.69%` (`2.42×`)** vs `S ≤ 4.0n` (`5.12 T`) |
| **$S$** | **`1,125,899,906,842,624`** (`1.1259n`) | Strictly inside `S ≤ 2.0n` |
| **$C$** | **`2,114,693,890,082`** | **`-98.53%`** vs `S ≤ 2.0n` |
| **$L$** | **`23,261,409,079,768`** | **`-97.30%`** vs `S ≤ 2.0n` |
| **$P$** | **`248,819,034,689,110,016`** (`248.82n`) | Full 34-stage WHT over $\mathbb{Z}_{2^{32768}-1}$ |

**Executable Verification (`costs.py` `small_case_test()` & `checkers/depir_point.py`).**
- `costs.py` `small_case_test()` completes in ~4.5 s with `passed: true, checked: 119517`, verifying: (1) the exact
  Krawtchouk cone-delta identity at all $t \in [0, m]$ for all five `(m, r) ∈ FAMILY_SPECS`; (2) exhaustive
  functional and gate-count checks of `butterfly_11` (all 4 sign pairs), `final_add_2x`, `Preprocess_1/2` (all
  4,096 DBs at `(3, 4)` with `full=True` ODC `= 0`), `Query` (all 256 and 4,096 `(s, z)` pairs at `m = 5, 7` with
  `full=True` ODC `= 0`), `Answer` address distinctness; (3) `full=True` ODC `= 0` on NAF folding `R + c*Y` for all
  headline coefficients `(-3, -7, 29, 37, -91, 367)` at `B = 6` (exhaustive) and `B = 10` (unwrapped); and
  (4) exact gate counts, end-to-end correctness on real `Preprocess` outputs, and real-execution `full=True` ODC `= 0`
  on the complete `Reconstruct` circuit at `(7, 1, 4)` and `(11, 2, 4)` (plus functional & gate-count verification
  at `(15, 3, 4)` exercising multi-term NAF folding `-3 = -4 + 1`).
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
