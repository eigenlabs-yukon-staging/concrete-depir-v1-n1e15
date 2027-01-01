# Quadratic-phase half-cube Hadamard PIR over $\mathbb Z_{2^B-1}$ with lanes (qp7), plus split download

Rules: `rules.md` revision 6.4. Grid size of this track: $n = 10^{15}$. Block width $w = 32768$.
All gate counts below are exact. Each one is either a closed form or a procedure-defined count (rules §3, §8) of a
circuit that `costs.py` builds; every procedure-defined count is also checked against a closed form (§5.2).

## 0. Theorem and listed points

**Theorem.** Let $m = 7$, $d = m-1 = 6$, $N = 2^d = 64$. Let $B$ be a power of two with $4 \le B \le w$, and let
$m_w = w/B$. The two-server scheme $\mathrm{qp7}_B$ of §2 has perfect correctness and perfect privacy
($\varepsilon_c = \varepsilon_p = 0$). Its database size is

$$n_0 = 64\, m_w\, (B-1),$$

and its exact per-server quantities ($j = 1, 2$) and client gate counts are

| quantity | server 1 | server 2 |
|---|---|---|
| $S_j$ | $64w$ | $64w$ |
| $R_j$ | $8$ | $8$ |
| $B_j$ | $8$ | $8$ |
| $U_j$ | $8w$ | $8w$ |
| $G_{A,j}$ | $6$ | $6$ |
| $G_{P,j}$ | $m_w\,(2432B - 1856)$ | $m_w\,(2464B - 1904)$ |
| $C_{q,j}$ | $6$ | $6$ |
| $C_{a,j}$ | $8w$ | $8w$ |

$$G_Q = 16, \qquad G_R = (96B + 23) + 16\cdot M(m_w, B) = 48w + 48B + 23,$$

where $M(k,b) = 3(k-1)b$ is the reference multiplexer of rules §5. $G_{P,j}$ is $m_w$ times the procedure-defined
count $G_{\text{lane},j}(B)$ of `build_pre_lane(7, B, j)`. The term $96B + 23$ is the procedure-defined count
$G_{\text{core}}(B)$ of the reconstruction part of `build_client(7, B, 1)`. It includes the reference multiplexer
$M(B-1, 1)$ that picks the output bit. $G_Q$ is the procedure-defined count of the query part of the same circuit.
§5 proves the closed forms, and `small_case_test` asserts them for $B \in \{4, 8, 16, 32, 64\}$.

**Split download** ($\mathrm{sd}$, as in submission 7f8967c6, archive commit 46e4cbf): $n_0 = 2w$. On each server:
$S_j = w$, $R_j = B_j = 1$, $U_j = w$, $G_{A,j} = G_{P,j} = C_{q,j} = 0$, $C_{a,j} = w$. On the client: $G_Q = 0$,
$G_R = M(2w, 1) = 6w - 3$. Perfect correctness and perfect privacy.

**Listed native points (`costs.py` `native_points()`):**

| id | $n_0$ | $S_j$ | $R_j=B_j$ | $U_j$ | $G_{A,j}$ | $G_{P,1}$ / $G_{P,2}$ | $C_q$ | $C_a$ | $G_Q$ | $G_R$ |
|---|---|---|---|---|---|---|---|---|---|---|
| `qp7_B32` | 2,031,616 | 2,097,152 | 8 | 262,144 | 6 | 77,791,232 / 78,790,656 | 6 | 262,144 | 16 | 1,574,423 |
| `split_download` | 65,536 | 32,768 | 1 | 32,768 | 0 | 0 / 0 | 0 | 32,768 | 0 | 196,605 |

**Nominated direct sum at $n = 10^{15}$:** $a = 462{,}387{,}547$ copies of `qp7_B32` plus $b = 924{,}775{,}106$
copies of `split_download`. It covers $a n_X + b n_Y = 1{,}000{,}000{,}000{,}032{,}768 \ge n$ and has
$S = 999{,}999{,}999{,}639{,}552 \le n$.

**Headline candidates at $n = 10^{15}$** (computed by the protected checker from the listed points):

| candidate | W | S | C | L | P |
|---|---|---|---|---|---|
| copies of `qp7_B32` ($k = 492{,}219{,}003$) | 129,035,211,636,450 | 1,032,258,066,579,456 | 129,032,258,322,438 | 774,193,549,936,582 | 39,814,516,208,615,424 |
| direct sum above | 151,517,926,119,458 | 999,999,999,639,552 | 151,515,151,794,182 | 909,090,910,767,113 | 37,431,818,154,000,384 |

The copies candidate has $W \approx 0.129\,n$ with $S \approx 1.032\,n$. The direct sum has $W \approx 0.1515\,n$ with
$S \le n$.

No-padding (§6) is proved for the listed instance $B = 32$. Part of that proof is a mechanical certificate that
`costs.py` computes at exactly the listed parameters. The cost theorem, correctness and privacy hold on the whole
stated range.

## 1. Conventions

* $M = 2^B - 1$. A *pattern* is a $B$-bit word $a = \sum_j a_j 2^j \in [0, 2^B-1]$. Its *residue* is $a \bmod M$.
  Both $0$ and $2^B - 1$ have residue $0$. The bitwise complement $\bar a = 2^B - 1 - a$ has residue $-a \bmod M$.
  Cyclic rotation left by one bit multiplies the residue by $2$.
* For $s' \in \{0,1\}^6$, let $\pi(s')$ be its parity, and embed it as the even-weight vector
  $S = (\pi(s'), s') \in \{0,1\}^7$. This map is a bijection from $\{0,1\}^6$ onto the even-weight half cube $E_7$.
  $\chi_v(S) = (-1)^{\langle v, S\rangle}$. For $y' \in \{0,1\}^6$ we write $\hat y = (0, y')$, so that
  $\chi_{\hat y}(S) = (-1)^{\langle y', s'\rangle}$.
* $\varphi(s') = (-1)^{|S|/2}$, the quadratic phase on $E_7$.
* Circuits are built by the literal builder of `costs.py`. A literal is a wire or its negation. Negated inputs are
  absorbed into gate tables. Constants, repeated inputs and one-argument tables are folded. Each stored gate is
  normalised so that $f(0,0) = 0$: a gate with $f(0,0)=1$ is stored complemented and its consumers absorb the
  negation. Identical gates are merged. So no circuit in this submission contains a NOT gate; `output_nots` is $0$
  everywhere. The gate count is the number of stored gates that feed an output. The multiplexer is the reference one,
  $\mathrm{MUX}(s,a,b) = a \oplus (s \wedge (a \oplus b))$, and `mux_tree` is line for line the reference
  `build_mux_tree`.

## 2. The scheme $\mathrm{qp}_m$ ($m \in \{3, 7\}$; listed: $m = 7$)

The construction is stated for $m \in \{3,7\}$, with $d = m - 1$ and $N = 2^d$, because the small-case tests run the
same code at $m = 3$. Everything scored uses $m = 7$. For $m = 7$, read $d = 6$, $N = 64$, $m + 1 = 8$ reads per
server and rotation $r = 3$. For $m = 3$: $d = 2$, $N = 4$, $4$ reads and $r = 2$. In general $r = (m+5)/4$.

### 2.1 Index, records and layout

The database $x \in \{0,1\}^{n_0}$ forms $m_w$ **lanes** of $N$ **records** of $B-1$ bits each. Index
$i \in [0, n_0)$ is split by wiring alone (0 gates), since $N m_w$ is a power of two:

$$i = \rho + N\ell + N m_w c, \qquad \rho \in [0,N),\ \ell \in [0,m_w),\ c \in [0, B-1).$$

So the index wires are, LSB first, the $d$ bits of $\rho$, then the $\log_2 m_w$ bits of $\ell$, then the bits of $c$.
There are $L = \lceil \log_2 n_0\rceil$ of them in total (21 for `qp7_B32`). The record $x_\ell(\rho) \in [0, 2^{B-1})$
has bit $c$ equal to $x_i$.

**Server data structures.** $DS_j$ has $N$ blocks. Block $y' \in [0,N)$ occupies bit positions $[y'w, (y'+1)w)$.
Inside it, lane $\ell$ occupies bits $[\ell B, (\ell+1)B)$ and holds the pattern $T^{(\ell)}_j(y')$ LSB first.
So $S_j = Nw$ ($= 64w$), and every position is a pattern bit: no gaps, headers or tails. The patterns are

$$T_1^{(\ell)}(y') \equiv \sum_{s'} (-1)^{\langle y', s'\rangle} x_\ell(s'), \qquad
T_2^{(\ell)}(y') \equiv \sum_{s'} (-1)^{\langle y', s'\rangle} \varphi(s')\, x_\ell(s') \pmod M,$$

with the exact patterns (which representative of residue $0$ appears) defined by the recursion of §2.2.

### 2.2 Preprocessing (`build_pre_lane(m, B, j)`, one lane; $DS_j$ is $m_w$ disjoint copies)

```
input  records x(s), s in [0, N), B-1 bits each
for s in [0, N):  word[s] = x(s) || 0          # B bits, top bit the constant 0
    if j == 2 and phi(s) == -1: word[s] = NOT word[s]   # free: negation is absorbed into consumers
for k in 0 .. d-1:                              # in-place Walsh-Hadamard butterflies
    for i in [0, N) with bit k of i clear:
        (word[i], word[i + 2^k]) = BUTTERFLY(word[i], word[i + 2^k])
output word[y] = T_j(y) for y in [0, N)
BUTTERFLY(u, v):  p_t = u_t XOR v_t (t < B);   return (OCADD(u, v, p), OCADD(u, NOT v, NOT p))
OCADD(a, b, p):                                  # one's-complement addition
    carry = 0
    for t in 0..B-1: s_t = p_t XOR carry;  carry = (a_t AND b_t) OR (p_t AND carry)
    k = carry                                    # end-around carry
    mixed = ({a_{B-1}, b_{B-1}} == {constant 0, constant 1})
    for t in 0..B-1: r_t = s_t XOR k;  if t < B-1: k = (mixed and t == B-2) ? 0 : (s_t AND k)
    return r
```

The integer model `wht_int` runs the same recursion on patterns, with
$\mathrm{ocadd}(a,b) = a + b$ if $a + b < 2^B$ and $a + b - 2^B + 1$ otherwise, and with $\bar v = 2^B-1-v$.

### 2.3 Query (client; inputs: index $i$, coins $z \in \{0,1\}^d$)

```
par_0 = rho_0;  par_j = par_{j-1} XOR rho_j (j = 1..d-1);   p = par_{d-1}         # parity of rho
t_j = rho_j XOR p  (j = 0..d-2);   t_{d-1} = par_{d-2}                  # = rho_{d-1} XOR p
q1 = z;   q2 = z XOR t              # i.e. q2 = z XOR rho XOR (p ? 1^d : 0)
```

That is $(d-1) + (d-1) + d = 3d - 2$ gates: $G_Q = 16$ for $m = 7$. The client keeps $i$, $z$ and the wires $par_j$
as state.

### 2.4 Answer (server $j$ on query $q \in \{0,1\}^d$)

The answer circuit computes $\bar q_t$ for $t = 0,\dots,d-1$ ($d$ NOT gates, each feeding only read addresses) and
reads $m+1$ blocks at base $0$ and offsets

$$q,\quad q \oplus 2^t\ (t = 0..d-1) \ \ (\text{wires of } q \text{ with bit } t \text{ replaced by } \bar q_t),\quad \bar q = q \oplus 1^d.$$

The answer is the concatenation of the $m+1$ blocks in this order. So $R_j = m+1$, $G_{A,j} = d$ and
$C_{a,j} = (m+1)w$. The $m+1$ addresses are pairwise distinct on every execution, because the offsets
$0, 2^t, 1^d$ are pairwise distinct for $d \ge 2$. Hence $B_j = m+1$, and every read-output wire is an answer output,
so $U_j = (m+1)w$.

### 2.5 Reconstruct (`build_client(m, B, m_w)`)

```
e2    = AND(rho_0, rho_1) XOR  XOR_{j=2..d-1} AND(par_{j-1}, rho_j)    # C(|rho|, 2) mod 2
sigma = e2 XOR p                                                     # 1 iff |rho| mod 4 in {1, 2}
kappa = XOR_j AND(z_j, rho_j)                                         # <z, rho> mod 2
ks    = kappa XOR sigma
sg1 = [kappa, kappa XOR rho_0, ..., kappa XOR rho_{d-1}, kappa XOR p]  # one sign per read, read order
sg2 = [ks,    ks XOR rho_0,    ..., ks XOR rho_{d-1},    ks XOR p]
for each read e and server j:
    word = M(m_w, B)(lanes of block e of a_j; select lane ell)       # reference mux; omitted if m_w = 1
    leaf = word XOR sg_j[e]  (bitwise)                               # B gates
queue = the 2(m+1) leaves in order (e, server 1), (e, server 2), e = 0..m
while |queue| > 2:                                                   # cyclic carry-save adders
    X, Y, Z = pop 3 from the front
    S_t = X_t XOR Y_t XOR Z_t;   C_{(t+1) mod B} = MAJ(X_t, Y_t, Z_t) = OR(AND(X_t,Y_t), AND(X_t XOR Y_t, Z_t))
    push S, C to the back
(P0, Q0) = queue;  P = rotate_right(P0, r), Q = rotate_right(Q0, r)   # wiring
tt = (P + Q) mod 2^B by ripple carry;   gtop = AND(P_{B-1}, Q_{B-1});   d1 = OR(tt_0, gtop)
Sv_{1..B-1} = tt_{1..B-1} + d1 by an incrementer (XOR / AND chain)
out = M(B-1, 1)(Sv; select c)                                        # reference mux
```

### 2.6 Split download

Server 1 stores $X_0 = x[0, w)$ and server 2 stores $X_1 = x[w, 2w)$, one block each. Queries are empty. Each server
reads its block (constant address $0$) and returns it. The client outputs $M(2w, 1)$ applied to $X_0 \| X_1$ with the
16 index wires of $i$, which gives $x_i$.

## 3. Correctness (perfect)

**Lemma 1 (one's-complement adder).** For any patterns $a, b$, `OCADD` without the `mixed` shortcut outputs the
pattern $r = \mathrm{ocadd}(a, b)$, so $r \equiv a + b \pmod M$.
*Proof.* The ripple pass gives $s = (a+b) \bmod 2^B$ and carry-out $co = [a + b \ge 2^B]$. If $co = 1$ then
$s = a + b - 2^B \le 2^B - 2$, so $s + 1 < 2^B$ and the incrementer computes $s + co$ without overflow. Finally
$a + b - 2^B + 1 \equiv a + b \pmod{2^B - 1}$. ∎

**Lemma 2 (the `mixed` shortcut).** If one operand has top bit the constant 1 and the other the constant 0, then
whenever $co = 1$ the low $B-1$ bits of $s$ are not all ones. So the incrementer carry into bit $B-1$ is always 0,
and replacing it by the constant 0 does not change $r$.
*Proof.* Say $a < 2^{B-1} \le b$. Then $co = 1$ means $a + b \ge 2^B$ and $s = a + b - 2^B \le a - 1 \le 2^{B-1} - 2$. ∎

The shortcut fires only in stage 0. There, stage-0 words are records padded with a constant-0 top bit, or their
complements, and the difference adder complements $v$. It does not fire at any later stage, whose words have no
constant bits.

**Lemma 3 (preprocessing).** The preprocessing circuit outputs exactly the patterns of `wht_int`, and their residues
are the Walsh–Hadamard sums of §2.1.
*Proof.* By Lemmas 1–2 each butterfly maps patterns $(u, v)$ to $(\mathrm{ocadd}(u,v), \mathrm{ocadd}(u, \bar v))$,
which are the residues $u + v$ and $u - v$. The $d$ in-place stages are the standard radix-2 fast Walsh–Hadamard
transform, so $\text{word}[y] \equiv \sum_s (-1)^{\langle y, s\rangle} \text{word}_0[s]$. Here
$\text{word}_0[s] \equiv x(s)$ for server 1 and $\equiv \varphi(s) x(s)$ for server 2, because complementing
negates the residue. `small_case_test` checks the pattern-exact equality on every database at $m = 3$,
$B \in \{2, 4\}$. `certify_pre*` checks it on 8,512 databases per server at $m = 7$, $B = 32$. ∎

**Lemma 4 (quadratic-phase identity).** Fix a lane, a target $s^* = \rho$ with $S^* = (p, \rho)$, and coins $z$. Let
$u_e$ and $v_e$ be the residues read by servers 1 and 2 at read $e$, for $e \in \mathcal E = \{0, e_0, e_1, \dots, e_d\}$.
Here $e = 0$ is offset $0$, $e = e_0$ is the antipode $1^d$, and $e = e_{t+1}$ is offset $2^t$. Let
$\nu_e = \langle e, S^*\rangle$, $\kappa = \langle z, \rho\rangle$ and $(-1)^\sigma = (-1)^{|S^*|/2}$. Then, as integers,

$$Y := \sum_{e\in\mathcal E} (-1)^{\kappa+\nu_e}\big(u_e + (-1)^{\sigma} v_e\big) = 2(m+1)\, x(s^*).$$

*Proof.* On $E_m$ the offsets act as characters: $\chi_{\widehat{q \oplus 2^t}} = \chi_{\hat q}\chi_{e_{t+1}}$, and
$\chi_{\widehat{q \oplus 1^d}}(S) = \chi_{\hat q}(S)(-1)^{|s'|} = \chi_{\hat q}(S)\chi_{e_0}(S)$. So with $\hat q = (0, z)$,
server 1's reads are $u_e = \sum_s \chi_{\hat q \oplus e}(S) x(s)$. Since
$\hat q_2 = (0, z \oplus \rho \oplus p 1^d) = \hat q \oplus S^* \oplus p\,1^m$ and $\chi_{1^m} \equiv 1$ on $E_m$,
server 2's reads are $v_e = \sum_s \chi_{\hat q}(S)\chi_{S^*}(S)\chi_e(S)\varphi(s)x(s)$. Also $\kappa = \langle \hat q, S^*\rangle$.
Write $D = |S \oplus S^*|$, which is even. Then $\sum_{e\in\mathcal E} (-1)^{\langle e, S \oplus S^*\rangle} = 1 + m - 2D$, so

$$\textstyle\sum_e (-1)^{\kappa+\nu_e} u_e = \sum_s x(s)\,\chi_{\hat q}(S\oplus S^*)\,(m+1-2D),$$
$$\textstyle\sum_e (-1)^{\kappa+\nu_e} v_e = \sum_s x(s)\,\chi_{\hat q}(S\oplus S^*)\,(m+1-2D)\,\varphi(s)\chi_{S^*}(S).$$

For even $S, S^*$ we have $|S \wedge S^*| = (|S| + |S^*| - D)/2$, so
$\varphi(s)\chi_{S^*}(S) = (-1)^{|S|/2 + (|S|+|S^*|-D)/2} = (-1)^{|S^*|/2}(-1)^{D/2}$. Hence

$$Y = \sum_s x(s)\,\chi_{\hat q}(S\oplus S^*)\,(m+1-2D)\,\big(1 + (-1)^{D/2}\big).$$

Terms with $D \equiv 2 \pmod 4$ vanish. For $m = 7$, $D \le 7$, so the remaining values are $D = 0$, with factor
$8 \cdot 2 = 16$, and $D = 4$, with factor $8 - 8 = 0$. For $m = 3$, only $D = 0$ remains, with factor $4\cdot 2 = 8$.
So $Y = 2(m+1)x(s^*)$. ∎

**Lemma 5 (control bits).** The circuit computes $\kappa = \langle z,\rho\rangle$, $\nu_e$ ($\rho_t$ for offset $2^t$,
$p$ for the antipode, $0$ for $e = 0$) and $\sigma = [|\rho| \bmod 4 \in \{1,2\}] = [|S^*|/2 \text{ odd}]$.
*Proof.* $|S^*| = |\rho| + p$. $e_2 = \sum_{j<k} \rho_j\rho_k = \binom{|\rho|}{2} \bmod 2$, built as
$\sum_j \rho_j par_{j-1}$. The pair $(\binom{w}{2} \bmod 2, w \bmod 2)$ for $w \bmod 4 = 0,1,2,3$ is
$(0,0),(0,1),(1,0),(1,1)$, so $e_2 \oplus p = 1$ iff $w \bmod 4 \in \{1,2\}$, iff $|S^*| \equiv 2 \pmod 4$. ∎

**Lemma 6 (carry-save reduction).** Each step replaces $(X,Y,Z)$ by $(S, C)$ with
$S + C \equiv X + Y + Z \pmod M$. Here $S = X \oplus Y \oplus Z$ bitwise, and $C$ is the majority vector rotated
cyclically left by one, whose residue is $2\,\mathrm{maj}$. So the final $P_0 + Q_0 \equiv \sum \text{leaves}$.
A leaf is the selected word, complemented when its sign bit is 1, so its residue is $\pm$ the read residue. By
Lemmas 4–5, $\sum \text{leaves} \equiv Y = 2(m+1)x(s^*)$. Rotating right by $r = \log_2(m+1)$ multiplies by
$2^{-r}$, which leaves $P + Q \equiv 2x(s^*) \pmod M$.

**Lemma 7 (final stage; the final-stage lemma of aeh4, submission 7f8967c6).** Let $P, Q$ be patterns with
$P + Q \equiv 2x \pmod M$, where $0 \le x < 2^{B-1}$. Then $Sv_{1..B-1} = x$.
*Proof.* $0 \le P + Q \le 2M$ and $2x \le M - 1$, so $P + Q \in \{2x, 2x + M, 2x + 2M\}$.
(a) $P + Q = 2x$: $tt = 2x$, $tt_0 = 0$, and $gtop = 0$ (otherwise $P + Q \ge 2^B > 2x$). So $d_1 = 0$ and
$Sv = \lfloor tt/2\rfloor = x$.
(b) $P + Q = 2x + 2^B - 1$, with $x \ge 1$: $tt = 2x - 1$ is odd, so $d_1 = 1$ and $Sv = (x - 1) + 1 = x$.
(c) the same with $x = 0$: $tt = 2^B - 1$, $d_1 = 1$, and $Sv = (2^{B-1}-1) + 1 \bmod 2^{B-1} = 0$.
(d) $P + Q = 2x + 2M$ forces $x = 0$ and $P = Q = 2^B-1$: $tt = 2^B - 2$, $tt_0 = 0$ and $gtop = 1$, so $d_1 = 1$ and
$Sv = (2^{B-1} - 1) + 1 \bmod 2^{B-1} = 0$.
Case (d) is reachable: for the zero database, $\rho = 0$ and, for example, $z = 3$, all 16 leaves are $1\cdots1$. The
client certificate includes these executions. ∎

**Theorem (correctness).** The lane multiplexers select lane $\ell$. By Lemmas 3–7, $Sv = x_\ell(\rho)$, and $M(B-1, 1)$
outputs bit $c$, which is $x_i$. This holds for every database, index and coin value, so $\varepsilon_c = 0$. For the
split download, $M(2w,1)$ selects position $i$ of $X_0 \| X_1$. `small_case_test` checks the full qp protocol on every
(database, index, coins) at $m=3$ with $(B, m_w) \in \{(2,1), (2,2), (4,1)\}$. It checks every (index, coins) for six
databases at $m = 7$, $B = 4$, and seeded executions at $m = 7$ with $B \in \{4, 32\}$ and $m_w \in \{1, 2\}$, and at
$m = 3$ with $m_w = 4$.

## 4. Privacy (perfect)

Server 1 receives $q_1 = z$, uniform on $\{0,1\}^d$. Server 2 receives $q_2 = z \oplus t(\rho)$, a fixed translate
of a uniform string, which is again uniform. Each server's view is its structure, which does not depend on $i$, plus
a uniform query. So the query distribution is the same for all $i$ and $\varepsilon_p = 0$. Split download sends
empty queries.

## 5. Costs

### 5.1 Per-server quantities
These are stated in §2.1 and §2.4: $S_j = 64w$ (layout of §2.1), $R_j = B_j = 8$ (distinct addresses), $U_j = 8w$
(all read wires are answer outputs), $G_{A,j} = 6$, $C_{q,j} = 6$, $C_{a,j} = 8w$. $W = \max_j(w R_j + G_{A,j}) = 262{,}150$
per native point. $P_j = S_j + G_{P,j}$.

### 5.2 Procedure-defined counts and their closed forms ($m = 7$, $B \ge 4$)

*Butterfly, stages $1..5$.* No constant bits occur. The parity XORs cost $B$ gates, shared by both adders. Each adder
costs $4B - 3$ for the ripple pass (bit 0 has carry-in 0: $s_0 = p_0$ is free and $carry_0$ is one AND; each other bit
costs XOR, AND, AND, OR) plus $2B - 1$ for the incrementer. That makes $13B - 8$ per butterfly and $32(13B - 8)$ per
stage.

*Stage 0.* The top bit of every input word is a constant. With top bits $(0,0)$, the difference adder has mixed top
bits and the sum adder has two zero top bits. With $(0,1)$ it is the other way round. Either way the butterfly folds
to $11B - 18$ gates. With top bits $(1,1)$ or $(1,0)$, the butterfly folds to $13B - 21$. Server 1 has 32 butterflies
of the first kind. Server 2 has $16 + 16$ (the signs $\varphi$ on the pairs $(2i, 2i+1)$ give 10 of type $(0,0)$, 6 of
$(0,1)$, 10 of $(1,0)$ and 6 of $(1,1)$). So

$$G_{\text{lane},1} = 32(11B-18) + 160(13B - 8) = 2432B - 1856,\qquad G_{\text{lane},2} = 16(11B-18)+16(13B-21)+160(13B-8) = 2464B - 1904.$$

At $B = 32$ these are $75{,}968$ and $76{,}944$. `small_case_test` asserts both forms at
$B \in \{4,8,16,32,64\}$ by building the circuits.

*Client core* ($m_w = 1$): control bits $9 + 1 + 11 + 1 + 7 + 7 = 36$; signs $16B$; carry-save $14 \cdot 5B = 70B$;
final stage $7B - 7$ (ripple $5B - 6$ including $tt_{B-1}$, then gtop, $d_1$, and an incrementer of $2B - 3$);
output multiplexer $M(B-1,1) = 3(B-2)$. Total $G_{\text{core}} = 96B + 23$ ($3{,}095$ at $B = 32$).

*Lane multiplexers.* The full client is the core with each of its 16 leaf inputs fed by a reference $M(m_w, B)$ over
the $m_w$ lanes of the corresponding answer block. These trees read distinct block wires, so the builder merges
nothing between them and the core. Therefore $G_R = G_{\text{core}} + 16\cdot 3(m_w - 1)B = 48w + 48B + 23$. The test
`test_count_identity` builds full clients at $m_w \in \{1,2,4,8,16\}$ for $B = 32$ (and at small parameters) and
asserts $G_R = G_{\text{core}} + 2(m+1)M(m_w,B)$ and $G_Q = 16$. We also built the full production client
($m_w = 1024$) once locally and counted $G_R = 1{,}574{,}423$, equal to the formula. The cost script evaluates the
formula rather than that build, because the build needs about 660 MB, over the sandbox's 512 MB.

## 6. No padding (rules §5)

**Kind 1 (unused stored bits).** Every block $y'$ is read by server 1 when $z = y'$. By server 2 it is read when
$z = y' \oplus t(\rho)$. All bits of a read block are answer outputs. Split download reads its only block.

**Kind 2 (ignored or duplicate message bits).** Each query bit is an address bit of every read, and the client uses
the answers. Query bits are independent uniform bits, so no two are equal on every execution. Two distinct answer
bits are never equal on every execution. Bits of different lanes depend on disjoint records. Bits $t \ne t'$ of one
pattern differ for a record value with different bits $t, t'$. For two different blocks $y_1 \ne y_2$ of the same
lane, pick $s'$ with $\langle y_1, s'\rangle \ne \langle y_2, s'\rangle$, set $x(s') = v \notin \{0, 2^{B-1}-1\}$ and
all other records to 0. Then the two patterns are $v$ and $\bar v$ (Lemma 3), which differ in every bit.

**Kind 4 (static duplicate reads).** The 8 addresses are pairwise distinct on every execution (§2.4).

**Kind 5.** The scheme is perfect, and every counted gate is observable (kind 3 below), so no subcircuit only adds
error or leakage.

**Kind 3 (removable gates or reads).** Every read feeds answer outputs and the 8 blocks differ, so no read is
removable. The answer circuit's 6 NOT gates feed only read addresses: they are exempt from absorption, and no
$\bar q_t$ is constant or equal to another wire. The reference circuits ($M$ for lane selection, output selection and
split download) are exempt. The remaining gates are those of the preprocessing lane circuits and of the client core
minus its output multiplexer. For these we use mechanical certificates at the listed parameters, computed by
`costs.py`: `certify_pre1` and `certify_pre2` run inside the `size` run, and `certify_client` runs inside the `small_case_test` run (each is also a separate mode).

**Definition (certificate).** For a circuit with counted gate set $G$ and a list of honest executions (arbitrary
databases; for the client, also index and coins), bit-sliced evaluation checks:
(a) every $g \in G$ takes both values;
(b) the wires of $G$, together with every circuit input that $G$ reads (and, for the client, all $\rho$, coin and
answer-word inputs), are pairwise neither equal nor complementary on the list;
(c) for each $g \in G$ with inputs $a, b$, and each $r \in \{0, 1, a, \bar a, b, \bar b\}$, some listed execution has
$r \ne g$ while complementing $g$ provably changes a circuit output (the observability criteria below).

**Lemma 8 (what a certificate proves).** (a) shows no gate equals a constant on all valid executions. (b) shows no
gate equals another existing wire or its negation on all valid executions. (c) shows that connecting the consumers
of $g$ to any $r \in \{0,1,a,\bar a,b,\bar b\}$ changes an output on some valid execution. On that execution the
replacement changes only $g$'s value ($a, b$ are non-descendants of $g$), and that change is observable. This also
excludes any gate whose contribution cancels or is masked identically: such a gate would fail (c) with $r = 0$ or
$r = 1$. There are no dead gates (only gates reaching outputs are counted) and no NOT gates. This is exactly the
reviewer's kind-3 list and the checker's single-gate scan set.

**Observability criteria.**
*Client.* Complement $g$, re-evaluate downstream, and compare $q_2$ and the whole vector $Sv$. $Sv$ and $q_2$ do not
depend on $c$, and for every (database, lane, $\rho$, $z$) the executions with all $c \in [0, B-1)$ are valid. So a
change of $Sv_c$ changes the output on the execution whose index has that $c$.
*Preprocessing* (Lemma 9). Complementing a gate of the butterfly at stage $k$ changes only that butterfly's
descendants. `certify_pre` asserts that gates leave a butterfly only as its output words. If the residue of one of
its two output words changes ($k < 5$), or a pattern changes ($k = 5$, where the words are stored outputs), then a
stored output bit changes. *Proof.* Later stages apply Lemma 1 to arbitrary patterns (no shortcut after stage 0), so
they act on residue vectors by the linear map $\bigotimes [[1,1],[1,-1]]$. That map has determinant a power of $\pm 2$
and is invertible modulo odd $M$. A changed residue vector therefore stays changed, some final residue differs, and
so does its pattern. ∎ The certificate uses only residue changes for $k < 5$. A change between $0\cdots0$ and
$1\cdots1$ has the same residue and is not counted, which is conservative.

**Lemma 10 (lanes).** $DS_j$'s preprocessing circuit is $m_w$ copies of the certified lane circuit on disjoint record
sets, so every lane circuit is certified. Take $g$ in lane $\ell$ and $h$ in lane $\ell' \ne \ell$. Fix lane $\ell'$
and vary lane $\ell$: $g$ takes both values by (a) while $h$ stays fixed, so $g \not\equiv h, \bar h$. Observability
within a lane is unaffected by other lanes.

**Lemma 11 (client with lane multiplexers).** Each core gate $g$ computes $G(\rho, z, x_\lambda)$, a function of the
selected lane $\lambda$'s records only, and the same function for every $\lambda$. (a) and (c) transfer from the core,
because the multiplexers deliver exactly the selected words. For (b), take another wire $h$. If $h$ is a core wire,
restricting to executions with a fixed $\lambda$ gives the core's distribution (all databases), so the core
certificate separates them. If $h$ is a block input of lane $\ell$, choose $\lambda \ne \ell$: with
$(\rho, z, x_\lambda)$ fixed, $g$ is constant and $h$ takes both values. If $h$ is internal to a multiplexer tree at a
level below the top, it depends only on a group $G_h$ of at most $m_w/2$ lanes and on low lane bits. Choose
$\lambda \notin G_h$ with the relevant low bit equal to 1. Then $h$ (an XOR of bits of two distinct lanes of $G_h$,
the AND of a select bit with it, or a bit of one lane of $G_h$) takes both values while $g$ is constant. If $h$ is a
top-level XOR or AND, it involves lane $\lambda \oplus 2^{\log m_w - 1}$. Choose $\lambda$ with top bit 1 and vary
that other lane. The tree outputs are the core's leaf inputs, which the core certificate covers. So no core gate
equals, or is complementary to, any wire of the production client. ∎

**Certificate results at the listed point** (`costs.py` output; deterministic seeds):

| circuit | samples | counted gates | wires compared | constant | equal/complementary pairs | own-input removable |
|---|---|---|---|---|---|---|
| lane, server 1, $B=32$ | 8,512 | 75,968 | 77,952 | 0 | 0 | 0 |
| lane, server 2, $B=32$ | 8,512 | 76,944 | 78,928 | 0 | 0 | 0 |
| client core minus $M(31,1)$, $B=32$ | 3,953 | 3,021 $= 16 + 3095 - 90$ | 3,545 | 0 | 0 | 0 |

The preprocessing samples are the all-zero and all-maximal databases, 62 seeded databases, and about 8,400 targeted
databases. In a targeted database, every butterfly of a chosen stage has its sum or difference adder hit an
end-around increment chain of a prescribed length $L \in [0, B)$, with lengths varied across butterflies (about
29,000 realised events per server). These are solved exactly from the records through the inverse transform and
verified against the integer model. The client samples are 2,048 seeded executions, executions whose selected record
has long runs of trailing zeros or ones, and zero-database executions that include case (d) of Lemma 7.

## 7. Cost script and small-case tests

`costs.py` is standard-library Python, exact and deterministic. It exposes `native_points()` and
`small_case_test()`, and a stdin JSON entrypoint with modes `small_case_test` (tests and client certificate) and
`size` (native points, nominated direct sum, and both preprocessing certificates, run in parallel). The counts come from the builders `build_pre_lane` and `build_client`, which implement §2.2–2.5 line
by line, and from $M$ and $W, S, \dots$ as in §5. `small_case_test` runs the same builders at small parameters:

* preprocessing on every database at $m = 3$, $B \in \{2, 4\}$, both servers, against `wht_int` (patterns);
* the full protocol (preprocessing circuits → reads → client circuit) on every database, index and coin value at
  $m = 3$, $(B, m_w) \in \{(2,1),(2,2),(4,1)\}$; on every index and coin value for six databases at $m = 7$, $B = 4$;
  and on seeded executions at $(m, B, m_w) \in \{(3,2,4), (7,4,2), (7,32,2)\}$; each checked against $x_i$ and $q_2$
  against its formula;
* the count identities and closed forms of §5.2, and $M(k, b) = 3(k-1)b$ for `mux_tree`.

Branch coverage: both stage-0 complement patterns of server 2, the `mixed` shortcut (server 1 difference adders,
server 2 both adders), $m_w = 1$ and $m_w > 1$, an output multiplexer with $B-1 > 1$ leaves, and all loops of the
$m = 7$ builders are exercised at $m = 7$.

## 8. Relation to published and prior constructions; what is new

* Two-server PIR from the Walsh–Hadamard transform of the database, with the client combining a few transform
  coefficients, is a known family (Hadamard or "half-cube" style schemes). Submission 7f8967c6 (aeh4, archive commit 46e4cbf; in review, not yet promoted) gave a
  form in this model: one's-complement arithmetic in $\mathbb Z_{2^B-1}$ with lanes, the final-stage trick
  $d_1 = t_0 \vee (P_{B-1} \wedge Q_{B-1})$ (Lemma 7 here), and the split-download primitive. We reuse those three
  elements and prove them again here.
* The quadratic-phase idea (server 2 stores the transform of $\varphi \cdot x$ with
  $\varphi = (-1)^{|S|/2}$, so the off-target terms cancel) comes from the qp-wht submissions on this track
  (first 29985074, latest 682d5dcb). Those used large $m$ and were rejected because their no-padding arguments at production widths
  were incomplete.
* New here: (i) the exact identity $Y = 2(m+1)x(s^*)$ for $m \in \{3,7\}$ (Lemma 4), with the $D = 4$ cancellation
  that makes $m = 7$ work with only 8 reads per server; (ii) small lanes ($B = 32$, $m_w = 1024$), so each server
  reads 8 blocks for $64 m_w (B-1)$ database bits, giving $W/n \approx 0.129$ at $S \approx 1.03\,n$; (iii) no-padding
  proved by mechanical certificates at exactly the listed parameters (Lemmas 8–11), which the reviewer can rerun in
  the sandbox.
