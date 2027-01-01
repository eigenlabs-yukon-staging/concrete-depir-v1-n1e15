# Krawtchouk-weighted quadratic-phase Hadamard PIR qp11 over $\mathbb Z_{2^B-1}$ with 32-bit lanes, plus split download

Rules: `rules.md` revision 6.4. Grid size of this track: $n = 10^{15}$. Block width $w = 32768$.
All gate counts are exact. Each one is either a closed form or a procedure-defined count (rules §3, §8) of a circuit
that `costs.py` builds. Every procedure-defined count is also asserted against a closed form (§5.2).

## 0. Theorem and listed points

**Schemes.** A scheme $\mathrm{qp}(m, r, g)$ has an odd $m \ge 3$, $d = m - 1$, $N = 2^d$, a read radius $r \ge 1$,
and layer coefficients $g = (g_0, \dots, g_r)$ with each $g_k = \pm 2^{t_k}$. Let
$\mathcal E = \{e \in \{0,1\}^m : |e| \le r\}$ and
$f(D) = \sum_{k \le r} g_k K_k(D; m)$, where $K_k$ is the Krawtchouk polynomial. The scheme is *admissible* if
$f(D) = 0$ for every $D \equiv 0 \pmod 4$ with $0 < D \le m$, and $f(0) = 2^{t}$ is a power of two. The scored
instance is qp11; the theorem also covers qp7 (run by the same builders in the tests):

* $\mathrm{qp7} = \mathrm{qp}(7, 1, (1, 1))$: $|\mathcal E| = 8$, $f(0) = 8$, $f(4) = 0$ (our submission 96c7263e).
* $\mathrm{qp11} = \mathrm{qp}(11, 2, (-2, 1, 1))$: $|\mathcal E| = 1 + 11 + 55 = 67$, with
  $f(D) = -2 + (11 - 2D) + \tfrac{(11-2D)^2 - 11}{2}$. Then $f(0) = 64$, $f(4) = -2 + 3 - 1 = 0$ and
  $f(8) = -2 - 5 + 7 = 0$.

**Theorem.** Let $(m, r, g) \in \{\mathrm{qp7}, \mathrm{qp11}\}$. Let $B \in \{4, 8, 16, 32\}$ and
let $m_w = w/B$. The two-server scheme $\mathrm{qp}(m,r,g)_B$ of §2 has perfect correctness and perfect privacy
($\varepsilon_c = \varepsilon_p = 0$). Its database size is $n_0 = N m_w (B-1)$. Its exact per-server quantities
($j = 1, 2$) are

$$S_j = Nw,\quad R_j = B_j = |\mathcal E|,\quad U_j = C_{a,j} = |\mathcal E|\,w,\quad G_{A,j} = C_{q,j} = d,\quad G_{P,j} = m_w\, G_{\text{lane},j}(B),$$

$$G_{\text{lane},1}(B) = 2^{d-1}(11B - 18) + (d-1)\,2^{d-1}(13B - 8),\qquad G_{\text{lane},2}(B) = G_{\text{lane},1}(B) + 2^{d-2}(2B - 3),$$

and its client gate counts are

$$G_Q = 3d - 2,\qquad G_R = G_{\text{core}}(B) + 2|\mathcal E|\, M(m_w, B),\qquad G_{\text{core}}(B) = 12|\mathcal E|B + 2|\mathcal E| + 4d - 17 - 2\,[g_0 < 0].$$

Here $M(k,b) = 3(k-1)b$ is the reference multiplexer of rules §5. $G_{\text{lane},j}$ is the procedure-defined count of
`build_pre_lane(m, B, j)`, and $G_{\text{core}}$ and $G_Q$ are procedure-defined counts of `build_client(scheme, B, 1)`
(reconstruction part, including the reference output multiplexer $M(B-1,1)$, and query part). Explicitly:

| | $G_{\text{lane},1}$ | $G_{\text{lane},2}$ | $G_Q$ | $G_{\text{core}}$ | $G_R$ |
|---|---|---|---|---|---|
| qp7 | $2432B - 1856$ | $2464B - 1904$ | 16 | $96B + 23$ | $48w + 48B + 23$ |
| qp11 | $65536B - 46080$ | $66048B - 46848$ | 28 | $804B + 155$ | $402w + 402B + 155$ |

§5 derives the closed forms. `small_case_test` asserts them by building the circuits (qp7 at
$B \in \{4, 8, 16, 32\}$, qp11 at $B \in \{4, 8, 16\}$), and `point_qp` asserts them at the listed $B = 32$.

**Split download** ($\mathrm{sd}$, as in submission 7f8967c6): $n_0 = 2w$. On each server $S_j = w$, $R_j = B_j = 1$,
$U_j = w$, $G_{A,j} = G_{P,j} = C_{q,j} = 0$, $C_{a,j} = w$. On the client $G_Q = 0$ and $G_R = M(2w, 1) = 6w - 3$.
Perfect correctness and perfect privacy.

**Listed native points (`costs.py` `native_points()`):**

| id | $n_0$ | $S_j$ | $R_j=B_j$ | $U_j = C_a$ | $G_{A,j} = C_q$ | $G_{P,1}$ / $G_{P,2}$ | $G_Q$ | $G_R$ |
|---|---|---|---|---|---|---|---|---|
| `qp11_B32` | 32,505,856 | 33,554,432 | 67 | 2,195,456 | 10 | 2,100,297,728 / 2,116,288,512 | 28 | 13,185,755 |
| `split_download` | 65,536 | 32,768 | 1 | 32,768 | 0 | 0 / 0 | 0 | 196,605 |

Here $m_w = 1024$, $G_{\text{lane},1}(32) = 2{,}051{,}072$, $G_{\text{lane},2}(32) = 2{,}066{,}688$ and
$G_{\text{core}}(32) = 25{,}883$.

**Nominated direct sum at $n = 10^{15}$** (largest $a$, then smallest $b$, with $S \le n$): $a = 28{,}899{,}221$
copies of `qp11_B32` plus $b = 924{,}775{,}447$ copies of `split_download`. Coverage is
$1{,}000{,}000{,}000{,}032{,}768 \ge n$ and $S = 999{,}999{,}987{,}744{,}768$.

**Headline candidates at $n = 10^{15}$** (computed by the protected checker `depir_point` from the listed points):

| candidate | W | S | C | L | P |
|---|---|---|---|---|---|
| copies of `qp11_B32` (claimed) | 67,540,631,038,608 | 1,032,258,077,065,216 | 67,540,323,401,738 | 405,241,940,423,774 | 66,137,097,578,217,472 |
| direct sum qp11 + sd ($S \le n$) | 93,750,298,979,282 | 999,999,987,744,768 | 93,750,009,987,082 | 562,500,059,935,897 | 62,159,089,395,793,920 |

So $W \approx 0.0675\,n$ at $S \approx 1.032\,n$, and $W \approx 0.0938\,n$ at $S \le n$.

The cost theorem, correctness and privacy hold for every $B \in \{4, 8, 16, 32\}$; this is exactly the range on which
`costs.py` builds the circuits and asserts the closed forms (qp7 at all four, qp11 at $B \le 16$ in
`small_case_test` and at $B = 32$ in `size`). The builder asserts $B \le 32$ and stores node ids in 64-bit arrays. No padding (§6) is proved for the listed
point `qp11_B32` and for `split_download`. Part of that proof is a set of mechanical certificates that `costs.py`
computes at exactly the listed parameters.

## 1. Conventions

* $M = 2^B - 1$. A *pattern* is a $B$-bit word $a = \sum_j a_j 2^j \in [0, 2^B-1]$. Its *residue* is $a \bmod M$.
  Both $0$ and $2^B - 1$ have residue $0$. The bitwise complement $\bar a = 2^B - 1 - a$ has residue $-a \bmod M$.
  Cyclic rotation left by $t$ bits multiplies the residue by $2^t$.
* For $s' \in \{0,1\}^d$, let $\pi(s')$ be its parity and $S = (\pi(s'), s') \in \{0,1\}^m$: a bijection from
  $\{0,1\}^d$ onto the even-weight half cube $E_m$. Coordinate $0$ of $S$ is the parity coordinate; coordinate
  $t + 1$ is bit $t$ of $s'$. $\chi_v(S) = (-1)^{\langle v, S\rangle}$.
* $\varphi(s') = (-1)^{|S|/2}$, the quadratic phase on $E_m$. Note $\varphi(0) = +1$ and $\varphi(2^k) = -1$ for every
  $k$ (then $|S| = 2$).
* A vector $e = (e_0, e') \in \{0,1\}^m$ acts on an address $q \in \{0,1\}^d$ by
  $\mathrm{addr}(q, e) = q \oplus e' \oplus e_0 1^d$ (`addr_of`). Since $\chi_{1^m} \equiv 1$ on $E_m$,
  $\chi_{(0, \mathrm{addr}(q,e))}(S) = \chi_{(0,q)}(S)\,\chi_e(S)$ for every $S \in E_m$.
* Circuits are built by the literal builder of `costs.py`. A literal is a wire or its negation. Negated inputs are
  absorbed into gate tables. Constants, repeated inputs and one-argument tables are folded. Each stored gate is
  normalised so that $f(0,0) = 0$, and identical gates are merged. No circuit here contains a NOT gate
  (`output_nots` is $0$). The gate count is the number of stored gates that feed an output. The multiplexer is the
  reference $\mathrm{MUX}(s,a,b) = a \oplus (s \wedge (a \oplus b))$, and `mux_tree` is line for line the reference
  `build_mux_tree`.

## 2. The scheme $\mathrm{qp}(m, r, g)$

The builders take the scheme as a parameter. The small-case tests run the same code on the instances
$(3, 1, (1,1))$ and $(3, 2, (-2, 1, 1))$ (both admissible: $f(0) = 4$). Everything scored uses qp7 or qp11.

### 2.1 Index, records and layout

The database $x \in \{0,1\}^{n_0}$ forms $m_w$ **lanes** of $N$ **records** of $B-1$ bits each. Index $i$ is split
by wiring alone (0 gates), since $N m_w$ is a power of two:

$$i = \rho + N\ell + N m_w c, \qquad \rho \in [0,N),\ \ell \in [0,m_w),\ c \in [0, B-1).$$

The record $x_\ell(\rho) \in [0, 2^{B-1})$ has bit $c$ equal to $x_i$.

**Server data structures.** $DS_j$ has $N$ blocks. Block $y' \in [0,N)$ occupies bits $[y'w, (y'+1)w)$. Inside it,
lane $\ell$ occupies bits $[\ell B, (\ell+1)B)$ and holds the pattern $T^{(\ell)}_j(y')$, LSB first. So $S_j = Nw$ and
every position is a pattern bit (no gaps, headers or tails). The patterns have residues

$$T_1^{(\ell)}(y') \equiv \sum_{s'} (-1)^{\langle y', s'\rangle} x_\ell(s'), \qquad
T_2^{(\ell)}(y') \equiv \sum_{s'} (-1)^{\langle y', s'\rangle} \varphi(s')\, x_\ell(s') \pmod M,$$

and their exact patterns are defined by the recursion of §2.2.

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

`build_pre_lane` stores gates in compact arrays and clears its hash-consing memo after each butterfly. Distinct
butterflies have distinct input words, so no gate of one can coincide with a gate of another, and the reset only
saves memory. The integer model `wht_int` runs the same recursion on patterns, with
$\mathrm{ocadd}(a,b) = a + b$ if $a + b < 2^B$, else $a + b - 2^B + 1$, and $\bar v = 2^B-1-v$.

### 2.3 Query (client; inputs: index $i$, coins $z \in \{0,1\}^d$)

```
par_0 = rho_0;  par_j = par_{j-1} XOR rho_j (j = 1..d-1);   p = par_{d-1}         # parity of rho
t_j = rho_j XOR p  (j = 0..d-2);   t_{d-1} = par_{d-2}                  # = rho_{d-1} XOR p
q1 = z;   q2 = z XOR t              # i.e. q2 = z XOR rho XOR (p ? 1^d : 0)
```

That is $(d-1) + (d-1) + d = 3d - 2$ gates. The client keeps $i$, $z$ and the wires $par_j$ as state.

### 2.4 Answer (server $j$ on query $q \in \{0,1\}^d$)

The answer circuit computes $\bar q_t$ for $t < d$ ($d$ NOT gates, each feeding only read addresses) and reads, for
each $e \in \mathcal E$ in the order of `reads_of` (by weight, then lexicographically), the block
$\mathrm{addr}(q, e) = q \oplus e' \oplus e_0 1^d$ (wires of $q$, some replaced by their negations). The answer is the
concatenation of the $|\mathcal E|$ blocks. So $R_j = |\mathcal E|$, $G_{A,j} = d$ and $C_{a,j} = |\mathcal E| w$.

*Distinct addresses.* $\mathrm{addr}(q,e) = \mathrm{addr}(q,f)$ means $e' \oplus f' = (e_0 \oplus f_0) 1^d$. If
$e_0 = f_0$ this gives $e = f$. Otherwise $|e'| + |f'| \ge d$, but $|e'| + |f'| \le 2r < d$ for qp7 ($2 < 6$) and
qp11 ($4 < 10$). So the $|\mathcal E|$ addresses are pairwise distinct on every execution, $B_j = |\mathcal E|$, and
every read-output wire is an answer output, so $U_j = |\mathcal E| w$. (The test instance $(3,2,(-2,1,1))$ has
coinciding addresses; this does not affect its correctness, and it is not scored.)

### 2.5 Reconstruct (`build_client(scheme, B, m_w)`)

```
e2    = AND(rho_0, rho_1) XOR  XOR_{j=2..d-1} AND(par_{j-1}, rho_j)    # C(|rho|, 2) mod 2
sigma = e2 XOR p                                                     # 1 iff |rho| mod 4 in {1, 2}
kappa = XOR_j AND(z_j, rho_j)                                         # <z, rho> mod 2
ks    = kappa XOR sigma
nu-coordinates: nuc_0 = p, nuc_{t+1} = rho_t                          # the coordinates of S* = (p, rho)
sg_j[0] = kappa (j = 1), ks (j = 2);  for e != 0 in read order:  sg_j[e] = XOR(sg_j[e minus its top coordinate], nuc_top)
for each read e (with g_|e| = (-1)^neg 2^t) and server j:
    word = M(m_w, B)(lanes of block e of a_j; select lane ell)       # reference mux; omitted if m_w = 1
    word = rotate_left(word, t)                                      # wiring
    leaf = word XOR (sg_j[e] XOR neg)  (bitwise; the constant neg is absorbed)      # B gates
queue = the 2|E| leaves in order (e, server 1), (e, server 2), e in read order
while |queue| > 2:                                                   # cyclic carry-save adders
    X, Y, Z = pop 3 from the front
    S_t = X_t XOR Y_t XOR Z_t;   C_{(t+1) mod B} = OR(AND(X_t,Y_t), AND(X_t XOR Y_t, Z_t))
    push S, C to the back
(P0, Q0) = queue;  P = rotate_right(P0, rot), Q = rotate_right(Q0, rot),  rot = log2 f(0)   # wiring
tt = (P + Q) mod 2^B by ripple carry
d1 = tt_0                                  if g_0 < 0   (qp11; Lemma 12)
d1 = OR(tt_0, AND(P_{B-1}, Q_{B-1}))       otherwise    (qp7)
Sv_{1..B-1} = tt_{1..B-1} + d1 by an incrementer (XOR / AND chain, carry out dropped)
out = M(B-1, 1)(Sv; select c)                                        # reference mux
```

For qp7 this is the circuit of submission 96c7263e up to the read order (same gate counts). For qp11,
$\mathrm{rot} = 6$.

### 2.6 Split download

Server 1 stores $X_0 = x[0, w)$ and server 2 stores $X_1 = x[w, 2w)$, one block each. Queries are empty. Each server
returns its block. The client outputs $M(2w, 1)$ applied to $X_0 \| X_1$ with the 16 index wires, which gives $x_i$.

## 3. Correctness (perfect)

**Lemma 1 (one's-complement adder).** For any patterns $a, b$, `OCADD` without the `mixed` shortcut outputs
$r = \mathrm{ocadd}(a, b)$, so $r \equiv a + b \pmod M$.
*Proof.* The ripple pass gives $s = (a+b) \bmod 2^B$ and $co = [a + b \ge 2^B]$. If $co = 1$ then
$s = a + b - 2^B \le 2^B - 2$, so the incrementer computes $s + co$ without overflow, and
$a + b - 2^B + 1 \equiv a + b$. ∎

**Lemma 2 (the `mixed` shortcut).** If one operand has top bit the constant 1 and the other the constant 0, then
whenever $co = 1$ the low $B-1$ bits of $s$ are not all ones, so the incrementer carry into bit $B-1$ is 0.
*Proof.* Say $a < 2^{B-1} \le b$. $co = 1$ means $a + b \ge 2^B$, and $s = a + b - 2^B \le a - 1 \le 2^{B-1} - 2$. ∎
The shortcut can fire only in stage 0 (later words have no constant bits).

**Lemma 3 (preprocessing).** The preprocessing circuit outputs exactly the patterns of `wht_int`, with the residues
of §2.1.
*Proof.* By Lemmas 1–2 each butterfly maps $(u, v)$ to $(\mathrm{ocadd}(u,v), \mathrm{ocadd}(u, \bar v))$, with
residues $u + v$ and $u - v$. The $d$ stages form the radix-2 fast Walsh–Hadamard transform, and
$\text{word}_0[s] \equiv x(s)$ (server 1) or $\varphi(s)x(s)$ (server 2). `small_case_test` checks pattern equality
on every database at $m = 3$, $B \in \{2,4\}$ and through the end-to-end protocol tests at $m \in \{7, 11\}$; the
lane certificates check it on 4 random databases at the listed parameters, and the butterfly templates check
$(\mathrm{ocadd}(u,v), \mathrm{ocadd}(u,\bar v))$ on all their sample pairs. ∎

**Lemma 4 (generalised quadratic-phase identity).** Fix a lane, a target $s^* = \rho$ with $S^* = (p, \rho) \in E_m$,
and coins $z$. Let $u_e, v_e$ be the residues that servers 1 and 2 return for read $e \in \mathcal E$. Let
$\nu_e = \langle e, S^*\rangle$, $\kappa = \langle z, \rho\rangle$, $(-1)^\sigma = \varphi(\rho) = (-1)^{|S^*|/2}$. Then, as integers,

$$Y := \sum_{e\in\mathcal E} g_{|e|}\,(-1)^{\kappa+\nu_e}\big(u_e + (-1)^{\sigma} v_e\big) = 2 f(0)\, x(s^*).$$

*Proof.* With $\hat q = (0, z)$: $u_e = \sum_s \chi_{\hat q}(S)\chi_e(S)x(s)$ (§1). Server 2's query is
$(0, q_2) = \hat q \oplus S^* \oplus p 1^m$, so $v_e = \sum_s \chi_{\hat q}(S)\chi_{S^*}(S)\chi_e(S)\varphi(s)x(s)$.
Also $\kappa = \langle \hat q, S^*\rangle$. With $D = |S \oplus S^*|$ (even),
$\sum_{e \in \mathcal E} g_{|e|}(-1)^{\langle e, S \oplus S^*\rangle} = \sum_k g_k K_k(D; m) = f(D)$. So

$$\textstyle\sum_e g_{|e|}(-1)^{\kappa+\nu_e} u_e = \sum_s x(s)\chi_{\hat q}(S\oplus S^*) f(D),\qquad
\sum_e g_{|e|}(-1)^{\kappa+\nu_e} v_e = \sum_s x(s)\chi_{\hat q}(S\oplus S^*) f(D)\varphi(s)\chi_{S^*}(S).$$

For even $S, S^*$, $|S \wedge S^*| = (|S| + |S^*| - D)/2$, so $\varphi(s)\chi_{S^*}(S) = (-1)^{|S^*|/2}(-1)^{D/2}$, and

$$Y = \sum_s x(s)\,\chi_{\hat q}(S\oplus S^*)\, f(D)\,\big(1 + (-1)^{D/2}\big).$$

Terms with $D \equiv 2 \pmod 4$ vanish, terms with $D \equiv 0 \pmod 4$, $D > 0$, vanish by admissibility, and
$D = 0$ means $s = s^*$, with factor $2f(0)$. ∎ `small_case_test` (`test_schemes`) verifies
$\sum_{e} g_{|e|}(-1)^{\langle e, v\rangle} = f(|v|)$ for all $v \in \{0,1\}^m$ and admissibility for all four schemes.

**Lemma 5 (control bits).** The circuit computes $\kappa$, $\sigma = [|\rho| \bmod 4 \in \{1,2\}]$, and
$sg_1[e] = \kappa \oplus \nu_e$, $sg_2[e] = \kappa \oplus \sigma \oplus \nu_e$ for all $e \in \mathcal E$.
*Proof.* $|S^*| = |\rho| + p$. $e_2 = \binom{|\rho|}{2} \bmod 2$, built as $\sum_j \rho_j par_{j-1}$. For
$|\rho| \bmod 4 = 0,1,2,3$, $(e_2, p) = (0,0),(0,1),(1,0),(1,1)$, so $e_2 \oplus p = 1$ iff $|S^*| \equiv 2 \pmod 4$.
$\nu_e = \bigoplus_{c \in e} S^*_c$ and $S^*_0 = p$, $S^*_{t+1} = \rho_t$; the recursion over the top coordinate
builds exactly this (the subset $e$ minus its top coordinate precedes $e$ in read order). ∎

**Lemma 6 (carry-save reduction).** Each step replaces $(X,Y,Z)$ by $(S, C)$ with $S + C \equiv X + Y + Z \pmod M$
($C$ is the majority vector rotated left by one, residue $2\,\mathrm{maj}$). A leaf has residue
$(-1)^{neg}2^{t}(-1)^{sg} \cdot$ (read residue), i.e. $g_{|e|}(-1)^{\kappa + \nu_e}u_e$ or
$g_{|e|}(-1)^{\kappa + \sigma + \nu_e}v_e$. By Lemmas 4–5, $P_0 + Q_0 \equiv Y = 2^{\mathrm{rot}+1}x(s^*)$, and
rotating right by rot leaves $P + Q \equiv 2x(s^*) \pmod M$. ∎

**Lemma 7 (final stage; the final-stage lemma of aeh4, submission 7f8967c6).** Let $P, Q$ be patterns with
$P + Q \equiv 2x \pmod M$, $0 \le x < 2^{B-1}$. Then $Sv_{1..B-1} = x$ for $d_1 = tt_0 \vee (P_{B-1} \wedge Q_{B-1})$;
and also for $d_1 = tt_0$ unless $P = Q = 2^B - 1$.
*Proof.* $0 \le P + Q \le 2M$ and $2x \le M - 1$, so $P + Q \in \{2x, 2x + M, 2x + 2M\}$.
(a) $P + Q = 2x$: $tt = 2x$, $tt_0 = 0$, and $P_{B-1} \wedge Q_{B-1} = 0$ (else $P + Q \ge 2^B$), so $d_1 = 0$, $Sv = x$.
(b) $P + Q = 2x + 2^B - 1$, $x \ge 1$: $tt = 2x - 1$ is odd, $d_1 = 1$, $Sv = (x - 1) + 1 = x$.
(c) the same with $x = 0$: $tt = 2^B - 1$, $d_1 = 1$, $Sv = (2^{B-1}-1) + 1 \bmod 2^{B-1} = 0$.
(d) $P + Q = 2x + 2M$: then $x = 0$ and $P = Q = 2^B-1$; $tt_0 = 0$ and the AND term is 1, so $d_1 = 1$ and $Sv = 0$.
In (a)–(c) the AND term never changes $d_1$. ∎ For qp7, case (d) is reachable (zero database, $\rho = 0$, $z = 3$:
all 16 leaves are $1\cdots1$), so the AND and OR gates are needed there; the qp7 client certificate of 96c7263e
includes these executions.

**Lemma 12 (case (d) is unreachable for qp11).** For qp11, on every execution, $(P, Q) \ne (2^B-1, 2^B-1)$.

*Proof.* (i) *All leaves are $1\cdots1$.* Let $\mathcal Q_\tau$ be the queue after $\tau$ carry-save steps; the last
queue is $(P_0, Q_0)$, and rotation preserves $1\cdots1$. Suppose every word of $\mathcal Q_\tau$ is $1\cdots1$.
$\mathcal Q_\tau$ is $\mathcal Q_{\tau-1}$ without its first three words $X, Y, Z$, followed by $S, C$. Since
$S_t = 1$ and $\mathrm{maj}(X_t, Y_t, Z_t) = C_{t+1} = 1$ for all $t$, $X_t = Y_t = Z_t = 1$. So every word of
$\mathcal Q_{\tau-1}$ is $1\cdots1$. By induction every leaf is $1\cdots1$. As rotation and the sign XOR map
$\{0\cdots0, 1\cdots1\}$ to itself, every read word is a pattern in $\{0, M\}$, and server 1's word for read $e$ is
$0$ exactly when $s_e := sg_1[e] \oplus neg_{|e|} = 1$, server 2's exactly when $s_e \oplus \sigma = 1$.

(ii) *Zero patterns of server 1.* In a butterfly, $\mathrm{ocadd}(u, v) = 0$ iff $u = v = 0$ (a sum $\ge 2^B$ gives
$\ge 1$, and a sum $= M$ gives $M$), and $\mathrm{ocadd}(u, \bar v) = 0$ iff $u = 0$ and $v = M$. So at most one
output of each butterfly is $0$, and either requires its input $u$ (at the position with bit $k$ clear) to be 0.
Hence "position $y$ is 0 after stage $k$" implies "position $y \wedge \overline{2^k}$ is 0 after stage $k-1$", and
this map is injective on zero positions. Composing for stages $d-1, \dots, 1$: every final zero $y$ maps injectively
to a zero at position $y \bmod 2$ after stage 0. After stage 0 an odd position holds
$\mathrm{ocadd}(x_a, \bar x_b)$, which is 0 only if $\bar x_b = 0$, impossible for a record $x_b < 2^{B-1}$. So
server 1 has at most one zero pattern, and only at an even address.

(iii) *Zero patterns of server 2.* The stage-0 inputs are $x_s$ or $\bar x_s$ ($\varphi(s) = -1$), and
$\bar x_s \ne 0$. After stage 0, position $a$ (even) is 0 only if both inputs are 0, so $\varphi(a) = \varphi(a+1) = +1$;
position $a + 1$ is 0 only if $\mathrm{word}_0[a] = 0$, so $\varphi(a) = +1$. Let $T_2(y) = 0$. By (ii)'s tracing,
position $y \bmod 2$ is 0 after stage 0. If $y$ is even this needs $\varphi(1) = +1$, false. So $y$ is odd. If bit
$k \ge 1$ of $y$ is 0, the stage-$k$ output at $y \bmod 2^{k+1}$ is a sum output, so both its inputs are 0, including
the stage-$(k-1)$ word at $2^k + (y \bmod 2^k)$; tracing that one through stages $k-1, \dots, 1$ gives a zero at
position $2^k + 1$ after stage 0, which needs $\varphi(2^k) = +1$, false. So $y = 1^d = N - 1$.

(iv) *Counting signs.* The $|\mathcal E| = 67$ addresses of each server are distinct (§2.4). By (i)–(iii), at most one
$e$ has $s_e = 1$ and at most one has $s_e \oplus \sigma = 1$. If $\sigma = 1$, at most one $e$ has $s_e = 0$, so
$67 \le 2$: impossible. So $\sigma = 0$ and at most one $e$ has $s_e = 1$, where
$s_e = \kappa \oplus [g_{|e|} < 0] \oplus \nu_e$ and $g = (-2, 1, 1)$. If $\kappa = 1$: $s_0 = 0$, and
$s_{\{c\}} = 1 \oplus S^*_c$, so at most one coordinate is outside $S^*$; then all $\ge \binom{10}{2} = 45$ pairs
$\{c, c'\} \subseteq S^*$ have $s = 1$: impossible. If $\kappa = 0$: $s_0 = 1$, so $S^*_c = 0$ for every unit vector,
i.e. $\rho = 0$, $p = 0$, and $q_2 = q_1$. Then read $e = 0$ requires $T_1(q_1) = 0$ and $T_2(q_1) = 0$, so $q_1$ is
even by (ii) and $q_1 = N - 1$ is odd by (iii): impossible. ∎

`small_case_test` (`test_zero_patterns`) checks (ii) and (iii) on every database for
$(d, B) \in \{(1,2),(2,2),(2,3),(2,4),(3,2),(3,3),(4,2)\}$ (135,700 databases). The exhaustive protocol tests of the
instance $(3,2,(-2,1,1))$ run the $d_1 = tt_0$ branch on every input.

**Theorem (correctness).** The lane multiplexers select lane $\ell$. By Lemmas 3–7 and 12, $Sv = x_\ell(\rho)$, and
$M(B-1, 1)$ outputs bit $c$, which is $x_i$. This holds for every database, index and coin value:
$\varepsilon_c = 0$. For the split download, $M(2w,1)$ selects position $i$.

## 4. Privacy (perfect)

Server 1 receives $q_1 = z$, uniform on $\{0,1\}^d$. Server 2 receives $q_2 = z \oplus t(\rho)$, a fixed translate of a
uniform string, hence uniform. Each server's view is its structure (independent of $i$) plus a uniform query, so
$\varepsilon_p = 0$. Split download sends empty queries.

## 5. Costs

### 5.1 Per-server quantities
As in §2.1 and §2.4: $S_j = Nw$, $R_j = B_j = |\mathcal E|$, $U_j = |\mathcal E|w$, $G_{A,j} = C_{q,j} = d$,
$C_{a,j} = |\mathcal E|w$. Per native point $W = w|\mathcal E| + d$: $262{,}150$ (qp7), $2{,}195{,}466$ (qp11).
$P_j = S_j + G_{P,j}$.

### 5.2 Procedure-defined counts and their closed forms ($B \ge 4$)

*Butterflies, stages $1..d-1$.* No constant bits occur. The parity XORs cost $B$ gates, shared by both adders. Each
adder costs $4B - 3$ for the ripple pass (bit 0: $s_0 = p_0$ free, $carry_0$ one AND; other bits XOR, AND, AND, OR)
plus $2B - 1$ for the incrementer. That is $13B - 8$ per butterfly, $2^{d-1}(13B - 8)$ per stage.

*Stage 0.* The top bit of every input word is a constant. With top bits $(0,0)$ the difference adder has mixed top
bits and the sum adder two zero top bits; with $(0,1)$ the other way round. Either way the butterfly folds to
$11B - 18$ gates. With top bits $(1,0)$ or $(1,1)$ it folds to $13B - 21$. Server 1 has $2^{d-1}$ butterflies of the
first kind. Server 2's type is set by $\varphi(2i)$ for the pair $(2i, 2i+1)$; with $i \in \{0,1\}^{d-1}$,
$|S| = 2\lceil |i|/2 \rceil$, so $\varphi(2i) = -1$ iff $|i| \bmod 4 \in \{1, 2\}$. That count is
$\binom51 + \binom52 + \binom55 = 16 = 2^{d-2}$ for $d = 6$ and
$\binom91 + \binom92 + \binom95 + \binom96 + \binom99 = 256 = 2^{d-2}$ for $d = 10$. So
$G_{\text{lane},2} - G_{\text{lane},1} = 2^{d-2}\big((13B - 21) - (11B - 18)\big) = 2^{d-2}(2B - 3)$, and

* qp7: $G_{\text{lane},1} = 32(11B-18) + 160(13B - 8) = 2432B - 1856$, $G_{\text{lane},2} = 2464B - 1904$
  ($75{,}968$ / $76{,}944$ at $B = 32$);
* qp11: $G_{\text{lane},1} = 512(11B-18) + 4608(13B - 8) = 65536B - 46080$, $G_{\text{lane},2} = 66048B - 46848$
  ($2{,}051{,}072$ / $2{,}066{,}688$ at $B = 32$).

*Client core* ($m_w = 1$). Control bits: $e_2$ costs $2d - 3$, $\sigma$ 1, $\kappa$ $2d - 1$, $ks$ 1, signs
$2(|\mathcal E| - 1)$ (one XOR per nonzero $e$ per server): $4d + 2|\mathcal E| - 4$. Leaves: $2|\mathcal E|B$.
Carry-save: $2|\mathcal E| - 2$ adders of $5B$. Final stage: ripple $5B - 6$ (including $tt_{B-1}$), then
$2[g_0 > 0]$ for the AND and OR of $d_1$, then an incrementer of $2B - 3$. Output multiplexer $M(B-1,1) = 3B - 6$.
Total $G_{\text{core}} = 12|\mathcal E|B + 2|\mathcal E| + 4d - 17 - 2[g_0 < 0]$: $96B + 23$ for qp7 ($3{,}095$ at
$B = 32$), $804B + 155$ for qp11 ($25{,}883$ at $B = 32$).

*Lane multiplexers.* The full client is the core with each of its $2|\mathcal E|$ leaf inputs fed by a reference
$M(m_w, B)$ over the $m_w$ lanes of the corresponding answer block. These trees read distinct block wires, so the
builder merges nothing between them and the core, and $G_R = G_{\text{core}} + 2|\mathcal E| \cdot 3(m_w - 1)B$.
`test_count_identity` builds full clients (qp7 at $B = 32$, $m_w \le 16$; qp11 at $B = 8$, $m_w \le 4$ and at $B = 32$,
$m_w \le 2$; and the small
instances) and asserts this identity and $G_Q = 3d - 2$. The full production clients are too large to build inside
the 512 MB sandbox, so the script evaluates the identity (we built the qp7 production client once locally:
$1{,}574{,}423$, equal to the formula).

## 6. No padding (rules §5)

**Kind 1 (unused stored bits).** Every block $y'$ is read by server 1 when $z = y'$ (read $e = 0$), and by server 2
when $z = y' \oplus t(\rho)$. All bits of a read block are answer outputs. Split download reads its only block.

**Kind 2 (ignored or duplicate message bits).** Each query bit is an address bit of every read, and query bits are
independent uniform bits. Two distinct answer bits are never equal on every execution: bits of different lanes depend
on disjoint records; bits $t \ne t'$ of one pattern differ for a record value with different bits $t, t'$; for two
different blocks $y_1 \ne y_2$ of one lane, pick $s'$ with $\langle y_1, s'\rangle \ne \langle y_2, s'\rangle$, set
$x(s') = v \notin \{0, 2^{B-1}-1\}$ and all other records to 0; the two patterns are then $v$ and $\bar v$ (Lemma 3;
up to the common sign $\varphi(s')$ for server 2), which differ in every bit.

**Kind 4 (static duplicate reads).** The $|\mathcal E|$ addresses are pairwise distinct on every execution (§2.4).

**Kind 5.** The schemes are perfect and every counted gate is observable (kind 3), so no subcircuit only adds error
or leakage.

**Kind 3 (removable gates or reads).** Every read feeds answer outputs and the blocks differ, so no read is removable.
The answer circuit's $d$ NOT gates feed only read addresses, are exempt from absorption, and no $\bar q_t$ is constant
or equal to another wire. The reference circuits ($M$ for lane selection, output selection and split download) are
exempt. The remaining gates are those of the preprocessing lane circuits and of the client core minus its output
multiplexer. For these we use mechanical certificates at the listed parameters, computed by `costs.py`.

### 6.1 Certificates

**Definition (certificate).** For a circuit with counted gate set $G$ and a list of honest executions, bit-sliced
evaluation checks: (a) every $g \in G$ takes both values; (b) the wires of $G$, together with every circuit input that
$G$ reads (for the client also all $\rho$, coin and answer-word inputs), are pairwise neither equal nor complementary
on the list; (c) for each $g \in G$ with inputs $a, b$ and each $r \in \{0, 1, a, \bar a, b, \bar b\}$, some listed
execution has $r \ne g$ while complementing $g$ provably changes a circuit output.

**Lemma 8 (what a certificate proves).** (a) no gate is constant on all valid executions; (b) no gate equals another
existing wire or its negation on all valid executions; (c) reconnecting the consumers of $g$ to any
$r \in \{0,1,a,\bar a,b,\bar b\}$ changes an output on some valid execution (on that execution the replacement changes
only $g$'s value, since $a, b$ are not descendants of $g$, and that change is observable). A gate whose contribution
cancels or is masked identically fails (c) with $r = 0$ or $r = 1$. Only gates reaching outputs are counted, and
there are no NOT gates. This is the reviewer's kind-3 list and the checker's single-gate scan set.

**Observability criteria.** *Client:* complement $g$, re-evaluate downstream, and compare $q_2$ and the whole vector
$Sv$. $Sv$ and $q_2$ do not depend on $c$, and all $c \in [0, B-1)$ give valid executions, so a change of $Sv_c$ changes
the output on the execution with that $c$. *Preprocessing* (Lemma 9): complementing a gate of a stage-$k$ butterfly
changes only that butterfly's descendants (`check_isomorphic` asserts that every gate reads only gates of its own
butterfly or the butterfly's input words, so gates leave a butterfly only through its two output words). If the residue of an output word changes ($k < d - 1$), or any pattern bit changes ($k = d-1$, whose
words are stored), a stored output bit changes. *Proof:* later stages act on residue vectors by the linear map
$\bigotimes [[1,1],[1,-1]]$, invertible modulo odd $M$, so a changed residue vector stays changed. ∎ A change between
$0\cdots0$ and $1\cdots1$ at $k < d - 1$ keeps the residue and is not counted, which is conservative.

**Lemma 10 (lanes).** $DS_j$'s preprocessing circuit is $m_w$ copies of the certified lane circuit on disjoint record
sets. For $g$ in lane $\ell$ and $h$ in lane $\ell' \ne \ell$, fix lane $\ell'$ and vary lane $\ell$: $g$ takes both
values while $h$ is fixed. Observability within a lane is unaffected by other lanes.

**Lemma 11 (client with lane multiplexers).** Each core gate $g$ computes $G(\rho, z, x_\lambda)$, a function of the
selected lane's records only, the same for every $\lambda$. (a) and (c) transfer from the core. For (b), let $h$ be
another wire. If $h$ is a core wire, fixing $\lambda$ gives the core's distribution. If $h$ is a block input of lane
$\ell$, choose $\lambda \ne \ell$: $g$ is fixed with $(\rho, z, x_\lambda)$ while $h$ varies. If $h$ is internal to a
multiplexer tree below the top level, it depends on a group $G_h$ of at most $m_w/2$ lanes and on low lane bits;
choose $\lambda \notin G_h$ with the relevant low bit 1, so $h$ varies while $g$ is fixed. If $h$ is a top-level XOR
or AND, it involves lane $\lambda \oplus 2^{\log m_w - 1}$; choose $\lambda$ with top bit 1 and vary that lane. ∎

### 6.2 Lane certificates: butterfly templates plus a global separation pass

A lane of `qp11_B32` has about $2.06$ million gates. Running the own-input ODC check over the whole lane is too slow
for the sandbox, so the certificate (`certify_lane(11, 32, j)`, run inside `size`) has three parts. It uses the fact
that every lane gate belongs to exactly one butterfly.

**Templates.** `bfly_template(B, typ)` builds one butterfly with the same `butterfly` function as the lane builder,
for five types. Type `g` (stages $\ge 1$) has two free $B$-bit input words. Stage-0 type $(p_u, p_v)$ has inputs
$x \| 0$ and $x' \| 0$ for $(B-1)$-bit records, complemented when $p_u$ (resp. $p_v$) is 1. This is exactly how
`build_pre_lane` forms stage-0 words; server 1 uses $(0,0)$, server 2 all four. Their sizes are $13B - 8$,
$11B - 18$ and $13B - 21$ gates (§5.2).

**Lemma R (reachability).** Fix a butterfly at stage $k \ge 1$ with input positions $a$ and $a + 2^k$, in group
$G = \{b, \dots, b + 2^{k+1} - 1\}$, where $b = a - (a \bmod 2^{k+1})$. For every pair of patterns
$(u, v) \in [1, 2^B - 2]^2$ there is a database whose stage-$(k-1)$ words at $a$ and $a + 2^k$ are $u$ and $v$.
At stage 0 every pair of records is a database.
*Proof.* The word at $a$ depends only on the sub-block $S_u = \{b, \dots, b + 2^k - 1\}$, and the word at $a + 2^k$ only
on the disjoint sub-block $S_v = S_u + 2^k$. Its residue is $\sum_{s \in S_u} \epsilon(s)\, x(s)$ with signs
$\epsilon(s) = \chi_f(s)$ (times $\varphi(s)$ for server 2), where $f = a \bmod 2^k$ (Lemma 3). A nonzero residue $t$
has the unique pattern $t$. So it suffices to reach every residue $t \ne 0$ with all other records of $S_u$ zero.
If some $s$ has $\epsilon(s)t \bmod M < 2^{B-1}$, set $x(s) = \epsilon(s) t \bmod M$. Otherwise every sign
$\epsilon_0$ that occurs has $\epsilon_0 t \bmod M \in [2^{B-1}, M-1]$. Take two records of the same sign
($|S_u| \ge 2$), with values $2^{B-1} - 1$ and $\epsilon_0 t - (2^{B-1} - 1) \in [1, 2^{B-1} - 1]$. Do the same
independently on $S_v$. ∎ `realize()` implements this construction. `test_realize` checks it on every instance
(stage, position, side, target) for $d \in \{2,3,4\}$, $B \in \{2,4\}$ and both servers (1,088 instances), comparing
with the integer model.

**Template certificate** (`certify_template`). It runs the certificate (a)–(c) of §6.1 on the template, over input
pairs inside the reachable domain: stage 0, any records; type `g`, $[1, 2^B-2]^2$. The pairs are 1,024 random pairs,
12 pairs for each end-around increment chain length $L \in [0, B)$ in each of the two adders, and pairs with long
ripple-carry propagate runs. A flip counts as observable only if the residue of an output word changes (Lemma 9).
The certificate also checks both output words against $\mathrm{ocadd}$ on every pair.

**Lemma T (transfer).** `check_isomorphic` verifies, for every lane butterfly, that its gates are in one-to-one
correspondence with the template's gates (creation order). Each gate reads the images of the template gate's two
inputs, and its stored table equals the template's table once input and output polarities are absorbed. Its output
literals correspond to the template's. Then, by induction over the gates, every lane gate computes (template
gate) $\oplus$ (a fixed bit) as a function of the butterfly's input words. Hence, at every lane butterfly:
(a) every gate takes both values; (b) no two wires of the butterfly, including its input wires, are equal or
complementary; (c) no gate is replaceable by $0, 1$, an input or an input's negation. Each template witness pair
$(u, v)$ lies in the reachable domain, so Lemma R turns it into an honest database that places $(u,v)$ at this
butterfly. For (c), Lemma 9 turns the witnessed residue change into a change of a stored output bit. ∎

**Global separation pass.** The pairs of wires not covered by Lemma T are those that are neither in one butterfly
nor such that one is an input wire of the other's butterfly. For these, `certify_lane` streams the lane circuit
butterfly by butterfly over $K$ explicit databases, keeping only live words. It keys every wire (record inputs and
gates) by 41 bits of a mixed hash of its $K$-bit sample vector, normalised so that the first sample is 0. Equal or
complementary wires always get equal keys. For every key shared by two uncovered wires, it streams again and compares
the exact vectors; a pair is uncovered-and-inseparable only if those are equal. The databases are:

* 2,048 random databases (sample 0 all-zero, sample 1 all-maximal);
* sparse event databases, zero except for one or two records per sub-block, placed by Lemma R's construction. For
  every stage $k$, in every group, one slot gets an input pair with an end-around increment chain of length $L$ in the
  sum or difference adder, or a long propagate run. Per stage there are $3 \times B$ databases with $L$ rotating over
  the groups, plus 32 each with $L \in \{B-1, B-2\}$ for both adders (the top incrementer gates fire only on chains
  this long). For server 1, the frequency-0 slot is chosen with probability 1/4, because its signs are all $+$ and
  its events need two records. At stage 0 half of the groups get random records instead.

So $K = 2048 + 10 \cdot (96 + 128) = 4{,}288$ at $B = 32$. The pass also checks that no gate is constant on the
samples, that the streamed gate count equals the counted gates and the closed form, and that the stored words of
4 random databases equal `wht_int`.

**Lemma 13 (what the lane certificate proves).** Let a lane certificate pass, with all templates certified, every
butterfly isomorphic to its template, no uncovered inseparable pair and no constant gate. Then the lane circuit
satisfies (a)–(c) of §6.1 over all valid executions. *Proof.* (a) and (c) follow from Lemma T. For (b), a pair of
wires is covered either by Lemma T or by the global pass, which exhibits explicit honest databases on which the two
wires are neither equal nor complementary. ∎ Lemma 10 then lifts this to the $m_w = 1024$ lanes.

**Client certificate** (`certify_client(qp11, 32)`, its own run). The samples are:

* 2,048 seeded executions;
* executions whose selected record has long runs of trailing zeros or ones;
* zero-database executions;
* the executions found by `rare_final_execs`: a deterministic search over 120,000 seeded (database, $\rho$, $z$)
  triples for configurations where column $j = (B - 1 + \mathrm{rot}) \bmod B = 5$ of the last carry-save adder
  (which becomes $P_{B-1}$) has inputs $(0,1,0)$ or $(1,0,1)$ while $P_0 = 0$. These make that column's
  carry-generate gate observable (its flip is observable only if $P_0 = 0$), and they occur with frequency about
  $10^{-4}$. The search finds 4.

**Certificate results at the listed point** (`costs.py` output, deterministic seeds):

| circuit | samples | gates | wires compared | constant | equal/compl. pairs | own-input removable |
|---|---|---|---|---|---|---|
| template `g`, $B = 32$ | 4,790 pairs | 408 | 472 | 0 | 0 | 0 |
| template (0,0) / (0,1), $B = 32$ | 2,932 pairs | 334 | 396 | 0 | 0 | 0 |
| template (1,0) / (1,1), $B = 32$ | 3,316 pairs | 395 | 457 | 0 | 0 | 0 |
| lane, server 1: 5,120 butterflies isomorphic | 4,288 DBs | 2,051,072 | 2,082,816 | 0 | 0 uncovered | (templates) |
| lane, server 2: 5,120 butterflies isomorphic | 4,288 DBs | 2,066,688 | 2,098,432 | 0 | 0 uncovered | (templates) |
| client core minus $M(31,1)$ | 3,936 | 25,821 $= 28 + 25883 - 90$ | 30,129 | 0 | 0 | 0 |

In the lane passes, 48,103 (server 1) and 49,671 (server 2) keys are shared only by pairs that Lemma T covers. No
key needed the exact second pass.

Lemma 12's removal of the AND/OR pair from the final stage is necessary: with them, the qp11 client certificate
reports the OR gate as replaceable by $tt_0$.

## 7. Cost script and small-case tests

`costs.py` is standard-library Python, exact and deterministic. It exposes `native_points()` and `small_case_test()`,
and a stdin JSON entrypoint with three initial runs: `small_case_test` (all tests, about 40 s), `size` (native points,
nominated direct sum, both lane certificates, about 30 s) and `certify_client` (about 55 s). The modes
`certify_lane1` and `certify_lane2` are also available on their own. The counts come from `build_pre_lane` and
`build_client`, which implement §2.2–2.5 line by line. `small_case_test` runs the same builders at small parameters:

* admissibility and the Krawtchouk identity for all four schemes (`test_schemes`); the zero-pattern facts of Lemma 12
  on every database at small $(d, B)$ (`test_zero_patterns`, 135,700 databases); Lemma R's construction on every
  instance at small parameters (`test_realize`, 1,088 instances);
* preprocessing on every database at $m = 3$, $B \in \{2,4\}$, both servers, against `wht_int` (patterns);
* the full protocol (preprocessing circuits → reads at `addr_of` → client circuit):
  * on every database, index and coin value for both instances $(3,1,(1,1))$ and $(3,2,(-2,1,1))$ at
    $(B, m_w) \in \{(2,1),(2,2),(4,1)\}$, and seeded at $(2, 4)$;
  * on every index and coin value for six databases of qp7 at $B = 4$;
  * on seeded executions of qp7 at $(B, m_w) \in \{(4,2),(32,2)\}$ and of qp11 at
    $(B, m_w) \in \{(4,1),(8,2),(32,2)\}$.

  Each output is checked against $x_i$, and $q_2$ against its formula;
* the count identities $G_R = G_{\text{core}} + 2|\mathcal E| M(m_w, B)$ (qp11 at $B = 8$, $m_w \le 4$ and at
  $B = 32$, $m_w \le 2$; qp7 and the small instances), the closed forms of §5.2, and $M(k, b) = 3(k-1)b$ for
  `mux_tree`.

Branch coverage: both stage-0 complement patterns of server 2 and the `mixed` shortcut; $m_w = 1$ and $m_w > 1$;
$r = 1$ and $r = 2$ sign recursions; negative and positive $g_0$ (both final-stage branches) with rotations
$t_k \in \{0, 1\}$; every read weight; all loops of the $m = 7$ and $m = 11$ builders, including the listed $B = 32$.

## 8. Relation to published and prior constructions; what is new

* Two-server PIR from the Walsh–Hadamard transform of the database, with the client combining a few transform
  coefficients, is a known family. Submission 7f8967c6 (aeh4) gave a form in this model: one's-complement arithmetic
  in $\mathbb Z_{2^B-1}$ with lanes, the final-stage trick $d_1 = t_0 \vee (P_{B-1} \wedge Q_{B-1})$ (Lemma 7), and the
  split-download primitive. We reuse those three elements and prove them again here.
* The quadratic-phase idea (server 2 stores the transform of $\varphi \cdot x$, $\varphi = (-1)^{|S|/2}$, so
  off-target terms with $D \equiv 2 \pmod 4$ cancel) comes from the qp-wht submissions on this track (29985074,
  682d5dcb). Our submission 96c7263e introduced qp7 with the $D = 4$ cancellation and small lanes.
* Our submissions 96c7263e (qp7) and de7f253b (qp11 at $B = 8$) precede this one. This submission keeps the qp11
  scheme and its proofs (Lemma 12 included), moves to 32-bit lanes, and replaces the whole-lane certificate with
  butterfly templates, the reachability Lemma R, structural isomorphism and a global separation pass (§6.2). That
  makes no-padding certifiable for 2-million-gate lanes inside the sandbox.
* New overall: (i) weighted read sets $|e| \le r$ with Krawtchouk-designed coefficients $g_k = \pm 2^{t_k}$ that also
  cancel $D = 4, 8$ (Lemma 4). The coefficients are free: a power of two is a rotation and a sign is absorbed. This
  gives 67 reads per server for $1024\, m_w (B-1)$ database bits. (ii) Lemma 12: for $g_0 < 0$ the all-ones
  final-stage case is unreachable, which removes two gates and is required for no padding. (iii) The template-based
  lane certificate. The result is $W/n \approx 0.0675$ at $S \approx 1.032\,n$, and $W/n \approx 0.0938$ at
  $S \le n$ with the split download.
