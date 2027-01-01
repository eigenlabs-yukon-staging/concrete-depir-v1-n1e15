# Krawtchouk-weighted quadratic-phase Hadamard PIR qp19 with 128-bit lanes over $\mathbb Z_{2^{128}-1}$, plus split download: $W = 0.0268\,n$ at $S \le n$

Rules: `rules.md` revision 6.4. Grid size of this track: $n = 10^{15}$. Block width $w = 32768$.
All gate counts are exact. Each one is either a closed form or a procedure-defined count (rules §3, §8) of a circuit
built by `costs.py`. Every procedure-defined count is also asserted against a closed form (§5.2).

## 0. Theorem and listed points

**Schemes.** A scheme $\mathrm{qp}(m, r, g)$ has:
* an odd $m \ge 3$, with $d = m - 1$ and $N = 2^d$;
* a read radius $r \ge 1$;
* nonzero integer layer coefficients $g = (g_0, \dots, g_r)$.

Let $\mathcal E = \{e \in \{0,1\}^m : |e| \le r\}$ and $f(D) = \sum_{k \le r} g_k K_k(D; m)$, where $K_k$ is the
Krawtchouk polynomial. The scheme is *admissible* if $f(D) = 0$ for every $D \equiv 0 \pmod 4$ with $0 < D \le m$, and
$f(0) = 2^{\mathrm{rot}}$ is a power of two.

Write $|g_k| = \sum_{t \in T_k} 2^t$ (binary expansion, so $T_k$ is a set of bit positions). Multiplying a pattern by
$2^t$ is a cyclic rotation, which is free wiring. So a read at weight $k$ enters the client as $|T_k|$ rotated copies
of one sign-corrected word. The number of carry-save leaves is $L_f = 2\sum_{e \in \mathcal E} |T_{|e|}|$.

**The scored instance is**
$$\mathrm{qp19} = \mathrm{qp}(19, 4, (11, -4, -4, 1, 1)),$$
with the following parameters:
* $d = 18$, $N = 262{,}144$.
* $|\mathcal E| = 1 + 19 + 171 + 969 + 3876 = 5036$.
* $f(D) = 11 - 4K_1(D) - 4K_2(D) + K_3(D) + K_4(D)$, with $K_k(D) = \sum_j (-1)^j\binom Dj\binom{19-D}{k-j}$.
* The values of $f$ are
  $(f(0), \dots, f(19)) = (4096, 2310, 1120, 390, 0, -154, -160, -90, 0, 70, 96, 70, 0, -90, -160, -154, 0, 390, 1120, 2310)$,
  so $f(4) = f(8) = f(12) = f(16) = 0$ and $f(0) = 2^{12}$ ($\mathrm{rot} = 12$).
* $T_0 = \{0, 1, 3\}$ ($11 = 8 + 2 + 1$), $T_1 = T_2 = \{2\}$ and $T_3 = T_4 = \{0\}$, so
  $L_f = 2(5036 + 2) = 10{,}076$.

The scheme is that of our submission 3dbcbe07; here it runs with **lane width $B = 128$** ($m_w = 256$ lanes of
127-bit records per block).

**Why $B = 128$.** A lane word has $B$ bits and holds a $(B-1)$-bit record, so a native point stores
$S/n_0 = B/(B-1)$ bits per database bit. A direct sum with split download (which stores half a bit per bit at
$W = 0.5$ per bit) must absorb this slack to reach $S \le n$. The filler fraction is about $2/(B+1)$ of $n$: 6.1% at
$B = 32$, 3.1% at $B = 64$ and 1.6% at $B = 128$. Preprocessing and reads per stored bit are essentially independent of $B$. The client
core grows linearly in $B$, but the lane multiplexers $2|\mathcal E| M(m_w, B) \approx 6|\mathcal E| w$ dominate
$L$ and do not depend on $B$. Our submissions d431439a (qp15 at $B = 256$) and
2ea68f13 (qp19 at $B = 64$) applied the same idea.

The same builders also run the following instances:
* qp15 $= \mathrm{qp}(15, 3, (-3, -3, 1, 1))$, with $|\mathcal E| = 576$, scored in our earlier submissions 338d0434
  ($B = 32$) and d431439a ($B = 256$), and qp19 at $B = 32$ (3dbcbe07) and $B = 64$ (2ea68f13);
* qp11 $= \mathrm{qp}(11, 2, (-2, 1, 1))$, with $|\mathcal E| = 67$, scored in our earlier submission fa91e783;
* qp7 $= (7, 1, (1,1))$;
* the 4-record test instances $(3,1,(1,1))$, $(3,2,(-2,1,1))$, $(3,1,(-1,3))$ and $(3,1,(5,1))$.

The last two have multi-term weights, one with $g_0 < 0$ and one with $g_0 > 0$. All are admissible (`test_schemes`).

**Theorem.** Let $B = 128$ and $m_w = w/B = 256$. The two-server scheme $\mathrm{qp19}_{128}$ of §2 has perfect
correctness and perfect privacy ($\varepsilon_c = \varepsilon_p = 0$). Its database size is
$n_0 = N m_w (B-1) = 8{,}522{,}825{,}728$. Its exact per-server quantities ($j = 1, 2$) are

$$S_j = Nw,\quad R_j = B_j = |\mathcal E| = 5036,\quad U_j = C_{a,j} = |\mathcal E|\,w,\quad G_{A,j} = C_{q,j} = d = 18,\quad G_{P,j} = m_w\, G_{\text{lane},j},$$

$$G_{\text{lane},1} = 2^{d-1}(11B - 18) + (d-1)\,2^{d-1}(13B - 8) = 3{,}872{,}129{,}024,\qquad G_{\text{lane},2} = G_{\text{lane},1} + c_\varphi(d)\,(2B - 3) = 3{,}888{,}709{,}632,$$

where $c_\varphi(d) = \sum_{w' \equiv 1, 2 \ (4)} \binom{d-1}{w'} = 65{,}536$ for $d = 18$. Its client gate counts are

$$G_Q = 3d - 2 = 52,\qquad G_R = G_{\text{core}} + 2|\mathcal E|\, M(m_w, B) = 993{,}998{,}221,$$
$$G_{\text{core}} = 2|\mathcal E|(B+1) + 4d - 4 + 5B(L_f - 2) + 10B - 15 + 2[\text{not tight}] = 7{,}747{,}981,$$

where "tight" means the final stage omits the AND/OR pair (Lemma 12; qp19 is tight, so the last term is 0).
Here $M(k,b) = 3(k-1)b$ is the reference multiplexer of rules §5. The counts come from two builders:
* $G_{\text{lane},j}$ is the procedure-defined count of `build_pre_lane(19, 128, j)`.
* $G_{\text{core}}$ and $G_Q$ are procedure-defined counts of `build_client(qp19, 128, 1)`. $G_{\text{core}}$ is the
  reconstruction part, including the reference output multiplexer $M(B-1,1)$; $G_Q$ is the query part.

The lanes have 3.89 billion gates and are not stored. `lane_sig(19, 128, j)` runs the builder's own loop on word
*patterns*: it builds each of the few distinct butterflies once with the builder's code and adds up their gate counts
(Lemma T', §6.2; run `size`). The result equals the closed form. `small_case_test` checks `lane_sig` against stored
lanes for $m \le 11$. The client core at $B = 128$ (7.7 million gates) is built by run `certify_client`, which
computes its procedure-defined counts $G_Q$ and $G_{\text{core}}$ (§6.3) and asserts that they equal the closed forms.
§5 derives the closed forms. `small_case_test` also asserts them by building the circuits:
* lanes for $m \in \{7, 9\}$ at $B \in \{4,8,16,32\}$, for $m = 11$ at $B \in \{4, 8\}$, and for $m \in \{3,5,7\}$
  at $B \in \{64, 128\}$;
* client cores of qp11, qp15 and qp19 at $B \in \{4, 8, 16, 32\}$, and of qp15 and qp19 at $B = 64$.

**Split download** ($\mathrm{sd}$, as in submission 7f8967c6): $n_0 = 2w$.
* Each server: $S_j = w$, $R_j = B_j = 1$, $U_j = w$, $G_{A,j} = G_{P,j} = C_{q,j} = 0$, $C_{a,j} = w$.
* Client: $G_Q = 0$ and $G_R = M(2w, 1) = 6w - 3$.
* Perfect correctness and perfect privacy.

**Listed native points (`costs.py` `native_points()`):**

| id | $n_0$ | $S_j$ | $R_j=B_j$ | $U_j = C_a$ | $G_{A,j} = C_q$ | $G_{P,1}$ / $G_{P,2}$ | $G_Q$ | $G_R$ |
|---|---|---|---|---|---|---|---|---|
| `qp19_B128` | 8,522,825,728 | 8,589,934,592 | 5,036 | 165,019,648 | 18 | 991,265,030,144 / 995,509,665,792 | 52 | 993,998,221 |
| `split_download` | 65,536 | 32,768 | 1 | 32,768 | 0 | 0 / 0 | 0 | 196,605 |

**Nominated direct sum at $n = 10^{15}$** (largest $a$, then smallest $b$, with $S \le n$): $a = 115{,}512$
copies of `qp19_B128` plus $b = 236{,}684{,}487$ copies of `split_download`.

**Headline candidates at $n = 10^{15}$** (computed by the protected checker `depir_point` from the listed points):

| candidate | W | S | C | L | P |
|---|---|---|---|---|---|
| direct sum qp19_B128 + sd, $S \le n$ (claimed headline) | 26,817,428,929,008 | 999,996,201,861,120 | 26,817,426,849,810 | 160,904,564,979,531 | 115,993,308,716,826,624 |
| copies of `qp19_B128` | 19,362,087,451,112 | 1,007,874,205,548,544 | 19,362,085,339,154 | 116,172,515,915,554 | 117,813,014,312,255,488 |

So $W = C \approx 0.0268\,n$, $L \approx 0.161\,n$ and $P \approx 116.0\,n$ at $S \le n$. Comparison with our other
$S \le n$ direct sums:
* qp19_B64 (2ea68f13): $W \approx 0.0343\,n$, $L \approx 0.206\,n$, $P \approx 114.5\,n$. This submission is 21.8%
  lower on $W$, $C$ and $L$.
* qp15_B256 (d431439a): $W \approx 0.0389\,n$, $L \approx 0.233\,n$, $P \approx 90.9\,n$. This submission is 31%
  lower on $W$, $C$ and $L$.
* qp19_B32 (3dbcbe07): $W \approx 0.0489\,n$.

**Scope of the claims.**
* The cost theorem, correctness and privacy are claimed for $\mathrm{qp19}$ at $B = 128$, the listed point.
* The other instances and lane widths appear only as test instances of the same builders.
* No padding (§6) is claimed for `qp19_B128` and `split_download` in the following scope. Kinds 1, 2, 4 and 5 are
  claimed as stated in rules §5. Kind 3 is claimed as the rules enforce it: the reviewer's list and the protected
  checker's single-gate scan set. So no gate:
  * is dead, or is an absorbable NOT;
  * is constant, or equal or complementary to another existing wire, on all valid executions;
  * can be replaced by $0$, $1$, $a$, $\bar a$, $b$ or $\bar b$ (its own inputs) without changing an output.

  The last item covers every gate whose contribution cancels or is masked off identically. The proof combines lemmas
  with mechanical certificates that `costs.py` computes at exactly the listed parameters.
* **Not claimed:** the stronger property that no gate $g$ can be replaced by an arbitrary other existing wire $w$
  that differs from $g$ (or from $\bar g$) only on executions where $g$ is unobservable. Our certificates show that
  $w \ne \pm g$ as functions, but not this. Rules §5 states that the reviewer need not run a global ODC search and
  that the checker scan uses the set above. We neither claim this property nor know of a gate that has it.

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
  normalised so that $f(0,0) = 0$, and identical gates are merged (hash-consing), except that the client builder
  creates a new node per gate from the sign-corrected words on (§5.2). No circuit here contains a NOT gate
  (`output_nots` is $0$). The gate count is the number of stored gates that feed an output. The multiplexer is the
  reference $\mathrm{MUX}(s,a,b) = a \oplus (s \wedge (a \oplus b))$, and `mux_tree` is line for line the reference
  `build_mux_tree`.

## 2. The scheme $\mathrm{qp}(m, r, g)$

The builders take the scheme as a parameter. The small-case tests run the same code on the 4-record instances
$(3, 1, (1,1))$, $(3, 2, (-2, 1, 1))$, $(3,1,(-1,3))$ and $(3,1,(5,1))$, all admissible, and on qp11 and qp15.
Everything scored uses qp19 at $B = 128$.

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
$e_0 = f_0$ this gives $e = f$. Otherwise $|e'| + |f'| \ge d$, but $|e'| + |f'| \le 2r < d$ for qp19 ($8 < 18$). So the $|\mathcal E|$ addresses are pairwise distinct on every execution, $B_j = |\mathcal E|$, and
every read-output wire is an answer output, so $U_j = |\mathcal E| w$. (Some 4-record test instances have
coinciding addresses; this does not affect their correctness, and they are not scored.)

### 2.5 Reconstruct (`build_client(scheme, B, m_w)`)

```
e2    = AND(rho_0, rho_1) XOR  XOR_{j=2..d-1} AND(par_{j-1}, rho_j)    # C(|rho|, 2) mod 2
sigma = e2 XOR p                                                     # 1 iff |rho| mod 4 in {1, 2}
kappa = XOR_j AND(z_j, rho_j)                                         # <z, rho> mod 2
ks    = kappa XOR sigma
nu-coordinates: nuc_0 = p, nuc_{t+1} = rho_t                          # the coordinates of S* = (p, rho)
sg_j[0] = kappa (j = 1), ks (j = 2);  for e != 0 in read order:  sg_j[e] = XOR(sg_j[e minus its top coordinate], nuc_top)
for each read e (with g_|e| = (-1)^neg sum_{t in T_|e|} 2^t) and server j:
    word = M(m_w, B)(lanes of block e of a_j; select lane ell)       # reference mux; omitted if m_w = 1
    xw   = word XOR (sg_j[e] XOR neg)  (bitwise; the constant neg is absorbed)      # B gates
    for t in T_|e| (increasing):  leaf = rotate_left(xw, t)          # wiring
queue = the L_f leaves in order (e, server 1, t), (e, server 2, t), e in read order
while |queue| > 2:                                                   # cyclic carry-save adders
    X, Y, Z = pop 3 from the front
    S_t = X_t XOR Y_t XOR Z_t;   C_{(t+1) mod B} = OR(AND(X_t,Y_t), AND(X_t XOR Y_t, Z_t))
    push S, C to the back
(P0, Q0) = queue;  P = rotate_right(P0, rot), Q = rotate_right(Q0, rot),  rot = log2 f(0)   # wiring
tt = (P + Q) mod 2^B by ripple carry
d1 = tt_0                                  if tight     (g_0 < 0 or lemma12_count: qp19, qp15, qp11; Lemma 12)
d1 = OR(tt_0, AND(P_{B-1}, Q_{B-1}))       otherwise    (qp7 and the test instances (3,1,(1,1)), (3,1,(5,1)))
Sv_{1..B-1} = tt_{1..B-1} + d1 by an incrementer (XOR / AND chain, carry out dropped)
out = M(B-1, 1)(Sv; select c)                                        # reference mux
```

For qp19, $\mathrm{rot} = 12$ and $L_f = 10{,}076$. For qp15 this is the circuit of 338d0434, and for qp11 that of
fa91e783.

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
on every database at $m = 3$, $B \in \{2,4\}$ and through the end-to-end protocol tests at $m = 11$. The block
certificates check it on 8-record blocks at $B = 128$, and the butterfly templates check
$(\mathrm{ocadd}(u,v), \mathrm{ocadd}(u,\bar v))$ on all their sample pairs. By Lemma T' every lane butterfly
computes its template's function. ∎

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
$D = 0$ means $s = s^*$, with factor $2f(0)$. The argument uses only that the $g_k$ are integers. ∎
`small_case_test` (`test_schemes`) verifies $\sum_{e} g_{|e|}(-1)^{\langle e, v\rangle} = f(|v|)$ and admissibility
for all eight schemes. It checks every $v \in \{0,1\}^m$ for $m \le 11$, and one $v$ per weight for $m \ge 15$: the sum
is invariant under permutations of the coordinates, since $\mathcal E$ and $g_{|e|}$ are.

**Lemma 5 (control bits).** The circuit computes $\kappa$, $\sigma = [|\rho| \bmod 4 \in \{1,2\}]$, and
$sg_1[e] = \kappa \oplus \nu_e$, $sg_2[e] = \kappa \oplus \sigma \oplus \nu_e$ for all $e \in \mathcal E$.
*Proof.* $|S^*| = |\rho| + p$. $e_2 = \binom{|\rho|}{2} \bmod 2$, built as $\sum_j \rho_j par_{j-1}$. For
$|\rho| \bmod 4 = 0,1,2,3$, $(e_2, p) = (0,0),(0,1),(1,0),(1,1)$, so $e_2 \oplus p = 1$ iff $|S^*| \equiv 2 \pmod 4$.
$\nu_e = \bigoplus_{c \in e} S^*_c$ and $S^*_0 = p$, $S^*_{t+1} = \rho_t$; the recursion over the top coordinate
builds exactly this (the subset $e$ minus its top coordinate precedes $e$ in read order). ∎

**Lemma 6 (carry-save reduction).** Each step replaces $(X,Y,Z)$ by $(S, C)$ with $S + C \equiv X + Y + Z \pmod M$
($C$ is the majority vector rotated left by one, residue $2\,\mathrm{maj}$). The leaves of read $e$ have total
residue $\sum_{t \in T_{|e|}} 2^t \cdot (-1)^{neg}(-1)^{sg} \cdot$ (read residue), i.e.
$g_{|e|}(-1)^{\kappa + \nu_e}u_e$ or $g_{|e|}(-1)^{\kappa + \sigma + \nu_e}v_e$. By Lemmas 4–5, $P_0 + Q_0 \equiv Y = 2^{\mathrm{rot}+1}x(s^*)$, and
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
all 16 leaves are $1\cdots1$), which is why the general builder keeps the AND and OR gates unless Lemma 12 applies.

**Lemma 12 (case (d) is unreachable for qp15 and qp19).** For qp15 and qp19, on every execution, $(P, Q) \ne (2^B-1, 2^B-1)$. Hence the tight final stage $d_1 = tt_0$ is correct for them.

*Proof.* (i) *All leaves are $1\cdots1$.* Let $\mathcal Q_\tau$ be the queue after $\tau$ carry-save steps; the last
queue is $(P_0, Q_0)$, and rotation preserves $1\cdots1$. Suppose every word of $\mathcal Q_\tau$ is $1\cdots1$.
$\mathcal Q_\tau$ is $\mathcal Q_{\tau-1}$ without its first three words $X, Y, Z$, followed by $S, C$. Since
$S_t = 1$ and $\mathrm{maj}(X_t, Y_t, Z_t) = C_{t+1} = 1$ for all $t$, $X_t = Y_t = Z_t = 1$. So every word of
$\mathcal Q_{\tau-1}$ is $1\cdots1$, and by induction every leaf is $1\cdots1$. A leaf is a rotation of the
sign-corrected word $xw$ of its read. Rotation and the sign XOR map $\{0\cdots0, 1\cdots1\}$ to itself. So every
read word is a pattern in $\{0, M\}$. Server 1's word for read $e$ is $0$ exactly when $s_e := sg_1[e] \oplus neg_{|e|} = 1$,
and server 2's exactly when $s_e \oplus \sigma = 1$.

(ii) *Zero patterns of server 1.* In a butterfly, $\mathrm{ocadd}(u, v) = 0$ iff $u = v = 0$ (a sum $\ge 2^B$ gives
$\ge 1$, and a sum $= M$ gives $M$). Also $\mathrm{ocadd}(u, \bar v) = 0$ iff $u = 0$ and $v = M$. So at most one
output of each butterfly is $0$, and either one requires the input $u$ (at the position with bit $k$ clear) to be 0.
Hence "position $y$ is 0 after stage $k$" implies "position $y \wedge \overline{2^k}$ is 0 after stage $k-1$", and
this map is injective on zero positions. Composing for stages $d-1, \dots, 1$ maps every final zero $y$ injectively
to a zero at position $y \bmod 2$ after stage 0. After stage 0 an odd position holds
$\mathrm{ocadd}(x_a, \bar x_b)$, which is 0 only if $\bar x_b = 0$; that is impossible for a record $x_b < 2^{B-1}$.
So server 1 has at most one zero pattern, and only at an even address.

(iii) *Zero patterns of server 2.* The stage-0 inputs are $x_s$ or $\bar x_s$ ($\varphi(s) = -1$), and
$\bar x_s \ne 0$. After stage 0, position $a$ (even) is 0 only if both inputs are 0, so $\varphi(a) = \varphi(a+1) = +1$.
Position $a + 1$ is 0 only if $\mathrm{word}_0[a] = 0$, so $\varphi(a) = +1$. Let $T_2(y) = 0$. By (ii)'s tracing,
position $y \bmod 2$ is 0 after stage 0. If $y$ were even this would need $\varphi(1) = +1$, which is false, so $y$
is odd. Suppose bit $k \ge 1$ of $y$ is 0. Then the stage-$k$ output at $y \bmod 2^{k+1}$ is a sum output, so both
its inputs are 0, including the stage-$(k-1)$ word at $2^k + (y \bmod 2^k)$. Tracing that word through stages
$k-1, \dots, 1$ gives a zero at position $2^k + 1$ after stage 0, which needs $\varphi(2^k) = +1$; that is false. So
$y = 1^d = N - 1$.

(iv) *Counting signs.* The addresses of each server are distinct (§2.4). By (i)–(iii), at most one $e$ has
$s_e = 1$ and at most one has $s_e \oplus \sigma = 1$.
* If $\sigma = 1$, at most one $e$ has $s_e = 0$, so $|\mathcal E| \le 2$: impossible.
* So $\sigma = 0$, and at most one $e$ has $s_e = 1$. Here $s_e = \kappa \oplus [g_{|e|} < 0] \oplus \langle e, S^*\rangle$,
  so the number of $e$ with $s_e = 1$ depends only on $\kappa$ and $w = |S^*|$ (even):
  $$\#\{e : s_e = 1\} = \sum_{k \le r}\ \sum_{i \le k} \binom{w}{i}\binom{m-w}{k-i}\,\big[\kappa \oplus [g_k < 0] \oplus i \equiv 1 \ (2)\big].$$
  `lemma12_count` evaluates this for both $\kappa$ and every even $w \le m$, and finds it $\ge 2$ for qp15 and qp19
  (the builder uses the tight stage exactly when this holds or $g_0 < 0$). By hand:
  * qp15, $g = (-3,-3,1,1)$, so $[g_k < 0] = 1$ for $k \le 1$.
    * If $\kappa = 1$: $s_0 = 0$ and $s_{\{c\}} = S^*_c$, so at most one coordinate has $S^*_c = 1$. Then all
      $\ge \binom{14}{2} = 91$ pairs with $S^*_c = S^*_{c'} = 0$ have $s = 1$: impossible.
    * If $\kappa = 0$: $s_0 = 1$, so $s_{\{c\}} = 1 \oplus S^*_c = 0$ for every $c$, i.e. $S^* = 1^{15}$, which has
      odd weight: impossible.
  * qp19, $g = (11, -4, -4, 1, 1)$, so $[g_k < 0] = 1$ for $k \in \{1, 2\}$.
    * If $\kappa = 0$: $s_0 = 0$ and $s_{\{c\}} = 1 \oplus S^*_c$, so $S^*_c = 1$ for all but at most one $c$. Then
      every triple $\{c, c', c''\}$ inside $S^*$ (there are $\ge \binom{18}{3}$) has $s = 1 \oplus 1 \oplus 1 = 1$:
      impossible.
    * If $\kappa = 1$: $s_0 = 1$ is the one exception, so every other $s_e = 0$. Singletons give
      $s_{\{c\}} = S^*_c = 0$ for all $c$, i.e. $S^* = 0$, and then every triple has $s = \kappa = 1$: impossible. ∎

`small_case_test` (`test_zero_patterns`) checks (ii) and (iii) on every database for
$(d, B) \in \{(1,2),(2,2),(2,3),(2,4),(3,2),(3,3),(4,2)\}$ (135,700 databases). The exhaustive protocol tests of the
instances $(3,2,(-2,1,1))$ and $(3,1,(-1,3))$ run the $d_1 = tt_0$ branch on every input. The second of these has a
multi-term weight.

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
$C_{a,j} = |\mathcal E|w$. Per native point $W = w|\mathcal E| + d = 165{,}019{,}666$ (qp19).
$P_j = S_j + G_{P,j}$.

### 5.2 Procedure-defined counts and their closed forms ($B \ge 4$)

*Butterflies, stages $1..d-1$.* No constant bits occur. The parity XORs cost $B$ gates, shared by both adders. Each
adder costs $4B - 3$ for the ripple pass, plus $2B - 1$ for the incrementer. In the ripple pass, bit 0 has $s_0 = p_0$
free and one AND for $carry_0$; every other bit costs XOR, AND, AND, OR. That is $13B - 8$ per butterfly, and
$2^{d-1}(13B - 8)$ per stage.

*Stage 0.* The top bit of every input word is a constant.
* With top bits $(0,0)$, the difference adder has mixed top bits and the sum adder two zero top bits; with $(0,1)$ it
  is the other way round. Either way the butterfly folds to $11B - 18$ gates.
* With top bits $(1,0)$ or $(1,1)$ it folds to $13B - 21$.

Server 1 has $2^{d-1}$ butterflies of the first kind. Server 2's type is set by $\varphi(2i)$ for the pair
$(2i, 2i+1)$. With $i \in \{0,1\}^{d-1}$, $|S| = 2\lceil |i|/2 \rceil$, so $\varphi(2i) = -1$ iff
$|i| \bmod 4 \in \{1, 2\}$. That count is $c_\varphi(d) = \sum_{w' \equiv 1,2\ (4)} \binom{d-1}{w'}$, which for
$d = 18$ is
$$\binom{17}1 + \binom{17}2 + \binom{17}5 + \binom{17}6 + \binom{17}9 + \binom{17}{10} + \binom{17}{13} + \binom{17}{14} + \binom{17}{17} = 65{,}536.$$
So $G_{\text{lane},2} - G_{\text{lane},1} = c_\varphi(d)\big((13B - 21) - (11B - 18)\big) = c_\varphi(d)(2B - 3)$.
For qp19 at $B = 128$:
* $G_{\text{lane},1} = 131{,}072 \cdot 1390 + 17 \cdot 131{,}072 \cdot 1656 = 3{,}872{,}129{,}024$;
* $G_{\text{lane},2} = 3{,}872{,}129{,}024 + 65{,}536 \cdot 253 = 3{,}888{,}709{,}632$.

`lane_sig(19, 128, j)` computes the same numbers by summing the built butterflies over the lane (§6.2).

`lane_closed` implements the general formula, and `small_case_test` checks it against built lanes for
$m \in \{7, 9, 11\}$ and for $m \in \{3, 5, 7\}$ at $B \in \{64, 128\}$. $m = 9$ is a case where $c_\varphi(d) \ne 2^{d-2}$.

*Client core* ($m_w = 1$), gate by gate:
* *Control bits,* $4d + 2|\mathcal E| - 4$ in total: $e_2$ costs $2d - 3$, $\sigma$ 1, $\kappa$ $2d - 1$, $ks$ 1,
  and the signs $2(|\mathcal E| - 1)$ (one XOR per nonzero $e$ per server).
* *Sign-corrected words:* $2|\mathcal E|B$. The $|T_k|$ leaves of one read are rotations of the same XOR outputs,
  so the extra copies cost nothing.
* *Carry-save:* $L_f - 2$ adders of $5B$ gates. From the sign-corrected words on, the builder creates every gate
  with two distinct non-constant inputs as a new node (no hash-consing). The certificate of §6.3(b) shows that these
  gates are pairwise distinct functions at the listed point, so hash-consing would merge nothing.
* *Final stage:* ripple $5B - 6$ (including $tt_{B-1}$), then $2[\text{not tight}]$ for the AND and OR of $d_1$,
  then an incrementer of $2B - 3$.
* *Output multiplexer:* $M(B-1,1) = 3B - 6$.

The total is $G_{\text{core}} = 2|\mathcal E|(B+1) + 4d - 4 + 5B(L_f - 2) + 10B - 15 + 2[\text{not tight}]$. For qp19 at
$B = 128$ this is $1{,}299{,}288 + 68 + 6{,}447{,}360 + 1{,}265 = 7{,}747{,}981$ (the last three terms of the final
stage and the output multiplexer: $634 + 253 + 378 = 1265$). At $B = 64$ it gives 3,879,053 (2ea68f13) and at
$B = 32$ 1,944,589 (3dbcbe07); for qp15 at
$B = 32$ it gives 227,493, and for qp11 $804B + 155$. `small_case_test` checks it against built cores for qp11,
qp15 and qp19 at $B \in \{4,8,16,32\}$, and for qp15 and qp19 at $B = 64$; at $B = 128$ run `certify_client`
computes the procedure-defined count of the built core and asserts it.

*Lane multiplexers.* The full client is the core with each of its $2|\mathcal E|$ read words fed by a reference
$M(m_w, B)$ over the $m_w$ lanes of the corresponding answer block. All copies (rotations) of a multi-term read use the same multiplexer output. These trees read distinct block wires, so the builder merges nothing between them and the core,
and $G_R = G_{\text{core}} + 2|\mathcal E| \cdot 3(m_w - 1)B$. `test_count_identity` builds full clients and
asserts this identity and $G_Q = 3d - 2$, for:
* qp19 and qp15 at $B = 4$, and qp15 at $B = 64$ ($m_w \le 2$);
* qp11 at $B = 8$ ($m_w \le 4$);
* the small instances.

The production client ($m_w = 256$, 994 million gates) is too large to build in the sandbox, so the script
evaluates the identity.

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

**Kind 3 (removable gates or reads), in the enforced scope of §0.** Every read feeds answer outputs and the blocks differ, so no read is removable.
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
there are no NOT gates. This is the reviewer's kind-3 list and the checker's single-gate scan set, the scope claimed
in §0. (c) does not cover replacement by an arbitrary existing wire $w \notin \{a, b\}$ that agrees with $\pm g$ on
every execution where $g$ is observable. (b) excludes only $w = \pm g$ everywhere, so that case is not claimed.

**Observability criteria.** *Client:* complement $g$ and decide whether $q_2$ or the whole vector $Sv$ changes, by exact
re-evaluation or by Lemma O (§6.3). $Sv$ and $q_2$ do not depend on $c$, and all $c \in [0, B-1)$ give valid executions, so a change of $Sv_c$ changes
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

### 6.2 Lane certificates: templates, structural isomorphism, and a separation lemma

A `qp19_B128` lane has about 3.89 billion gates, so it can be neither stored nor evaluated in the sandbox. Every lane
gate belongs to exactly one butterfly, and the certificate uses that: mechanical checks on five template butterflies,
on the five distinct 8-record blocks, and on the structure of every butterfly (Lemma T'), plus Lemma S below.

**Notation.** A butterfly $X$ at stage $k$ has input positions $a$ and $a + 2^k$ (bit $k$ of $a$ clear).
* Its *group* $G(X)$ is the aligned block of $2^{k+1}$ records containing $a$.
* Its *sub-blocks* are the two halves $S_u(X)$ and $S_v(X)$ of $G(X)$.
* For $k \ge 1$, its *frequency* is $f(X) = a \bmod 2^k$.

Its input words $u(X), v(X)$ are the words at positions $a$ and $a + 2^k$ after stage $k-1$. For $k = 0$ they are
the records $x(a), x(a+1)$, as $x \| 0$, complemented where $\varphi = -1$ for server 2. By Lemma 3, for $k \ge 1$
the residue of $u(X)$ is

$$\textstyle\sum_{s \in S_u(X)} \varepsilon_{f}(s)\, x(s), \qquad \varepsilon_f(s) = (-1)^{\langle f, s\rangle}\,\varphi_j(s),$$

where $\varphi_1 \equiv 1$ and $\varphi_2 = \varphi$; the same holds for $v(X)$ on $S_v(X)$. A word with a nonzero
residue is the unique pattern with that residue. A pair of wires is *covered* if both lie among the gates and
input-word bits of one butterfly. Record bits are wires; the constant top bit of a stage-0 word is not.

**Templates.** `bfly_template(B, typ)` builds one butterfly with the lane's own `butterfly` function, for five
types:
* type `g` (stages $\ge 1$), with two free $B$-bit input words;
* stage-0 types $(p_u, p_v)$, with inputs $x \| 0$ and $x' \| 0$, complemented when $p_u$ (resp. $p_v$) is 1.

Their sizes are $13B - 8$, $11B - 18$ and $13B - 21$ gates, and every built gate feeds a template output.

`certify_template` runs the certificate (a)–(c) of §6.1 on input pairs inside the *reachable domain*: any records at
stage 0; $[1, 2^B-2]^2$ for type `g`.
* The pairs are 1,024 random pairs, 12 pairs for each end-around increment chain length $L \in [0, B)$ in each adder,
  and pairs with long ripple-carry propagate runs.
* A flip counts as observable only if the residue of an output word changes (Lemma 9).
* The certificate also checks both outputs against $\mathrm{ocadd}$ on every pair.
* For type `g` it adds 16 *rows* (fixed $u_0$, varying $v$) and 16 *columns* (fixed $v_0$, varying $u$). Each line
  contains random values and, for every $L$, the partner values giving a chain of length $L$ in either adder.
* It checks (L): every gate and every output node is non-constant along some row and along some column.

**Lemma R (reachability, fa91e783).** At a stage-$k \ge 1$ butterfly, every pair $(u, v) \in [1, 2^B-2]^2$ of input
patterns is produced by a database that is zero outside $G(X)$ and has at most two nonzero records in each
sub-block. `realize()` implements the construction, and `test_realize` checks it on 1,088 small instances.

**F1 (two free records).** Let $F$ be a set of at least two records and $S \supseteq F$ a sub-block. Fix all records
outside $F$ arbitrarily. Then every residue $t$ is reached by $\sum_{s \in S} \varepsilon_f(s) x(s)$ by choosing
values in $[0, 2^{B-1}-1]$ for the records in $F$.

*Proof.* Use two records $s_1, s_2 \in F$ and set the others to 0; the target is $t'$, $t$ minus the fixed part.
* Equal signs $\varepsilon$: $x_1 + x_2$ takes every value in $[0, 2^B - 2] = [0, M-1]$.
* Opposite signs: $\varepsilon(x_1 - x_2)$ takes $2^B - 1 = M$ consecutive values.

Either way every residue occurs. ∎

**F2 (two frequencies on one sub-block).** Let $S$ be a sub-block of a stage-$k$ group with $|S| = 2^k \ge 4$, and
let $f \ne f'$ be frequencies in $[0, 2^k)$. Then every pair of targets $(t, t')$ is reached as
$(\sum_S \varepsilon_f x, \sum_S \varepsilon_{f'} x)$.

*Proof.* $S$ is aligned, so $\varepsilon_f/\varepsilon_{f'} = (-1)^{\langle f \oplus f', s\rangle}$ is a nontrivial
character on $S$ ($\varphi$ cancels). It splits $S$ into halves $A$ ($\varepsilon_f = \varepsilon_{f'}$) and $A'$
($\varepsilon_f = -\varepsilon_{f'}$), each with $\ge 2$ records. With $\alpha = \sum_A \varepsilon_f x$ and
$\beta = \sum_{A'} \varepsilon_f x$ the two sums are $\alpha + \beta$ and $\alpha - \beta$. Choose
$\alpha \equiv (t + t')/2$ and $\beta \equiv (t - t')/2$ (2 is invertible modulo odd $M$) by F1 on $A$ and on $A'$. ∎

**Lemma T' (structure, by word patterns).** For a word $u$ (a list of $B$ literals), its *pattern* $\kappa(u)$
records, bit by bit, whether the literal is the constant 0 or 1, and otherwise its polarity and the index of its node
among the distinct nodes of $u$ (numbered by first occurrence). Let $X$ be a lane butterfly with input words
$u = u(X)$, $v = v(X)$, and let $(u', v')$ be words on fresh circuit inputs with the same patterns. Then the gates
that `butterfly(c, u, v)` creates in the lane builder correspond one-to-one, in creation order, to those that
`butterfly(c', u', v')` creates in a fresh circuit. The correspondence extends the map $u' \mapsto u$, $v' \mapsto v$,
preserves each gate's fan-in up to order, preserves its table up to input/output polarity, and maps output literals
to output literals. In particular both create the same number of gates, and their output words have the same patterns.

*Proof.*
1. *No node is shared between $u$ and $v$.* Every non-constant node has nonempty support (inputs do; `gate()`
   creates a node only for two non-constant inputs). A node of a stage-$k$ word at position $a$ depends only on the
   records of the aligned $2^k$-block containing $a$, and the blocks of $u$ and $v$ are disjoint. Within one word,
   $\kappa$ records which bits share a node. So the map from fresh inputs to the nodes of $u, v$ is well defined and
   injective on nodes, and it preserves constants and polarities.
2. *The builder's decisions depend only on the pattern.* `butterfly` and `oc_add` build words from literals with
   `XOR/AND/OR` and literal complementation. Their only other inspection is the `mixed` test, a comparison with the
   constants. `gate()` branches on:
   * the polarity bits of its operands;
   * whether a node is 0;
   * node equality;
   * the order $a > b$, which only transposes the stored table; the projection tests are closed under transposition,
     so the outcome (the node or literal returned) is the same;
   * memo lookups of $(t, a, b)$, i.e. node equality.

   The memo is cleared before each butterfly (in `build_lane_flags`), and `lane_sig` uses a fresh circuit. New nodes
   receive fresh identifiers in both runs.
3. By induction over the sequence of `gate()` calls, the two runs take the same branches, create corresponding nodes
   and return corresponding literals. ∎

**Applying it.** `lane_sig(m, B, j)` runs the loop of `build_lane_flags`: the same stages, positions and stage types
(stage-0 flags). It carries one pattern per word instead of the word itself. For each distinct triple (type,
$\kappa(u)$, $\kappa(v)$) it builds `butterfly` once on fresh inputs realizing the patterns, and checks the result
against the butterfly template of that type with `check_isomorphic`. The check covers:
* gate correspondence in creation order;
* fan-in images;
* tables up to polarity;
* output literals;
* at the final stage, that no output literal needs a NOT gate.

It then records the gate count and the two output patterns. At $m = 19$, $B = 128$:
* server 1 has 5 distinct pattern triples and 3 word patterns;
* server 2 has 9 triples and 4 patterns.

All 2,359,296 butterflies of each lane have an isomorphic pattern triple. The summed counts are 3,872,129,024 and
3,888,709,632, equal to the closed forms (at $B = 32$ the same run gives 3dbcbe07's 952,893,440 and 956,891,136). By Lemma T' every lane butterfly is isomorphic to its template, with gates
reading only their own butterfly's gates and input words, so every lane gate of $X$ computes (template gate)
$\oplus$ (a fixed bit) as a function of $(u(X), v(X))$. The lane's gate count is the sum of the butterfly counts.
`test_lane_sig` checks the count against stored lanes of `build_pre_lane` for $m \in \{3,5,7,9,11\}$ (26 cases,
both servers). At $m = 15$, `lane_sig` reproduces the counts that 338d0434 obtained by building every butterfly
(46,186,496 and 46,436,352).

**Lemma S (separation).** Let $w_1 \ne w_2$ be lane wires forming an uncovered pair. Then some honest databases give
$w_1 = w_2$ and others give $w_1 \ne w_2$.

*Proof.* It suffices to find a set of databases on which one wire is constant and the other takes both values. By
Lemma T', a gate of $X$ is a function of $(u(X), v(X))$. By the template facts, every gate and output node of $X$ is
non-constant on the reachable domain, and for type `g` also along some row and some column (L). For $k \ge 1$,
input words with nonzero residues are exactly the patterns with those residues. Two record bits are trivially
separated, so let $w_1$ be a gate of $X$ at stage $k$. Then $w_2$ is a record bit, or a gate of some $Y \ne X$. Let
$\mathrm{dep}(w_2)$ be $\{s\}$ for a bit of record $s$, or $G(Y)$ for a gate of $Y$. Dyadic groups are nested or
disjoint. The cases are:

* **(A) $\mathrm{dep}(w_2) \cap G(X) = \emptyset$.** Freeze $\mathrm{dep}(w_2)$, which fixes $w_2$. Then realize
  $X$'s template witnesses: at stage 0 the records are set directly, and for $k \ge 1$ use F1 on $S_u(X)$ and
  $S_v(X)$.
* **(B) $w_2$ is a bit of a record $s \in G(X)$.**
  * $k = 0$: $s$ is an input record of $X$, so the pair is covered.
  * $k \ge 2$: say $s \in S_u(X)$. Freeze $x(s)$. Reach any $u(X)$ by F1 on $S_u(X) \setminus \{s\}$ (3 or more
    records), and any $v(X)$ likewise.
  * $k = 1$: block case.
* **(C) $w_2$ is a gate of $Y$ with $G(Y) \subsetneq G(X)$.** Say $G(Y) \subseteq S_u(X)$ (for $S_v(X)$, exchange
  the roles of $u$ and $v$ and of rows and columns). $v(X)$ is free.
  * *(C1) $k(Y) \le k-2$.* Freeze $G(Y)$. Reach any $u(X)$ by F1 on $S_u(X) \setminus G(Y)$, which has at least
    $2^{k-1} \ge 2$ records.
  * *(C2) $k(Y) = k - 1$,* so $G(Y) = S_u(X)$. Let $Z$ be the stage-$(k-1)$ butterfly that produces $u(X)$.
    * (C2a) $Y = Z$, $k \ge 2$. Take a row $u_0$ along which $w_1$ is non-constant. By F1 on $Y$'s sub-blocks,
      choose $Y$'s input residues nonzero with $Y$'s output at position $a(X)$ equal to $u_0$; this fixes $w_2$.
      Then vary $v(X)$.
    * (C2b) $Y \ne Z$. Then $Y$ and $Z$ have distinct frequencies on the halves $H_1, H_2$ of $S_u(X)$. For
      $k \ge 3$ ($|H_i| \ge 4$), F2 on each $H_i$ keeps $Y$'s input residues at fixed nonzero values (fixing $w_2$)
      and sets $Z$'s freely, so $u(X)$ reaches every nonzero residue. Then vary $v(X)$.
    * $k = 1$ in (C2a) and $k = 2$ in (C2b): block cases. (For $k = 1$, $S_u(X)$ has one butterfly, so (C2b)
      cannot occur.)
* **(D) $w_2$ is a gate of $Y$ with $G(Y) \supsetneq G(X)$.** Say $G(X) \subseteq S_u(Y)$. We fix $w_1$ and make
  $w_2$ take both values, using $Y$'s rows and columns; $v(Y)$ is free.
  * *(D1) $k(Y) \ge k + 2$.* Freeze $G(X)$. Reach any $u(Y)$ by F1 on $S_u(Y) \setminus G(X)$.
  * *(D2) $k(Y) = k + 1$,* so $G(X) = S_u(Y)$. Let $Z$ be the stage-$k$ butterfly that produces $u(Y)$.
    * (D2a) $X = Z$ (any $k$). Take a row $u_0$ of $Y$'s template. By F1 on $X$'s input records or sub-blocks,
      choose $X$'s inputs so that its output at position $a(Y)$ is $u_0$; this fixes $w_1$. Then vary $v(Y)$.
    * (D2b) $X \ne Z$, so $k \ge 1$. For $k \ge 2$, F2 on the halves of $S_u(Y)$ fixes $X$'s inputs and sets $Z$'s
      freely.
    * $k = 1$ in (D2b): block case.
* **(E) $G(Y) = G(X)$, $Y \ne X$.** Same stage and group, distinct frequencies, $k \ge 1$. For $k \ge 2$, F2 on
  $S_u(X)$ and on $S_v(X)$ fixes $Y$'s input residues and sets $X$'s freely. $k = 1$: block case.

Every *block case* involves two wires of the stage 0–2 subcircuit of one aligned 8-record block. That block is
$G(X)$ in (B), (C2a) and (E); $G(X)$ itself (8 records) in (C2b); and $G(Y)$ in (D2b).

`block_flags` shows that the 32,768 blocks of server 1 all have the stage-0 flags $00000000$. Those of server 2
have one of four flag patterns (the same four as at $m = 15$):

| flags | blocks |
|---|---|
| $01111110$ | 8,256 |
| $11101000$ | 8,128 |
| $10000001$ | 8,128 |
| $00010111$ | 8,256 |

For each pattern, `certify_block` builds `build_lane_flags(3, 128, flags)`. This is the same builder, processing that
block's butterflies in the same relative order, so the subcircuit is an order-preserving renaming with equal tables.
It checks two things on explicit databases of the 8 records:
* every gate is non-constant;
* every uncovered pair of its wires (record bits and gates) is neither equal nor complementary.

The databases are random ones plus, for every butterfly of stages 0–2 and every chain length and adder, databases
built with the construction of Lemma R. Since block wires depend only on the block's records, this settles every
block case. ∎

**Lemma 13 (no padding in the lanes).** Every lane gate satisfies (a)–(c) of §6.1 over all valid executions.

*Proof.*
* (a) and (c) follow from the template certificates, Lemma T', Lemma R (which turns template witness pairs into
  honest databases) and Lemma 9.
* (b) follows from template (b) for covered pairs, and from Lemma S for the rest.

Lemma 10 lifts this to the $m_w = 256$ lanes. ∎

**Lane results** (`costs.py` output, deterministic seeds):

| check | samples | gates | wires | constant | equal/compl. | own-input removable | other |
|---|---|---|---|---|---|---|---|
| template `g` | 24,946 pairs | 1,656 | 1,912 | 0 | 0 | 0 | 0 gates without row, 0 without column |
| template (0,0) / (0,1) | 8,692 pairs | 1,390 | 1,644 | 0 | 0 | 0 | |
| template (1,0) / (1,1) | 10,228 pairs | 1,643 | 1,897 | 0 | 0 | 0 | |
| block 00000000 (server 1) | 9,208 DBs | 18,808 | 19,824 | 0 | 0 uncovered | | 32,768 blocks |
| blocks 01111110, 11101000 (server 2) | 10,488 DBs | 19,567 | 20,583 | 0 | 0 uncovered | | 8,256 + 8,128 blocks |
| blocks 10000001, 00010111 (server 2) | 9,976 DBs | 19,061 | 20,077 | 0 | 0 uncovered | | 8,128 + 8,256 blocks |
| `lane_sig(19, 128, 1)` | | 3,872,129,024 | | | | | 2,359,296 butterflies, 5 pattern triples, all isomorphic |
| `lane_sig(19, 128, 2)` | | 3,888,709,632 | | | | | 2,359,296 butterflies, 9 pattern triples, all isomorphic |

The templates and blocks are evaluated bit-sliced, and their functional checks compare output columns with
`columns_of_words` of the `ocadd` results (as in d431439a).

As a cross-check of Lemma S on a smaller lane: the whole-lane global separation pass of fa91e783 found no uncovered
equal or complementary pair at $m = 11$.

### 6.3 Client certificate: local residue observability (Lemma O), streaming evaluation

The single-lane client core of qp19 at $B = 128$ has 7,747,655 counted gates (core minus the reference output
multiplexer, plus the query gates). `certify_client` runs the certificate (a)–(c) of §6.1 on it within the sandbox's memory.
Observability comes from Lemma O wherever it decides; the remaining gates use exact propagation.

**Lemma O.** Let the tight final stage ($d_1 = tt_0$) receive arbitrary patterns $P', Q'$, and put
$R' = (P' + Q') \bmod M$. If $R' \notin \{2x - 1, 2x, 2x + 1\} \pmod M$, then $Sv' \ne x$.

*Proof.* The circuit computes $Sv' = \lceil tt/2 \rceil \bmod 2^{B-1}$ with $tt = (P' + Q') \bmod 2^B$. Since
$0 \le P' + Q' \le 2M$, we have $P' + Q' \in \{R', R' + M, R' + 2M\}$.
* For $R' \ge 1$: $Sv' = \lceil R'/2 \rceil$ (if $P' + Q' = R'$) or $\lceil (R'-1)/2 \rceil$ (if $P' + Q' = R' + M$,
  since then $tt = R' - 1$). Both are below $2^{B-1}$, so $Sv' = x$ forces $R' \in \{2x-1, 2x, 2x+1\}$.
* For $R' = 0$: $Sv' \in \{0, 2^{B-1} - 1\}$. This equals $x$ only if $x = 0$ ($R' = 2x$) or $x = 2^{B-1} - 1$
  ($R' \equiv 2x + 1$). ∎

**Residue locality.** Every carry-save adder satisfies $S + C \equiv X + Y + Z \pmod M$ for arbitrary input bits,
where the carry word $C$ is already rotated. So after complementing a gate, the residue of $P_0 + Q_0$ changes by
exactly the change $\delta$ of the residue sum of the words where the change first appears, and $R'$ changes by
$\delta' = 2^{-\mathrm{rot}}\delta$. By Lemma O, the output changes on that execution whenever
$\delta' \notin \{0, \pm 1\}$. The certificate computes $\delta$ per sample as follows:

* *Adder gates* (column $t$: $pp = X_t \oplus Y_t$, $S_t$, $a_1 = X_t Y_t$, $a_2 = pp\, Z_t$, $C_{t+1}$). Each
  column gate feeds only its column and the words $S$, $C$, so $\delta = \Delta S_t\, 2^t + \Delta C_{t+1} 2^{t+1}$,
  with $\Delta \in \{0, \pm 1\}$ evaluated bit-parallel. $\delta' = \pm 1$ happens exactly when:
  * only $S_t$ changes and $t = \mathrm{rot}$;
  * only $C_{t+1}$ changes and $t + 1 \equiv \mathrm{rot}$;
  * both change with opposite signs and $t = \mathrm{rot}$.

  In every other case, a change is observable.
* *Leaf XOR gates.* A sign-corrected word bit $xw_t$ enters the leaves at bits $t + t'$ for $t' \in T_{|e|}$, so
  $\delta = \pm \sum_{t'} 2^{t+t'}$. For the distance-0 read of qp19 ($|g_0| = 11$) this is $\pm 11 \cdot 2^t$,
  never $\pm 2^{\mathrm{rot}}$. For a single-term read, $\delta' = \pm 1$ exactly for the one bit with
  $t + t' \equiv \mathrm{rot}$; those bits go to exact propagation.
* *Sign and control gates* (below the leaves). Propagate the flip exactly inside the query/control subcircuit. This
  gives the samples where $q_2$ changes (observable directly) and the sign literals that toggle. Toggling a sign
  complements a word $xw$ of residue $r$, contributing $-2r|g_{|e|}|$; the certificate sums these from the
  integer-model words.
* *Final stage:* exact event-driven propagation inside the final stage on all samples.
* *Every gate for which these criteria leave one of the six replacements of §6.1(c) without a witness* (in practice
  the adder and leaf gates with $\delta' = \pm 1$, about 3% of the gates). The certificate complements the gate and
  propagates the change exactly through the queue of the carry-save reduction, then decodes.
  * The queue is propagated in its integer model: leaves are rotated sign-corrected answer words, and adder $c$
    consumes queue items $3c, 3c+1, 3c+2$ and appends $S$ and the rotated $C$.
  * The decoder is the final stage's function, $Sv = \lceil tt/2 \rceil \bmod 2^{B-1}$ for the tight stage (§2.5,
    Lemma O's proof).
  * The certificate asserts that the circuit is this model, literal by literal: for every adder column, the three
    input literals are the queue items' bits, and $P, Q$ are the last two items rotated by $-\mathrm{rot}$. It also
    checks the model's $P, Q$ against the circuit's values on each sample it uses.

**Structure, checked on whole slices.** Before any evaluation, `certify_client` checks that the built circuit is
exactly the circuit described here:
* *Layout.* The answer inputs are in their blocks. Nodes are inputs up to the control region and gates from there on.
* *Sign-corrected words.* For every read word: its $B$ literals are consecutive nodes with the sign literal's
  polarity; every gate is stored as XOR (table 6) of answer bit $t$ and the sign node (compared as whole `array`
  slices of `ta`, `ia`, `ib`).
* *Adders.* For every adder, the literals of $pp$, $S$, $a_1$, $a_2$, $C$ are the expected consecutive nodes with one
  polarity per gate kind (slice comparison), and the three input literal arrays equal the queue items, literal by
  literal:
  * a leaf is a rotation of a sign-corrected word;
  * an $S$ item is the producer's $S$ literals;
  * a $C$ item is the producer's $C$ literals rotated by one column.

  For each gate kind, the stored input nodes (`ia`, `ib`) are the elementwise minimum and maximum of the expected
  input nodes. The stored tables and the output polarity are what the builder's normalisation (`Circuit.gate`)
  produces for the input polarities and the node order (`gnorm`).
* $P, Q$ are the last two items rotated by $-\mathrm{rot}$.
* *Control and final stage,* gate by gate: control gates read only index/coin inputs or earlier control gates;
  final-stage gates read only $P, Q$ or earlier final-stage gates.

Every gate of the sign-corrected words and the adders has its inputs fixed this way, and every item is consumed by
exactly one adder or by the final stage. So the fanout facts used by the criteria follow:
* answer bits feed only their XOR;
* the control region is left only through the sign literals;
* leaf bits and queue items feed only their consuming column, or the final stage;
* $pp$ feeds only $S$ and $a_2$ of its column, $a_1$ and $a_2$ only $C$;
* every sign-corrected word and adder gate feeds the output.

The certified set is therefore the control and final-stage gates reached from $Sv$, $q_2$ and the sign literals
(found by search), plus all sign-corrected word and adder gates. The procedure-defined counts
$G_Q = $ `size_fast(q2)` and $G_Q + G_{\text{core}} = $ size$(q_2 + [\mathit{out}])$ follow from this set plus the
output-multiplexer gates found by a search from $\mathit{out}$ that stops at $Sv$. The run asserts that they equal
the closed forms.

**Word-parallel, depth-first streaming evaluation.**
* *Sample sets.* The $K$ executions are split into $K_1$ *main* samples and $K - K_1$ *final-stage* samples
  (run-length and rare executions, below). The query/control region is evaluated on all $K$ samples. The
  sign-corrected words and adder columns are evaluated on the $K_1$ main samples.
* *Words.* A word of $B$ columns is one integer of $B$ segments of $K_1$ bits: bit $k$ of segment $t$ is column $t$
  on sample $k$. An adder is evaluated with five whole-word operations (the literal values
  $pp = X \oplus Y$, $S = pp \oplus Z$, $a_1 = XY$, $a_2 = pp\,Z$, $C = a_1 \vee a_2$), and the carry item is $C$
  rotated by one segment. The structure check above proves that these are the values of the stored gates.
* *Depth-first order.* Adder $c$ is evaluated when one of its output items is first requested. It requests its three
  input items, and an item is kept only until its single consumer has been evaluated. The sign-corrected word of a
  read is evaluated when its first leaf is requested, and kept until its last leaf (rotation) is consumed. So only
  $O(\text{depth})$ words are live; the run reports the peak (19 items). Every adder and every sign-corrected word is
  evaluated exactly once; the run asserts this, and that nothing remains cached at the end.
* *(a)/(b).* Every certified wire except the final stage is recorded by a fingerprint of its main-sample vector: the
  builtin hash of the vector's $K_1/8$ bytes, after complementing it if sample 0 is 1 (which identifies
  complements). For a word, all $B$ columns are normalised with one multiplication and hashed from one byte string.
  Fingerprints are bucketed by their low 6 bits and each bucket is sorted separately. Distinct fingerprints prove
  distinct vectors, so (b) holds when no fingerprint repeats. (None do; a repeat would fail the certificate.)
  Constant columns are found with the segment test $\mathrm{nz}(T) = (((T \wedge LO) + LO) \vee T) \wedge HI$. Here
  $LO$ has the low $K_1 - 1$ bits of every segment and $HI$ the top bit, so $\mathrm{nz}(T)$ has the top bit of
  segment $t$ set iff segment $t$ of $T$ is nonzero.
* *(c), local criteria, all columns at once.* For each gate kind the observability word $o$ is computed with
  whole-word operations, exactly as the column-by-column criterion of 3dbcbe07 and 2ea68f13 computes it. It is the
  samples where complementing the gate changes $S_t$ or $C_{t+1}$, minus, in the segments of columns $\mathrm{rot}$
  and $\mathrm{rot} - 1$, the samples where the residue change is $\pm 2^{\mathrm{rot}}$. Every replacement in
  $\{0, 1, a, \bar a, b, \bar b\}$ has a witness iff for each $c \in \{g, g \oplus a, g \oplus b\}$ both
  $\mathrm{nz}(c \wedge o)$ and $\mathrm{nz}(\bar c \wedge o)$ have every segment set. (The candidate set is closed
  under complementing $g$, $a$ or $b$, so literal values can be used.)
  * Columns where the test fails are decided by the column-by-column code of 2ea68f13, which evaluates that
    column's five stored gates; it gives the undecided replacements.
  * The sign-corrected word gates are tested the same way, with $o$ = all samples. The columns whose residue change
    is $0$ or $\pm 2^{\mathrm{rot}}$ are left to phase 2.
* *Final stage,* on all $K$ samples. Its inputs $P, Q$ come from phase 1 on the main samples, and from the integer
  model of the queue on the other samples. `final_csa_batch` evaluates that model for many executions at once: it
  packs their words into $B$-bit fields of one integer, so each adder is a few whole-integer operations. Phase 2
  compares the exact model with the circuit's $P, Q$ on every sample it uses. For the final-stage wires:
  * (a) is checked on all $K$ samples;
  * (b) among final-stage wires is checked exactly on all $K$ samples;
  * (b) against all other wires: the fingerprint of the final-stage wire's main-sample vector must not occur among
    the other fingerprints;
  * (c) uses exact event-driven propagation inside the final stage on all samples.

  Phase 1 also checks $Sv = x_\rho$ on every sample, and $q_2$.
* *Phase 2* runs the exact queue propagation sample by sample (the rare executions first), for the gates still
  undecided. It uses the integer model of the queue, computed by `final_csa_batch` for 32 samples at a time and
  unpacked per sample. Within one sample, gates whose complement changes the same queue items to the same values
  share one propagation (memo).

**Samples** ($K = 770$, $K_1 = 512$):
* Main samples: 384 executions on 6 databases (64 each), plus 128 zero-database executions. The databases are:
  * 2 random databases, those of `rare_condition` with seeds 100 and 101;
  * 2 databases whose records have long runs of trailing zeros or ones;
  * the all-zero and the all-maximal database.
* 252 *run-length executions*, for the final incrementer, whose carry chain reaches bit $L$ only when the decoded
  record has exactly $L$ trailing zeros and $d_1 = 1$. For every $L \in [1, B-2]$: one execution whose record has
  exactly $L$ trailing zeros and whose integer-model $P + Q$ is odd ($d_1 = tt_0 = 1$), and one whose record has
  exactly $L$ trailing ones.
* 6 *rare executions* found offline on the seed-100 and seed-101 databases, hardcoded as (database seed, $\rho$,
  $z$); mode `rare_check` confirms their property. At column $(B - 1 + \mathrm{rot}) \bmod B = 11$ of the last adder
  (whose carry becomes bit 0 of $Q$ after the rotation), the inputs are $(0,1,0)$ or $(1,0,1)$ while $P_0 = 0$; this
  has frequency about $10^{-4}$. These executions make that column's carry-generate gate observable, as for qp19 at
  $B = 32$, qp15 and qp11.

**Client results** (run `certify_client`, about 56 s, 430 MB):

| $K$ | certified gates | wires | constant | equal fingerprints | decided in phase 1 | lazy residue checks | exact propagations | removable |
|---|---|---|---|---|---|---|---|---|
| 770 | 7,747,655 $= 52 + 7{,}747{,}981 - 378$ | 9,036,907 | 0 | 0 | 7,676,136 | 60,840 | 270,003 (+190,842 shared, +887 final stage) | 0 |

Phase 2 resolved all 60,440 gates left after phase 1 within 481 samples.

`small_case_test` runs the same procedure on qp11 and qp15 at $B = 32$ (25,821 and 227,443 gates); both pass. This
agrees with the exact whole-circuit certificate of fa91e783 and the certificates of 338d0434, 3dbcbe07 and 2ea68f13.
During development we also checked that the word-parallel phase 1 gives exactly the phase-1 results of 2ea68f13's
column-by-column implementation on qp11 and qp15 at $B = 32$, qp15 at $B = 256$, and qp19 at $B = 32$ and $64$. Lemma 11
lifts the result to the client with the $2|\mathcal E| = 10{,}072$ reference lane multiplexers.

Lemma 12's removal of the AND/OR pair from the final stage is necessary: with the pair present, the OR gate would be
replaceable by $tt_0$ on every execution. (A first run of the certificate with the pair present flagged exactly these
two gates.)
## 7. Cost script and small-case tests

`costs.py` is standard-library Python, exact and deterministic. It exposes `native_points()` and `small_case_test()`,
plus a stdin JSON entrypoint with three initial runs (times measured locally):

| run | contents | time | peak memory |
|---|---|---|---|
| `small_case_test` | all small-case tests (below), including the client certificate procedure on qp11 and qp15 at $B = 32$ | about 66 s | 212 MB |
| `size` | native points, the nominated direct sum, the template and block certificates at $B = 128$, `lane_sig(19, 128, j)` for both servers | about 16 s | 209 MB |
| `certify_client` | the client certificate of §6.3 for qp19 at $B = 128$, including the procedure-defined counts of the built core | about 56 s | 433 MB |

The modes `lane_local`, `lane_sig` (both servers; qp19 at $B = 128$, $64$ and $32$, qp15 at $B = 256$) and `rare_check` are
also available.

The counts come from `build_pre_lane` (via `build_lane_flags`) and `build_client`, which implement §2.2–2.5 line by
line. `small_case_test` runs the same builders at small parameters:

* Identities and lemmas:
  * admissibility and the Krawtchouk identity for all eight schemes (`test_schemes`; every $v$ for $m \le 11$, one $v$
    per weight for $m \ge 15$, where the sum depends only on $|v|$); it also reports `lemma12_count`;
  * the zero-pattern facts of Lemma 12 on every database at small $(d, B)$ (`test_zero_patterns`, 135,700
    databases);
  * Lemma R's construction on every instance at small parameters (`test_realize`, 1,088 instances);
  * `wht_fast` (the packed integer model used by the certificate) equals `wht_int`, for $B$ up to 256;
  * Lemma T': `lane_sig` equals the count of stored lanes for $m \in \{3, 5, 7, 9, 11\}$ (26 cases).
* Preprocessing on every database at $m = 3$, $B \in \{2,4\}$, both servers, against `wht_int` (patterns).
* The full protocol (preprocessing circuits → reads at `addr_of` → client circuit):
  * on every database, index and coin value for the four 4-record instances at $(B, m_w) \in \{(2,1),(2,2),(4,1)\}$,
    and seeded at $(2,4)$;
  * seeded executions of qp11 at $(B, m_w) \in \{(4,1),(32,2)\}$.

  Each output is checked against $x_i$, and $q_2$ against its formula.
* Client circuits with integer-model answers (`test_client_intmodel`): qp15 at $(B, m_w) \in \{(4,2), (64,2)\}$, and
  qp19 at $(4,2)$ and $(8,1)$. The certificate of §6.3 additionally runs 770 executions through the qp19 core at
  $B = 128$ and checks $Sv = x(\rho)$ on each.
* The certificate procedure of §6.3 on qp11 and qp15 at $B = 32$ (both pass).
* The count identities of §5.2; the lane closed forms for $m \in \{7,9,11\}$ and for $m \in \{3, 5, 7\}$ at
  $B \in \{64, 128\}$; the core closed forms for qp11, qp15 and qp19 at $B \in \{4, 8, 16, 32\}$, and for qp15 and
  qp19 at $B = 64$ (at $B = 128$: run `certify_client`).

Branch coverage:
* both stage-0 complement patterns of server 2 and the `mixed` shortcut;
* $m_w = 1$ and $m_w > 1$;
* $r = 1, 2, 3, 4$ sign recursions;
* single- and multi-term weights;
* positive and negative $g_0$ with tight and non-tight final stages (qp19: $g_0 > 0$ with the tight stage by Lemma
  12);
* every read weight;
* all loops of the $m = 19$ builders at the listed $B = 128$: the client is built and certified, and every distinct
  lane butterfly is built by `lane_sig`.

## 8. Relation to prior submissions; what is new

* This submission builds on our submissions:
  * 2ea68f13: qp19 at $B = 64$, the depth-first streaming client certificate, batched integer model;
  * d431439a: wide lanes, bit-sliced template and block certificates, run-length samples;
  * 3dbcbe07: qp19, Lemma T', the streaming certificate, the general Lemma 12;
  * 338d0434, fa91e783 and 96c7263e.

  It also builds on aeh4 (7f8967c6: one's-complement lanes, the final-stage decoding, split download) and on the
  quadratic-phase construction of 29985074 / 682d5dcb.
* **qp19 at $B = 128$.** Doubling the lane width again halves the split-download filler of the $S \le n$ direct
  sum (1.6% of $n$). This gives $W = C \approx 0.0268\,n$, $L \approx 0.161\,n$ and $P \approx 116\,n$ at $S \le n$.
  That is 21.8% below qp19_B64 (2ea68f13) and 31% below qp15_B256 (d431439a) on $W$, $C$ and $L$.
* **Word-parallel phase 1 and slice-wise structure check.** The 7.7-million-gate core is certified in about 56 s:
  * each adder is evaluated with a few whole-word operations on $B \cdot K_1$-bit integers;
  * the Lemma O criteria use segment tests on whole words;
  * the structure is verified by comparing whole `array` slices, instead of gate by gate.

  The column-by-column implementation of 2ea68f13 took about 90 s at this size.
