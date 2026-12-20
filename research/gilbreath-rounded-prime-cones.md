# Disjoint prime cones disagree at every possible entrance order

**PROVED using the cited prime results.** Write \(\nabla x_i=x_{i+1}-x_i\)
over the integers, with no absolute value. Fix any integer \(K\ge0\).
For all sufficiently large \(M\), set
\[
            T=\left\lceil C_K M^{21/40}/\log M\right\rceil .
\]
Take two ordered blocks \(p,q\) of \(m\ge T\) consecutive primes
above three and at most \(M\). Traverse the first forward and the
second in either direction. At each site round the labels arbitrarily
and independently to integers
\[
                   |x_i-p_i|\le K,\qquad |y_i-q_i|\le K .
\]
The rounded words need not be increasing. For **every**
\(1\le d\le m/6\) and **every** real \(\lambda\ne0\),
\[
 \boxed{\quad \nabla^d y=\lambda\nabla^d x
                   \quad\Longrightarrow\quad q=p,\quad\lambda=1 .\quad}   \tag{1}
\]
In particular replace each \(6b\pm1\) by \(6b\). This discards
**every orientation** while keeping (1) at \(K=1\). The allowed
order grows linearly with the number of vertices. There is no
claim that the perturbations themselves can be recovered. A constant
translation of a rounded word is invisible.

The [signed second-row theorem](gilbreath-signed-prime-blocks.md)
also treats rough lists and omissions. Here both lists must have
true prime adjacency. The proof adds three ingredients. Integer
polynomial growth cuts a growing order down to four, a long gap
rules out the wrong slope direction, and a simultaneous congruence
excludes drift even after rounding. These tests use whole blocks,
unlike the [typical short-window estimate](gilbreath_true_prime_coarse_mesh_growing_depth_uniform_sieve.md).

## Consequence for the actual \(6\to4\to3\to2\) cones

Write \(N\) for the first failure date, \(M\) for its endpoint
prime and \(u\) for the date of entry into three. By the
[three-decrease bound](gilbreath-three-decreases.md#application-to-the-path)
we can choose \(C_K\) so that \(6u\le T\) uniformly in any late
failure of this type. Fix \(21/40<\beta<1\), \(B=\lfloor N^\beta\rfloor\).
By the [Rule 90 spread theorem](gilbreath-terminal-parity-spread.md#the-actual-three-and-the-other-paths)
there are arbitrarily many disjoint actual prime cones on \(B+2\)
vertices supporting odd paths from \(u\) through \(B\), inside the
same terminal strip. This is a conditional application to a failure.
The odd paths need not all be free threes.

In any two of these cones, partition the aligned vertices into
\(\lfloor(B+2)/T\rfloor\) disjoint full blocks of size \(T\)
and discard the remainder. In **each** block, even after choosing
roundings, any order \(1\le d\le u\) and any nonzero scale afresh,
at least one internal comparison in (1) fails. Thus the number
of discrepancies per pair is
\[
        \gg N^{\beta-21/40}(\log N)^{19/40}.
\]
Take \(d=u\) in particular. No cone can reproduce the other's
integer difference row of the bin labels, even up to scale.

There is also an exact statement about the information lost by
Rule 90. With \(a_i=(p_i-1)/2,\ g_i=a_{i+1}-a_i\), use \(D\)
for absolute difference. In each cone the
[strip](gilbreath-six-collatz.md#what-is-forced) gives
\[
 (D^{u-1}g)_i=1+3A_i,\qquad
 (\nabla^u a)_i=(D^{u-1}g)_i+2R_i,\qquad A_i,R_i\in\mathbb Z.         \tag{2}
\]
Indeed both integer rows reduce to the same binary Pascal row
\((1+S)^u a\), where \(S\) is forward shift. At each doubling
\((1+S)^{2^j}=1+S^{2^j}\) modulo two. The correction \(R\)
records the signed effect of all absolute folds. Apply (1) at
scale one to the unrounded labels, dividing the differences by
two. On each full block at least one of \(A,R\) must differ
between the cones. If the absolute rows coincide then \(R\)
must differ in at least the stated number of places. If the
binary rows coincide then the integer quotients
\(\lfloor(\nabla^u a)_i/2\rfloor\) must differ that often.

**OPEN.** This forces incompatibility of integer rows between
different actual addresses. The common strip fixes neither \(A\)
nor \(R\). The [one-sign decoder](gilbreath-six-collatz.md#one-new-sign-or-rejection)
uses the bin sequence as input, and the separated cones can give
consistent restrictions of just one global prime list. A further
implication forcing one copy despite these differences would be
needed for a contradiction.

## 1. Reducing the order

Let \(\sigma=1\) for forward \(q\) and \(-1\) for reverse.
Replace \(y\) by \(\sigma y\) in the proof and denote it by \(z\).
When \(\nabla^d x\) is nonzero, write the slope from \(x\) to
\(z\) as \(a/b=\sigma\lambda\) in lowest terms with \(b>0\).
It is rational by a single nonzero entry. The integral word
\(F=bz-ax\) has degree less than \(d\), meaning its \(d\)-th
difference vanishes. On the finite interval this is exactly
polynomial interpolation in the basis \(\binom{i}{j}\).
If its degree is \(j\ge1\), then \(\nabla^j F\) is a nonzero
constant integer. Taking this difference with step
\(h=\lfloor(m-1)/j\rfloor\) multiplies it by \(h^j\).

If \(j\ge4\), re-evaluate the slope using order \(j+1\).
The row \(\nabla^{j+1} x\) is nonzero since \(j+1\le d\).
It follows that \(\max(|a|,b)\le 2^{j+1}(M+K)\). Hence
\[
       h^j\le 2^j\|F\|_\infty\le4^{j+1}(M+K)^2 .                \tag{3}
\]
This is impossible. For \(j\ge10\log M\), \(h\ge6\) gives
\((h/4)^j\ge(3/2)^{10\log M}\). For \(4\le j<10\log M\),
\((h/4)^j\gg(m/\log M)^4\), and \(4(21/40)>2\).
The same argument with \(F=x\) excludes degree \(4\le j<d\)
in case \(\nabla^d x=0\). The following local test excludes
degrees zero through three for \(x\) and \(z\).

Each true block spans at least \(c m\log M\) by the elementary
upper sieve, and at most \(C m\log M\) by the short-interval
lower bound, as in the [signed-row proof](gilbreath-signed-prime-blocks.md#proof-of-2).
Inside each there are five consecutive primes of bounded diameter
with fourth difference larger than \(16K\) in absolute value.
For details use the [fixed packet construction](gilbreath-three-decreases.md#fixed-depth-lemma-at-exponent-2140)
from [Alweiss–Luo, Theorem 1.1](https://arxiv.org/pdf/1707.05437#page=4).
Use enough offsets for five hits. Take offsets \(W32^i\) with
\(W>32(K+1)\) a fixed multiple of every prime up to the number
of offsets, and block intervening integers as there. The largest
selected offset outweighs the other four with their binomial
coefficients since they are at most \(1/32\) as large and their
coefficients have absolute sum 15. Translation cancels. Reversal
preserves the magnitude. Rounding changes the reading by at most
\(16K\). We obtain a nonzero fourth difference bounded by a
constant depending only on \(K\) somewhere in each word.

Consequently the zero-row case is impossible and
\(\nabla^4 F=0\). Coprimality makes \(b\) divide every fourth
difference of \(x\) and \(a\) every fourth difference of \(z\).
Both coefficients are bounded. If \(j=2,3\), the step estimate
now gives \(m^j\ll_K M\), impossible since \(2(21/40)>1\).
Thus for integers \(c,D_0\),
\[
 b z_i=a x_i+c+D_0 i,\qquad
 b\sigma q_i=a p_i+c+D_0 i+e_i,\qquad
 |e_i|\le (|a|+b)K.                                            \tag{4}
\]

## 2. The slope must be positive

By the two span estimates, \(|D_0|\ll_K\log M\). If \(a<0\),
subtracting successive equations in (4), and using
\(\sigma(q_{i+1}-q_i)>0\), forces every source gap to be
\(O_K(\log M)\). In fact the largest gap divided by \(\log M\)
tends to infinity uniformly in these blocks.

Here is a direct covering proof of the last assertion. Fix any
constant \(A>1\) and put \(v=(\log M)/10\). Cover
\(1,\ldots,\lceil Av\rceil\) by one residue class per prime
up to \(v\). First use the zero class at primes
\(y<r\le v/2\), with \(y\) a large constant chosen after \(A\).
Any survivor has only factors at most \(y\), or has form \(kr\)
with \(r>v/2\) prime and \(k\le 2A+2\). The former contribute
\(O_{y,A}((1+\log v)^{\pi(y)})\) by counting exponent vectors.
The latter contribute \(O_A(v/\log v)\) by prime counting.
Choose independent uniform classes at the primes through \(y\).
The expected remaining count is the preceding bound times
\(\prod_{r\le y}(1-1/r)\). This product tends to zero by the
harmonic series. Choose \(y\) so that for large enough \(v\)
there are fewer survivors for some choice than primes in
\((v/2,v]\), and assign one fresh prime to each survivor.

By the Chinese remainder theorem there is a translate covered
by divisibility, repeated with period
\(\prod_{r\le v}r=M^{1/10+o(1)}\) by the prime number theorem.
It fits inside the middle half in value of the source span, and
all its entries exceed \(v\), so they are composite. The source
has no omitted primes. As \(A\) was arbitrary this proves the
gap assertion and hence \(a>0\).

## 3. Killing the drift in the presence of arbitrary rounding

Each true list contains a bounded gap from the five-prime test.
Use the source small gap in (4) to bound \(D_0\) from below
and the target small gap to bound it from above, using \(a>0\).
Thus \(|D_0|\ll_K1\).

Let \(E\) be a fixed bound for \((|a|+b)K\), with the coefficient
bounds chosen before this step. Assign to **each**
\(e=-E,\ldots,E\) its own distinct prime \(r_e>\max(b,|D_0|)\),
using fixed upper bounds for both numbers. Put \(W_*=\prod r_e\).
Force a run of \(W_*\) consecutive source primes all congruent
to one modulo \(W_*\) inside the middle half by rank. This
uses the same fixed packet construction, increasing \(C_K\)
last of all. The middle half still spans \(\gg m\log M\), and
both traversals have labels larger than every \(r_e\) there.

If \(D_0\ne0\), one rank \(i\) in this run solves simultaneously
\[
                a+c+D_0 i+e\equiv0\pmod{r_e}
                         \qquad(-E\le e\le E).
\]
At that rank the actual \(e_i\) in (4) forces \(r_{e_i}\mid q_i\).
The target prime is too large. This proves \(D_0=0\), without
fixing the perturbations in advance.

Finally for each \(e\) with \(c+e\ne0\), only \(o(m)\) pairs
of primes can satisfy \(b\sigma q_i=a p_i+c+e\). Use the
[two-class upper sieve](gilbreath-signed-prime-blocks.md#proof-of-2)
on the source span \(H\), discarding primes dividing
\(6ab(c+e)\). Outside these factors, the two forbidden classes
are \(0\) and \(-(c+e)/a\). A target prime at most \(H^{1/12}\)
or a small source prime adds at most \(O(H^{1/12})\) exceptions.
Here \(|c|\ll_K M\), so the same bound
\(O_K(H(\log\log M)^2/\log^2 M+H^{1/3})=o(m)\) applies.
There are only boundedly many such \(e\). At a remaining
middle rank \(b\sigma q_i=a p_i\), with both primes larger than
the coefficients. Hence \(\sigma=1,\ p_i=q_i,\ a=b=1\).
One aligned common prime identifies the two forward consecutive
blocks, proving (1).

## Controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_rounded_prime_cones.py)
computes the largest length at which (1) fails below 1,000 for
each listed order \(d\). The universe is all lengths at least
\(d+1\), every consecutive prime block above three, either
target direction, and any nonzero rational scale. The two tests
use exact labels and the deterministic replacement \(6b\pm1\mapsto6b\),
respectively. Other perturbations are not enumerated.

| Order | Exact | Rounded |
|---:|---:|---:|
| 1 | 12 | 16 |
| 2 | 12 | 18 |
| 3 | 12 | 18 |
| 4 | 12 | 18 |
| 8 | 12 | 18 |
| 16 | 17 | 18 |
| 32 | 33 | 33 |

The rounded block from 421 through 523 and its reversal witness
the length 18 entries. A single nonzero output can match any
other by scale, so an order close to the length needs care.
The search normalizes primitive vectors up to overall sign,
keeping zero separate. It stops when there is no unequal match,
since either a prefix or a suffix would preserve an inequality.
Direct binomial differences and minors verify 117,612 tests on
all pairs of distinct length-five ternary input words at orders
one through four. There are also 96 stepped polynomial checks
and 950 simultaneous congruence tests including zero drift.

    python3 -B 04-computation/experiments/gilbreath_rounded_prime_cones.py
    python3 -OB 04-computation/experiments/gilbreath_rounded_prime_cones.py
