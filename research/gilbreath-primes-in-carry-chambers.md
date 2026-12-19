# Shared carry chambers for actual consecutive primes and large Gilbreath differences

**PROVED, using cited sieve theorems.** Write \(\alpha=(\sqrt5-1)/2\) and
\(E(v)=\lfloor\alpha(v+1)\rfloor-\alpha v\).
Use the [named carry chambers](zeckendorf-ferrers-typical-chambers-and-gilbreath-color-transfer.md)
with cuts \((\alpha-j)/2^i\), \(0\le i\le K\), on the phase circle.
Here the marks are read at the **primes themselves**.

Fix \(r\ge3,\ 0<\epsilon<1\), a class \(b=1,3\bmod4\), and one
direction, increasing or decreasing. Set \(H=\log X\). For each
chamber \(J\) of length \(\Delta\) at any
\(K\le(1-\epsilon)\log_2 H\), there are
\[
                 \asymp_{r,\epsilon}\frac{X\Delta^r}{\log X}        \tag{1}
\]
runs of \(r\) **consecutive primes** in \([X,2X)\) with all the
following properties.

* Every prime in the run belongs to \(b\bmod4\) and has \(E(p)\in J\).
* The span is at most \(H\). Every entry of every positive-depth
  row in the absolute-difference triangle is at least \(c_r H\)
  for a fixed \(c_r>0\).
* Every row starting with the gaps and having at least two entries
  is strictly monotone in the chosen direction.

The upper bound even counts all increasing prime \(r\)-tuples
in that span and chamber without any further conditions.
Both directions in (1) give identical full carry labels and
the constant initial color \((b-1)/2\bmod2\). The Rule 90 color
on every divided positive-depth row is zero since the differences
are divisible by four. Nevertheless the integer comparisons after
the first row can all be reversed. This reaches real adjacency
and the ordinary logarithmic gap scale simultaneously.

Summing (1) gives order
\[
            \frac X{\log X}\,2^{-(r-1)K}
\]
for runs satisfying those restrictions in some common chamber.
Indeed there are \(2^{K+1}-1\) chambers with lengths summing to
one, each at most \(2^{-K}\). Use convexity below and the largest
length above. This gives order bounds, without independence or
an asserted limiting constant.

There is also a cutoff in the other direction. If \(2^K>3H\),
even two distinct integers at distance at most \(H\) cannot
have phases in a common chamber, since
\(\|d\alpha\|\ge1/(3d)\). Thus \(\log_2\log X\) is the correct
first-order scale for this all-primes-in-one-chamber question,
different from the resolution available on one seed.

This extends the [common phase span calculation](riemann-gilbreath-common-carry-transcript-absolute-span.md)
to positive counts on primes. That calculation reads the seed
\((p-1)/2\). For (1) the label is evaluated at \(p\) throughout.
The proof works for the seed as well. In §2 use the phase of
\(2n+(b-1)/2\), the test \(\|\alpha h_i/2\|<\Delta/8\)
and in §3 restrict to even offsets and replace \(\alpha d\)
by \(\alpha d/2\). This is the same rotation estimate on
the variable \(d/2\). In the divisor sum, factor 2 contributes
only a fixed constant, and impose odd divisor classes on \(d/2\).

## 1. Distribution needed by the sieve

We give extra room here for the fixed-offset result in §4.
Take integer \(x\) large, \(0<\lambda<1/5\), and an interval \(I\)
of length \(w\ge x^{-1/5+\lambda}\) on the circle. Restrict
\(x\le n<2x\) to a set \(\mathcal A\) given by
\[
                   \{\gamma n+\xi\}\in I ,
\]
where \(\gamma\) is a fixed nonzero integer multiple of \(\alpha\)
and \(\xi\) is arbitrary. Let \(L(n)=an+c\) with \(a\) fixed
positive, \(1\le c\ll_a\log x,\ (a,c)=1\). We verify
[Maynard, Hypothesis 1, p. 2](https://arxiv.org/pdf/1405.2593#page=2)
with the full prime set, \(B=1\), any fixed number of such forms,
and \(\theta=\lambda/10\). Constants may depend on fixed
coefficients and the number of forms, uniformly in \(I,\xi,c\).

For integers the [rotation discrepancy bound](zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md)
gives \(xw/q+O_\gamma(q\log x)\) in each class modulo \(q\).
This proves both the integer distribution requirement and the
pointwise bound for \(q\le x^\theta\).

For each reduced condition \((L(v),q)=1\), let \(N(q,v)\)
count \(n\in\mathcal A\) in the class \(v\bmod q\) with
\(L(n)\) prime, and \(N_0(q,v)\) the count without the phase
restriction. Uniformly for \(q\le x^\theta\),
\[
 N(q,v)=w N_0(q,v)+O(x^{4/5+\lambda/2}\log^C x).              \tag{2}
\]
Indeed apply the Erdős–Turán inequality at
\(T=\lfloor x^{1/5-\lambda/2}\rfloor\). The truncation costs
\(O(x/T)\). For \(1\le h\le T\), substitute \(p=L(n)\)
and expand \(p\equiv L(v)\bmod aq\) by additive characters.
The result up to a unit scalar is an average of prime sums with
frequencies \(t=h\gamma/a+j/(aq)\). For every \(l\ge1\),
\[
 \|lt\|\ge \frac{\|l q h\gamma\|}{aq}
             \gg_{a,\gamma} (l h q^2)^{-1}.
\]
Dirichlet approximation with denominator limit \(\lfloor x^{3/5}\rfloor\)
therefore gives a reduced fraction of denominator
\(d\gg x^{3/5}/(h q^2)\gg x^{2/5}\), \(d\le x^{3/5}\),
and error at most \(d^{-2}\).
[Vaughan's prime sum bound, as applied by Parsell, p. 370](https://nyjm.albany.edu/j/2003/9-19p.pdf#page=8)
bounds the logarithmically weighted sums by
\[
 \ll (x/\sqrt d+x^{4/5}+\sqrt{xd})\log^C x .
\]
This also bounds the unweighted interval sums by partial summation,
since all endpoints are comparable to \(x\). Summing with weights
\(1/h\) proves (2).

Write \(\phi_L(q)=\phi(aq)/\phi(a)\). The usual
[Bombieri–Vinogradov theorem](https://kskedlaya.org/ant/chap-bombieri2.html)
for moduli \(aq\) gives
\[
 \sum_{q\le x^\theta}\max_{(L(v),q)=1}
 \left|N_0(q,v)-N_0(1,0)/\phi_L(q)\right|
 \ll_A x(\log x)^{-A}
\]
for every fixed \(A\). To pass from von Mangoldt weights use partial
summation on the common interval of values of \(L\), bounding the
sum over moduli at each endpoint of integration. Prime powers cost
\(O(x^{1/2+\theta}\log^2x)\) in total and
\(\sum_{q\le x^\theta}1/\phi_L(q)\ll_a\log x\).
The error of (2) summed over the moduli saves a fixed power
relative to \(xw\), so the analogous bound for \(N\) is
\(\ll_A xw(\log x)^{-A}\). In particular
\[
 N(1,0)\sim\frac{a}{\phi(a)}\frac{x w}{\log x}.
\]
These estimates give all the required logarithmic savings for
a fixed number of forms and allow Maynard's density parameter
to be \(1/2\) for sufficiently many forms.

## 2. A family of offsets where every subsequence works

Use \(x=\lceil X/4\rceil\), and let the phase condition on \(n\)
be that \(E(4n+b)\) lies in the middle half of \(J\). By the
[all-chamber spacing bound](littlewood-zeckendorf-near-log-carry-chamber-sieve.md),
\(\Delta H\gg_\epsilon H^{\epsilon/2}\). Thus §1 applies,
for instance with \(\lambda=1/10\).

Take \(m\) fixed sufficiently large in terms of \(r\) so that
[Maynard, Theorem 3.1, consecutive-prime clause](https://arxiv.org/pdf/1405.2593#page=2)
guarantees at least \(r\) primes. Choose \(m\) pairwise disjoint
closed subintervals of \((0,1/(4m^2))\), each of positive length,
in increasing order. They can be chosen so that **every** ordered
\(r\)-subsequence of points, one from each of \(r\) of the
intervals, has all positive-depth differences at least \(c_r>0\)
and all rows starting at depth one increasing. Indeed start with
\(m\) centers in geometric progression of ratio \(B>2^{r+1}\).
For each subsequence every ordinary forward difference of order
\(j=1,\ldots,r-1\) has positive leading term from the final point,
and the other terms have absolute sum at most
\((2^j-1)/B\) times that point. All these differences are positive,
so the absolute triangle agrees with the forward differences.
Finiteness and continuity allow intervals of positive length.
For the decreasing direction reflect the collection about the
midpoint of the containing interval. The first difference row is
reversed, and absolute differencing commutes with reversal.

Put \(M=4\prod_{p\le m}p\). In interval \(i\) scaled by \(H\)
choose the integer offset \(h_i\) subject to
\[
                    M\mid h_i,\qquad \|\alpha h_i\|<\Delta/8 .
\]
There are \(\asymp_r \Delta H\) choices per interval by the same
rotation bound at the fixed modulus \(M\), since
\(\Delta H\gg_\epsilon H^{\epsilon/2}\) dominates \(\log H\).
All \(4n+b+h_i\) now have phase in \(J\). The forms are admissible.
At 2 they are odd, at other primes up to \(m\) they have only
one forbidden residue in total, and a larger prime exceeds the
number of forms. The constants \(b+h_i\) are positive and at
most \(\log x/m^2\) for large \(x\), as required by the
consecutive-prime clause. The leading coefficient is 4.

For every such choice of offsets §1 and that theorem give
\(\gg_r X\Delta/H^m\) starts \(n\) yielding at least \(r\)
genuinely consecutive primes among the forms. The \(O(H)\) starts
near the upper endpoint where a value could reach \(2X\) may
be discarded. Select a consecutive run of length \(r\) among
these primes. All desired comparisons and absolute bounds hold
independently of which positions survived.

Counting pairs of a start and a full offset choice gives
\(\gg_r X\Delta^{m+1}\) incidences. A fixed run arises at most
\(O_r((\Delta H)^{m-r+1})\) times. Choose the \(r\) slots, then
the first retained offset, which determines \(n\) and the other
\(r-1\) retained offsets. Fill the unused \(m-r\) slots arbitrarily.
Division gives the lower bound in (1).

## 3. Upper bound without assuming adjacency

For any such prime tuple, take \(p_0\) first and offsets
\(0=d_0<d_1<\cdots<d_{r-1}\le H\). The nonzero offsets are in
\[
          \mathcal D=\{1\le d\le H:\|\alpha d\|\le\Delta\},
          \qquad |\mathcal D|\asymp\Delta H.
\]
For each vector of distinct offsets the number of possible \(p_0\)
with phase in \(J\) is at most
\[
 \ll_r \frac{X\Delta}{H^r}
     \prod_{i<j} F(|d_i-d_j|),\qquad
 F(v)=\prod_{p\mid v}(1+C_r/p) .                               \tag{3}
\]
Inadmissible tuples give zero for large \(X\), since a covering
prime would be at most \(r\). Otherwise apply the
[fundamental lemma, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)
to integer starts in the phase interval with forbidden density
\(\nu(p)/p\), where \(\nu(p)\) counts distinct offsets modulo \(p\).
The dimension bound is uniform since \(\nu(p)\le r\) and
\(\nu(p)<p\). The rotation error summed to level \(X^{1/8}\)
is \(O_r(X^{1/4}\log^{O_r(1)}X)\) by the progression estimate
with at most \(r^{\omega(d)}\) forbidden classes modulo squarefree
\(d\). Sift to a sufficiently small fixed power of \(X\).
For \(p>2r\) without collisions the product factor \(1-r/p\)
is at most \((1-1/p)^r\). At a collision the ratio is at most
\(1+C_r/p\) and \(p\) divides a pair difference. This proves (3)
by Mertens' product estimate, absorbing the small primes.

For clarity the weight in (3) has bounded average even on
\(\mathcal D\). Let \(s=\binom r2\), define \(F(0)=0\), and
fix \(0\le v\le H\). Then
\[
              \sum_{d\in\mathcal D} F(|d-v|)^s\ll_{r,\epsilon}
                         |\mathcal D| .
\]
Here \(v\) is an integer. For \(d\ne v\), expand the product
with squarefree divisor weights bounded by \(C^{\omega(l)}/l\)
for some fixed \(C=C(r)\). Put \(Y=(\Delta H)^{1/3}\).
Terms with \(l>Y\) contribute at most
\((1+C)^{\omega(|d-v|)}/Y=H^{o(1)}/Y=o(1)\) per \(d\).
For each \(l\le Y\) there are
\(O(\Delta H/l+l\log H)\) points of \(\mathcal D\) in the class
\(v\bmod l\). Thus the main terms sum to \(O_r(\Delta H)\)
by convergence of \(\sum C^{\omega(l)}/l^2\), and the errors
are at most \(Y^{1+o(1)}\log H=o(\Delta H)\).
Apply Hölder to the \(s\) pair factors for independent uniform
\(d_1,\ldots,d_{r-1}\in\mathcal D\), conditioning on one endpoint
of each pair when estimating that factor's moment. Coincident
points contribute zero. Summing (3) now gives (1).

## 4. What persists at fixed, undilated gaps

Let \(0=h_1<\cdots<h_m\) be any fixed admissible tape.
Admissibility means that at every prime the list omits at
least one residue. This is necessary to recur at arbitrarily
large translates even among integers sifted by all small primes.

**PROVED.** Fix \(0<\delta<1/5\). For sufficiently large fixed
\(m\) in terms of \(\delta\), in every chamber at
\(K\le(1/5-\delta)\log_2 X\) there are translates \(v+h_i\)
with \(E(v)\in J\) having both properties below.

* All \(m\) sites are consecutive in the pool of \(X^\beta\)-rough
  integers for some \(\beta>0\) depending on the fixed parameters.
  The entire signed integer difference triangle is retained at
  its original magnitudes.
* At least \(c_\delta\log m\) of the sites are prime. The prime
  sites constitute a consecutive prime block in their original order.

Only the phase at \(v\) is prescribed in this statement.
The prime subsequence need not keep the full difference triangle.

To prove it, apply [the CRT blockers](euler-gilbreath-rough-adjacency-in-every-carry-chamber.md)
directly to the \(h_i\). Use one distinct prime larger than
\(h_m+m+2\) per missing offset to force that offset composite,
without dividing any retained site. Include 2 in the fixed modulus,
making the sites odd. This produces forms \(Qn+A+h_i\) with
\(1\le A\le Q\), each constant coprime to \(Q\). At every prime
outside \(Q\), a change of variable preserves admissibility.
Work on \(X\le n<2X\) and impose \(E(Qn+A)\in J\).
The chamber bound gives \(\Delta\gg_\delta X^{-1/5+\delta/2}\),
so §1 applies with \(\lambda=\delta/3\).

Use the first part of [Maynard's proof, equations (6.2)–(6.12)](https://arxiv.org/pdf/1405.2593#page=8).
Here the entire fixed family already lies in the restricted range of (6.1),
so there is no preliminary passage to a smaller family.
In particular the score in (6.2) penalizes every small prime
factor of **any** of the \(m\) forms, with no exceptions when
\(B=1\). Keeping the positive summands used for (6.12) yields
the prime count stated above and all sites free of factors
below \(X^\rho\) for a fixed \(\rho>0\).
Take \(\beta=\rho/2\). All fixed blockers are eventually below
\(X^\beta\). The retained offsets are consequently consecutive
rough integers, and there are no other primes between the
retained prime sites. The phase condition may equally be imposed
at any one prescribed offset by shifting \(J\).

**OPEN.** The final construction does not prescribe which sites
are prime. Taking every site prime already includes fixed prime
tuple questions. The genuine consecutive runs of (1) have
large interior differences at every fixed depth, but their
locations vary. They give no verdict on the particular triangle
whose leftmost input is 2 and whose depth grows with its width.

## 5. One prescribed prime position and no other primes

There is a complementary result for **any** fixed admissible tape,
including short ones. Keep the resolution and notation of §4,
specify one site in advance and mark its phase. In every chamber
there are \(\gg X\Delta/(\log X)^m\) choices of \(n\) where the
specified site alone is prime and the whole tape is consecutive
among \(X^\beta\)-rough integers for a sufficiently small fixed
\(\beta>0\). Thus even seeing one actual prime on an exact
admissible rough tape does not force the others to be prime.

For \(m=1\) this is §1. Otherwise include in \(Q\) all primes up
to \(m\) and all prime divisors of pairwise differences, taking a
simultaneous unit translate at each by admissibility. The large
blocker primes can be chosen independently. In §1 use the anchor
site as \(L\). Among the \(p-1\) residue classes away from the
anchor root for \(p\nmid Q\), the other \(m-1\) sites have
distinct roots. At \(p\mid Q\) no site vanishes. Thus the anchor
prime sequence can be sifted on the other sites at density
\[
 g(p)=(m-1)/(p-1)\quad(p\nmid Q),\qquad g(p)=0\quad(p\mid Q).
\]
All these values are strictly less than one. For squarefree \(d\)
coprime to \(Q\), the remainder is bounded by
\((m-1)^{\omega(d)}R_d\), where \(R_d\) is the maximum reduced
class error for \(N(d,v)\) in §1. On \(d\le X^\theta\) these
bounds sum to \(\ll_A X\Delta(\log X)^{-A}\) for any fixed \(A\).
Indeed §1 controls \(\sum R_d\) to arbitrary logarithmic saving,
and \(R_d\ll X\Delta/d\) by the integer progression bound and
\(d/\phi(d)\ll\log X\). Apply Cauchy–Schwarz and
\(\sum_{d\le X^\theta}m^{2\omega(d)}/d\ll_m (\log X)^{O_m(1)}\)
by Euler products.

Choose a fixed \(\eta>0\) sufficiently small that the fundamental
lemma at level \(X^\theta\) has relative main-term error below
\(1/4\) at cutoff \(X^\eta\) for this dimension bound. Use a
smaller fixed \(\beta>0\) for the lower sieve of all other sites.
With \(V=\prod_{p\le X^\beta}(1-g(p))\asymp(\log X)^{1-m}\),
this gives at least \((3/4-o(1))N(1,0)V\) choices. For any one
additional site, upper-bound the cases where it too is prime
by continuing to sift just that site to \(X^\eta\). Beyond
\(X^\beta\) its density is \(1/(p-1)\), so this upper bound is
\[
               (5/4+o(1))N(1,0)V\,\beta/\eta
\]
by Mertens' product formula. The same uniform dimension and
remainder bounds suffice. Choose \(\beta<\eta/(4m)\) and take
the union bound over the other \(m-1\) sites. The surviving
positive proportion proves the assertion.

## 6. Exact controls

Run the [checker](../04-computation/experiments/gilbreath_primes_in_carry_chambers.py).

    python3 -B 04-computation/experiments/gilbreath_primes_in_carry_chambers.py
    python3 -OB 04-computation/experiments/gilbreath_primes_in_carry_chambers.py

**FINITE-EXACT.** Sieve all 70,435 primes in \([10^6,2\cdot10^6)\).
For each indicated length, chamber depth and span cap, count
consecutive runs that share a full chamber and mod-four class
and have one of the two strict comparison patterns throughout.
The counts pool both directions and all labels. No asymptotic
height cutoff \(c_r\) is imposed.

| \(r\) | \(K\) | span cap | runs |
|---:|---:|---:|---:|
| 3 | 1 | 13 | 44 |
| 3 | 2 | 40 | 74 |
| 4 | 1 | 80 | 21 |
| 4 | 2 | 80 | 0 |

Only the first span cap is within \(\log(10^6)\).
For example the consecutive runs
\((1155449,1155457,1155461)\) and
\((1143469,1143473,1143481)\) have gaps \((8,4)\) and \((4,8)\).
All six primes are \(1\bmod4\) with identical level-one reading 0.
The checker also verifies no pair within distance 13 shares a
depth-six chamber and tests every five-element subsequence of
an eight-element geometric list and its reflection, plus a
constant-gap tie. It uses integer square roots for all phase cuts.
