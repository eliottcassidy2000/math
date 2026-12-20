# A power saving for alternation of the actual Fermat carry bits

**PROVED.** Set \(n\ge33,\ k=2^n,\ Q=2^k,\ P=Q+1\),
\(L=Q/(4k),\ z=3^L\bmod P\). For nonzero residues use
\[
 h(x)=\operatorname{popcount}(x-1)\bmod2,\qquad
 U_j=h(z^j)\oplus h(z^{j+1}).
\]
This is exactly the raw XOR of minimum signed weight parities on
the \(j\)-th length-\(L\) block of actual consecutive powers of three
starting at \(3^{jL}\), by the [Rule 90 carry identity](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue).
Here are two uniform implications.

* **Without assuming compositeness**, an alternating run of
  \(H=\lceil P^{91/100}\rceil\) consecutive \(U\)'s forces
  \(\operatorname{ord}_P(z)<H\). In fact the same conclusion holds
  for **any unit** in place of \(z\). Long alternation is incompatible
  with that many distinct powers, by a Fourier estimate below.
* At the prescribed \(z\), every \(H\) consecutive \(U\)'s contain
  two adjacent equal bits if \(P\) is composite. If \(P\) is prime
  they alternate forever. These assertions also hold with \(z^j\)
  everywhere replaced by \(r z^j\) for **any** nonzero start \(r\),
  including nonunits. In the first assertion the order is then the
  orbit length of \(r\).

The [first single-weight reading of each block](#4-the-first-weight-of-each-block)
has an analogous bound of \(\lceil P^{39/40}\rceil\) at composites.
The proofs use elementary Fourier estimates and, for the
single-weight version, a separate finite interval certificate.

This shortens the [odd-order test](fermat-two-orbit-carries.md)
from \(P^{1-o(1)}\) to \(O(P^{0.91})\) samples without changing the
bit. In \(U_j\oplus U_{j+1}=V_{2L}(z^j)\) an equality is precisely
a failure of the expected value one at the next doubling.
Multiplying displacements by \(3/4\) at each step, as in the
translated affine Collatz branch, leaves \(h\) and these XORs
unchanged by rotation. No claim about realized Collatz itineraries
is used. The [short spatial tests](fermat-carry-short-windows.md)
need many fewer block indices but retain a different observable.

**OPEN.** A small orbit of order divisible by four is the obstruction.
In particular at a prime the order of \(z\) is exactly \(4k\), far
below \(H\). The first assertion by itself cannot exclude that
alternative. Neither the activation of one spatial carry nor the
balance of an ensemble of starts implies an equality on a specified
pair of raw blocks.

## 1. Completing a sum along a multiplicative orbit

Use \(e(x)=\exp(2\pi i x)\) and normalized additive Fourier
coefficients on \(\mathbb Z/P\), with phase \(e(-tx/P)\).
For a function \(f\) on this ring set
\[
 \mathcal B(f)=\sum_{t\bmod P}\frac{|\widehat f(t)|}{\sqrt{d(t)}},
                 \qquad d(t)=P/\gcd(t,P).
\]
For any unit \(v\), residue \(r\) with orbit length \(b\) under
\(v\), interval \(I\) of at most \(b\) consecutive integers and real
\(\theta\),
\[
       \left|\sum_{j\in I} f(rv^j)e(\theta j)\right|
       \le (3+\log b) P\mathcal B(f).                         \tag{1}
\]
All unmarked logs are natural. For a complete twist put
\(\mu(rv^j)=e(aj/b)\) for \(0\le j<b\), and zero off the orbit.
Then \(\sum_t|\widehat\mu(t)|^2=b/P\), and the magnitudes are
constant on each frequency orbit \(t\mapsto vt\). At frequency
order \(d\) its length is the order of \(v\bmod d\). Among
\(\operatorname{ord}_P(v)\) distinct powers, at most \(P/d\)
have the same reduction modulo \(d\). The orbit therefore has
size at least \(bd/P\). Thus \(|\widehat\mu(t)|\le1/\sqrt d\).
Fourier inversion bounds each complete twisted sum by
\(P\mathcal B(f)\). This argument requires no primality,
generation of the whole unit group or coprimality of \(r\).

Expand the interval weights \(e(\theta j)\) on the cycle of
length \(b\) by the finite Fourier series, using the specified
integer representative in \(I\) and zero elsewhere. The coefficient
absolute sum is at most \(3+\log b\). Indeed on the shifted
grid of spacing \(1/b\) the unnormalized geometric sum is bounded
by \(\min(b,1/(2\|x\|))\) with distance to the nearest integer.
On each side of zero bound the nearest point by \(b\) and the
subsequent ones by \(b/(2j)\), \(j\ge1\). This proves (1).

We will also use the same grid estimate for a trigonometric
polynomial \(F\) supported in an interval of at most \(d\)
consecutive integer frequencies. Convolution with the one-sided
Dirichlet kernel for that interval reproduces \(F\). Summing
the translated absolute kernel as above yields
\[
       \sum_{a=0}^{d-1}|F(a/d)|
           \le d(3+\log d)\int_0^1 |F(x)|\,dx .               \tag{2}
\]

## 2. Two estimates for the binary digit product

Take \(f(0)=0,\ f(x)=(-1)^{h(x)}\) elsewhere. Factoring over
the \(k\) bits of \(x-1\) gives
\[
             |\widehat f(t)|=(Q/P)\prod_{j=0}^{k-1}
                                   |\sin(\pi 2^j t/P)|.
\]
Write \(F_l(x)=2^{-l}\prod_{0\le j<l}(1-e(2^j x))\). Its frequencies are \(0,\ldots,2^l-1\).
We need the following two estimates for \(l\ge0\):
\[
     \int |F_l|\le (9/7)(53/80)^l,\qquad
     \sup |F_l|\le(19/15)(\sqrt3/2)^l .                         \tag{3}
\]
For the first use the usual
[Thue–Morse transfer operator, §3.2](https://pcwww.liv.ac.uk/~karpenk/JournalUDT/vol13/no1/01Queff.pdf#page=9)
with the normalization for our sine product,
\[
  \mathcal L g(x)=\tfrac12\big[\sin(\pi x/2)g(x/2)
                    +\cos(\pi x/2)g((1+x)/2)\big].
\]
A change of variables gives \(\int|F_l|=\int \mathcal L^l1\)
on \([0,1]\). Put \(t=\sin(\pi x)\), \(g(x)=1+2t/7\).
Then
\[
       \mathcal L g(x)=(\sqrt{1+t}+2/7)/2\le (53/80)g(x).
\]
After isolating the square root, squaring leaves a positive
quadratic, with numerator \(11236t^2-16708t+6281\) over 78400.
Use positivity of the operator and \(1\le g\le9/7\).

For the second put \(w=2t/\sqrt3\), \(t'=|\sin(2\pi x)|\).
Then
\[
 (15+4t^2)-w(15+4(t')^2)
             =3(w-1)^2(3w^3+6w^2+5w+5)\ge0.
\]
Multiplication along doublings telescopes the ratio, giving (3).

## 3. Every frequency denominator and the actual orbit

For \(d\mid P,\ l=\lfloor\log_2 d\rfloor\), the frequencies of
order \(d\) correspond to a subset of the \(d\)-grid. Use (2)
and the integral in (3) on the first \(l\) factors. Bound the
remaining \(k-l\) factors by the supremum in (3).
With \(\rho=\sqrt2(53/80),\ \sigma=\sqrt3/2\), the contribution
to \(\mathcal B(f)\) from this denominator is at most
\[
  (3+\log d)\sqrt d\,(9/7)(19/15)(53/80)^l\sigma^{k-l}
      \le 3(k+3)\rho^k(\sigma/\rho)^{k-l}.
\]
Here \(d<2^{l+1}\). Also
\(\rho<2^{-94/1000},\ \sigma/\rho<2^{-11/100}\).
Use \(k-l\ge\log_2(P/d)-1\) and sum:
\[
 \mathcal B(f)\le
       6(k+3)2^{-0.094 k}\sum_{c\mid P} c^{-0.11}.               \tag{4}
\]
At each prime divisor \(p\), 2 has order \(2k\) because
\(2^k=-1\) and \(2k\) is dyadic. Thus \(p\equiv1\bmod8\)
and 2 is a square, giving \(p\equiv1\bmod4k\).
There are fewer than \(k/(n+2)\) prime factors with multiplicity.
Indeed \(4k=2^{n+2}\), and an integral power of \(4k\)
strictly less than \(2^k+1\) is at most \(2^k\), with equality
in the exponent count excluded by the strict increase from
\(4k\) to \(4k+1\) in each factor. Bounding each geometric
divisor sum by the corresponding binomial expansion gives
\[
 \sum_{c\mid P} c^{-0.11}
       \le (1+2^{-0.11(n+2)})^{k/(n+2)}
       \le (15/14)^{k/35}<2^{0.003k}.                          \tag{5}
\]

Now put \(a_j=f(rv^j)\) for any unit \(v\) and nonzero \(r\).
An alternating sequence of \(H\) bits
\(h(rv^j)\oplus h(rv^{j+1})\) forces \(a_{j+2}=-a_j\)
through that run. Thus on its first \(H\) indices
\[
              \left|\sum a_j i^j\right|\ge H/\sqrt2 ,
\]
since all even terms coincide and all odd terms coincide
on the perpendicular axis. If \(H\le b\), (1), (4), (5) give
\[
             H\le 6\sqrt2(k+3)^2 P\,2^{-0.091k}<P^{0.91}.
\]
For the last step \(P^{0.09}<2^{0.09(k+1)}\) and
\(5+2n<2^n/1000\) for \(n\ge33\). This proves the first
assertion for \(H=\lceil P^{0.91}\rceil\).

At the actual multiplier \(v=z\), the
[odd-order argument](fermat-two-orbit-carries.md#raw-carries-on-a-single-orbit)
shows that a composite \(P\) gives odd order, hence odd \(b\).
When \(b<H\) an alternating run would repeat the same bit after
an odd number of steps within the run, impossible. This uses
only the **parity** of the order in the short-orbit case.
The prime case follows from the same cited result. In particular
at a composite at least \(\lfloor J/H\rfloor\) disjoint failures
of alternation occur among any \(J\) consecutive raw bits.

For a direct check of the logical boundary, the unit
\(v=1+2^{k/2}\) has \(v^2=2^{1+k/2}\). Thus \(h(v^2 x)\)
is the complement of \(h(x)\) for every nonzero \(x\) at **all**
indices in scope, including composite ones. The resulting bits
alternate forever on an orbit of length \(4k\). The same
rotation law is necessary at a prime for the prescribed \(z\).
A method treating that multiplier as arbitrary cannot eliminate
the small orbit.

## 4. The first weight of each block

The second raw observable of the [two orbit test](fermat-two-orbit-carries.md)
is \(W_j=w(z^j)\bmod2\). At a prime \(W_j\) alternates from
\(W_0=1\). At a composite, every \(\lceil P^{39/40}\rceil\)
consecutive samples contain an adjacent equality. As with \(U\),
the long-orbit exclusion does not assume compositeness. Here
there is also a discrepancy estimate. At a composite, for every
nonzero start \(r\) and every interval \(I\) of integer times,
\[
        \left|\sum_{j\in I}(-1)^{j+w(rz^j)}\right|
                    \le 2P^{39/40}.                            \tag{6}
\]
The specific prime control uses \(r=1\).

**Proof using a finite exact bound.** Write \(G(x)=(-1)^{w(x)}\)
with \(G(0)=1\). A signed word on \(k\) bits with no adjacent
occupied positions, including the seam, represents a residue
of minimum weight by the
[nonadjacent word argument](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue).
Every residue occurs. Indeed for \(2r\) the construction there
subtracts the padded words for \(3r-1\) and \(r-1\), reducing
\(3r\) before subtracting one, and zero has the empty word.
The total number of such words is
\[
 \operatorname{tr}\begin{pmatrix}1&2\\1&0\end{pmatrix}^k
                   =2^k+(-1)^k=P,
\]
by the transition count between unoccupied and occupied sites.
Thus each occurs once. Weighting each occupied site by the
negative sum of its two Fourier phases gives
\[
 P\widehat G(t)=\operatorname{tr} M_k(t/P),\quad
 M_l(x)=\prod_{j=0}^{l-1}
       \begin{pmatrix}1&-2\cos(2\pi 2^j x)\\1&0\end{pmatrix}
\]
in the indicated order. The [matrix estimate and interval certificate](fermat-carry-naf.md)
bound the integral of \(\|M_l\|\) by \(6\rho^l\) and the
supremum by \(6\sigma^l\), where
\[
 \rho=\sqrt2(9/10)^{1/6},\qquad
 \sigma=\sqrt2(7/4)^{1/3}.
\]

For order \(d\) take \(l=\max(0,\lfloor\log_2 d\rfloor-1)\).
The four entries of \(M_l\) have frequencies in
\([1-2^l,2^l-1]\), fitting (2). Apply it to each entry,
bound the operator norm by their absolute sum, and use the
supremum estimate on \(M_{k-l}(2^l x)\). The factor for trace
is at most two. Thus the contribution to \(\mathcal B(G)\) is
at most
\[
 288(k+3)\sqrt d\,\rho^l\sigma^{k-l}/P
    \le576(k+3)(\rho/\sqrt2)^k(\sigma/\rho)^{k-l}.
\]
The constants satisfy \(\rho/\sqrt2<2^{-0.02533}\) and
\(\sigma/\rho<2^{-0.20}\). Now \(k-l\ge\log_2(P/d)-1\).
As in (5),
\[
 \sum_{c\mid P} c^{-0.20}
 \le(1+1/128)^{k/35}\le2^{0.000322k},\qquad
 \mathcal B(G)\le1152(k+3)2^{-0.025008k}.
\]
Consequently (1) at \(\theta=1/2\) gives an absolute bound
\(1152(k+3)^2 P2^{-0.025008k}<P^{39/40}\) on intervals of
at most one orbit, using \(14+2n<2^n/125000\). An alternating
sequence of \(W\)'s attains the full interval length in this
sum. For a shorter odd orbit, an equality is automatic within
\(b+1\) terms. Also each \(2b\) consecutive twisted terms
cancel exactly by oddness. The remainder needs at most two
applications of (1). This gives (6).

## Finite controls

**FINITE-EXACT.** Run the [orbit checker](../04-computation/experiments/fermat_actual_alternation_bound.py)
and the separate [interval certificate](fermat-carry-naf.md).

    python3 -B 04-computation/experiments/fermat_actual_alternation_bound.py
    python3 -OB 04-computation/experiments/fermat_actual_alternation_bound.py

The checker works with coefficients before evaluating any phases.
It computes all cyclic trace coefficients in
\(\mathbb Z[X]/(X^P-1)\) for widths 4, 8 and 16 and verifies them
against shortest signed-power distances by breadth-first search.
It compares the ordinary binary digit product with all the starting
word signs. The frequency orbit inequality is tested at every
start, frequency and unit multiplier on odd moduli 3 through 39
(248,956 triples with the modulus specified). The exponential
constants are checked after clearing denominators, including
the large powers in §4.

At \(F_3,F_4\) both raw sequences from 1 alternate across the
cycle boundary. At \(F_5\) the full cycle from 1 has length
87,245 and the longest alternating stretches are 18 and 17 for
\(U,W\), respectively, counting across the boundary. Starting
instead at 641 gives 16 and 13, and at 6,700,417 gives 3 and 2.
The multiplier \(1+2^{k/2}\) is checked as the small-order
control in all three cases. No \(F_{33}\) orbit was evaluated.
