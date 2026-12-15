# Growing-depth gcd bounds in every short interval of consecutive primes

**PROVED using the cited analytic estimates.** Fix \(7/12<\tau<1\).
There is \(c_\tau>0\) such that for all sufficiently large \(X\), in
**every** interval \([X,X+X^\tau]\), the following holds. Take the
consecutive primes in it, form their half-gaps \(g\), and use adjacent
absolute difference \(D\). For every \(0\le d\le c_\tau\log\log X\),
\[
 \gcd\{\, |a-b|: a,b\text{ entries of }D^dg\,\}=1.
\]
In particular each such row has gcd one and is nonconstant modulo
**every** integer \(m\ge2\). The witnesses may depend on the modulus.
All inputs to the differences lie inside the interval.

This connects [uniformity over all moduli at fixed depth](hardy_gilbreath_uniform_modulus_fixed_depth_via_bounded_positive_prime_cones_20261214.md)
with [sparse markers at growing depth](gilbreath_growing_depth_sign_independent_prime_panels_20261214.md).
The [fixed-depth exponent 21/40](gilbreath_pointwise_fixed_depth_residue_breaks_20261214.md)
is smaller for fixed moduli. The point here is to allow growing depth,
arbitrary moduli, and all locations at once. Two steps matter. First, a
short-interval distribution estimate with more than logarithmic saving
allows a growing number of consecutive primes. Second, we can prevent
a long zero row using a whole block of overlapping cones, although it
would cost more to prevent a single zero in every possible subtuple.

## 1. A short-interval estimate for the sieve

Set \(x=\lceil X\rceil\), \(L=\log x\), \(H=x^\tau/2\). Choose \(v,\varepsilon>0\)
so small that
\[
 A(1-\tau+4v)<1,\qquad A=\tfrac{12}5+\varepsilon,\qquad v+1/2<\tau.
\]
Write \(Q=x^v,\ T=x^{1-\tau+2v}\). There exists a number \(B\), either
1 or a prime \(\le \exp(\sqrt L)\), such that uniformly for intervals
\(I\subset [x,2x]\) of length at most \(H+2\),
\[
 \sum_{\substack{q\le Q\\(q,B)=1}}\ \max_{(a,q)=1}
 \left|\pi(I;q,a)-\frac{1}{\varphi(q)}\int_I \frac{dt}{\log t}\right|
 \ll_\tau H\exp(-c L^{1/4}).                                      \tag{1}
\]
Here \(c>0\) may depend on \(\tau\). The error is absolute in \(H\),
including for much shorter intervals. No assertion of an asymptotic for
those lengths is intended.

Use [Landau–Page as in Maynard §6, around (6.15)](https://arxiv.org/pdf/1405.2593#page=9)
up to conductor \(R=\exp(\sqrt L)\), taking \(B\) to be the largest prime divisor
of the possible exceptional conductor, or 1 if none. For primitive
characters of conductor at most \(R\) coprime to \(B\), all nontrivial
zeros \(\rho=\beta+i\gamma\) at height \(|\gamma|\le2T\) have
\[
                         1-\beta\gg L^{-3/4}.
\]
Indeed [Khale (1.4) and (2.3)](https://arxiv.org/pdf/2210.06457)
give this for \(|\gamma|\ge10\), since
\(\log R+(\log T)^{2/3}(\log\log T)^{1/3}\ll L^{3/4}\), and below 10
apart from the possible real exceptional zero just removed. Include
zeta as conductor one, using the ordinary Vinogradov–Korobov region.

For the whole conductor family use the [Huxley–Jutila estimate stated in
Klurman–Mangerel–Teräväinen, Lemma 8.1](https://archive.mpim-bonn.mpg.de/id/eprint/4591/1/mpim-preprint_2021-33.pdf#page=25).
For \(0\le u\le1/2\) the number of zeros with \(1-\beta<u\) and
\(|\gamma|\le2T\), summed over all primitive characters of conductors
at most \(Q\), is
\[
                 \ll_\varepsilon (2Q^2T)^{Au}\ll x^{(1-\eta)u}
\]
for some \(\eta>0\). All constants in the density bound may depend on the fixed exponent slack.
Group zeros by \(j/L\le 1-\beta<(j+1)/L\). Each group up to
\(1-\beta=1/2\) contributes \(O(e^{-\eta j})\) to the sum of
\(x^{\beta-1}\). For the final partial group and all zeros with
\(1-\beta\ge1/2\) use the full count \(O(Q^2T\log(QT))\),
whose product with \(x^{-1/2}\) is power-saving. Thus the sum is
\(O(1)\) over the whole family and \(O(\exp(-c L^{1/4}))\)
over the allowed conductors at most \(R\).

To apply this counting estimate, subtract the [truncated explicit
formulas, §§11.7–8](https://dms.umontreal.ca/~andrew/Courses/Chapter11.pdf#page=5)
at two half-integer endpoints \(y,z\) of the interval, with a common
good height in \([T,2T]\) for each primitive character. Use the
[ordinary formula](https://dms.umontreal.ca/~andrew/Courses/Chapter10.pdf)
for the principal case. Endpoint rounding costs \(O(\log x)\).
Conductor-dependent constant terms cancel and
\[
                 |(z^\rho-y^\rho)/\rho|\ll Hx^{\beta-1}
\]
by integration, even for zeros close to zero. Apart from the principal
main term, the weighted prime-power sums are bounded by these zero
contributions and \(O(x L^2/T+L^2)\) per character. Replacing an
induced character by the primitive one costs at most \(O(L^2)\) on
prime powers. Orthogonality averages these errors over the characters
modulo each \(q\). Summed over \(q\), the truncation error is
\(O(Qx L^2/T)=O(Hx^{-v}L^2)\). A zero of a primitive character of
conductor \(r\) receives total weight at most
\[
          \sum_{r\mid q,\ q\le Q}\frac1{\varphi(q)}
          \ll\frac{\log(2Q)}{\varphi(r)}
\]
by \(\varphi(rj)\ge\varphi(r)\varphi(j)\) and the elementary reciprocal
totient sum. For \(r>R\) this is \(O(LR^{-1/2})\), which pays for the
entire large-conductor zero sum. For the remaining allowed conductors
use the exponential saving above. Removing higher powers costs
\(O(Q x^{1/2} L^2)\), again power-saving. Partial summation, with the
same bounds for every initial subinterval, gives (1).

## 2. Consecutive survivors among many possible offsets

Take \(k=\lfloor L^{1/20}\rfloor\). For **any** admissible set of \(k\)
distinct positive shifts \(b_i\le L^{1/2}\), there exists \(n\) with
\(x\le n<x+H\) for which at least \(\kappa_\tau\log L\) of the
\(n+b_i\) form a string of consecutive primes. This string lies inside
the target interval.

Apply [Maynard, Theorem 3.1, consecutive clause](https://compositio.nl/Content/prize2018_maynard.pdf#page=4)
with all primes, \(\mathcal A=[x,x+H)\cap\mathbb Z\), \(L_i(n)=n+b_i\),
\(\theta=v,\ \alpha=1\) and \(B\) above. The two conditions on integer
progressions follow by rounding. For the prime condition use (1) on
the translated interval for each form, replacing the integral by its
actual prime count via the \(q=1\) estimate and
\(\sum_{q\le Q}1/\varphi(q)\ll L\). This beats the required saving
\(L^{-100k^2}\) relative to \(H/L\), since \(k^2\log L=o(L^{1/4})\).
Each count is asymptotic to \(H/L\), and \(\varphi(B)/B\ge1/2\), so
one may use density parameter \(1/4\). The slope is 1,
\(b_i\le L/k^2\), and \(k\le L^{1/5}\). The lower bound
\(\gg H L^{-k}\exp(-Ck^5)\) tends to infinity. This uses the general
sieve theorem with its hypotheses checked here, without varying the
fixed cluster size in the short-interval corollary.

## 3. Two choices of offsets suffice for every modulus

Let \(D_0=\lfloor c_\tau\log L\rfloor\) with \(c_\tau\) sufficiently
small and \(Y=\lfloor L^{1/4}\rfloor\).

For \(2\le m\le Y\), take offsets \(2m p_i\), with \(p_i\) distinct
primes between \(k\) and \(k^2\), strictly above \(k\).
These are below \(L^{1/2}\). Modulo each prime \(\ell\le k\) they omit
zero if \(\ell\nmid 2m\) and otherwise occupy only zero. Larger primes
cannot be covered, so the set is admissible. Section 2 gives at least
\(D_0+2\) primes all in a single class modulo \(2m\). The whole target
interval also contains a prime outside that class. For sufficiently
large \(m\) this follows uniformly by Brun–Titchmarsh, since a single
class contains at most \(2 X^\tau/(\varphi(2m)\log(X^\tau/(2m)))\)
primes and the interval contains \(\gg X^\tau/\log X\) by (1).
For the finitely many smaller \(m\) use (1) with fixed modulus \(2m\).
Indeed the exceptional primitive real conductor, if present, eventually
exceeds every fixed bound. We took \(B\) above to be its largest
prime factor, which then also tends to infinity since a primitive real
conductor is squarefree apart from its 2-part dividing 8.

The maximal monochromatic run containing the string in this interval has
an adjacent exit on at least one side. At depth \(d\le D_0\) a wholly
internal cone gives zero modulo \(m\). Taking the exit gap and \(d\)
internal gaps gives a nonzero residue, since at each step only the
extreme entry is nonzero modulo \(m\) and it passes on up to sign.

For **all** \(m>Y\), a single other bank will do. Choose \(k\) distinct
primes in \((Y/2,Y]\) as offsets, again admissible. We can choose them
so that every \(t=2(D_0+2)\) of them, put in increasing order, have a
nonzero row at depth \(D_0+1\) of the half-gap triangle. To see this,
choose a uniform \(k\)-subset of the \(M\gg Y/\log Y\) available primes.
The number of bad \(t\)-subsets of the whole pool is at most
\[
                 M^{t/2}(2^{D_0+1})^{t/2}.
\]
The first \(D_0+2\) prime labels are free. Each next label must give
a zero apex for the latest depth-\((D_0+1)\) cone. The new half-gap
undergoes \(D_0+1\) absolute-difference folds against fixed previous
values, with at most two inverse choices per fold. Each bad subset
is included with probability at most \((k/M)^t\). Hence the expected
number included is at most
\[
                     (k^2 2^{D_0+1}/M)^{t/2}=o(1),
\]
taking \(c_\tau\log 2<1/10\). Also take \(c_\tau\) small enough that
\(t\le\kappa_\tau\log L\). Apply §2 to a good bank. Any \(t\)
consecutive survivors have the claimed nonzero row by translation
invariance. Thus every earlier row through \(D_0\) is nonconstant as
integers, and all its entries are less than \(Y\). This proves the
claim for all \(m>Y\) simultaneously. Together the two constructions
prove the gcd assertion. ∎

## 4. The last two positive payments on a first-failure path

At a hypothetical first nonbinary apex \(h\ge2\) of the actual
half-gap wall at depth \(N\), trace the strictly larger parents back
to the top and read this path forward. A payment is the height of the
other parent. Write \(s<N\) for the last earlier wall 1. The
[anchored mismatch theorem](gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md)
implies \(s\gg_\epsilon N^{1-\epsilon}\) for every fixed \(\epsilon>0\).
Indeed the wall parities through \(N-1\) vanish after \(s\), so Pascal
inversion gives the top half-gap bits through \(N-1\) period
\(2^{\lceil\log_2(s+1)\rceil}\) whenever it fits. A period bounded
by a fixed subunit power of \(N\) is impossible there.

The first \(N-s\) cells of row \(s\) equal 1, since the first departure
from a constant row reaches the wall at precisely its index. Its last
cell must equal \(h+1\), since its difference from 1 is \(h\ge2\).
The final positive payment is therefore 1 into row \(s+1\). Let \(u\)
be the first row where the path attains \(h+1\). The support of that
last row-\(s\) cell in row \(u\) consists entirely of multiples of
\(h+1\), by the [zero-payment gcd argument](gilbreath_prime_gcd_fences_and_late_tolls_20261214.md).
Start at height \(h+1\) and extend its interval one site at a time.
If all the old entries are divisible by \(h+1\), a skipped sibling
of value zero forces the newly exposed extreme to be divisible too,
because its contribution modulo \(h+1\) passes along the edge up to sign.

Consequently **\(u\gg\log\log N\)** for every sufficiently late first
failure, independently of the origin and height. Indeed the underlying
final \(s+2\) primes ending at \(Z\asymp N\log N\) contain all the
primes of a numerical interval \([X,X+X^{2/3}]\) near \(Z\), even
using just \(s\gg N^{3/4}\) and the minimum prime spacing. Apply the
gcd theorem there. This forces a penultimate positive payment and puts
it beyond a growing depth. For the remaining
[6 to 2 branch](gilbreath_height_six_terminal_three_colour_route_decoder_20261214.md)
this supplies the log-log lower bound without a zero-location
hypothesis. It still permits a long height-three plateau with a later
entrance. No quantitative control is proved at polynomial entrance
depths, and Gilbreath remains open.

### Three payments, with one unit lost at each

If the total loss is three, the payment into \(u\) cannot be the
initial payment when \(N\) is sufficiently large. Hence there are
exactly three positive payments, all one. Write \(G=h+3\) for the
starting height. The plateau at \(G-1\) starts in row one, so its
support just before the second payment uses \(u\) top gaps all
congruent to 1 modulo \(G-1\). The initial pair is \(G,1\) in some
order and all intervening first differences are divisible by \(G-1\).
For every odd prime \(q\mid G-1\), the \(u+1\) supporting primes
advance by 2 modulo \(q\). Among \(2q\) such primes there would be
two multiples of \(q\), impossible even if one equals \(q\). Thus
\(2q>u+1\gg\log\log N\) simultaneously for every such divisor.
This argument does not restrict the case where \(G-1\) is a power
of two.

## Finite check

Run the [checker](../04-computation/experiments/gilbreath_local_gcd.py)
from the repository root.

    python3 04-computation/experiments/gilbreath_local_gcd.py
    python3 -O 04-computation/experiments/gilbreath_local_gcd.py

**FINITE-EXACT.** Both modes pass 44,226 words with an exit at either
end for moduli 2 through 14, and 22,698 subsets from a pool of 16
prime offsets, with 4, 39 and 45 bad subsets for test depths 0, 1
and 2. All 269 first failures among positive words starting at 1 of
length 2 through 7 on the alphabet 1 through 6 have the required
final row and divisible interval. In each of 100 adjacent bins of
width 10,000 covering \([10^6,2\cdot10^6)\), the actual pair-difference
gcd was one at each of depths 1, 3, 6 and 12. This tests the finite
mechanisms only. It gives no effective threshold for the theorem.
