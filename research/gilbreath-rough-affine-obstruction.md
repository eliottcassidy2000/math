# A long genuine prime block cannot recur as consecutive rough integers

**PROVED using the cited distribution results.** A fixed finite
[Gilbreath shape can recur in a growing rough sieve](euler-gilbreath-rough-adjacency-in-every-carry-chamber.md).
Here the source is itself a growing interval of consecutive primes.
The order of the quantifiers changes the conclusion. The whole group
of prime labels forces most source composites that passed the sieve
to remain between the new labels. In addition, [the signed second
row alone](#rigidity-from-just-the-signed-second-row) determines
the full block among long consecutive-prime blocks below a common
ceiling.

Let \(I=(X,X+H]\), where \(X^{1-o(1)}\le H\le X\), and \(L=\log X\).
Write \(m\sim H/L\) for the number of primes in \(I\).
Delete any \(D=o(m)\) of these primes. Let \(p_-,p_+\) be the first
and last retained primes. Use a nonconstant integral affine map
\[
                   F(t)=at+b,\qquad a\ne0.
\]
The coefficients can depend on all the primes with no size limit.
Assume all retained prime images are positive and \(Z\)-rough,
meaning they have no prime divisor at most \(Z\). Reflection is
allowed. All intermediate images are positive by linearity.

## Forced extra labels for fixed powers

Fix \(0<\delta<1/2\) and \(Z=X^\delta\). Then for every fixed \(A>0\)
the following hold uniformly in the deletions and the affine map.

1. The primes \(q\le Z\) with \(q\nmid ab\) satisfy
   \[
             \sum_{q\le Z,\ q\nmid ab}\frac1q
               \ll_{\delta,A} D/m+L^{-A}.                         \tag{1}
   \]
2. Among **all** \(Z\)-rough integers \(t\in(p_-,p_+)\), at most
   \(O_{\delta,A}(D+H/L^A)\) have a nonrough image. In particular
   at least
   \[
          \left(\log\frac{1-\delta}{\delta}+o(1)\right)\frac{H}{L}
                                                                    \tag{2}
   \]
   distinct extra \(Z\)-rough labels lie strictly between the
   extreme images, from source semiprimes alone. The retained list
   cannot be consecutive in that sieve.
3. If \(b\ne0\) and \(D=o(m/L)\), then
   \[
        \log|ab|\ge (1-o(1))Z,\qquad
        \log\max(|a|,|b|)\ge(1/2-o(1))Z.                          \tag{3}
   \]
   Both constants are sharp for roughness of the retained images.
   Even for \(D=o(m)\) we obtain \(\log|ab|\ge Z^{1-o(1)}\).

For \(D=0\), the minimum possible number of extra rough labels
is the number of \(Z\)-rough composites strictly inside the source
block, up to \(O_{\delta,A}(H/L^A)\). The identity attains this
count, as does translation by the product of the primes through
\(Z\). For \(1/3<\delta<1/2\), these composites are all semiprimes
for large \(X\), so (2) has the sharp leading constant.
The proof below also reaches cutoffs close to the square root.

## A common missing class across the whole group

Call the primes in (1) exceptional for \(F\).
For each \(q\le Z\), both \(a,b\) cannot vanish modulo \(q\).
If exactly one vanishes, every \(Z\)-rough input passes this
test after mapping. If neither vanishes, every source prime in
the one reduced class
\(u_q=-b/a\bmod q\) must have been deleted.

We use [Timofeev's short interval Bombieri–Vinogradov theorem as
quoted by Koukoulopoulos, (1.1), first range](https://arxiv.org/pdf/1405.6592#page=1).
For each fixed \(A>0\) and all \(Q\le X^\delta\),
\[
 \sum_{q\le Q}
 \max_{(u,q)=1}
 \left|\sum_{\substack{p\in I\\p\equiv u\bmod q}}\log p
                  -\frac H{\varphi(q)}\right|\ll_A H L^{-A}.
                                                                    \tag{4}
\]
Indeed \(H\) exceeds \(X^{3/5}L^{2A+129}\) and
\(X^\delta\le H/(\sqrt X L^{A+64})\) eventually. The sum here
allows all positive integer moduli. The term at modulus one gives
the prime count and implies \(p_- = X+o(H)\) and
\(p_+=X+H-o(H)\), by applying it to fixed fractions at either end
and using \(D=o(m)\).

Discard from the exceptional primes those with
fewer than \(H/(2(q-1))\) in log weight in their forbidden class.
Their reciprocal sum is \(\ll_A L^{-A}\) by (4). Call the rest
\(E\), put \(S=\sum_{q\in E}1/q\), and for each prime \(p\in I\)
let \(T_p=\sum_{q\in E}[p\equiv u_q\bmod q]\). Then
\[
      \sum_{p\in I}T_p\gg mS,\qquad
      \sum_{p\in I}T_p^2\ll_\delta m(S+S^2).
\]
Here and below sums indexed by \(p\) are over primes. For the
second inequality use the [Brun–Titchmarsh inequality, Theorem 3.9](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=109)
on a single reduced class for the diagonal and on the joint CRT
class modulo \(qr\) for two distinct \(q,r\in E\).
The largest modulus is at most \(X^{2\delta}\), so
\(\log(H/(qr))\gg_\delta L\). Since \(T_p\) is supported on
the deleted primes, Cauchy–Schwarz yields
\(S^2\ll_\delta (D/m)(S+S^2)\), proving (1).
The common deleted set matters. Summing an allowance of
\(D\) independently over the primes would lose this conclusion.

## Transferring the rough composites

Uniformly for each exceptional \(q\), the count of rough integers
in \(I\) congruent to \(u_q\bmod q\) is \(\ll_\delta H/(qL)\).
Here is an elementary upper sieve that also supplies weights for
the refinement below. Set \(R=\lfloor X^\gamma\rfloor\) with
\(\gamma=\min(1/250,\delta/2)\). Use
\[
 G=\sum_{\substack{d\le R\\ (d,q)=1}}\frac{\mu(d)^2}{\varphi(d)},
 \qquad y_d=\frac{\mu(d)[(d,q)=1]}{\varphi(d)G},\qquad
 \lambda_d=d\sum_{\substack{j\le R\\d\mid j}}\mu(j/d)y_j.
\]
Here \(G\gg\log R\), uniformly in prime \(q\). In fact summing
\(1/n\) over \(n\le R\) coprime to \(q\) gives at least half the
harmonic sum, and collecting by squarefree kernel \(d\) costs at
most \(1/\varphi(d)\) per \(d\) by summing the geometric series.
We have \(\lambda_1=1,\ |\lambda_d|\le R\), and the weights vanish
when \(q\mid d\). Inversion gives
\[
 \sum_{d,e\le R}\frac{\lambda_d\lambda_e}{[d,e]}
       =\sum_{j\le R}\varphi(j)y_j^2=1/G
\]
by the divisor sum for \(\gcd(d,e)\), where \([d,e]\) denotes lcm.
The square of \(\sum_{d\mid t,\ d\le R}\lambda_d\) majorizes
the rough indicator. Sum over the progression and expand, using
\(H/(q[d,e])+O(1)\) by CRT for every contributing pair. This
gives \(H/(qG)+O(R^4)\ll_\delta H/(qL)\).
Summing over (1) proves the claimed loss of rough inputs.

For completeness count the semiprimes. First use an interval
\((Y,Y+J]\subset I\) with \(J\sim H\) or a fixed positive fraction
of \(H\). Count products \(rs\), where \(r,s\) are primes and
\(Z<r\le\sqrt Y\), \(Y/r<s\le(Y+J)/r\). Each is counted once.
The modulus-one case of (4) at scale \(Y/r\) gives uniformly
\((1+o(1))J/(r\log(Y/r))\) choices of \(s\), since the interval
length is \((Y/r)^{1-o(1)}\). Partial summation with the prime
number theorem gives
\[
 \sum_{Z<r\le\sqrt Y}\frac{J}{r\log(Y/r)}
   \sim \frac{J}{L}\int_\delta^{1/2}\frac{du}{u(1-u)}
   =\frac{J}{L}\log\frac{1-\delta}{\delta}.
\]
Pairs with both factors above \(\sqrt Y\) have only \(O(J/L^2)\)
possibilities. Indeed each prime \(r\) between \(\sqrt Y\) and
\(\sqrt{Y+J}\) offers \(O(J/(rL))\) choices, and the sum of their
reciprocals is \(O(1/L)\). Take \((Y,Y+J]=(p_-,p_+]\).
All but \(o(H/L)\) of these products have rough images by the
previous bound, and injectivity keeps their images distinct from
all retained labels. This proves (2).

For (3) the total \(\log q\) over exceptional primes is at most
\(Z\log Z\) times (1). This is \(o(Z)\) for \(D=o(m/L)\).
Every other prime divides \(ab\), so apply the prime number
theorem. Split the primorial through \(Z\) into two coprime
parts \(a,b\) by assigning 2 to \(b\), then assigning each
successive prime to the smaller part. The log imbalance is at most
\(\log Z\). All prime images pass and \(a\) is odd, attaining (3).
For the weaker deletion assumption, if \(\log|ab|\le Z^{1-\tau}\)
for any fixed \(0<\tau<1\), the reciprocal sum of its prime
divisors above \(Z^{1-\tau/2}\) tends to zero. The full prime sum
between \(Z^{1-\tau/2}\) and \(Z\) tends to
\(-\log(1-\tau/2)>0\) by the prime number theorem and partial
summation, contradicting (1).

## Consequence for genuine primes and the scale of the image

**PROVED.** If all retained images are prime, then either \(F(t)=t\)
or the largest image \(Y\) satisfies
\[
                         \log Y\ge X^{1/2-o(1)}.                  \tag{5}
\]
Here and below this lower bound means at least \(X^{1/2-\eta}\)
eventually for each fixed \(\eta>0\). The image primes need not
be consecutive. If \(b=0\) positivity and primality imply \(a=1\).
Otherwise for any fixed \(\delta<1/2\) as above, discard the
at most \(X^\delta=o(m)\) additional inputs whose images are
primes \(\le X^\delta\). Apply the last assertion of (3).
Since \(|a|\le Y\) and \(|b|\le(1+2X)Y\), this gives (5) on
letting \(\delta\) approach \(1/2\). This extends the
[upper obstruction for translations of size \(O(X)\)](weil_gilbreath_actual_prime_tail_sharp_translation_overlap_20261214.md)
in the regime of nearly complete retention.

There is a different statement for the **image** cutoff
\(Y^\beta\), fixed \(0<\beta<1/2\). Suppose the retained images
are consecutive \(Y^\beta\)-rough integers. Then (5) is necessary,
even allowing the identity map. First \(Y\ge p_+-p_-\sim H\),
so the images are rough at \(X^\delta\) for some fixed
\(0<\delta<\beta\). If \(b\ne0\), (3) already forces \(Y\)
to exceed every polynomial in \(X\). Thus the images are rough
at \(X^\delta\) for **every** fixed \(\delta<1/2\), proving (5).
If \(b=0\), then \(a\) is positive. For \(a\ge2\), the interval
between the extreme images has length \(\sim aH=(aX)^{1-o(1)}\)
and lies above the roughness cutoff. The modulus-one estimate
gives \(\sim aH/\log(aX)\) genuine primes there, all intermediate
rough labels distinct from the composite images. If \(a=1\)
choose \(\beta<\delta<1/2\). The source semiprimes counted
in (2) have both factors above \(Y^\beta\) since \(Y\le 2X\).
Thus neither case with \(b=0\) gives consecutiveness.

The integral slope requirement here is automatic for a map to odd
integers, even if the proposed scale was initially real. The gcd of
differences of the retained source primes is 2. Indeed that gcd
is \(O(L)\) by the mean spacing, and (4) for moduli up to \(O(L)\)
shows that a single class modulo 4 or any odd prime in that range
cannot contain all but \(o(m)\) of the primes. For nonreduced
classes this is immediate, and for reduced ones the main term is
at most half the total. By Bézout twice the slope must therefore
be an even integer. The intercept is then integral as well.

Actual Gilbreath triangles whose labelled gap lists agree up
to a common positive integer dilation, with or without reversal,
have labels related by exactly such an affine map by summing gaps.
The \(s+2\) terminal vertices in the
[last-one construction](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-FOUR-DATES.md#at-the-wall-the-last-unit-comes-separately)
have length \(n^{1-o(1)}\) in ranks for a hypothetical late first
failure at row \(n\). Their endpoint is \(n^{1+o(1)}\). They
therefore contain a block as above ending at that prime, by
cutting at half the endpoint if necessary. For exactly matching
gap lists the restriction to a consecutive subblock preserves
consecutiveness of the image. Thus these obstructions apply at
the required growing width.

No result here excludes a failure on the **original** prime
tape. Also, identical comparison signs alone need not fix
the gap list. For a fixed finite source followed by arbitrarily
large target scales, (5) makes no exclusion.

## Refinement up to a power below the square root

**PROVED.** Continue with \(D=o(m)\), put \(V=p_+\) and suppose
\[
                    2\le Z\le\sqrt V-X^{9/20}.
\]
Then a consecutive \(Z\)-rough image is impossible. Here \(Z\)
is measured on the **source** scale. Unlike the fixed-power
statement, this assertion also treats a cutoff with a small
relative deficit from the square root. At \(Z\ge\sqrt V\)
with \(Z<p_-\) the full undeleted source itself is consecutive
in the rough sieve, since every intermediate composite has a
prime divisor at most \(\sqrt V\). We do not settle the last
\(X^{9/20}\) of the cutoff range.

As before call \(q\le Z\) with \(q\nmid ab\) exceptional.
Their reciprocal sum is \(o(1)\). Indeed for each fixed
\(\delta<1/2\) the argument for (1) applies to just the
exceptional primes up to \(\min(Z,X^\delta)\). The prime sum
between \(X^\delta\) and \(\sqrt{2X}\) tends to
\(\log(1/(2\delta))\), arbitrarily small.

Set \(U=X^{9/20}/4\). Take two primes \(r,s\) from
\[
             J=(\sqrt V-2U,\sqrt V-U].
\]
There are \(\gg U^2/L^2\) ordered pairs by the modulus-one
prime estimate, since \(J\) has length of order
\((\sqrt V)^{9/10}\), within its stated first range.
All products \(rs\) are rough, exceed \(p_-\) since
\(V-p_-\sim H\gg U\sqrt V\), and are strictly below \(V\).
For any exceptional prime \(q\), the product class
\(rs\equiv u_q\bmod q\) catches at most
\[
                             O(U^2/(qL^2))                     \tag{6}
\]
ordered pairs, uniformly. For \(q\le X^{3/10}\), fix \(r\)
and use Brun–Titchmarsh in \(s\) since \(U/q\gg X^{3/20}\).
Thus (6) for larger \(q\), proved next, finishes the result.
All exceptional primes together catch only \(o(U^2/L^2)\)
pairs. The remaining products have rough images and each
product is counted at most twice.

### A uniform two-prime product bound

Fix \(X^{3/10}<q\le\sqrt{2X}\), prime, and any nonzero
\(u\bmod q\). In the field of \(q\) elements consider the
\(q-1\) points \((v,u/v)\) for \(v\ne0\). Their additive energy,
counting ordered equal sums of two points, is at most \(3q^2\).
Indeed a nonzero first-coordinate sum and its second-coordinate
sum fix both the sum and product of the two arguments, hence
at most two ordered pairs. A zero first-coordinate sum gives
only the origin, with \(q-1\) pairs.
By character orthogonality the sum of fourth powers of the
absolute unnormalized Fourier coefficients is at most \(3q^4\).
Each nonzero frequency has \(q-1\) distinct frequencies of the
same magnitude by \((v,w)\mapsto(cv,w/c)\). Thus every nonzero
frequency has coefficient \(O(q^{3/4})\).

For integers \(d,e\) coprime to \(q\), count integer pairs in
\(J^2\) with \(d\mid r,e\mid s\) and \(rs\equiv u\bmod q\).
On writing \(r=dr',s=es'\) use the preceding curve with
\(u/(de)\) in place of \(u\). A consecutive interval of length
\(W\) reduced modulo \(q\) with multiplicities has normalized
Fourier coefficient \((W+O(1))/q\) at zero and sum of absolute
nonconstant coefficients \(O(\log q)\), by the geometric sum
bound \(1/(2h)\) at distance \(h\) from zero. Expanding both
intervals, the number is
\[
 \frac{(q-1)U^2}{q^2de}
   + O\left(q^{3/4}\left(L^2+\frac Uq L\right)+1+\frac Uq\right).
\]
The last two terms allow endpoint rounding. Since \(q\le\sqrt{2X}\)
and \(q>X^{3/10}\), the error is \(O(X^{3/8}L^2)\).

Use the squared divisor majorant above independently in \(r\)
and \(s\) with \(R=\lfloor X^{1/1000}\rfloor\). The primes in
\(J\) exceed \(R\). Each lcm from the expansion is at most
\(R^2<q\). The main term is \((q-1)U^2/(q^2G^2)\), and the total
error is \(O(R^8 X^{3/8}L^2)\) from at most \(R^4\) terms with
coefficients at most \(R^4\). This is \(o(U^2/(qL^2))\) since
\(3/8+8/1000<2/5\). This proves (6).

## Rigidity from just the signed second row

**PROVED using the cited short-interval estimate.** Fix
\(0<\epsilon<5/12\). For all sufficiently large \(M\), take two
blocks of \(n\ge M^{7/12+\epsilon}\) consecutive primes, all at most
\(M\). Traverse the first in increasing order and the second in
either order. Form their lists \(x_i,y_i\) of positive distances
between neighbors. If a single real \(\lambda>0\) satisfies
\[
           y_{i+1}-y_i=\lambda(x_{i+1}-x_i)
                      \quad(0\le i<n-2),                         \tag{8}
\]
then the two prime blocks agree term by term, including the
traversal direction, and \(\lambda=1\). Thus the **second**
absolute-difference row just up to a common dilation, with its
comparison signs, recovers all the labels among such actual blocks.
The gap magnitudes, the first label and all higher rows can be
discarded. This concerns all starting positions within the range.

For the proof take \(7/12<\tau<7/12+\epsilon\). Each aligned
middle half of either block lies above \(n/5\), spans at least
\(n/3\), and contains every prime in the interval it spans.
Consequently each contains the complete primes of some
\([T,T+T^\tau]\) with \(T\gg n,\ T\le M\). Endpoints may be moved
inward by two to give strict containment. Throughout the two
middle halves all gaps are even, so put \(g=x/2,\ f=y/2\)
there. Three facts hold in each such subinterval.

1. The gcd of pairwise differences of half-gaps is one by
   [the local gcd theorem at depth zero](gilbreath-growing-depth-local-gcd.md).
2. There is a half-gap at most \(C_\tau\) for a fixed constant.
   Use [the consecutive survivors argument, §2](gilbreath-growing-depth-local-gcd.md#2-consecutive-survivors-among-many-possible-offsets)
   with a sufficiently large **fixed** number \(k\) of shifts
   instead of a growing number. Use the shifts \(P,2P,\ldots,kP\)
   for \(P=\prod_{p\le k}p\). They are admissible, and their fixed
   diameter satisfies every size restriction there eventually.
   The same estimate gives the hypotheses of
   [Maynard's Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2)
   with density \(1/4\). Choose \(k\) so the consecutive clause gives
   at least two primes. The constant depends only on \(\tau\).
3. For each fixed odd prime \(q\) there are \(q\) consecutive primes
   congruent to one another modulo \(q\). The same argument works
   with \(k\) fixed sufficiently large for \(q\) primes and all
   shifts multiples of \(qP\). Here we need only one such \(q\).

Equation (8) gives \(f=\lambda g+b\). Taking differences within
the middle halves and using the two gcd values shows both
\(\lambda\) and \(1/\lambda\) are integers, so \(\lambda=1\).
Then \(b\) is integral with \(|b|\le C_\tau\) by comparing minima.
Choose a fixed odd prime \(q>C_\tau\). In a run given by fact 3
in the first middle half, the corresponding second block advances
by \(\pm 2b\bmod q\) at each step, with fixed traversal direction.
If \(q\nmid b\) its \(q\) entries cover zero, impossible because
they are primes greater than \(q\). Thus \(b=0\).

It follows throughout the blocks that the second labels have
form \(\sigma p_i+c\), with \(\sigma=\pm1\) and \(|c|\le2M\).
Use [the short-interval progression estimate (1)](gilbreath-growing-depth-local-gcd.md#1-a-short-interval-estimate-for-the-sieve)
on the middle source interval, shortened by a factor of two if
needed. It supplies **all** reduced classes for every prime
\(q\le(\log M)^2\) except possibly one prime. Indeed
\(\log T\asymp\log M\), and the entire summed error is smaller
than even the smallest of these main terms. If \(q\nmid c\),
the class \(-\sigma c\bmod q\) supplies an input whose paired
output is divisible by \(q\), impossible in the middle half.
Thus the product of these primes divides \(c\). Even omitting
one prime its logarithm is \((1+o(1))(\log M)^2\) by the prime
number theorem. Hence \(c=0\) and positivity forces \(\sigma=1\).
This proves (8)'s rigidity assertion.

**Error tolerance.** Put \(s=\lceil M^{7/12+\epsilon}\rceil\).
Distinct ordered prime blocks disagree with (8), at *every* fixed
positive scale, in at least \(\lfloor(n-2)/(s-2)\rfloor\) places.
Partition the second row into disjoint stretches of \(s-2\)
comparisons. One fully matching stretch gives \(s\) identical
consecutive primes and hence equality throughout by the fixed
starting indices and direction. This proves the bound.
At fixed width there is no such general conclusion. For example
the consecutive triples \((5,7,11)\) and \((11,13,17)\) even
have identical gaps. And a match only at the apex need not
give a matching stretch of the second row.

In particular for a hypothetical arbitrarily late first failure,
the terminal block described above has enough labels for (8) with
\(M\) its final prime. It cannot have a distinct signed second-row
copy anywhere earlier. This is a uniqueness constraint. It does
not show that a failure would require two such copies.

### Reconstructing the primes from their relations alone

In fact a decoder on promised inputs uses no primality tests on
any candidate label. It only needs the labelled second row up to
positive scale with signs, the ceiling \(M\) and the small auxiliary
primes through \((\log M)^2\). Use consecutive central vertices
of ranks \(\lfloor n/4\rfloor,\ldots,\lfloor 3n/4\rfloor\)
with indices starting at zero. In this description the original
block may have been traversed in either direction.

* Normalize the **central** signed row to a primitive integer
  vector by clearing denominators of the ratios and dividing by
  the positive gcd. It is nonzero. It equals the signed differences
  of the true central half-gaps. Indeed the gcd of successive
  differences equals the gcd of all pair differences by telescoping.
  Apply that same normalization factor everywhere, including outside
  the central segment, where half-integers are allowed.
* Take prefix sums on the central segment and subtract the minimum.
  This gives \(v_i=g_i-\min g\) there. Scan odd primes
  \(q\le(\log M)^2\) for a run of \(q-1\) consecutive identical
  residues \(v_i=w\bmod q\). Such a run forces
  \(\min g\equiv-w\bmod q\), since otherwise the \(q\) labels
  traverse the entire field. Use the largest successful \(q\).
  It tends to infinity by fact 3 applied to each fixed prime,
  whereas the minimum stays bounded by fact 2. The least
  **positive** representative therefore gives the exact minimum
  eventually. This test does not require knowing \(C_\tau\).
  Recover the remaining gaps by the signed differences.
* Integrate the distances from the first central vertex to get
  increasing offsets \(h_i\) with \(h_0=0\) there. The labels are
  \(\sigma(t+h_i)\) with \(t\) an unknown signed starting prime.
  For every small prime \(q\le(\log M)^2\) for which the
  central offsets occupy exactly \(q-1\) residues, take
  \(t\equiv-w_q\bmod q\) where \(w_q\) is the missing class.
  This holds because none of the labels can be divisible by \(q\).
  The progression estimate ensures this test succeeds for all
  but at most one small prime. Their product exceeds \(2M\).
  CRT recovers the unique \(t\in[-M,M]\), its sign gives
  \(\sigma\), and integration recovers every labelled position.

The decoder is asymptotic and assumes a true block. It cannot
certify that an arbitrary proposed shape came from primes. There
are two different uses of the prime group here. Constant residues
of successive *gaps* fix an integration constant. The one missing
residue of the *positions* fixes the other.

## Allowing several alternative reconstructions at each prime

**PROVED.** Fix \(j\ge1\). Offer at most \(j\) nonconstant
affine functions of the source label, with arbitrary real
coefficients, none the identity. For each retained prime choose
one function, with no restriction on how that choice depends on
the whole list. Suppose its image is a positive prime at most \(Y\).
Then
\[
                         \log Y\ge X^{1/(2j)-o(1)}.             \tag{7}
\]
No output adjacency or injectivity across different functions is
required. The same conclusion holds if an identity option is used
only \(o(m)\) times. If it may be used everywhere there is no such
bound.

Discard functions used at most once, losing at most \(j\) inputs.
At least one function remains because the retained set grows.
Each remaining function interpolates between two pairs of integer
labels, so has the form
\[
                   (a_i t+b_i)/c_i,\qquad
 0<c_i\le 2X,\quad 0<|a_i|\le Y,\quad |b_i|\le 4XY
\]
with integers \(a_i,b_i,c_i\). A positive rational dilation other
than one maps at most one prime to a prime, by reducing the
fraction. A negative dilation maps none. Thus \(b_i\ne0\).

Suppose to the contrary that \(\log Y\le X^\lambda\) along a
subsequence for some fixed \(0<\lambda<1/(2j)\).
Choose mutually disjoint exponent intervals
\((\lambda_i,\mu_i]\) inside \((\lambda,1/(2j))\), one for each
remaining function, and let \(E_i\) consist of the primes
\[
 X^{\lambda_i}<q\le X^{\mu_i},\qquad q\nmid a_i b_i c_i .
\]
We can pass to a subsequence with fixed number of functions.
Each \(E_i\) has reciprocal sum bounded above and below by
positive constants. The excluded primes in that interval have sum
\(O((X^\lambda+\log X)/X^{\lambda_i})=o(1)\) by the bounds on
the coefficients, and the full sum tends to
\(\log(\mu_i/\lambda_i)\).

For each source prime \(p\) count the tuples
\((q_i)_i\in\prod_i E_i\) such that \(a_i p+b_i=0\bmod q_i\)
for **all** \(i\). Write \(T_p\) for this count. Each tuple
specifies one reduced residue class modulo \(\prod_i q_i\),
and these products are distinct because the intervals are
disjoint. With \(\sigma=\sum_i\mu_i<1/2\), equation (4) therefore
gives \(\sum_p T_p\gg m\). Here the sum is over all source primes
before deletion, and the main term in logarithmic weights is
\(H\prod_i\sum_{q\in E_i}1/(q-1)\).

For two tuples their joint modulus is at most \(X^{2\sigma}\),
so Brun–Titchmarsh bounds the second moment by
\[
 \sum_p T_p^2\ll m\prod_i\left(
   \sum_{q\in E_i}\frac1{q-1}
     +\left(\sum_{q\in E_i}\frac1{q-1}\right)^2\right)\ll m.
\]
The single sums allow repetitions between the two tuples.
Cauchy–Schwarz now gives \(\gg m\) source primes at which every
candidate, if integral, has a specified prime divisor at most
\(X^\sigma\). Each function can output a prime that small at
at most \(X^\sigma\) inputs by injectivity. Even with all deletions,
these exceptions cannot cover the simultaneous obstructions.
This proves (7).

For example a pointwise choice between the two orientations
\(6k-1,6k+1\) after a common affine change of coordinates can
be treated this way when it really gives two affine functions
of the original prime, neither the identity. In the actual
[orientation reconstruction](gilbreath-six-collatz.md) a site
may stay in place. A sparse change of sites is not excluded
by (7). This distinction prevents a direct inference that a
reconstructed word must disagree with the genuine one.

## Finite controls

**FINITE-EXACT.** Run the [checker](../04-computation/experiments/gilbreath_rough_affine_obstruction.py).

    python3 -B 04-computation/experiments/gilbreath_rough_affine_obstruction.py
    python3 -OB 04-computation/experiments/gilbreath_rough_affine_obstruction.py

For \(1000<p\le2000\) it exhausts the \(210^2\) pairs of
coefficients modulo the primorial through 7. All 768 pairs taking
the 135 primes into 7-rough labels also take the 93 interior
7-rough composites into rough labels. Delete the primes congruent
to 1 modulo 7. Now 384 additional maps work, each losing 21 of
those composites, showing how a collectively missed class changes
the result. These counts concern the images of the source integers
only. A nonunit slope modulo 210 can also make previously excluded
integers rough.

The script checks the sieve normalization at \(R=15\) and the
energy bound on all 267 nonzero product classes through prime
43. At \(100000<p\le200000\) every reduced class occurs through
prime 97. Splitting the primorial through 100 as in (3) leaves
all 8,392 prime and 3,687 interior rough semiprime images rough.
At the square-root cutoff the identity has no extra rough labels.

For the signed second row the checker exhausts all 78,498 primes
through \(10^6\), including blocks starting at 2, in **both**
traversal directions. The first width at which the signed row
up to positive scale uniquely identifies every ordered block
is **15 primes**. To compare integer vectors exactly, divide
by the positive gcd of their entries, leaving zero unchanged.
Reversal negates and reverses the signed vector. At width 15 the
\(2(78\,498-15+1)=156\,968\) records are all different.
Any collision at greater width would restrict to one at width 15.
At width 14 the blocks starting at 12,323 and 36,473 have the
identical signed second row
\[
           (8,-10,22,-22,-2,10,-2,-2,-4,4,4,-8).
\]
In fact the blocks are translates by 24,150. This finite threshold
does not determine the rate of growth of the required width.

The decoder is checked separately on every 10,000-prime block
starting at index \(0,1000,\ldots,68000\) in the same list
(index zero is 2). Both directions are used. Give it only 37 times
the signed second row, the ceiling and the auxiliary primes through
181. All **138** ordered lists are recovered exactly. In 50 tests
the largest successful constant-residue prime was 3, in 88 it
was 5. The recovered minimum half-gap was one in each middle
segment. A direct implementation with rational numbers and the
integer implementation in the checker returned the same counts.
