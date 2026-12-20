# Sharp parity defects in prime-clock affine covers of codimension two

Let the odd prime m≥7 act by full Frobenius on W=F_(2^m)/F_2, n=m−1, and write e=ord_m(2). Consider invariant covers by **distinct** affine (n−2)-flats, covering every nonzero vector at least once. The parity discrepancy is P=1+Σ 1_L. Fix ε=P(0), and require P≠0. The sharp minimum number of defective nonzero points is:
```
ε=0:  2^(n−1)−2^(n−e−1)           if e odd or e<n;
      2^(n−1)+2^(n−e/2−1)         if e=n.

ε=1:  2^(n−1)+2^(n/2−1)−1         if e odd;
      2^(n−1)−2^(n−e/2−1)−1       if e even.
```
For clock seven the respective minima are 28 and 35. For clock eleven they are 528 and 495. This sharpens the general [parity-defect floor](https://github.com/eliottcassidy2000/math/blob/0a22146543759df03d0f61a3717ede4fab64215d/research/lagrange-five-seam-selector-parity-defect-support.md) in the codimension-two clock setting. The construction does not claim that the flats are the agreement sets of a single affine selector.

## Optimize the invariant discrepancy

The indicator of each cover flat is quadratic, so P is an invariant Boolean quadratic. The [quadratic seam block calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7bd172b71d8791ad9871171f2554f86e7fa95572/research/nemenyi-project11-first-quadratic-seam-distance.md) already gives the minimum nonzero weight with P(0)=0. For P(0)=1, write P=1+Q and maximize the weight of a normalized invariant quadratic Q. If e is odd, active blocks come in dual pairs and are all split: weight is 2^(n−1)−2^(n−r/2−1) at rank r>0. It is largest at full rank n, attainable by activating all dual pairs. If e is even, each active irreducible has dimension e and negative quadratic sign. The maximum is attained by a single such block, with weight 2^(n−1)+2^(n−e/2−1). Complement the weight and subtract one for the origin. These lower bounds do not assume anything else about the cover.

## Realize all invariant quadratics by genuine covers

Start with the family of *all* distinct affine (n−2)-flats of W. Each point is covered exactly [n choose 2]_2=(2^n−1)(2^n−2)/6 times, which is odd. Its discrepancy is zero.

Every Boolean quadratic is a sum of codimension-two flat indicators: a mixed squarefree monomial already is one, a coordinate function splits into two by fixing another coordinate, and the constant splits into four by fixing two. Thus P can be represented by at most binom(n,2)+2n+4 such indicators. Average the representation over the odd Frobenius clock using XOR; since P is invariant, the resulting invariant family of indicators still sums to P and contains at most m[binom(n,2)+2n+4] distinct flats after cancellation. This is strictly below [n choose 2]_2 for n≥6 (at n=6 it is at most 217 versus 651, and the ratio only grows).

Delete those flats from the original full family. Every point is still covered since fewer flats were deleted than originally passed through any point. The resulting invariant family is a genuine cover with parity discrepancy P. This realizes both extremizing quadratics above and preserves the advertised distinctness. It is a finite cover theorem, not an assertion about arithmetic descent or prime gaps.
