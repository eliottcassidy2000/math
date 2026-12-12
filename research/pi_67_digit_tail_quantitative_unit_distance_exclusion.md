# An eventual 6/7 decimal tail forces a quantitative unit-distance exclusion

This gives an open geometric test for the two-digit hypothesis, not a proof that the hypothesis fails for \(\pi\). It also shows exactly why an irrationality exponent of two does not by itself resolve the question.

## Center and scale the digit tail

If \(x_n=\{10^n\pi\}\) has only 6s and 7s in its expansion for all sufficiently large \(n\), then
\[
 y_n=9(x_n-2/3)\in K,\qquad
 K=\left\{\sum_{j\ge1}9\epsilon_j10^{-j}:\epsilon_j\in\{0,1\}\right\}.
\]
In particular all pairs of normalized tail readings belong to the same planar product \(K^2\).

For any displacement \((a,b)\in(K-K)^2\) one has
\[
 \left|a^2+b^2-1\right|\ \ge\ \frac{6}{25}\min(a^2,b^2).
\tag{*}
\]
Thus the only unit distances on \(K^2\) are the horizontal or vertical ones between opposite boundary coordinates 0 and 1. The inequality is stronger than that graph statement: it excludes an open band around a unit-distance comparison whenever both coordinates move.

## One decimal-place gap in the Pythagorean equation

Put \(D=K-K\). A nonzero signed-digit difference whose first nonzero digit is at place \(k\) has magnitude in \([8,10]10^{-k}\) by summing the remaining geometric series. In particular every coordinate displacement either has magnitude at most \(0.1\) or at least \(0.8\). If both are small, or both are large, (*) follows directly. Otherwise write \(|a|\ge0.8\) and \(0<|b|\le0.1\), with \(|b|\in[8,10]10^{-k}\). The case \(b=0\) needs no estimate.

Put \(d=1-|a|\in[0,0.2]\). Subtracting the signed-digit expansion of \(|a|\) from \(1=0.999\ldots\) gives nonnegative digits \(0,9,18\) in an additive expansion, whether or not those are standard digits. Thus if \(d>0\), the first nonzero place \(j\) gives \(d\in[9,20]10^{-j}\). Write \(z=10^{-2k}\). Either \(d\le20z\) or \(d\ge90z\). In the former case
\[
a^2+b^2-1=b^2-2d+d^2\ge(64-40)z\ge(6/25)b^2.
\]
In the latter case
\[
1-a^2-b^2=(2-d)d-b^2\ge(1.8)(90)z-100z\ge(6/25)b^2.
\]
That is (*). Nontrivial unit edges would violate it. This is a Hadwiger–Nelson-style obstruction using the actual decimal carry scales, rather than assuming the chromatic number of the plane is already a decimal statement.

To exploit (*) for \(\pi\), one would have to find violating displacements using arbitrarily late tails, or another analytic source guaranteeing such violations. It would be wrong to look for **exact** nontrivial unit distances from four tails: each displacement is an integer-affine function of \(\pi\) times 9, and an exact unit relation with nonzero displacement would force a nonzero rational quadratic equation in \(\pi\). The open gap (*) avoids this artificial obstruction.

## Exponent two is compatible with every digit staying on the two rails

The natural independent fair-digit measure on \(K\) is Ahlfors-regular of dimension \(d_0=\log 2/\log 10\): at scale \(10^{-h}\) there are \(2^h\) separated cylinders of mass \(2^{-h}\). For each dyadic denominator block \([Q,2Q)\), distinct reduced rationals are separated by at least \(1/(4Q^2)\). Those lying within \(Q^{-2-\epsilon}\) of \(K\) therefore number \(O(Q^{2d_0})\), by covering \(K\) by \(O(Q^{2d_0})\) intervals of length \(Q^{-2}\). Each approximation interval has measure \(O(Q^{-(2+\epsilon)d_0})\). The resulting \(O(Q^{-\epsilon d_0})\) bounds are summable in dyadic \(Q\); Borel–Cantelli followed by Dirichlet gives irrationality exponent exactly two for almost every point of \(K\). An affine rational change \(2/3+K/9\) preserves that exponent and gives numbers with every decimal digit in \(\{6,7\}\).

Thus even the [irrationality-exponent-two result for \(\pi\)](https://github.com/openai/math/blob/main/preprints/The-irrationality-exponent-of-pi-is-2-September-24-2026/build/main.tex), used as an input, does not contradict the tail model. A result such as uniformly nontrivial spread of the late \(\{10^n\pi\}\), or an analytic certificate violating (*), would be a different kind of information.

## Even the full finite-prime approximation bound is compatible

[Yin-Kai Yu's preprint](https://arxiv.org/abs/2612.11441) states a stronger Ridout-type bound for \(\pi\). For all finite prime sets \(P,D\) and all \(\epsilon>0\), it asserts that for sufficiently large \(q\) and nonzero \(p\),
\[
 |\pi-p/q|>\frac{s_P(|p|)s_D(q)}{q^{2+\epsilon}},
\]
including unreduced fractions and overlapping prime sets. The full assertion is still compatible with an all-6/7 digit expansion, not just its ordinary-exponent special case.

In fact the same bound holds for almost every point in the fair 6/7 digit measure. Fix \(P,D,\epsilon\). In a dyadic denominator block \([Q,2Q)\), split the rationals by exact smooth parts \(A=s_P(|p|)\), \(B=s_D(q)\). Relevant numerators satisfy \(|p|=O(Q)\): the right side cannot exceed \(|p|q^{-1-\epsilon}\), so numerators far outside the bounded support cannot give a violation. The number of smooth-part pairs is polylogarithmic in \(Q\), since the prime lists are fixed.

For one smooth-part pair the **distinct ratios** \(p/q\) are separated by \(AB/(4Q^2)\): their cross-determinant is an integer multiple of \(AB\). This uses \(A\mid p,B\mid q\) and does not require coprime lists or reduced fractions. Thus the proposed approximation radius \(AB/Q^{2+\epsilon}\) is smaller than the center spacing by a factor \(O(Q^{-\epsilon})\). Cover the digit support with \(O((Q^2/AB)^{d_0})\) intervals at the spacing scale (or \(O(1)\) intervals if that scale is order one). Only boundedly many rationals from this pair are candidates per covering interval. Each small neighborhood has digit measure \(O((AB/Q^{2+\epsilon})^{d_0})\). The product costs \(O(Q^{-\epsilon d_0})\) for each pair. The polylogarithmic factor is harmless in dyadic Borel–Cantelli. Intersect the probability-one sets over finite lists and rational \(\epsilon>0\).

Consequently even adding all the stated fixed-prime valuation information to the ordinary approximation bound does not force a third infinitely recurring digit. The valuation gains enlarge the permitted error, but enlarge the spacing of rational centers by the very same factor. A proof for \(\pi\) will need to use further arithmetic information particular to that number.