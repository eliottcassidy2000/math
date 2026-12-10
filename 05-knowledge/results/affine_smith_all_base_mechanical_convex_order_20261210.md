# Mechanical words minimize the finite Smith repair expectation in every base

December 10, 2026. The [binary optimizer](affine_smith_binary_balanced_word_exact_defect_optimizer_20261210.md) uses Jenkinson's binary majorization theorem. Here is an all-integer-base extension, with an explicit first-exit certificate for the flattening inequality. At fixed period \(t\) and total digit sum \(S\), let \(\rho=S/t\). Among all words in \(0,\ldots,p-1\) with this sum, the mechanical word
\[
 b_j=\lfloor(j+1)\rho\rfloor-\lfloor j\rho\rfloor
\]
minimizes the sum of every convex function of the numerical rotations \(x_i=\sum_{j\ge0}p^{-(j+1)}a_{i+j}\). For a strictly convex function it is the unique minimizing orbit up to rotation. The word uses only the two digit levels adjacent to its mean, even if all other levels are allowed. This comparison is at fixed sum, not fixed multiplicities of three or more distinct symbols.

## 1. Flattening on any interval of length \(1/p\)

Adapt the inverse-branch construction from [Jenkinson, Optimization and majorization of invariant measures](https://doi.org/10.1090/S1079-6762-07-00170-9). Write \(T(x)=px\bmod 1\) and choose \(I=[L,U]\subset[0,1]\) of length \(1/p\). Let \(a\) be the inverse branch of \(T\) into \(I\), choosing half-open endpoints for integration. This is an injective piecewise affine map of slope \(1/p\); thus \(a^j\) sends Lebesgue measure to lengths reduced by \(p^{-j}\) on each measurable set, and the images \(a^j[0,1)\) are nested for \(j\ge1\).

For a smooth convex \(f\), put
\[
 b=(p-1)\sum_{j\ge1}p^{-j}\int_0^1 f'(a^j u)\,du,\quad
 g=f-bx,\quad h'(u)=\sum_{j\ge1}p^{-j}g'(a^j u).
\]
Then \(h'\) has integral zero, so its primitive \(h\) is continuous and periodic. The function \(G=g+h-h\circ T\) (extended continuously on the closed interval) is constant on \(I\), by the recurrence \(p h'(Tx)=g'(x)+h'(x)\) a.e. on \(I\). Its integral on a finite digit orbit is the integral of \(g\), since the coboundary sums to zero.

## 2. A first-exit certificate for the minimum

Take \(y\in I\) and \(x=y+m/p\le1\) for a positive integer \(m\); let \(K=[y,x]\). The numerator \(m\) is forced by \(Tx=Ty\) on the circle. The difference \(G(x)-G(y)\) equals \(\int f'(v)D(v)\,dv\), where changing variables in each inverse branch gives the integrable coefficient
\[
 D=1_K+\sum_{j\ge1}1_{a^j K}-m\sum_{j\ge1}1_{a^j[0,1)}.
\]
It has total integral zero. For \(m\ge2\), it is nonpositive a.e. on \(I\): the first inverse image of the whole domain already contributes at most \(1-m\), and all other inverse-image differences are nonpositive. Off \(I\) it is \(1_K\), only to the right. Thus all upper tails of \(D\) have nonnegative integral.

For \(m=1\), let \(V=[0,1)\setminus K\), so \(D=1_K-\sum_{j\ge1}1_{a^j V}\). Below \(y\) it is nonpositive and above \(U\) nonnegative. For \(y\le z\le U\), the positive tail contribution is \(x-z\). The negative tail satisfies
\[
 \sum_{j\ge1}|a^j V\cap[z,1]|
 \le U-z+\sum_{j\ge1}|a^j(V\cap I)|
 =U-z+\frac{y-L}{p-1}
 \le x-z.
\]
The first term is the first-exit budget: the sets \(a^j(V\setminus I)\) for \(j\ge1\) are pairwise disjoint inside \(I\), because membership means the first exit of the forward \(T\)-orbit from \(I\) is exactly at step \(j\). The second term handles returns that are still in \(I\) but are outside \(K\), where the remaining length is \(y-L\). Hence every upper tail is nonnegative again. Integrating against \(f''\ge0\) proves \(G(x)\ge G(y)\). Reflection gives the same conclusion to the left of \(I\). Every \(x\notin I\) has such a comparison with the unique representative \(y\) of its fiber modulo \(1/p\) inside the half-open interval, using endpoint continuity when needed.

This certificate is strictly positive outside \(I\) when \(f''>0\), because the tail is positive on an interval between \(U\) and \(x\) (or by reflection). More generally, smooth approximation gives the convex inequality for continuous convex \(f\). For strict convexity in the finite-word comparison one may subtract a small positive multiple of \(v^2\) at the finite ordered list of competing rotation values and interpolate the remaining list convexly: strict adjacent secant inequalities leave room for the subtraction. Thus strictness for \(v^2\) suffices.

## 3. The minimizing orbit

The mechanical word has block sums at every length \(k\) in \(\{\lfloor k\rho\rfloor,\lceil k\rho\rceil\}\). Summation by parts expresses each rotation value as \((1-1/p)\sum_{k\ge1}p^{-k}\) times its respective block sums at length \(k\). Any pair of rotations therefore differ by less than \(1/p\), strictly because the block sums at the full period agree. For \(0<S<(p-1)t\) its orbit is inside \((0,1)\); choose \(I\) with the orbit in its interior. All words with that digit sum have rotation mean \(\rho/(p-1)\), so the linear tilt and coboundary cancel in comparing their orbit sums. The preceding certificate proves the convex comparison.

For uniqueness with a strictly convex test, equality for the square test requires that the competing orbit also stay in \(I\). To see directly that any finite \(T\)-orbit in such an interval is mechanical, list its distinct points in increasing order. The digits \(\lfloor px\rfloor\) there are either constant or take consecutive values \(d,d+1\), since the interval has length \(1/p\). If \(s\) of the \(q\) points have the larger digit, the map on the ordered list is addition of \(s\) modulo \(q\): it is increasing on each branch, and the upper-digit branch maps below the lower-digit branch, since \(p(x_{\max}-x_{\min})<1\) for a periodic orbit not containing both endpoints. Even if both endpoints belonged to an orbit they would share an image, contrary to injectivity on that orbit. The emitted larger digit is exactly the wrap indicator of this addition, so the word is mechanical up to rotation. Constant-digit orbits and extreme sums are immediate. Larger periods are just repeated tours of the distinct points. Together with the finite-list argument this gives uniqueness for all strictly convex tests.

## 4. Finite Smith consequence

Put \(M=p^t-1\), \(n=d-1\). Write \(x_i\) for the normalized *defect* rotations (thus the deficiency rotation is \(1-x_i\)). With the [exact deletion formula](affine_smith_full_residue_inhomogeneous_poisson_20261210.md), the expected repair count at rank \(d-k\) is \(\sum_i F_n(kM-Mx_i)\) where \(F_n\) is the CDF of the sum of \(n\) independent uniforms on \(0,\ldots,M-1\). For an interior digit sum all thresholds lie from \((k-1)M+1\) to \(kM-1\), since each \(Mx_i\) is an integer in \([1,M-1]\). The same strict discrete convexity argument as in the binary note applies to arbitrary \(M\), so for \(n\ge2\) and \(kM-1\le\lfloor n(M-1)/2\rfloor\) this summand has a strictly convex interpolant over the tested rotations. The unique minimizing defect orbit is thus mechanical, simultaneously for every covered rank and for their sum in the expected full exponent. Likewise for the continuous clipped-volume surrogate at \(k\le n/2\). This is a statement about expectations, not stochastic ordering of the complete finite process.

A finite enumeration of the ordered partial sums found the same direction in bases \(3,4,5\) through periods \(10,7,6\), respectively; the first-exit argument replaces any finite cutoff.
