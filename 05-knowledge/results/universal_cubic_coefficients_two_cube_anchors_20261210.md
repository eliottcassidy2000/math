# Two cube anchors yield a growing family of universal coefficients

The [coefficient sieve upper bound](https://github.com/eliottcassidy2000/math/commit/65747cbbd945a5106113bb4e3078df41ed62249c) is \(O(B^3/\log B)\). An explicit structured subfamily gives a lower bound \(\gg B^{5/3}/(\log B)^{2/3}\) for ordered universally local coefficient triples in \([1,B]^3\), and has an asymptotic with a positive constant.

**Construction.** Use coefficients \((u^3,v^3,3m)\) with \((uvm,42)=1\), \(u,v\le B^{1/3}\), \(m\le B/3\), and \((u,v)=1\). For every prime \(p\mid uv\) require \(p\nmid m\), and, if \(p\equiv1\bmod3\), additionally require \(3m\) to be a cube mod \(p\). At 2 the first two coefficients are units, and at 3 the valuation pattern is 001, hence both local tests pass. At 7 all coefficients are units; either all sign classes coincide and three signed unit cubes cover, exactly two coincide and Cauchy–Davenport gives coverage, or all three distinct classes are covered by singletons. Zero has a regular solution by the smooth projective cubic's Hasse bound. Away from 2,3,7 there are at least two unit coefficients. At nonsplit primes this already suffices. At split primes where a coefficient vanishes, the other two have cube ratio: if \(p\mid m\) both are cube anchors, and if \(p\mid uv\) this is our marked condition on \(m\). Thus zero targets have regular cancelling pairs, and unit targets have a regular solution via the [binary cubic bound](https://github.com/eliottcassidy2000/math/commit/5ca404186709a43219ef19cd083f3d5253f13014). At all remaining primes use the ternary unit case (zero via the projective cubic, units via a binary subform or the nonsplit cubing permutation). The same coefficient triple is used at every prime. No global integer representation claim is needed.

**CRT and the outer count.** Put \(x=B^{1/3}\), \(Y=B/3\), and define the multiplicative weight \(w\) by \(w(p^j)=0\) for \(p\mid42\), and otherwise, for every \(j\ge1\),
\[
  w(p^j)=(1-1/p)\begin{cases}1/3,&p\equiv1\bmod3,\\1,&p\equiv2\bmod3.\end{cases}
\]
For each allowed coprime \(u,v\), the permitted \(m\) are a proportion \((2/7)w(u)w(v)\) of the classes modulo \(42\,\operatorname{rad}(uv)\). The modulus is \(O(B^{2/3})\); summing each permitted class over \(m\le Y\) has relative error \(O(B^{-1/3})\) uniformly. This is the reason for the two cube anchors: they do not tie up the free coefficient, and the combined CRT modulus stays smaller than its range.

**The exact order.** For \(A(x)=\sum_{u\le x}w(u)\), the [Frobenian multiplicative mean-value theorem](https://ems.press/content/serial-article-files/48228#page=12) gives \(A(x)\sim Kx(\log x)^{-1/3}\) with \(K>0\). Indeed the mean prime weight is \((1+1/3)/2=2/3\); the factors \(1-1/p\) change the Euler product by a nonzero convergent factor, or equivalently they are summable perturbations in the prime harmonic sum in Wirsing's theorem. Writing
\[
 b_p=\frac{w(p)}{p-1+w(p)},
\]
the weighted probability that a fixed prime divides one anchor tends to \(b_p\). This follows from deleting a finite set of Euler factors in the mean-value theorem; finite sets of these events become independent. The coprimality limit is \(\prod_p(1-b_p^2)>0\). For completeness, the tails are uniformly negligible: the weight of multiples of \(p\) is at most \(A(x/p)\), since \(w(pu)\le w(u)\). For \(p\le\sqrt x\) the normalized weighted pair having this common divisor is \(O(p^{-2})\), by the mean-value bound. For \(p>\sqrt x\), the trivial bound \(A(x/p)\le x/p\) gives total normalized contribution \(O((\log x)^{2/3}/\sqrt x)\).

Combining, the number of triples in this family is asymptotic to
\[
  \frac{2K^2}{7\cdot3^{1/3}}
    \Big(\prod_p(1-b_p^2)\Big)\frac{B^{5/3}}{(\log B)^{2/3}}.
\]
The repeated-anchor case \(u=v=1\) contributes \(O(B)\) only, so the same result applies with distinct coefficients. The power \(2/3\) of the logarithm here reflects a cost of one out of three cubic phases at half the primes, from each of two independent anchors. The large interval of \(m\) pays the CRT constraints without a loss in its exponent.
