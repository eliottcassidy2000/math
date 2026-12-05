# Blue and black means, Euler return, and the two 88s

## Exact AM–GM in the line model

In the [blue/black phase model](https://github.com/eliottcassidy2000/math/commit/41f16cbeb2be2100bd6a1aeac81815919773a395), a reflected black pair has delays \(L\pm \varepsilon s\), \(s\ne0\), while a blue line has just the central mark \(s=0\). For real \(x\), the two exponential responses have geometric mean exactly \(e^{-Lx}\) and arithmetic mean \(e^{-Lx}\cosh(\varepsilon sx)\). The extra factor is strictly greater than 1 for a genuinely broken black pair at \(x\ne0,\varepsilon\ne0\). For imaginary \(x=it\), after dividing out the central phase the average is instead \(\cos(\varepsilon s t)\) and its modulus is at most one. This is an exact form of symmetry with asymmetry above it: multiplication of the two responses retains the central delay, but addition sees the displacement. Phase loss is generic, not uniform close to every return. The [golden closest-return theorem](https://github.com/eliottcassidy2000/math/commit/db4737de5f78e5a060896a859b2eec4ff466b359) quantifies the remaining near-returns.

For a global cube with \(r\) mirror pairs in the balanced-ternary chart, set \(\chi(t)=\prod_{j=0}^{r-1}\cos^2(3^j t/2)\). With averages over \(0\le t\le2\pi\),
\[
\operatorname{AM}(\chi)=2^{-r},\qquad
\operatorname{GM}(\chi)=4^{-r},\qquad
\operatorname{AM}(\chi^2)=(3/8)^r .
\]
The first is the zero Fourier coefficient, exactly the blue density. The second integrates \(\log\cos^2\) in each factor, equal to \(-2\log2\) by the usual log-sine integral, or the circle mean of \(\log|1+e^{it}|\). The third is the collision probability of independent draws of the entire balanced-ternary mark; using the unique digit representation it equals the product over digits of \((1/4)^2+(1/2)^2+(1/4)^2=3/8\). Thus multiplicative clocks and an additive sum over labels coincide for this exact purpose, without treating black count as a complete description of the metalines.

## Euler's gcd phase has an exact range and exact means

For the [Euler gcd law](https://github.com/eliottcassidy2000/math/commit/663fa7e1521399d1dc5ad43e2db584191f75f90e), \(\Pr(G=n)=1/(\zeta(2)n^2)\). More generally fix \(\sigma>1\) and use \(\Pr(G=n)=1/(\zeta(\sigma)n^\sigma)\). Its multiplicative character mean reads either as a sum over all positive integers or a product over prime factors:
\[
\Phi_\sigma(t)=\mathbb E G^{it}
=\frac{\zeta(\sigma-it)}{\zeta(\sigma)}
=\prod_p\frac{1-p^{-\sigma}}{1-p^{-\sigma} e^{it\log p}} .
\]
These describe the same probability law because the prime valuations are independent geometric variables. The natural-number normalization comes from sum of masses; multiplication of primes becomes addition of independent log phases.

The modulus has sharp supremum \(1\) and sharp infimum \(\zeta(2\sigma)/\zeta(\sigma)^2\), on arbitrarily late times. Its upper bound follows from the triangle inequality; its lower bound comes from minimizing each local factor at phase \(\pi\) and multiplying. Both are sharp: for any finite list of primes the phases can simultaneously approximate all zeros or all \(\pi\)'s arbitrarily late, and the tail product tends uniformly to 1. For a proof of the finite phase statement, each nonconstant torus character along the flow has time average zero, since its frequency \(\sum_p k_p\log p\) is nonzero by unique factorization. Approximation of continuous functions by trigonometric polynomials gives uniform torus distribution for the continuous flow. No nonzero time attains the supremum or any time attains the infimum, since even the phases on primes 2 and 3 cannot both exactly be 0 (except at zero) or both exactly be \(\pi\).

There are two independent mean identities:
\[
\langle \Phi_\sigma\rangle
=\exp\langle\log|\Phi_\sigma|\rangle=\frac1{\zeta(\sigma)},
\qquad
\langle|\Phi_\sigma|^2\rangle
=\frac{\zeta(2\sigma)}{\zeta(\sigma)^2}
=\inf|\Phi_\sigma|,
\]
where brackets denote long continuous-time averages. The arithmetic mean of the **complex** character is the unit mass at \(G=1\), not the arithmetic mean of its absolute value. The geometric mean follows by uniformly absolutely convergent expansion of \(-\log(1-p^{-\sigma}e^{it\log p})\); the squared modulus mean is the diagonal \(n=m\) in its absolutely summable double series. At \(\sigma=2\), the results are respectively \(6/\pi^2\) and \(2/5\). Thus the same “no exact return but no uniform gap” mechanism appears in an actual Euler product, not only in a two-clock toy. The lower modulus bound \(2/5\) is a bound from zero, not a gap below one.

## The two 88s, and the one seven-vertex identity they suggested

For decimal Armstrong numbers, count positive \(k\)-digit solutions to \(N=\sum d_i^k\). The [Winter table](https://oeis.org/A005188) has 88 positives, or 89 including zero. This is base dependent: in base two, the right hand side is the number of 1s and at most \(k\), whereas a \(k\)-digit value is at least \(2^{k-1}\); for \(k=2\) check 2 and 3, for \(k\ge3\) the lower bound exceeds \(k\), so 1 is the only positive solution. The finite search in decimal is legitimate since \(k9^k<10^{k-1}\) from \(k=61\) onward and the ratio decreases thereafter. The actual enumeration, not this bound, gives 88.

The tournament 88 has a short different derivation by twisted Burnside averaging. Let \(\tau\) be converse commuting with vertex relabeling. The number of relabeling orbits fixed by \(\tau\) is \(1/7!\) times the sum over relabelings \(g\) of the number of labeled tournaments fixed by \(g\tau\). This follows because on any converse-invariant orbit each labeled board has a coset of relabelings of size its stabilizer witnessing the converse; the orbit contributes exactly \(7!\). For \(g\tau\) to fix a tournament, \(g^2\) is an automorphism. No nontrivial involution is an automorphism (it would swap the endpoints of an arc), so automorphism groups have odd order. Thus the 2-part of the length of each \(g\)-cycle is at most 2. An odd vertex cycle of length greater than one is impossible (its odd cycle length would reverse all its internal edges while fixing their vertices), and at most one vertex is fixed. The only permitted types on seven vertices are \(2^3 1\) and \(6\,1\).

A permutation of the first type has \(3+6+3=12\) unordered edge orbits: one per swapped vertex pair, two between each two such pairs, one from each pair to the fixed point. A permutation of the second type has four: three circular distance classes within the six-cycle, and the edges to the singleton. An orbit closes consistently since even-length edge orbits return with the same ordering, and odd-length orbits swap their endpoints (the within-pair or antipodal cases). Each orbit has two choices. There are \(105=7!/48\) permutations of the first type, \(840=7!/6\) of the second. Therefore
\[
\#\text{self-converse classes on 7}
=\frac{105\cdot4096+840\cdot16}{5040}=88.
\]

There is one more exact connection to the mean calculation, not to Armstrong arithmetic. At odd tournament order \(2k+1\), the involution of type \(2^k1\) fixes \(2^{k(k+1)}\) labeled tournament orientations under composition with converse, by the same orbit calculation. On the fixed-spine tiling cube there are \(r=k(k-1)\) mirror pairs, so the reciprocal geometric phase mean is \(4^{k(k-1)}\). These two powers agree for exactly \(k=3\) among positive \(k\). At seven, blue density is \(1/64\) and the reciprocal geometric mean is \(4096\), precisely the larger labeled count in the twisted Burnside formula. The agreement has a dimension explanation; it does not produce a bijection to decimal fixed points. See the [previous independent seven-vertex census](https://github.com/eliottcassidy2000/math/commit/db4737de5f78e5a060896a859b2eec4ff466b359).
