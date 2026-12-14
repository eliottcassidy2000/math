# A unit-torus zero has a measurable finite-budget cost

For the known Hall partner with source masses \(1\) at slopes \(1,2\), let \(C(H)\) be the largest ratio
$$
\frac{\|X-Y\|_1}{\|(X-Y)\otimes Q\|_1}
$$
over distinct Hall profiles X,Y whose two shores each have size at most H. The [torus-zero criterion](https://github.com/eliottcassidy2000/math/blob/865abeffb19c7d330475396eb6a438224e15b626/research/erdos600_hall_tensor_inverse_stability_torus_criterion_20261214.md) rules out a uniform constant; in fact \(C(H)=\Theta(\log(2H))\). More generally the partner whose Laurent polynomial is \((1+z)^m\) has finite-budget constant \(\Theta_m((\log(2H))^m)\) for each fixed m. Thus the vanishing order governs the sharp power of log budget on this binary rail.

For the upper bound, decompose input into cosets of the group of powers of 2. On each rail write its supported slopes as \(r_0 2^j\) with \(r_0\) an odd numerator over odd denominator in lowest terms. A nonzero source discrepancy at j must occur in at least one of X,Y. If j≥0, its reduced numerator is at least \(2^j\), and cannot exceed H since its target mass is an integer multiple of that numerator. If j<0, the reduced denominator is at least \(2^{-j}\) and cannot exceed H by the source-mass budget. Thus the missing signs or masses may be arbitrary, but the exponent support fits in a common interval of length \(O(\log(2H))\). On this interval recover by formal convolution with
$$
(1+z)^{-m}=\sum_{j\ge0}(-1)^j\binom{m+j-1}{m-1}z^j.
$$
Truncating after the input support loses nothing for reconstruction: the recurrence at each site reads only earlier output. The truncated coefficient ℓ¹ norm is \(O_m((\log(2H))^m)\). Sum the bound over cosets. It holds for all allowable inputs including slopes involving other primes.

For the lower bound, take \(P_L(z)=1-z+z^2-\cdots+(-z)^L\). Let the positive and negative coefficients of \(P_L(z)^m\) be X and Y at slopes \(2^j\); these are integer Hall profiles, hence realizable by connected trees for large L. Every coefficient at a given exponent has the same sign before collecting terms, so the input ℓ¹ discrepancy is \((L+1)^m\). Multiplying by \((1+z)^m\) gives \((1-(-z)^{L+1})^m\), of ℓ¹ mass \(2^m\). Each source total is at most \((L+1)^m\); each target total is at most \((L+1)^m 2^{mL}\). Taking \(L\) a sufficiently small fixed multiple (depending on m) of log H puts both within H and proves the lower bound. This improves the endpoint-only binary cancellation example to arbitrary fixed multiplicity, but neither classifies general multivariate partners nor addresses the Erdős #600 gap.
