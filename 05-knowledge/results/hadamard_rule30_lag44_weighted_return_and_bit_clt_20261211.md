# Lag 44 has an exact two-return law for the penultimate time bits

The [time code](https://github.com/eliottcassidy2000/math/commit/af320658f0a3d3cd19ac4773e9325e0fe664692b) finds two return lengths, 19 and 56, in the recurrent lag-44 component. Tagging the actual time bits reveals their different empirical densities, so the two returns do not conceal the same binary observer.

The two first-return words from state 424712 (oldest bit low) are

    0100001101111001100
    11010100000001011111000110011110011000100001101111001100

and carry 9 and 27 ones. To recover them, reverse-search all states that can reach the marked state using the local 22-bit time-code test. Starting at the mark, both outgoing edges remain viable, and after either one there is exactly one continuation with a return, until the mark is reached. The reverse-search contains 151,344 states. Thus the weighted spectral root satisfies

    z^9 lambda(z)^(-19) + z^27 lambda(z)^(-56) = 1.

The weighted conclusion applies to the full physical strip: the time-code conjugacy preserves periodic paths and the product of the time-bit weights around each path, so the traces of every positive weighted adjacency power agree and give the same nonzero spectrum. At z=1, all other physical components have spectral radius at most one, while rho=lambda(1)>1. The leading component is primitive since gcd(19,56)=1.

**Conditional front law.** Under two surviving ambiguity gates at lag 44 and depth w, let K_w count ones in the right penultimate time column. Then

    (K_w − w mu)/sqrt(w) => N(0,sigma²),

where P=rho^(-19), Q=rho^(-56), P+Q=1, and

    mu = (9P+27Q)/(19P+56Q),
    sigma² = [P(9−19mu)^2+Q(27−56mu)^2]/(19P+56Q).

Indeed the finite surviving path generating function is a positive initial-final matrix coefficient, with exact weight z per observed one (a bounded boundary factor is immaterial). Near z=1 its leading simple eigenvalue is analytic and uniformly beats the others, so the leading log generating function per step is log lambda(z). Implicit differentiation in log z gives the two displayed derivatives; the Gaussian follows by scaling the centered moment-generating function. Equivalently each Markovian bulk return chooses the shorter path with probability P, the longer with probability Q, and keeps both its length and its number of ones. The variance is strictly positive: 9/19 is not 27/56.

This is a marked law inside a rare double-survival event, not an unconditional bit bias or a statement about the Rule 30 center column.
