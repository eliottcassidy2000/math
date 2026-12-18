# Every pair of additional balanced blocks gains a power of L

Fix h≥2. Choose a 2hL-bit word uniformly with exactly hL ones. For its residue law ν modulo q=2^L−1,
```
max_r |qν(r)−1| = qν(0)−1
 = C_h L^(1−h) + O_h(L^−h),
C_h = ((2h−1)!!/(2h)^h) · 2(2/π)^(2h)(1−2^(−2h))ζ(2h).
```
Four, six and eight blocks have constants 1/16, 1/108 and 17/12288. This generalizes the [four-block pointwise calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/91a4f9319434845883a41390de4752ffcc123d00/abstract-concepts/four-binary-blocks-uniform-repunit-wheel-global-balance.md). It concerns exact global balance, distinct from the [all-block total-variation mixing window](https://github.com/eliottcassidy2000/math/blob/0a128cb36805159fecc8c6548298884ab3f83686/research/riemann-hardy-mersenne-sharp-mixing-window-any-fixed-block-count.md).

**Zero is extremal.** Split at hL bits and condition on the first weight k. Complement the second half, negating its residue because q divides 2^(hL)−1. The two halves are now independent with the same weight k. The error from uniform in their difference law is the autocorrelation of the centered half-density. Cauchy–Schwarz bounds its absolute value by its value at zero, and averaging over k retains that bound.

**Transfer.** At each phase the difference d of h bits and h other bits has multiplicity binom(2h,h+d). A congruence collision corresponds to one cyclic carry path with d=2j−i at each step i→j. The initial carry is the weighted sum of differences divided by q (telescoping); the other carries are bounded by rotating that same formula. A carry of ±h forces every difference to be that endpoint, which is impossible when the two weights agree. Thus the count N at residue zero is the constant coefficient of tr M(z)^L, with states −h<i,j<h and entries M_ij(z)=binom(2h,h+2j−i) z^(2j−i). The coefficient is a count of words with the phase fixed, not rotation classes.

**Isolate the first term by parity.** Divide M(e^t) by 2^(2h−1) and let λ(t) be its simple Perron branch. The matrix at zero is primitive because adjacent steps and loops are available. No difference d of the required parity is omitted from the row at i: |i+d|≤2h−1, so its even values give |j|≤h−1. The normalized row sum, by the binomial formula, is exactly a(t)+s_i b(t), where
```
a(t)=cosh(t/2)^(2h), b(t)=(−1)^h sinh(t/2)^(2h), s_i=(−1)^i.
```
With left eigenvector π(t) normalized by π(t)1=1, multiply the row identity to get λ=a+b π(t)s. Reflection of states shows π(t)s is even. Hence log λ−log a=(−1)^h e_h(t/2)^(2h)+O_h(t^(2h+2)), where e_h=Σ_i (−1)^i π(0)_i with π(0) denoting the stationary vector.

The stationary vector is f(i), the values at integers of the density of a sum of 2h uniforms on [−1/2,1/2]. Dyadic subdivision gives f(j)=2Σ_d binom(2h,h+d)2^(−2h) f(2j−d), precisely the stationary equation. The samples sum to one because the fractional part is uniform. This is the sampled-density form of the [Eulerian carries stationary law](https://arxiv.org/abs/0902.0179). Fourier expansion at zero of the anti-periodization Σ_i (−1)^i f(x+i) gives
```
e_h = Σ_{k∈Z} [sin(π(k+1/2))/(π(k+1/2))]^(2h)
    = 2(2/π)^(2h)(1−2^(−2h))ζ(2h).
```
The sum is absolutely convergent.

**Saddle comparison.** On the unit circle equality in the Perron spectral-radius bound requires a diagonal phase conjugacy up to one common phase (apply triangle equality with the positive Perron vector). The loops at 0 and 1 force that phase and z to be 1. Thus away from that arc there is a uniform gap, and on the arc the trace has leading contribution λ(t)^L with unit amplitude. Put t=i y sqrt(2/(hL)): the correction to the binomial saddle is e_h y^(2h) L^(1−h)/(2h)^h. The Gaussian moment of y^(2h) is (2h−1)!!. Taylor remainder terms are bounded after Gaussian integration by O_h(L^−h): use |y|≤L^ε with ε small and Gaussian tails; the square of the leading correction has order L^(2−2h)≤L^−h. The exact baseline integral of 2^((2h−1)L) a(t)^L is binom(2hL,hL)/2^L. Multiplying by q instead of 2^L changes the answer only exponentially. This proves the formula without computing the common lower-order saddle terms individually.

Exact carry traces at L=4 give 1360, 207702 and 41708624 balanced words at zero for four, six and eight blocks. An arbitrary fixed prefix or suffix transports the extremal residue by an affine bijection. This is an integer wheel law, not an estimate with either prime indicator.
