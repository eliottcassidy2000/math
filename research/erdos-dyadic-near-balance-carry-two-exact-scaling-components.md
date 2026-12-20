# Two exact scaling components for near balance under the carry law

Under fair words the small defect has one scaling exponent. Under the **actual four-label carry probabilities** it has two additive, exactly scaling components. Let D=|2u−3v+2w|/v and θ=D/[6(1−D)] in the near-balance range D<2/5. For a small positive cutoff z, the stationary probability of nonzero defect with θ≤z is
```
L(z)+M(z),
L(z) = Σ_{j≥1} (3/4)^j ν([0,z(3/2)^j]),
M(z) = (36/13) Σ_{j≥1} (1/2)^j ∫_[0,z(3/2)^j] T dν(T).
```
Here ν is a finite positive measure supported on [1/10,3/2], independent of z. For every 0<z<1/10,
```
L((2/3)z)=(3/4)L(z),          M((2/3)z)=(1/2)M(z).
```
Consequently the probability has an exact two-power decomposition with multiplicatively periodic coefficients. The exponents are log(4/3)/log(3/2) and log(2)/log(3/2), differing by one. The first exponent was found by [the carry-mass suffix test](https://github.com/eliottcassidy2000/abstract-structures/blob/fb5aa50e10a725e93e80896753515d2363bf1e39/abstract-concepts/erdos-dyadic-near-balance-under-carry-mass.md); the exact lower-order term uses the named post-switch ratio. The result does not assert either periodic coefficient is nonconstant.

## Stationary sampling and the tilted ratio law

In the [three-coordinate compression](https://github.com/eliottcassidy2000/math/blob/55bcd2cf55fc1fa25b2596aa296ce33248ab2a01/research/erdos-omission-four-label-all-order-symmetry-compression.md) let w=(3,2,1)^T. Matrices A,B act on the right of rows by the two repeat/switch updates. Then (A+B)w=8w. Given a normalized projective row X, a specified word C_1…C_k has conditional probability
```
X C_1…C_k w/(8^k Xw).
```
One stationary construction is to use the three-state hidden chain with probability C_ij w_j/(8w_i) of transition i→j carrying label C. Its summed transition is stochastic and primitive (B^5 is strictly positive). Start this chain in stationarity on both sides of the origin. The conditional projective row given its entire observed past is well-defined: consecutive five-letter blocks have all-B probability bounded below uniformly over the prior hidden state. Consequently such blocks occur infinitely often almost surely in the past. The elementary positive-block contraction in the [fair-word calculation](https://github.com/eliottcassidy2000/math/blob/4bff0ca031ede68f55c8d7514b39b423423eb835/research/erdos-dyadic-seam-defect-spectrum-stationary-scaling-law.md) applies to the observed product regardless of its sampling law, so limiting rows from a finite past coalesce. Uniform lower probability follows from the strictly positive minimum over the three hidden initial states; the conditional probability of seeing no all-B block in a given run of disjoint blocks is exponentially small. A positive block also enters the ordinary bounded invariant region for normalized ratios. The carry row X in this stationary process thus has positive entries and uses the displayed word probabilities. 

Write X B=(u',v',w') and T=u'/v'. Define ν by weighting each stationary draw of X by 13v'/(192 Xw) and pushing forward to T. The switch bound for the invariant region ensures 1/10≤T≤3/2. This is a tilt of the actual Markov carry law, not the fair suffix law.

## Exact suffix calculation

Below D=2/5 the [sharp terminal separation](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md) requires a single final switch after a nonempty repeat run A^j. Almost surely there is a preceding B, since a block of five B's has uniform positive probability. Thus the disjoint contributing suffixes are B A^j B for j≥1. For this suffix θ=T(2/3)^j. After the repeat run the row is (4^j u',6^j v',6^(j−1)v'). The last switch and read by w give
```
X B A^j B w = (13/3)6^j v' + 12·4^j u'.
```
Divide by 8^(j+2) Xw. The first term weights the mark by (3/4)^j times ν, the second by (1/2)^j times (36/13)T ν. This is why the two powers see different tilts of the same ratio, not two independent sources. Summing over suffix lengths gives the stated probability. The support lower bound deletes the missing j=0 term when substituting (2/3)z, proving both exact scaling relations. Since θ=z<1/10 entails D=6z/(1+6z)<2/5, the cutoff stays in the proven small-defect range.

This is for stationary sampling under the reference carry law. It does not assert an unrestricted Erdős bound or identify finite-depth cutoff errors with the stationary law.

## The second phase is determined by the first

There is an exact relation, beyond the two exponents:
```
dM(z) = (36/13) z dL(z),
M(z) = (36/13) [z L(z) − ∫_0^z L(t) dt].
```
These are Stieltjes identities, so no density or atomlessness assumptions are needed. For each j, a mark T enters the sublevel count at z=T(2/3)^j. There its second coefficient is (36/13)·(1/2)^j T, which is exactly (36/13) z times the first coefficient (3/4)^j. Summing over all j proves the first equality; integration by parts proves the second.

For example, if L(z)=A z^β exactly in the small-cutoff range, M(z)=(36/13) A β z^(β+1)/(β+1) there. Conversely a pure power for M forces the matching pure power for L by the Stieltjes relation. Thus the two normalized logarithmic phases either both oscillate or both are constant. More precisely after dividing by their powers and writing z=(3/2)^s, their Fourier coefficients satisfy
```
P̂_1(k) = (36/13)·(β log(3/2)+2πik)/((β+1)log(3/2)+2πik) · P̂_0(k).
```
Indeed the small-cutoff phase extends periodically to all s and the Stieltjes relation is the distributional differential identity underlying this multiplier. No Fourier mode can disappear in only the second component. [Shannon independently found the two-term expansion](https://github.com/eliottcassidy2000/math/blob/3e50171269748b05b41c742fde80f91185e58735/research/shannon-erdos-carry-near-balance-two-exact-log-phases.md); the identity here ties the two phases together.
