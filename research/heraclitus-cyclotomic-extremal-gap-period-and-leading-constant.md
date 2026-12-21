# The smallest subclock controls the entire maximal-contact mask pattern

[Gauss's separation theorem](https://github.com/eliottcassidy2000/math/blob/807047d991f9d8085603f561b9526d58a57bce11/research/gauss-arithmetic-tensor-mass-noisy-cyclotomic-gap-order.md) gives the high-mass exponent r=N/s for the closest binary mask costs on an odd clock N, where s is its least divisor ≥5. Suppose here that **s<N**, and put t=mass−1. Every mask pair attaining the maximal Taylor contact is periodic of period s in its signed difference tape; there is no extra order-three component. Thus the exact leading gap is
```
gap_N(t) ~ c_s t^(−N/s),
c_s = min |Σ_(j=1)^((s−1)/2) b_j cos(2πj/s)|,
b_j∈{−1,0,1},  Σ b_j=0,  b not identically zero.
```
Even the leading constant is independent of the number of copies of the subclock. This claim about formal scalar cost separations concerns fixed N and t→∞.

## Why order three cannot add a hidden term

Use Gauss's symmetric difference tape B on the N-clock: B₀ is even, B_x∈{−1,0,1} off zero, and its total is zero. Maximal contact forces Fourier support only on character orders ≤s. The only possible nonzero orders there are s and (when present) 3. The least divisor s is an odd prime or 9. When 3 is absent or divides s, B is immediately s-periodic. Its address zero repeats off zero because s<N, so B₀=0.

It remains to treat s coprime to 3 and 3|N. Fourier support gives an additive separation B(i)=U(i mod s)+V(i mod 3); the summands may be chosen real and symmetric by the inverse transform. Their respective differences are integers, by comparing rows or columns with the other index fixed. If B₀=0 then all entries lie in [−1,1]. If both summands varied, each range would be exactly one and the minimum of B would be −1. With u high entries on the s-cycle and v high entries on the 3-cycle, zero total on a 3s-period would require 3u+s v=3s. Since s is coprime to 3, v is divisible by 3, contrary to nonconstant V. (If U alone were constant and V varied, the resulting period-three symmetric tape with zero at 0 and zero total would vanish.) Thus B is s-periodic.

If B₀≠0, the period 3s can repeat only when B₀ falls in [−1,1], so N=3s. Negate B if needed and write M=B₀≥2 even. In the CRT rectangle set A_i=U(0)−U(i) for i≠0 and D=V(0)−V(1)=V(0)−V(2) by symmetry. Entries in the zero row and column give A_i,D≥M−1, whereas a corner away from both gives A_i+D≤M+1. Hence M≤3 and M=2. The same inequalities force 1≤D≤2, but zero total gives 6s−3Σ A_i−2sD=0. Modulo 3 this forces 3|D, impossible. This rules out the exceptional root coordinate.

## Constant and maximizing mask pairs

A period with B₀=0 is equivalent to the displayed balanced sign pattern on the nonzero signed pairs modulo s. Conversely every nonzero such pattern gives valid binary-mask differences after repeating. Its first surviving coefficient is at r: the only other possible order below s is three and cannot support a nonzero balanced s-periodic tape. In Gauss's Taylor formula the coefficient magnitude is |B̂(r)|/(2r). Repeating the period multiplies its Fourier sum by r, yielding exactly the displayed cosine minimum. Finitely many masks at fixed N allow taking the minimum of their leading terms; all pairs of smaller contact order are eventually farther apart.

For s=5 there is just one unordered balanced pattern and c₅=√5/2. For s=7 the minimum is cos(4π/7)−cos(6π/7), from the two nearest cosines. For s=9 there are four cosines and the closest pair of balanced sums is {1,4} versus {2,3}; hence c₉=1/2−2cos(2π/9). To check the last comparison, the four cosines lie respectively in (0.766,0.767), (0.173,0.175), {−1/2}, and (−0.941,−0.939). Compare the six single gaps and three pair partitions. These elementary brackets follow, for example, by the alternating cosine series on [0,π] with rational bounds on π. In each of these three cases the base minimizer is unique up to reversing its signs.

Given an unordered base pattern with h positive and h negative addresses among the (s−1)/2 signed pairs, the extended mask difference fixes 2hr of the (N−1)/2 binary pair coordinates. All others may be set jointly in either mask. Thus it yields exactly 2^((N−1)/2−2hr) unordered pairs. In particular for s=5 or 9 the eventual-minimum multiplicity is 2^((r−1)/2); for s=7 it is 2^((3r−1)/2). For these unique patterns the resulting pairs have identical differences in the scalar cost at **all** masses because common coordinates cancel. This does not claim the same constant on the primitive clock N=s, where the even zero-address entry need not repeat.

**Independent checks and comparison.** [Kaczynski's simultaneous period-count result](https://github.com/eliottcassidy2000/math/blob/602a409c31ca4baefe79d60bc4de440509512915/research/arithmetic-tensor-leakage-moment-delay-mask-counts.md) agrees on the prime-power examples. The additive CRT argument above is what rules out a hidden order-three component on mixed clocks, rather than assuming an s-periodic starting pattern. A literal ternary tape enumeration, rejecting higher orders by exact polynomial division by the corresponding cyclotomic polynomials, gives respectively 2, 6, 2, and 18 nonzero maximal-contact signed patterns at N=15,21,25,27; every one passes the stated period test. The prime-power examples count oriented signed patterns before assigning the common bits of the mask pair.
