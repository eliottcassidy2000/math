# Rank-two Smith exponent: exact zeta quotient and an equivalent RH pole test

Cycle 121/223 · 000106 (manifest title only; independent number theory). The all-order global invariant pole law of 105 has a special exact completion at rank two. It produces a natural probabilistic observable whose pole question is equivalent to RH, rather than asserting RH from local positivity.

For c≥1 let J be the largest actual global invariant factor under independent Smith(2,2+c) prime charts. Its exact Mellin transform is
 F_c(s)=ζ(s+c+1)ζ(s+c+2)ζ(s+2c+4) /
         [ζ(c+1)ζ(c+2)ζ(2s+2c+4)].
Initially valid for Re s>−c; the right side supplies meromorphic continuation. In particular the following are equivalent:
- the Riemann hypothesis;
- F_c has no poles in Re s>−c−7/4 other than its two real poles at −c and −c−1.
This holds for every fixed integer c≥1. The pole test is an equivalence, NOT a proof of pole-freeness.

## Exact local law
Write t=1/p, q=t^(c+1), u=t^(c+3), v=t^(c+2), so qu=v². The exact rank-two maximum tail (099) is
 P(λ_1≥k)=A q^k−B(qu)^k,
 A=(1+t)(1−v)/(1−u),
 B=t(1−q)/(1−u).
It holds for k≥1, and A−B=1 extends to k=0. Hence its pgf for x is A(1−q)/(1−qx)−B(1−qu)/(1−qu x), which simplifies exactly to
 (1−q)(1−v)(1+v x)/[(1−qx)(1−v²x)].
The simplification follows by comparing constant numerators (full rank probability (1−q)(1−v)) and value at x=1. Multiply these identities over p, using 1+v x=(1−v²x²)/(1−v x) and putting x=p^(−s). Absolute convergence in the initial half-plane justifies multiplication and gives the displayed formula. The two real leading poles are genuine, with residues of opposite signs: at s=−c and −c−1 the denominator is respectively ζ(4) and ζ(2), and at the second the first numerator equals ζ(0)<0.

## RH equivalence, cancellation repaired
Use the standard zero distribution and functional symmetry of zeta, as summarized in [NIST DLMF §25.10](https://dlmf.nist.gov/25.10). If RH holds, every nontrivial denominator zero occurs at s=(ρ−2c−4)/2 with real part −c−7/4. Trivial denominator zeros and the third numerator pole lie strictly left of that vertical line; the denominator pole produces a zero, not a pole. Thus the half-plane assertion holds.

Conversely suppose RH fails. By functional symmetry choose a zero ρ with 1/2<Re ρ<1. At s=ρ/2−c−2 the numerator factors have arguments ρ/2−1, ρ/2, ρ/2+c+2. The first and third are nonzero: the first lies strictly between real parts −1 and −1/2, hence outside both the critical strip and trivial zero set, and the third lies in Re>1. Thus an apparent denominator pole can be cancelled only by ζ(ρ/2)=0. This cancellation possibility should not be discarded by assumption.

If all right-of-line apparent poles cancel, then ζ(ρ/2)=0, so by functional symmetry ρ'=1−ρ/2 is also a zero, again with Re>1/2. Iterate. The points follow the affine contraction ρ↦1−ρ/2 and converge to 2/3. They are distinct, because a fixed point would be the real number 2/3, not a zero (alternating eta series gives ζ(s)<0 on 0<s<1; or if initial zero were real the same contradiction applies). A nonzero meromorphic function cannot have accumulating zeros at this regular interior point. Therefore at least one off-line denominator zero is not fully cancelled, producing a pole strictly right of −c−7/4. This proves the converse, including potential zeta numerator cancellation.

## Historical interpretation
This does not supply prime-side positivity: it reduces the target to cancellation-free continuation for the Mellin transform of a bona fide integer-valued observable. The numerator records both row height and smaller Smith seam; the denominator comes from the local 1+v x footprint, i.e. the exact binary either/or choice. Compare [prime dilation and Jacobi normalization](https://github.com/eliottcassidy2000/math/commit/2023f84720f55eb12022970ef5cb097c5f23bfaa), [two-sheeted Z/2 cover and Buffon synthesis](https://github.com/eliottcassidy2000/math/commit/d1190eb7370ac5cb862fee133e3d2995bacb115e), [merge chart divisor-pair overlap](https://github.com/eliottcassidy2000/math/commit/afc3efe0ea8b7b03342318b0e166f86f5dc8e8a4). Peer named register results emphasize that an apparent obstruction may disappear in a quotient: the descending zero recursion here prevents every such cancellation. The next target is an equivalent smoothed remainder estimate rather than circularly assuming pole-freeness.
