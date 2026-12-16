# The five-mark elliptic progression has an explicit height asymptotic

[Fermat's exact index clock](https://github.com/eliottcassidy2000/math/blob/c2bca0dbe6f66eb3484ba3a73425caaa01fd5fa5/research/fermat-beal-five-mark-exact-elliptic-clock.md) for the [Beal preprint's Proposition 7.4](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/build/main.tex#L3090-L3166) counts indices. Here is a count by actual primitive projective height on that same family. It does not estimate the height density of all primitive Beal triples or prove the preprint's comparison inequality.

Set B=34992, E:Y²=X³−B, Q=(73,595), and P_j=(1+6j)Q, j≥0. Write the image as primitive (m:n:h) with h>0, and let H=max(m,n,h) on the positive arc. Use the convention hhat(P)=lim_n h_x([2^n]P)/(2·4^n). In the progression, the number N(H) of distinct positive triples of height ≤H retaining all five stated prime orders satisfies
```
N(H) ~ [5948640/18180577] / [6 sqrt(3 hhat(Q))] · sqrt(log H).
```
The multiplier is between 0.020854 and 0.020861, with natural log. In particular the exact 32.72% index proportion also holds among all positive and negative reports in this one progression when ordered by absolute projective height; it is not a positive density among general cubic triples.

## Why the height factor is 3, not 2

The map is the projective linear isomorphism
```
 [X:Y:Z] → [Y+324Z : Y−324Z : 6X].
```
Indeed the difference of the cubes of the first two coordinates is 1944(Y² Z+34992 Z³)=1944 X³=9(6X)³. Both this rational linear map and its inverse change logarithmic projective height by a bounded constant: clear denominators in each matrix, multiply the primitive vectors, and compare maximum norms before taking any gcd.

For a finite rational point on E write x=a/c² and y=b/c³ with gcd(a,c)=gcd(b,c)=1 and c>0 (a negative x-valuation is even by the Weierstrass equation). Then [ac:b:c³] is primitive, a>c² since x>B^(1/3)>1 except the zero-Y endpoint where the same inequality holds. Its maximum absolute coordinate is at most a^(3/2); if b²≥a³/2 it is at least a^(3/2)/sqrt(2), and otherwise b²=a³−B c^6 forces ac≥a^(3/2)/(2B)^(1/6). Thus the logarithmic projective height is (3/2)h_x(P)+O(1), hence 3 hhat(P)+O(1) by the duplication limit. The point at infinity is harmless. The quadratic scaling of the canonical height is in [Silverman, Arithmetic of Elliptic Curves, VIII §9](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=264).

So the finite height constraint differs from the interval 1+6j≤sqrt(log H/(3 hhat(Q))) by only O(1) possible endpoints. The exact good-prime exclusions remove one class at each of 73,271,919; the other two valuations are fixed on this progression. Equidistribution of irrational rotation on each retained class gives the real factor 1/3, because the arc boundary is the first positive point of order three. The resulting factor is δ=(1/3)(72/73)(270/271)(918/919). The image is injective because the plane map is invertible and Q is nontorsion.

## Certified size of hhat(Q)

Homogeneous x-duplication is F(a,z)=a⁴+8Ba z³ and G(a,z)=4z(a³−B z³). Their resultant in absolute value is R=4⁴(9B)³B: the factor z contributes 1 and F(r,1)=9Br at each r³=B. For a coprime pair a,z the gcd of F,G divides R (apply the two homogeneous resultant identities, evaluated at the coprime coordinates). For points of this real curve a≥z, F≥a⁴, and both F,G are bounded in absolute value by (1+8B)a⁴. Thus |h_x([2]P)−4h_x(P)|≤log R; the canonical-height telescoping tail after n doublings is at most (log R)/(6·4^n). Seven exact integer duplications, reducing by gcd each time, give a 32,428-digit numerator and central estimate 2.27863638, tail at most 0.00054920. Bounds on its logarithm can be done with the first 15 digits, a power of ten, and the series 2Σ ((v−1)/(v+1))^(2j+1)/(2j+1) (rescale by powers of two first). Rounding out gives 2.2780871<hhat(Q)<2.2791857.

## All points on this fixed curve: the lattice formulation

Let r be the rank of E(Q), R_E the determinant of the quadratic height matrix in any free integral basis (so hhat(n)=nᵀG n), and τ the rational torsion size. Take a finite-index subgroup Γ of E(Q) that is contained in sufficiently deep formal neighborhoods at 2,3,73,271,919. Let A be any union of Γ-cosets implementing the chosen local marks, for example the cosets reducing to the original branches with the specified exact valuations. Such a set is finite modulo Γ: nonzero finite valuations of rational coordinate functions on the indicated compact local sections are locally constant, and the smooth 3-torsion parameter charts above give finite precision for the three good-prime marks. Choose e.g. a sufficiently deep congruence subgroup so that the exact matching valuations are constant on each admitted coset. Put ρ=|A/Γ|/[E(Q):Γ]. The number of positive points satisfying A and of height ≤H is
```
[τ ρ vol(B_r) / (3 · 3^(r/2) sqrt(R_E))] · (log H)^(r/2) + o((log H)^(r/2)),
```
where B_r is the Euclidean unit ball. This formula leaves r, R_E and the finite-image proportion ρ unevaluated and applies only to this fixed curve.

Proof: count the free Mordell–Weil lattice in the ellipsoid hhat(P)≤(log H)/3+O(1), with torsion fibers and equidistributed fixed finite cosets by the usual boundary-to-volume estimate. In each coset translate by a nontorsion multiple of Q in Γ. In E(R)^0 (the whole real curve here) it is an irrational rotation. For a nontrivial real character, translation multiplies its sum by a fixed number different from 1, but changes only a boundary layer of o(volume) lattice points. All nontrivial character averages therefore vanish. This proves the 1/3 arc factor in every admitted finite coset without independent randomness assumptions, without assuming that Q generates the curve, and without interpreting stable modular node reports as rational points.
