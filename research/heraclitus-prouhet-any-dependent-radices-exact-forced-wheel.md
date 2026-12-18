# Any finite collection of dependent radices has exactly its forced moment wheel

The [simultaneous base-four/base-eight construction](https://github.com/eliottcassidy2000/math/blob/7e45b273b2ec71b4006b2eb52c1424e763367172/research/heraclitus-prouhet-mixed-base-four-eight-exact-wheel-obstruction.md) works by a short signed stencil special to the pair. The exact conclusion holds for **any finite list of radices b^a sharing a base**, even when the relevant least-common-multiple polynomial has coefficients bigger than one. A Prouhet color partition lets one flatten those coefficients without adding any obstruction on a prescribed finite wheel.

Let A be a nonempty finite set of positive integers, b≥2, k≥1, and q≥1 coprime to b. Preserve digit histograms and all colored positional moments through order k−1 in every base b^a, a∈A. Set
```
V(z)=lcm_(a∈A)(z^a−1)   (monic over Z),
g=gcd(q,V(b)^k).
```
There is a fixed joint moment fiber containing exactly one selected integer per residue of a full coset modulo g inside Z/q. One binary stencil suffices for this fixed wheel, repeated in disjoint copies. The stencil depends on q; this is not one radix-gcd bank that works for every q at once.

The necessary divisor for all differences is lcm_(a∈A)(b^a−1)^k, where the kth power is taken after the lcm. Indeed the digit-color jump polynomials in each radix are divisible by (z−1)^k. This numeric lcm equals V(b). One proof uses inclusion-exclusion over divisibility: each nonempty set of powers has monic polynomial gcd z^gcd(a)−1 and numeric gcd b^gcd(a)−1. The product formula for lcm from all nonempty subset gcds follows at each prime valuation (polynomial or numeric) by inclusion-exclusion on the levels reached. Evaluating the polynomial product formula gives the equality. Thus the coset is as large as it can be.

## Coefficient flattening

Write P(z)=V(z)^k=Σ_j c_j z^j, D=deg P. Choose C≥max(2,max_j|c_j|) coprime to q. For i=1,…,C let P_i keep coefficient sign(c_j) at exponent j if |c_j|≥i and zero otherwise, so Σ_i P_i=P.

Partition 0,…,C^k−1 by base-C digit sum modulo C, and let T_i(X) be the indicator polynomial of class i (any indexing of the C classes). All classes have size C^(k−1), and T_i−T_1 is divisible by (X−1)^k. For a nontrivial Cth root of unity ω, the corresponding character sum factors as
```
∏_(h=0)^(k−1) Σ_(d=0)^(C−1) ω^d X^(d C^h).
```
Each factor vanishes at one; Fourier inversion gives agreement through order k−1, hence the claimed integral divisibility.

Let o=ord_q(b), with o=1 for q=1. Take s≥max A, s≡1 mod o, and take L>sD+max A divisible by o and every a∈A. Form
```
F(z)=Σ_(i=1)^C T_i(z^L) P_i(z^s).
```
The T_i partition the large slots, so every coefficient of F is 0 or ±1, and every two occupied positions are separated by at least max A. Modulo V(z)^k all T_i(z^L) equal T_1(z^L), since V(z)|z^L−1. Hence F is congruent to T_1(z^L)P(z^s), which is zero there: each z^a−1 divides z^(as)−1, so V(z)|V(z^s). The signed stencil therefore preserves moments within each exponent residue class mod a (decompose as a direct sum of z^r polynomials in z^a). Since each a-bit group contains at most one occupied position, the signed stencil really switches a single digit b^r against zero, not a fictitious sum of overlapping digits. Counts for digit zero follow by complement inside a common fixed-length window.

Now evaluate modulo q. The large variable b^L is 1 and b^s≡b, so
```
F(b) ≡ C^(k−1) P(b) mod q.
```
The multiplier is a unit. The additive orbit of this single jump thus has size q/g and is the full forced coset. Place q/g−1 copies at disjoint positions with shifts divisible by o, add guard zeros and one common leading digit beyond them, and flip the first j copies for each j=0,…,q/g−1. The words are distinct and the wheel is exact. A fixed suffix separated by a guard lets n+2 have the same joint invariants whenever the suffix addition does not overflow. All arithmetically separate small-prime marks can be imposed in that suffix when desired; no claim of primality is implied.

For bases 4,8,32, use b=2 and A={2,3,5}. Already V(z) has some coefficients of magnitude two, so the four-term trick for two radices does not immediately apply. The flattening construction produces the sharp modulus (3·7·31)^k anyway, without paying for radix 2^30. This gives chosen subfamilies of exact moment fibers; it does not yield uniformity of the full fiber or a prime-weighted estimate.

## Small replay

With (b,A,k,q)=(2,{2,3,5},2,99), taking C=20, s=31 and L=510 produces 2,640 signed sites. Direct integer checks give the same zeroth and first moments on each residue class for a=2,3,5. The jump is 36 modulo 99, so all 11 residues in its coset modulo 9 are reached. The factor 11 in the wheel is genuinely free despite the three simultaneous radix conditions.
