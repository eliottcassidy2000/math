# Positive Pollock pair boxes have full modular coverage with one parity slot

December 10, 2026. [Fixed proportional centers cannot cover prime targets](pollock_proportional_center_sieve_cauchy_20261210.md). This is a complementary local test: once centers can depend on the modulus, two **fixed positive** pair centers suffice for all target residues, with just a choice of zero or one in the fifth slot. The result is not a pointwise representation of the actual target.

Write T(x)=(x³−x)/6, x≥1. At modulus M≥3 take a=M+1 and b=M−1 and put B=2T(a)+2T(b). For each residue class u,v choose least absolute representatives. They satisfy |u|≤M/2<a, |v|≤M/2<b. Thus all four arguments a±u,b±v are positive and at most floor(3M/2)+1. The four-value sum equals B+a u²+b v², so its offset from B is u²−v² mod M. The same construction works for M=2 if a=3,b=5; M=1 is trivial.

* If M is odd, every offset is a difference of squares: solve u−v=1, u+v=z.
* If M≡2 mod4, both offsets mod2 occur and the odd part causes no obstruction.
* If 4 divides M, the missing offsets are exactly z≡2 mod4. Squares modulo four show necessity. Odd offsets are represented by the first identity using an odd integer lift. Multiples of four are represented by u=z/4+1, v=z/4−1, using a lift divisible by four.

Consequently the four-slot image fills all residues except one quarter in the third case. Adding the fifth value T(c) with c=1 or 2 (values 0 or 1) restores full coverage, with the same fixed pair centers and positive coordinates. This is an explicit fixed-center refinement of the modular consequence of [Ponomarenko's signed four-term identity](https://vadim.sdsu.edu/maa-pollock-v3.pdf), not a claim that four nonnegative terms suffice globally.

## Exact modular multiplicity

Counting ordered residues of the two radii (before forgetting the sign of a radius), let R_M(z) be the count at offset z. It multiplies over prime powers. For odd p and modulus p^k, put j=min(k,v_p(z)), with j=k for zero residue. Setting x=u−v,y=u+v is invertible. At valuation i of x, for i<k, there are φ(p^(k−i)) choices of x and p^i choices of y whenever i≤j, hence φ(p^k) per valuation. The extra x=0 row contributes p^k only when z=0. Therefore

    j<k: R_(p^k)(z)=(j+1)φ(p^k),
    j=k: R_(p^k)(z)=kφ(p^k)+p^k.

For p=2, R₂(z)=2. At k≥2 the map to (x,y) is two-to-one onto the equal-parity pairs. Thus odd z gives R_(2^k)=2^k, z≡2 mod4 gives zero, and a multiple of four gives eight times the product count for XY=z/4 mod 2^(k−2). The latter count uses the preceding product-count formula with p=2, with modulus one interpreted as one pair. The factor eight accounts for two preimages and two lifts of each half-variable.

For each N choose c=1 or 2 at even M so z=N−B−T(c) is odd; at odd M choose c=1. The number of modular radius pairs in that one choice is at least

    M ∏_(p|M, p odd) (1−1/p).

This lower bound and the positivity of the box are uniform in the target residue. The actual sums may be as large as O(M³), and adding or removing M from an index changes the actual sum, so this is not a way to turn a congruence into an exact Pollock representation. A pointwise argument would need a box near the cubic target scale, with control of the actual values rather than merely their residue projection.
