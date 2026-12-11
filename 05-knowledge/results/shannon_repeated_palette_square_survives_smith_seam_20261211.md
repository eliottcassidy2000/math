# Repeated palette Smith seam at the first surviving square

December 11, 2026. This extends [Euler's square-zero range](https://app.slack.com/archives/C0CR5PHT4LR/p1797007826222349) through the endpoint k=2p−1, and identifies the marked extension class. Compare [Kaczynski's simultaneous clock-depth reduction](https://github.com/eliottcassidy2000/math/blob/de18485897e6cf6bc6d0c51d96adf300ad99f913/05-knowledge/results/kaczynski_repeated_palette_one_higher_layer_smith_seam_20261211.md). The endpoint result includes p=2, k=3 at arbitrary clock depth.

Put d=gcd(t,m), n=m/d, and k=u−1 for multiplication by S_t(q)^u on the m-clock. As in Euler's quotient exchange, at p|n the finite block is multiplication by H=(q−1)S_n(q^d) on B=Z_p[q]/S_d(q)^k. The residual S_(t/d)(q^d) is a unit because q^d=1 modulo the nilpotent ideal (S_d) and gcd(t/d,n)=1. Here treat p|d and p≤k≤2p−1; the free rank of the full cokernel is d−1, unchanged.

## The list

Let s=q−1, A=S_d(1+s), h=v_p(d), ν=v_p(n), a=p^h−1, g=d−1, and N=kg. Define
    ρ₁=(k−p+1)g−(p−1),
    ρ₂=0 for k<2p−1; ρ₂=g−min(a,2(p−1)) at k=2p−1.
Start with the following N exponents (including units):
    0 repeated ρ₁
    1 repeated N−2ρ₁+ρ₂
    2 repeated ρ₁−2ρ₂
    3 repeated ρ₂.
Make one replacement: lower one exponent b to b−1, append kh+1, and delete one 0. In the square-zero range k<2p−1 take b=1 if k=p and h=1, otherwise b=2. At k=2p−1 take b=2 if h=1, otherwise b=3. Finally add ν−1 to every exponent; omit zeros only after this shift.

For instance, at p=2, d=4, k=3, ν=1 the positive list is 2,2,2,2,7. At p=3, d=9, k=5, ν=1 it is fifteen 2s, three 3s, and one 11. Neither is obtained by extending the square-zero list.

## The second clock jump and the marked extension

Set Y=q^d−1=sA. Since Y^k=0, the coefficients of S_n(1+Y) after normalization by n/p are divisible by p except the coefficient of Y^(p−1), which is a unit. (The next possible index divisible by p is 2p, corresponding to Y^(2p−1), which vanishes in the whole stated range.) Dividing by a unit in B therefore gives H equal to p^(ν−1) times the endomorphism sM, where
    M=p+K,     K=c(Y)Y^(p−1)
with c(Y) a unit. Multiplication by K is nilpotent, with K²=0 below the endpoint and K³=0 at the endpoint. Mod p, the s=0 primary chain has length ka, and K shifts by (p−1)(a+1) on that chain. In the complementary chart s is a unit, so rank K is (k−p+1)(g−a) there. This gives rank ρ₁ in total. At the endpoint the same calculation for K² gives ρ₂. Since p³M^(−1)=p²−pK+K² is integral, the largest exponent of M is at most three and exactly rank K² exponents are three; below the endpoint use K²=0. Rank mod p, total rank, and determinant p^N now give the displayed list for M.

Multiplication by s is injective on the integral lattice, with cokernel Z_p/(d^k). The cokernel of sM is its cyclic extension of coker M with generator 1 and marked extension class
    Q=(d^k−A^k)/s,   since sQ=d^k in B.
The class of Q has **order p**, not just a determinant bound. For j≥1, K^j Q is divisible by d^k because every K contains a factor s; at these depths kh≥2, and at the endpoint kh≥3. The inverse expansion gives pM^(−1)Q integral with reduction exactly Q mod p. Meanwhile Q itself is nonzero mod p, being a unit times the top vector s^(ka−1) in the s=0 chain and zero in the other chains. Thus Q is killed by p, but not zero in coker M.

Its height in the finite group (largest i for which it lies in p^i times the group) is b−1. The height is at least one exactly if Q mod p is in the image of K mod p, as follows by reducing the presentation. At the endpoint height at least two is equivalent to pM^(−1)Q mod p lying in the image of p³M^(−1) mod p: in a Smith basis this selects precisely the domain coordinates corresponding to exponent three. The images in question are therefore the shift images of K and K². In the special chain they contain the top vector exactly when their respective ranks are positive. Below the endpoint the K rank vanishes on that chain only at k=p and h=1. At the endpoint K always has positive rank there, and K² has positive rank exactly when h≥2. This yields the claimed b.

By a finite p-group automorphism an order-p element of height b−1 can be written p^(b−1) times a generator of one exponent-b summand. Now adjoining the cyclic lift with relation p^(kh) times that lift equal (up to a unit) to the marked element gives the two-by-two Smith pair b−1,kh+1. This explains the replacement, with one zero removed to return to matrix size N. Thus the extension does not split, and its marked height explains which factor loses a digit. The normalized clock shift simply adds ν−1. In the original clock extension before removing that scalar, the same marked class Q has exact order p^ν, by the displayed inverse applied before division by the scalar.

## Replay

64 direct integer-modular relation-matrix checks: (p,d)=(2,2),(2,4),(2,6),(2,8),(2,12),(3,3),(3,6),(3,9),(3,18),(5,5),(5,10); ν=1,2, n=p^ν, and all p≤k≤2p−1. Build A from the binomial coefficients of S_d(1+s), retain the original S_n(1+sA), multiply by s, reduce in the monic quotient A^k, and extract Smith exponents by least-valuation pivots modulo p^(ν+kh+4). All lists agree.
