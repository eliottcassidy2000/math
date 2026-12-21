# The full deck-period census over each named seam

Combine [Euclid's least-period criterion](https://github.com/eliottcassidy2000/math/blob/93745683b951da6086bdd3df7048a76d54fe531d/research/euclid-riesel-deck-seam-minimal-lift-period.md) with [Weil's mixed-clock equivariant integral recursion](https://github.com/eliottcassidy2000/math/blob/b344c4886a8515ca5e7a2efce974a010ddafe990/research/weil-riesel-mixed-clock-equivariant-smith-layers.md). We count every lift of every period, not just whether the seam can be lifted equivariantly. The object here is the **full finite deck-character gluing quotient** (two regular copies in genus two), not the fixed locus of the complex Prym.

Given d and a seam element z in (Z/d)^2 of order n, set r=n/rad(n). For p^a exactly dividing d, write m=d/p^a. Define
```
 C_p(k) = Σ_(j=0)^(a−1) gcd(k, m p^j)
 H_p(k) = min(a,1+v_p(k)).
```
The count of lifts of z fixed by t^k is
```
 F_z(k) = 0                                      if r does not divide k,
 F_z(k) = ∏_(p^a || d) p^[2(C_p(k)−H_p(k))]      otherwise.
```
Consequently the exact-period-k count is Σ_(l|k) μ(k/l) F_z(l), where μ is the Möbius function. Divide that integer by k for the number of deck orbits of period k in this fiber. Thus both the smallest attainable period and the entire distribution depend only on n/rad(n), not on the direction of the seam vector.

**Why counting Smith layers suffices here.** Fixed points of a filtered module do not in general lift through its layers. In this particular regular gluing quotient the p-primary recursion of Weil recombines as
```
 D_(m,a) = R_(m,a−1) / pS_(m,a−1),
 R_(m,j) = Z_p[t]/(t^(m p^j)−1),
 pD_(m,a) ≅ D_(m,a−1).
```
To see the recombination explicitly, write t as the product of the m-rotation and p-power rotation (CRT coordinates); after the m-étale splitting, killing the top p-power summands imposes p-period p^(a−1) in every component, and the lower separate generators acquire the factor p. The mod-p layer is a permutation module on m p^(a−1) positions. A vector fixed by t^k is precisely constant on each stride orbit, so choosing an integer coefficient per orbit lifts it to an **exactly** t^k-fixed element of R_(m,a−1) itself. The map on fixed groups onto the mod-p fixed layer is therefore surjective, with kernel the fixed group on pD_(m,a). Induction counts p^C_p(k) fixed classes in one copy. The image in the seam comes from the trivial prime-to-p character; Euclid's augmentation proof gives image order p^H_p(k) in one copy. Every attained point in a homomorphism's image has the same fiber size. Square for the two copies and multiply over primes to obtain F_z(k).

**At d=45.** Above any of the 225 seam elements whose order divides 15, there are precisely 9 deck-fixed lifts. Above all other 1,800, the minimum period is three, and each has 3^4·5^4 = 50,625 minimal-period lifts, forming 16,875 minimal-period cycles. In all fibers, regardless of the attained minimum, there are 3^36·5^16 lifts in total. For any seam element, the stride-5 fixed count is 3^18 if its order divides 15, zero otherwise; the stride-9 fixed count is 3^4·5^16 for every seam element. The minimum-period statistic alone misses these prime-to-p multiplicities.

This refines counts on the named integral deck action; it does not specify the labelled graph embedding or furnish a Riesel covering.
