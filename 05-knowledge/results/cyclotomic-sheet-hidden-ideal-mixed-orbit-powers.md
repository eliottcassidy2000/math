# Exact hidden-transfer powers for mixed cyclotomic sheets modulo p

Use the unscaled cyclotomic-sheet observer of [Littlewood's prime-power calculation](https://github.com/eliottcassidy2000/math/blob/262056b5ced678ccc07267555b74cbb4fbbdb58c/05-knowledge/results/littlewood_prime_power_cyclotomic_seam_hidden_digits_20261212.md). Allow any finite collection of cyclic port orbits of lengths p^a, with multiplicities and missing levels allowed. Work modulo the rational prime p, and let K be the kernel of the sheet observer on commuting endomorphisms.

**The nilpotence index of K is exactly one plus the number of distinct positive orbit levels present.** More precisely let L be the set of occupied positive levels. For a source level a, target level b, and j≥1, let h be the j-th largest member of L∩[1,b]. If it does not exist, the (b,a) block of K^j is zero. Otherwise, writing t=x−1 and q_b=p^b, that block is exactly
```
t^(q_b−p^min(a,h−1)) · F_p[t]/(t^q_b)
```
in *each* matrix entry from a chosen source orbit to a chosen target orbit. The exponent formula gives the dimension of this block as p^min(a,h−1) per entry. This is more than a bound on nilpotence; it says which output coefficients can still carry a product of hidden corrections.

## The single-transfer exponent ledger

For two marked integral orbit modules R_a=Z[x]/(x^(p^a)−1) and R_b, a commuting map is determined by the image of 1. If a≤b this image is a polynomial of degree <p^a times the norm factor
```
H_ab = (x^(p^b)−1)/(x^(p^a)−1).
```
Indeed the image must be annihilated by x^(p^a)−1, giving precisely that ideal. If a≥b the image is arbitrary in R_b. These integer bases reduce onto the corresponding modular Hom spaces: t^(q_b−q_a) is the reduced upward norm, fitting exactly the requirement t^q_a times the image be zero.

A strict upward map a<b is automatically hidden modulo p: H_ab evaluates to p^(b−a) on every common sheet and to zero on all new sheets. Its least possible t-exponent is q_b−q_a. A non-upward map a≥b>0 instead has the ordinary sheet read on its target coefficient. It is hidden iff that coefficient is divisible by the top cyclotomic factor Φ_(p^b), because all lower evaluations of this factor equal p. Modulo p the factor is t^(q_b−q_(b−1)). Thus for b>0 the minimum image exponent w(a,b) of a hidden map is
```
q_b−q_a             if a<b,
q_b−q_(b−1)         if a≥b.
```
A non-upward map into level zero cannot be hidden unless it is zero.

## After the first hidden step, only strict climbs can survive

If a hidden step lands at positive level b, its image already has exponent at least q_b−q_(b−1)≥q_(b−1), even when it came from below. Any next non-upward hidden step into c≤b would add q_c−q_(c−1), so a nonzero result would require the incoming exponent to be smaller than q_(c−1)≤q_(b−1). This is impossible. A strict upward step from b to c adds q_c−q_b and therefore preserves the remaining slack q_b minus the current exponent. It never kills a nonzero monomial.

Consequently a nonzero product of j hidden steps first lands at some positive h and then strictly climbs j−1 times. The first landing gives slack q_a if a<h, or q_(h−1) otherwise, exactly p^min(a,h−1). Later climbs preserve it. The latest feasible first landing h is the j-th largest occupied positive level at or below b; it maximizes the slack. This proves the upper exponent bound for all sums of products. To attain it, choose one orbit at each level on that chain and take the indicated least-exponent monomial map at each step, setting all other matrix entries to zero. Multiplying on the target by further powers of t gives every higher exponent in the stated ideal, which proves equality entrywise. Multiplicities therefore do not change the index. The maximal chain is attained even without a fixed port, by a same-level hidden map at the lowest positive level followed by climbs.

For example a system with levels 0,2,5 has K² nonzero at level 5 and K³=0, even though the largest orbit has length p^5. For any source a≥2, the block of K² landing at level 5 occupies its final p coefficients. The count depends on occupied levels rather than the numerical gaps between them. Equal positive lengths give the familiar square-zero case.

**Scope:** This predicts the full filtration for the unscaled sheets at precision p. Higher p-adic precision, scaling the upward reads by denominators, or requiring global Frobenius descent are different problems.
