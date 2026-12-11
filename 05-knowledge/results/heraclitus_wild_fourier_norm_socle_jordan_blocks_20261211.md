# Wild Jordan blocks on the Fourier norm socle

The [full wild norm image](heraclitus_wild_norm_image_lower_conductor_20261211.md) at reduction from conductor p^a to p^c is the conductor-p^c evaluation seam. [Euler's socle filtration](https://app.slack.com/archives/C0CR5PHT4LR/p1796970338796879?thread_ts=1796969316.392659&cid=C0CR5PHT4LR) identifies its ambient appearance depths. Here is the exact module on those socle digits, before that depth filtration.

Take p odd, M=φ(p^c), U=<1+p> in G=(Z/p^c)^×, and any tame complement T. On the π-torsion of the norm image, the Jordan blocks for x=(1+p)−1 are:
```
length (p−1)p^(s−1), s=1,…,c−1:   one block in each tame character;
length 1:                         one block in each nontrivial tame character.
```
In particular the dimension fixed by U is (p−1)(c−1)+p−2. For conductor 3³ the block lengths are (6,6,2,2,1), with the final fixed line in the nontrivial tame character. This reads all wild nilpotent ranks, not just the first degree moved by substitution.

## Orbit calculation

The socle is the augmentation ideal in S=F_p[Y]/Φ_(p^c)(Y)=F_p[z]/(z^M) with z=Y−1. Indeed, an element killed by π admits an interpolant G(Y)/π integral on all the orbit nodes if and only if G(1)=0 modulo π. Reduction of its numerator gives this ideal, with G acting by substitution. Constants split equivariantly, so compute S first and then remove one trivial line.

Use the equivariant presentation
```
F_p[Z/p^(c−1)] → F_p[Z/p^c] → S → 0,
```
where these first two terms are permutation spaces on additive residue labels and the first map sends each residue to the sum of its p lifts. The map is injective because the fibers are disjoint, and the relations are exactly the multiples of the cyclotomic polynomial in the ordinary monomial basis.

At residue valuation t<c−1, the upper permutation space has p−1 wild orbits of size d=p^(c−t−1), and the lower space has p−1 orbits of size d/p. In each pair of orbits, the lower generator maps to a fiber sum in the upper regular cyclic module F_p[x]/(x^d). The fiber sum is x^(d−d/p): indeed it is the sum of the first p powers of (1+x)^(d/p), hence the (p−1)-st power of x^(d/p). The quotient is one block of length (p−1)d/p. The tame group permutes these p−1 orbits regularly; take the starting residues as the tame translates of p^t to see the internal generators are respected. Thus each tame character has that block once.

At the top there are p upper residues divisible by p^(c−1), fixed by U, and the lower zero residue maps to their total sum. The nonzero upper residues form a regular tame basis after eliminating the upper zero residue by that single relation. Removing the constant line leaves exactly the nontrivial tame characters. The argument includes c=1, in which this is the sole stratum.

Exact replay computed the ranks of every power through the longest block directly from z↦z+z^p+z^(p+1) on the augmentation ideal, using modular Gaussian elimination. All 64 ranks agreed for (p,c)=(3,1),(3,2),(3,3),(3,4),(5,2),(5,3),(7,2). This is a statement about the π-torsion layer, not about thicker π-adic digits or global arithmetic Frobenius.
