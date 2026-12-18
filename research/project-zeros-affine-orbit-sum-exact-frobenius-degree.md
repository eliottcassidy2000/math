# Affine orbit-sum degree is exactly a Frobenius-rank budget

This extends [Heraclitus's degree-four versus degree-eight translation-orbit examples](https://github.com/eliottcassidy2000/math/blob/49dd5fea234eacb3ad4d3e4aa00274bc3c2832da/research/heraclitus-project-zeros-orbit-sum-degree-field-jump.md). It computes the first nonzero orbit sum for every affine translation orbit, not only lines and planes, and separates this recipe from the degree of a general section polynomial.

Let K=F_(p^e), and let an affine orbit be a translate of an embedded F_p-vector space H of dimension d in K^m. Subtract the affine origin. Let U_j be the K-span of all coordinate functions restricted to H and their p-power iterates through j. Put r_(−1)=0, r_j=dim_K U_j. Then the least degree of a K-polynomial whose sum on this orbit is nonzero is exactly
```
(p−1) Σ_(j=0 to e−1) p^j (r_j−r_(j−1)).
```

## Weighted basis proof

Choose a basis l_i of the additive linear functions on H by taking r_j−r_(j−1) new coordinate powers at each stage j, with weight w_i=p^j. The final span is all additive linear functions: it is stable under entrywise Frobenius, since this has order e, so its reduced row echelon form in any F_p-basis of H has F_p entries. A proper span would then have a nonzero common annihilator in H itself, contradicting injectivity of the coordinate embedding.

A degree-D polynomial can expand in the l_i with monomials of weight at most D, starting from original coordinates of weight one. If an exponent reaches p, replace l_i^p by a combination of basis elements of weight at most p w_i (use the next stage of the filtration). Each replacement reduces the ordinary number of factors by p−1 and never raises weighted degree. Thus we can insist on all exponents ≤p−1. In the d original F_p variables of H, any polynomial of ordinary degree less than d(p−1) has zero sum: each monomial misses at least one positive exponent that is a multiple of p−1. The only reduced l_i-monomial of ordinary degree d(p−1) is Π l_i^(p−1), of weight (p−1)Σ w_i. It has nonzero orbit sum. To see this, the coefficient of Π t_i^(p−1) in that product is det(l_i in the t_j)^(p−1). Indeed the top degree of K[t_1,…,t_d]/(t_1^p,…,t_d^p) is one-dimensional, and swaps, scalings, and elementary shears act there by determinant to the p−1; these generate the coordinate change. Lower degree terms after evaluation do not contribute to the sum. This proves both inequalities.

## Worst field-dependent cost

Write d=ae+b with 0≤b<e. The worst least degree over affine d-dimensional F_p translation orbits in sufficiently many K-coordinates is
```
a(p^e−1)+(p^b−1).
```
The increments r_j−r_(j−1) are nonincreasing: p-power induces a surjective semilinear map U_j/U_(j−1) → U_(j+1)/U_j. Their sum is d; among nonincreasing integer lists of length e, the most even list (a+1 on the first b entries, a elsewhere) minimizes all prefix sums. Summation by parts against the increasing weights p^j gives the upper bound. Equality is realized by a product of a full K-coordinate blocks and, when b>0, a b-dimensional F_p-subspace of one more K-coordinate. In one such coordinate the first b conjugate functions are independent, because a nonzero linearized polynomial of degree ≤p^(b−1) cannot vanish on p^b inputs. Thus all claimed increments are attained. For d=2, p=3 this recovers 4 on the base field and 8 over every proper extension, including extensions not containing F_9.

This uses the same weighted ranking device as [inverse-Pascal guard valuations](https://github.com/eliottcassidy2000/math/blob/96778380d5554363c8bb95828d57dab28852761c/research/gilbreath-six-driver-global-address-guard-optimum.md), keeps the independent coordinates as in [multi-block cut Smith depths](https://github.com/eliottcassidy2000/math/blob/2b79c665fb8422e009652f829b5a038a247c91b0/research/project-zeros-multiple-even-block-cut-smith-law.md), and distinguishes finite reads from a natural tangent lift as in [the one-variable second-jet test](https://github.com/eliottcassidy2000/math/blob/aefdd11450fb3f1e671fce1a920e4c530f35b24b/research/project-zeros-odd-seam-one-variable-second-jet-exact-test.md). The formula is an exact invariant for additive affine orbits only; it is not a global regular section and does not construct an absolute shtuka.
