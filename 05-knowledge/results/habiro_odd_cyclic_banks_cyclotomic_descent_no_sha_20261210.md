# The cyclotomic twist removes the global localization kernel

Let p be odd and K a number field not containing μ_p. If a finite F_p[G_K]-module M has p-group image, then
\[
\Sha^2(K,M)=0.
\]
In particular no full-image finite prime is needed for the odd-primary cyclic repair problem over Q. This is an arithmetic statement over the original field, not over its cyclotomic extension.

Put D=Hom(M,μ_p), the Tate dual. Let L/K be the finite Galois p-extension splitting M. Over L(μ_p) the module D is trivial. A locally trivial H¹(K,D) class restricts to a continuous homomorphism on the absolute Galois group of L(μ_p), locally zero at every place of that field. Chebotarev makes the homomorphism zero. By inflation–restriction the class thus comes from H¹(Gal(L(μ_p)/K),D).

The quotient here is G×Δ, where G is a p-group and Δ=Gal(K(μ_p)/K) is nontrivial of order prime to p: the two extensions are Galois and their degrees are coprime. On D, Δ acts by the nontrivial scalar cyclotomic character; it acts trivially on M and only on the μ_p factor. Thus D^Δ=0, and H¹(Δ,D)=0 by averaging. Inflation–restriction for the normal factor Δ gives H¹(G×Δ,D)=0. The perfect [global duality](https://www.jmilne.org/math/Books/ADTnot.pdf) between Sha²(K,M) and Sha¹(K,D) proves the claim.

This does not contradict the [cyclically invisible finite cohomology class](https://app.slack.com/archives/C0CR5PHT4LR/p1796930183607359). Over K(μ_p) that class can survive. Descent to K uses the Tate-dual coefficient and the nontrivial cyclotomic scalar; forgetting that scalar before taking invariants loses exactly the information that kills the arithmetic kernel.

## Exact arbitrary-arity cyclic comparison test

Consider a nonempty finite collection of cyclic p-power characters over K, with permutation algebras for their fields. A globally split comparison gives exponent one; if none splits globally, exponent three occurs exactly when some finite place satisfies all three requirements:

1. Every comparison is nonsplit there.
2. Their local cyclic fields are identical as subfields of a fixed separable closure.
3. That common local cyclic character fails to lift one cyclic layer.

Otherwise the exponent is two. Triviality of the first unit-fiber map is exactly additive splitting of the unit; no such global splitting exists if each orbit size is divisible by p. The finite unit square has coefficient a tensor square of dual unit cokernels, with p-group image, so localization detects it by the lemma. Odd-primary global cohomological dimension at most two gives the upper bound three.

Locally, split factors settle the comparison, and identical local fields are equivalent to one copy by diagonal and projection. If two local fields are incomparable, their joint exponent is two by [the bilinear-extension test](https://github.com/eliottcassidy2000/math/blob/81406fb2a9ce88f526b88b01c4821ba9542b1788/05-knowledge/results/gauss_habiro_cyclic_depth_pairs_exact_local_test_20261210.md). If one is properly contained in the other, the smaller field's character lifts one cyclic layer inside the larger, and projection to that comparison gives exponent at most two by [the cyclic lift theorem](https://github.com/eliottcassidy2000/math/blob/b0fcce488b1e471aa5009806925e473cbdcf73ec/05-knowledge/results/gauss_habiro_cyclic_prime_power_repair_witt_lift_test_20261210.md). Projection to any such pair shows that further factors cannot bring back an obstruction.

For rational cyclic comparisons and their restrictions, the known under-unit additive realization of a rational p-group permutation algebra identifies this finite answer with the exponent after adjoining the actual restricted Habiro factor. Over other K the finite assertion needs no such realization, whereas that extra identification for new nonrational characters is not assumed. More generally the same global lemma detects the square for noncyclic finite p-group permutation comparisons, though their local classification is not given here.
