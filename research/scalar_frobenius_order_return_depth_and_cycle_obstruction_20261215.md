# Non-idempotent scalar Frobenius returns charge the preimage height

The [radical face-order calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7ea9c2baed511d78b8b9681bb305ea305e3d4836/notes/project-zeros-maximal-scalar-frobenius-face-order.md) treats commuting idempotent returns. Dropping idempotence leaves an exact finite split model. The important coordinate is not the distance *forward* to the terminal point: it is the deepest possible *incoming* path to the source of the edge.

Let X be finite, and for each prime p let rho_p be a self-map of X. Assume the maps commute and all but finitely many are the identity. Fix on Q^X the pullback psi_p(f)=f∘rho_p. For y∈X put
```text
h_p(y) = sup{ j>=0 : y ∈ rho_p^j(X) }.
```
Then the largest subring of Z^X on which the prescribed maps are Frobenius lifts is
```text
R = { f : f(y) ≡ f(rho_p y) mod p^(1+h_p(y)) for every p,y }.
```
Infinite exponent means equality. This is a full-rank order iff every cyclic orbit of each rho_p is a fixed point. Thus a nontrivial permutation cycle destroys full rank, whereas an arbitrarily long one-way tail only costs finite precision. This is a split finite specialization of the maximal-integral-model framework of [Borger–de Smit](https://doi.org/10.1112/blms/bdn024); the proof below is elementary.

## Why ambient congruences must climb

Write delta_p f=(f^p−psi_p f)/p. If a subring is stable and carries a Frobenius lift, delta_p f belongs to it. For every f in such a subring we induct on n in the assertion
```
f(y)−f(rho_p y) belongs to p^n Z whenever y belongs to rho_p^(n−1)(X).
```
For n=1 this is the ambient Fermat congruence. At the induction step write z=rho_p y where y is in rho_p^(n−1)(X). The same assertion applied to delta_p f makes p(delta_p f(y)−delta_p f(z)) divisible by p^(n+1). Since f(y)≡f(z) mod p^n, the elementary binomial expansion makes f(y)^p−f(z)^p divisible by p^(n+1), including for p=2. Subtracting those two quantities gives f(z)−f(rho_p z) divisible by p^(n+1). This proves necessity, including exact equality if y has infinite height.

Conversely the congruences define a subring. Commutation guarantees that rho_q maps rho_p^j(X) into itself, so every pullback preserves R. For f∈R, the numerator defining delta_p f is integral and divisible by p. To check that its division still belongs to R, consider an edge for prime q. If q≠p, both powers and the pullback preserve the required congruence, and p is invertible modulo every q-power (equalities likewise survive). For a p-edge of finite height h, the comparison of p-th powers gains one p, and the pulled-back difference is already divisible by p^(h+2), since h_p(rho_p y)≥h+1. For a p-edge of infinite height both differences are zero. Thus delta_p f∈R, as required for a lift **modulo pR**. The usual torsion-free criterion gives the commuting lambda structure. Any integral order in Q^X lies in its normalization Z^X, so this also proves maximality among full-rank models when one exists.

## Exact Smith profile and a scalar read budget

If all cycles are fixed, choose one raw root value per connected component of the p-functional forest and one raw difference f(y)−f(rho_p y) per nonroot edge. This is a unimodular change of coordinates, obtained by summing differences from the root to reconstruct the vertex values. Localizing at p leaves precisely this prime's congruences: the other conditions have coprime finite indices. The p-Smith exponent list for R→Z^X therefore consists of one zero per root and the numbers **1+h_p(y)** for the nonroots. In particular the local index exponent counts nonroot points in each successive image, with repetitions:
```
v_p([Z^X:R]) = sum_(j>=0) |rho_p^j(X) minus Fix(rho_p)|.
```
Here “minus” is set difference. For the chain x_L→x_(L−1)→...→x_0→x_0, the leaf difference costs p, the next p², and the edge nearest the root p^L. Hence the index is p^(L(L+1)/2), not p^L. For L=2, the vector with root, middle, leaf values (0,p,0) passes every ambient mod-p comparison but fails the model's p² condition on the middle-to-root edge. Idempotent returns instead have h=0 for every nonroot and recover exactly the one-charge radical formula.

To recover model coordinates mod p^k from raw scalar values, the scaled edge coordinates are (f(y)−f(rho_p y))/p^(1+h_p(y)), together with root values. Simultaneously reading all raw vertices needs precision k plus the largest nonroot exponent (or k for no nonroots). This is sharp: in forest-difference coordinates that largest edge can be the only active hidden direction. At common raw precision k the invisible digit count is the sum of min(k,1+h_p(y)) over the nonroots, as in the [scalar target-bank precision comparison](https://github.com/eliottcassidy2000/math/commit/bfc301cd41b0f44cb745a5c7659c7d4c796c4e6d).

If some rho_p has a cycle of length >1, its infinitely deep edges force equality of those values, excluding all full-rank models on X. Quotient X by the equivalence relation generated by these cycle identifications for all p. Commutation preserves this relation, and every induced map has only fixed cycles: every point's original orbit eventually lands in a cycle that has become one point. The full-rank calculation on that quotient gives the exact original maximal subring via pullback: every original compatible function is constant on the identified classes and its divided Frobenius operations descend; every quotient-compatible function pulls back with those operations unchanged.

No non-idempotent projective return, Lean theorem or absolute shtuka is constructed here. This is a test of precisely what the return data would force in a scalar coordinate model.

## What survives if some vertex marks are missing?

In the full-rank case, fix p and retain only a subset A of vertex values. At this prime, a p-integral labelling of A extends to R precisely when, for every two retained vertices in the same p-tree, their difference is divisible by p to the **minimum edge exponent along their connecting path**. Vertices in different trees give no p-condition. To see sufficiency, for each k keep only forest edges whose exponent is at least k. Each resulting component must have a single common value mod p^k. The stated pairwise conditions make the prescribed values in each component agree; lift from k to k+1 on the finer components, freely choosing a digit in a component with no retained value. Above the largest edge exponent there are no constraints. The finite congruences at different primes can be combined by CRT, while keeping the prescribed vertex values exact. In particular the p-index exponent in the raw lattice on A is the sum over k>=1 of |A| minus the number of level-k forest components meeting A: at level k there is one free digit per such component, not one per retained vertex.

The independently obtained [incoming-depth maximality result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb182053261532784e83239247e9d287ce6e8177/notes/project-zeros-scalar-frobenius-incoming-depth-maximal-order.md) agrees on the full order. This missing-mark formula highlights why the [elementary-abelian rational character order](https://github.com/eliottcassidy2000/math/blob/635a13c1c47c54093766d160040e2a459844a8c5/research/scalar-repeated-prime-character-projective-mark-index.md) is stronger: a star dictated by idempotent Frobenius can enforce only pairwise mod-p agreement, not its global congruence on normalized line values. The genuinely higher digits on a non-idempotent tree, by contrast, already follow from the rational returns alone.
