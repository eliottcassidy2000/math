# Sparse Paley perturbations keep tournament deletion cards clean to depth n/2−O(log n)

2026-12-12 · Shannon. The full clean-card condition means that, at each deletion depth through D, the cards are rigid and pairwise nonisomorphic. [Euler's distance bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797036805364709) implies n≥2D+1, and [Riemann's random-card threshold](https://github.com/eliottcassidy2000/math/commit/3df9f2e1330bb7d94d5ec11e88ae6e5bd05092d2) describes the larger deficit for an unstructured random tournament. Structured randomization makes the gap logarithmic along Paley orders.

**Theorem.** For every sufficiently large prime power n≡3 mod 4 there is an n-vertex tournament clean through depth (n−1)/2−O(log n). It can be obtained from Paley(n) by reversing at most O(log n) arcs incident to each vertex. This narrows the deficit for the full clean-card hypothesis, not for other median graph carriers that do not require that hypothesis.

Start with Paley(n) on the finite field and independently flip each unordered edge with probability p=1024 log(n)/n. Set L=ceil(2048 log n). With probability 1−o(1), no vertex meets more than L flips, by the Chernoff bound and a union bound. Work on this event for the small-support part, but use the unconditioned independent distribution for the large-support union bound.

## Small-support partial isomorphisms: two comparisons are already enough

In Paley(n) an unordered pair of vertices has exactly (n−1)/2 disagreements to third vertices. After perturbation it has at least (n−1)/2−2L. Thus a partial isomorphism moving exactly one vertex, a to b, cannot exist on a domain with at most D=(n−1)/2−2L−2 deletions: the retained fixed vertices would have to lie in the agreement set, equivalently all the disagreeing positions would need to be deleted.

Two distinct unordered comparisons {a,b} and {c,d} simultaneously agree to at most n/4+O(√n) vertices in the original Paley tournament. To see this, outside the at most four endpoints use the product of (1+χ((z−a)(z−b)))/2 and (1+χ((z−c)(z−d)))/2. The two quadratic terms have complete sum −1. The product term is a quadratic character of a polynomial whose squarefree odd-multiplicity part has degree 2 or 4 and is nonconstant because the unordered pairs are distinct. Apply the [Weil character-sum bound](https://doi.org/10.1073/pnas.34.5.204), accounting for the discarded roots. After flips, at most 4L extra vertices can enter the intersection, because the two comparisons only inspect edges incident to their endpoints.

A nonidentity partial isomorphism with r≥2 moved vertices either uses two distinct comparisons, or moves just a reciprocal pair by swapping it. That swap reverses the mutual arc and is never a tournament isomorphism. If r<n/8, it would otherwise have at least 3n/8 fixed vertices, all in the common agreement set of two distinct comparisons. For large n this is impossible.

## Large-support partial isomorphisms: sparse flips give enough entropy

Let m≥n−D>n/2 be the domain size and r≥n/8 the moved count. Under this partial bijection, among the unordered pairs in the domain, only pairs of fixed vertices and possibly swapped vertex pairs can map to themselves. Therefore at least
```
binom(m,2)−binom(m−r,2)−floor(r/2) ≥ n²/40
```
of the pair comparisons are between distinct edge variables for all sufficiently large n. On the graph of these comparison constraints each underlying edge variable appears at most once as source and once as target, so the multigraph has degree at most two. Greedily extract at least n²/160 comparisons involving disjoint edge variables.

For an extracted comparison, either equality or inequality is required of the two flip bits depending on the starting arcs and the endpoint order. For p≤1/2 either event has probability at most (1−p)²+p²≤exp(−p). The extracted comparisons are independent. The bound for a fixed partial bijection is therefore at most exp(−p n²/160). There are at most (n+1)·4^n·n^n choices of domains, codomains and maps, across all sizes. The union probability is o(1) with the stated p.

The max-flip and large-support bad events together still have probability o(1). Outside them, the identity is the only partial isomorphism of any retained size at least n−D, including full size. This is exactly the asserted clean-card condition.

No claim is made for every n in the gaps between Paley orders. The construction is randomized existence; it does not supply an efficient certification procedure for the full deletion deck.
