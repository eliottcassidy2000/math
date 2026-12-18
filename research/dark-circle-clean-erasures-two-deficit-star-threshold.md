# One more clean-erasure threshold: the core changes from a path to a star

Take e≥16, t=2e−5, in a sufficiently large degree-(t+1) regular first bank of the [clean clustered-erasure theorem](./dark-circle-clean-clustered-erasure-bmatching.md). It has high girth, and all surviving first-bank reports agree with the base. The **exact maximum over clean placements** of e visible erasures is
```
f(2e)+ceil((3e−1)/2),   f(m)=mt+2e−binom(m,2)+m−1.
```
It is attained by erasing the e pendant edges of the corona of an e-vertex **star**, rather than the corona of a path used at [t=2e−4](https://github.com/eliottcassidy2000/math/blob/3b54b9de21b22ea6d4e194f6fe68681d49782ba7/research/dark-circle-clean-erasures-next-threshold-leaf-matching.md). The path corona at this threshold needs f(2e)+e+1, strictly less. The claim is about clean ledgers, not those with bank lies.

## Matching placements

For an erased matching let F be the forest induced by its 2e endpoints in the first bank. Write c for its number of components, L for its leaves, H for its vertices of degree ≥3. In the complement of F each endpoint must keep at most 2e−4 chords. To respect capacities one needs to delete a degree of at least two at leaves and at least one at degree-two sites, and no demands elsewhere. The sum of the demands is D=2e+L−H. The exact cost is f(2e)−(c−1)+ceil(D/2).

Here is a two-demand deletion lemma justifying equality, not only the lower bound. Let P be the positive-demand set (it has at least e+1 vertices because L≥H+2c and 2e≥L+H). The forbidden graph on P is F[P], of degree at most two. If D is odd, lower the demand of one leaf from two to one provisionally. For the resulting even sequence of ones and twos take any realization of precisely those degrees: pair the one-demand sites, put the two-demand sites consecutively on one of these paths, or use a cycle when there are no ones. Now minimize the number of forbidden edges in a realization. For a forbidden edge xy, choose an oriented realization edge uv with u outside {x,y} ∪ N_real(x) ∪ N_forbid(x), and v outside the corresponding set for y. Each excluded set has at most four vertices, since xy belongs to both graphs. Each vertex excludes at most two oriented edges on its respective side. There are at least |P|≥17 oriented edges, so at least one choice survives. Switching xy,uv to xu,yv keeps degrees and removes a forbidden edge without introducing another. Thus the minimizing realization is allowed. If one leaf had a provisional reduction, add one unused allowed chord incident to it, which is possible because only its one or two forest neighbors and at most two previously used partners are unavailable. This constructs exactly ceil(D/2) deleted chords.

Let i be the number of isolated edge components. Since the erased matching must cover all leaves, L≤e+i. For c=1 we have either a path, giving D=2e+2, or H≥1, giving D≤3e−1. For c=2, i≤1 and hence ceil(D/2)−1≤ceil((3e−1)/2). For c≥3, i≤c and ceil((i+1)/2)≤c−1, giving the same bound. The corona of the e-vertex star has L=e, H=1 and c=1; the path corona has L=e, H=e−2. Both trees embed induced: the maximum degree is at most e≤t+1, and a collision or extra edge would create a cycle of length at most 2e.

## Shared-endpoint placements

With m≤2e−2 all internal chords fit, giving at most max f(m)=f(2e)+6. With m=2e−1 each overloaded vertex has degree one in the induced forest and needs one deletion (an erased degree of one is then forced). Cover these leaves by at most e chords: for three or more leaves use a maximum matching on the leaves in the complement of the forest, which is complete minus disjoint isolated pairs; cover any single unmatched leaf with a fresh chord. For one or two leaves at most two chords suffice. Thus the cost is at most f(2e−1)+e=f(2e)+e+3, strictly smaller for e≥16.

## Archive transfers

- [Fermat's three-neighbor sieve](./fermat-orientation-three-neighbor-odd-prime-sieve.md) distinguishes the local demands of neighboring offsets before summation. Here one-step and two-step deficit sites likewise live on different vertex strata, and the optimal witness changes as soon as the second deficit appears.
- [The unit-norm rotation-rank correction](../07-reflections/the-unit-norm-group-the-rotation-rank-and-the-cyclotomic-floor-s699.md) warns that a carrier count need not count available independent transformations. Here the erased edge count alone misses which genuine two-switches remain allowed.
- [Square-sum Pell gap fourth moments](./square-sum-pell-gap-fourth-moment-linear-tail.md) retains independent repair shifts rather than charging a single scalar loss repeatedly. The switching proof likewise prices missing partner slots before allocating actual distinct pair repairs.
