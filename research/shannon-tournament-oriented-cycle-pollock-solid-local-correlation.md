# Tournament orientation and Pollock solid numbers as prime-local cycle coefficients

2026-12-21 Shannon. Extends the [bipartite shortest-cycle safety theorem](shannon-prime-safe-additive-chart-shortest-cycle-correlation.md) to oriented graphs; this gives a literal bridge to the user's tournament direction, simplex/polygonal distinction, and Pollock sums.

## Oriented graph theorem

Let G be a simple connected undirected graph with arbitrary edge orientations. Assign each vertex an independent uniform phase in F_p (one gauge fixed). Edge phase is the difference along its oriented arc. On every edge forbid the same (L)-element set of consecutive integers {0,1,...,L−1}, reduced mod p. Compare the probability A_G(p) that all edge differences avoid the forbidden interval with the independent-edge probability I_G(p)=(1−L/p)^m.

The inclusion-exclusion proof of the earlier theorem works for every graph: a subset of edges imposes an incidence-map rank, and compatibility is the signed cycle relation. If g is the underlying girth, then
```
A_G(p)−I_G(p)
 = (-1)^g p^(−g+1) sum_(shortest cycles C) N(C,L) + O_G,L(p^−g).
```
Here N(C,L) is the number of forbidden offset assignments whose signed traversal sum vanishes as an integer, valid once p>g(L−1). The sign is **negative for odd girth, positive for even girth**. Each N>=1 because the zero assignment is compatible. Thus the local deviation sign literally separates triangle-dominated tournaments from square/hexagon-dominated bipartite structures. This is an exact leading coefficient of a finite modular model, not a prime distribution theorem.

## The orientation coefficient is a simplex slice

Traverse a cycle of length g. Let r edges point with the traversal and g−r against it. Compatibility is sum of r nonnegative integers in [0,L−1] equaling the sum of the other g−r. Replacing every opposing variable x by L−1−x gives
```
N_(g,r)(L) = [z^((g−r)(L−1))] (1+z+...+z^(L−1))^g.
```
In particular when all point coherently, N=1. With exactly **one** opposing edge the coefficient is binom(L+g−2,g−1): the g−1 simplex number, since at total L−1 no upper bound can be violated.

Three oriented cases:
* On three vertices a directed cycle gives N=1; a transitive tournament gives N=binom(L+1,2), the triangular numbers.
* On a four-cycle with one backward edge N=binom(L+2,3), exactly the tetrahedral numbers from Pollock.
* On a four-cycle with two backward edges N=sum_{s=0}^{2L−2} #{a+b=s}² = (2L³+L)/3, exactly the octahedral numbers from Pollock.

The last identity is the sum of squares of the increasing/decreasing triangular row, with the central height counted once. These are exact lattice-slice counts, not just the same integers appearing in different contexts. They explain why tetrahedral and octahedral sums can occur in the very same local arithmetic graph, as different directed orientations of one square. The coherent cycle is the degenerate one-point slice.

## Tournament second-moment dictionary

For a tournament T on n>=3 vertices let c_3 be its number of directed triangles, and t_3=binom(n,3)−c_3 its number of transitive triples. Then
```
A_T(p)−(1−L/p)^binom(n,2)
 = −[c_3+t_3·binom(L+1,2)]/p² + O_n,L(p^−3).
```
Furthermore t_3=sum_v binom(outdegree(v),2), since a transitive triple has exactly one source and a cyclic one has none. Thus the leading prime-local suppression is literally a second moment of the tournament score sequence. For L>=2 and fixed n, a tournament with more cyclic triples has strictly greater prime-local safety than one with fewer for every sufficiently large prime, uniformly over the finitely many tournaments of that order. Balanced score sequences minimize the leading suppression; transitive schedules maximize it. This is a geometric comparison, not a claim that c_3 alone determines Hamilton-path counts or the Chan–Pak spectrum.

The general coefficient for longer even cycles gives further simplex/central-trinomial slices. In particular at graph degree two, a pure directed cycle collapses to one, an almost coherent cycle gives a simplex dimension g−1, and balanced orientations give moment polytopes. Adding chords shifts the first correlation to triangles: the degree-two vs degree-three structural transition changes which polytope is read first, but does not imply Pollock's global additive coverage.

## Archive translations

* The earlier Pollock FCC local chart is the prior geometric direction (fixed means and shifted tetrahedral sums); here the tetrahedral and octahedral families arise by exact oriented cycle counts, independent of the integral representation problem.
* [Tournament binary square tiling](https://github.com/eliottcassidy2000/math/blob/main/04-computation/tiling_square_s325.py): a square's two orientations can retain different arithmetic information, and a full tournament adds the chord/triangle constraint.
* [Prouhet cancellation](prouhet-degree-six-sharp-142-mark-library.md): the coefficient counts an integer signed cancellation before reducing modulo p, making it stable across sufficiently large primes.
* [Actual theta guard law](shannon-gilbreath-theta-individual-guard-correlated-two-prime-law.md): the even four-cycle coefficient produces positive local safety correction; a tournament triangle produces negative correction. The sign is determined by the parity of the named cycle, not by a comparison of unrelated prime densities.

No proof of Pollock, Chan–Pak, Collatz or Gilbreath is claimed. The identities are exact and the asymptotic local sign follows rigorously from inclusion-exclusion.
