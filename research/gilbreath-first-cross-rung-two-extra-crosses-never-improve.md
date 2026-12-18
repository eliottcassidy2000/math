# Two extra cross reads cannot improve the first balanced XOR rung

Let the two shores have even size s≥4 and require 2s−1 reports across all cuts meeting each shore oddly. The [minimum-cross class](https://github.com/eliottcassidy2000/math/commit/3ebb6fdf4871f5d067acb2af5aa4bcdc7afa7d8e) has s cross reads and exact cost s²−M, with
```
M=max_r min(binom(r,2),s/2−r).
```
[Euler excludes an improvement with s+1 crosses](https://github.com/eliottcassidy2000/math/commit/a61c3b876f0d16bc293e939a0c2b70801fab8903). Here **s+2 crosses also cannot improve**. Any improvement needs at least s+3. We also identify the shape at the exact lower bound for covering both shores with cross reads.

## Mixed-pair test and the two-shore covering boundary

Write c(a) for cross degree and u(a) for missing internal degree. Testing the cut containing a∈A and b∈B gives
```
u(a)+u(b)+1 ≤ c(a)+c(b)−2·1_(ab retained).
```
If both shores are cross-covered and there are s+t crosses, on each shore at most t vertices have c≥2 and their summed cross degree is at most 2t. Every cross edge touches one such vertex. Thus s≤3t, as in Euler's proof.

**At equality s=3t the cross graph is forced to be a disjoint union of 2t two-edge stars, with t centers on each shore.** On each shore equality forces precisely t vertices of cross degree two and 2t of degree one. There are no high-to-high edges because the two degree sums together already equal the total number of crosses. Hence every retained cross joins degrees two and one, and its mixed cut forces both endpoints to have internal omission degree zero. Both shores are therefore internally complete, and the total cost is s²+t. Conversely this graph pair meets every relevant cut: mixed singletons cross at least one by the listed degree pattern, opposite orientations cross at least one because the total cross count is 4t and the mixed-singleton cross count is at most four (here s even implies t≥2), and all larger cuts have enough internal reports. Thus coloring the edges by which side contains a star center explains why the cheapest way to touch both shores is not itself a cheap total bank.

## Two spare crosses when one shore has an isolate

For s≥8 at X=s+2, the covering bound forces a cross-isolate on one shore A; B must be covered. At s=6 a fully covered bank is the equality case just treated. At s=4 the [complete width-eleven result](https://github.com/eliottcassidy2000/math/commit/db04023674331193d9c3abd41ec8b6d573679632) handles the small exception.

The B degree excess is two: either one vertex has degree three, or two have degree two. The isolate on A forces every degree-one B vertex to have u=0. Let R be the largest integer with R(R+1)≤s, and let r count the A vertices incident to a degree-one B vertex. Call those vertices regular centers (the term refers only to incidence with a leaf). Each such a has u(a)≤c(a)−2 by testing with one of its own leaves. Every other A vertex has u(a)≤c(a) by testing against a degree-one B nonneighbor. Therefore the number of A omissions is at most s/2+1−r. Also M≥binom(R,2) and M≥s/2−R−1. If r≥R+1 the A omissions are at most M+1, and B has at most one omission. Total omissions are at most M+2, as needed for X=s+2.

It remains that r≤R.

* **Two degree-two B vertices.** If the edge joining them is omitted, any A vertex outside the regular centers has no allowable internal omission: if it has a cross neighbor, test that edge, using c(a)≤2 and u(b)=1. Thus A has at most binom(r,2) omissions and B has one. If their edge is retained, an A vertex outside the centers can have a positive omission degree only with two cross neighbors, and then u(a)≤1. At most two such vertices exist because the two B high vertices carry four cross edges in total. This gives at most binom(r,2)+2 omissions.
* **One degree-three B vertex.** B is internally complete, since there is only one site where u could be positive. Outside the regular centers, an A vertex can omit at most one internal edge and then must be attached to that sole high B vertex. Thus at most three omitted edges touch the outside. For r≤R−1, binom(r,2)+3≤M+2 because R≥2. At r=R, exceeding M+2 would require a complete deletion clique on R centers, M=binom(R,2), and three distinct extra deleted edges touching outside vertices. Each outside vertex has deletion degree one, so all three deleted edges join an outside vertex to a center. They also use all three edges of the high B vertex, leaving the s−1 remaining cross edges to supply the centers' full budgets. The sum condition is then
```
s−1 ≥ R(R−1)+3+2R = R(R+1)+3.
```
But s≥R(R+1)+4 gives s/2−R−1≥binom(R,2)+1, contrary to M=binom(R,2).

Hence no bank with X=s+2 has more than M+2 omissions, and its total cost is at least s²−M. The unrestricted first-rung optimum remains open beyond this window.

## Archive lenses

- [Higher-occupancy Poisson singletons](https://github.com/eliottcassidy2000/math/commit/238eb0f1da38668fcf3a2764bc37f732d6a25db0) distinguish a singleton regime from the first permitted clusters. Here the degree-one class forces internal edges and only the small excess class can spend an omission.
- [Hoffman–Singleton observer residuals](https://github.com/eliottcassidy2000/math/commit/afe83aebc61e480278f0c3323baae0698b071f7f) expose a common residual shape without requiring one fixed labeled bank. The equality case here similarly forces two-edge stars even though their labels are arbitrary.
- [Seven-sheet integral Chan–Pak flags](https://github.com/eliottcassidy2000/math/commit/00b72d40abbb3cf27d64084d233d805e8581eb92) retain actual covered marks before reducing to a coarser statistic. The marked high B sites here are similarly what an aggregate cross count would forget.
