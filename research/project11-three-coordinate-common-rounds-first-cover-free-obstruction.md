# Two three-coordinate places break the shared-round antichain budget

The [common-degree binomial observation theorem](https://github.com/eliottcassidy2000/math/blob/56552d352992d6747dde0b62873fdf8845688949/research/project11-frobenius-common-extension-rounds-sperner-and-tetrahedron.md) uses each extension degree n simultaneously at several primes, with outputs labeled. For binary active coordinates, think of a codeword for each coordinate, with a 1 at rounds omitting that coordinate's full prime-power threshold. At a place with active set A, every coordinate needs a private 1 against all other coordinates of A. Pairwise incomparable codes do not guarantee this for triples.

## Smallest strict example and complete five-coordinate classification

There are five coordinates and seven observation places. The two triple places have active sets {a,b,c} and {a,b,d}. Add the pair places {a,e},{b,e},{c,d},{c,e},{d,e}, so the graph of coactivity is K5. Its clean pairwise budget is four, but **the true budget is five**.

Any four-round solution would give five pairwise incomparable subsets of a four-element round set. All must be two-element sets. A singleton would force the remaining four subsets to lie in the Boolean lattice on three elements, whose width is only three; by taking complements the same rules out a three-element set. Thus the five codewords are the five edges of a K4 with one edge missing. Three of those codewords have private 1s against one another iff the corresponding edges form a star: three distinct degree-one endpoints are necessary, leaving the fourth round vertex with degree three. Two different stars share at most one edge. Here the triples share a,b, so the two required stars cannot both occur. Five rounds suffice by giving each coordinate a singleton code.

This also classifies every instance with coactivity graph K5 and places of size at most three. Four rounds suffice for zero or one triple, or exactly two different triples meeting in one coordinate. In the latter case assign the two star centers to the ends of an edge and their shared edge to the common coordinate. If there are at least three distinct triples, four rounds fail: K4 minus one edge has only two vertices of degree three and so only two possible stars. Duplicate observation places do not change the clean answer. If the coactivity graph on at most five vertices is not K5, coloring it with its chromatic number and giving each color a singleton round always works; in the cases with chromatic number at most four this equals the pairwise optimum except when the chromatic number is three or four versus the central width thresholds, which still give exactly three or four, respectively. Thus five coordinates and two triple places are minimal for a strict gap in the at-most-three-coordinate model.

## Explicit single-binomial realization

Take coordinate primes 3,5,7,11,13 and odd square wing degree t=(3·5·7·11·13)²=225,450,225. The following prime places have v_ℓ(p−1)=1 on the listed set and 0 on the remaining coordinate primes:
```
211  {3,5,7}         331  {3,5,11}
 79  {3,13}          131  {5,13}
617  {7,11}         5279  {7,13}       8867  {11,13}
```
Trial division confirms primality and the clipped valuations follow by integer division. The independent local profiles are realizable by one irreducible binomial by the [odd-square alternating criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/40c3ef832607d273c192534db6a3deb2523186bb/sources/project11-binomial-wing-alternating-frobenius-complete-criterion.md). The use of t being large is only to realize these seven binary observation places, not to claim a small root count for a different Witt construction.

## Odd rounds are a separate resource

For the [split-versus-two-quadratic packet comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4e09b8bd80cc640d0587c113d1bf5ec09adf3722/sources/project11-two-half-orbits-scalar-padding-jump.md) at p=5, the least degrees to distinguish are 1 and 2. Even degrees always merge them. If no spare odd round is allowed, no finite number of extra even rounds helps. If one spare odd round is allowed, choose it divisible by every fully active odd threshold at the places in question. This tests all such 1-versus-2 coordinates simultaneously, with each count labeled. It leaves separate probes for the odd coordinates at places where 2 is active: these latter probes must include 2 so that the all-high alternatives at that place can be separated. This is the degree-parity distinction, not an incompatibility between independent choices of binomial parameter.

The counting model is rounds with a common n, not the total number of field operations or the terminal Witt witness. Pairwise coactivity forgets the private-address obligation of a triple; the two-star obstruction is a finite exact certificate of what that quotient loses.
