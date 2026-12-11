# Exact finite Ramsey degrees in the unmarked two-wing tournament age

Let K be the class of finite tournaments admitting a partition into two transitive wings, allowing empty wings. This is the finite age of the bare Rule 30 model in [Hardy's result](https://github.com/eliottcassidy2000/math/commit/f4980542a0ab7969ee991d9c015a993ed788d32f). For A in K, let s(A) be the number of unordered transitive splits on its fixed vertex set, not the number modulo automorphisms.

**The finite copy Ramsey degree of each nonempty A in K is exactly**
```
t(A) = 2 s(A) / |Aut(A)|.
```
For the empty tournament the degree is one. “Copy” means color induced subsets rather than embeddings. Thus the singleton has degree 2, an arc degree 4, a directed triangle degree 2, and the n-vertex transitive tournament degree 2^n. Every uniquely split nonempty board also has degree 2. In particular the amalgamation bases from Hardy's theorem do not eliminate the Ramsey effect of the two possible global names.

## Marked upper bound

With names 0 and 1, the wing orders are intrinsic. Encode such a board by an ordered graph with one unary predicate for wing 0, all wing-0 vertices before wing 1, and a graph edge at a cross pair when the tournament arc points from 0 to 1. There are no graph edges within wings. This expansion class is Ramsey by the [Nešetřil–Rödl induced ordered relational theorem](https://doi.org/10.1016/0097-3165(77)90004-8). More explicitly, take the unrestricted ordered graph with one unary predicate given by that theorem, then delete graph edges inside either unary class and stably regroup the total order by class. Every copy of either input class-member from before repair remains a copy after repair. A coloring after the repair restricts to a coloring before it, so the requisite homogeneous copy survives.

Choose a named lift of the target B. List the isomorphism types A_i of all named lifts of A. Iterating the marked Ramsey property through that list gives a named host in which every coloring of bare A-copies restricts on some marked copy of B to a coloring constant separately on each marked type A_i (omit types that do not occur). Forget names to obtain the upper bound. A named lift has trivial automorphism group because each wing's transitive order fixes its vertices. Hence Aut(A) acts freely on its named splits, giving exactly 2s(A)/|Aut(A)| marked types.

## Matching lower bound and finite witness order

Build a single named B_0 containing disjoint copies of every A_i. Concatenate the copies' orders separately in the wings, preserve each copy's cross arcs, and choose other cross arcs arbitrarily. Then apply [Hardy's five-vertex repair](https://github.com/eliottcassidy2000/math/commit/f4980542a0ab7969ee991d9c015a993ed788d32f) to lock the split of B_0. We get a bare witness B on at most |A|t(A)+5 vertices. For any candidate host C, choose one named split of C and color each induced A-copy by the marked type it inherits. Any copy of B in C has the locked split, with either global naming. Under one naming it contains every marked type by construction. Under the other it still does, since name swap permutes the full list. Thus all t(A) colors occur on every copy of B. This proves the lower bound independently of the expansion upper bound.

The factor of two is genuine even for an asymmetric partition inside a rigid object: a wing-swapping automorphism would square to the identity, since its square preserves both chains. Any nonidentity involution in a tournament would reverse the edge between one of its two-cycles. Thus the two namings are distinct Aut(A)-orbits for each unordered-split orbit. The coloring is defined from a choice of global names on C, not by an intrinsic name on C.

## Small exact replay

A wing assignment is valid iff no directed triangle is monochromatic. For each of the 1,099 labeled tournaments of orders 1–5, enumerate valid masks and automorphisms, then independently enumerate mask orbits and check the quotient above whenever the tournament is in K. Counts below are labeled and grouped by resulting degree.

```
1: {2:1}
2: {4:2}
3: {2:2, 8:6}
4: {4:16, 10:24, 16:24}
5: {2:24, 4:40, 8:120, 12:120, 14:120, 16:120, 18:120, 20:240, 32:120}
```
This is a finite Ramsey theorem in the age. It does not transfer to big Ramsey degrees or assert a homogeneous physical countable model.
