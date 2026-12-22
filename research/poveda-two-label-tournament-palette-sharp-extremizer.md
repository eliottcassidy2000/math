# The sharp two-address palette inequality on strong tournaments

Inspired by [Poveda's fresh-address recovery mechanism](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf) and the [three-label Pascal–Catalan subclass](https://github.com/eliottcassidy2000/math/commit/d123cc7f08d597d4b2ef9d1eabbafa8291523570). This is an elementary new finite statement, not a set-theoretic conclusion.

For a strongly connected n-vertex tournament T, n>=3, let F(T) be the number of unordered partitions into two nonempty classes such that every infinite directed walk revisits both classes. In a finite directed graph this is equivalent to each monochromatic induced subgraph being acyclic. In a tournament that means both classes are transitive, or equivalently every cyclic triangle is nonmonochromatic.

**Theorem.** The exact maximum is

    F(T) <= 2^(n-2)+1.

Equality holds if and only if T is obtained from a cyclic triangle by replacing one of its vertices by a transitive tournament of size n-2. Thus there is exactly one isomorphism class attaining the maximum at every n>=3. For n>=4 it is rigid: the two singleton triangle shores cannot be exchanged, and the ordered large shore admits no nonidentity automorphism. This is one sharp entire-size family, not an assertion about Hamiltonian-path counts.

## Proof

Use the strong-vertex-deletion lemma from the three-color theorem: every strong tournament of order n>=4 has an induced strong subtournament S of order n-1. Let v be the deleted vertex. Every valid unordered partition of T restricts to a valid unordered partition of S (S contains a directed triangle, so both colors occur). Conversely each partition of S has at most two choices for the color of v. Because T is strong and S is strong, v has both incoming and outgoing arcs to S; a path in S from an out-neighbor to an in-neighbor gives a cyclic triangle containing v and two old vertices. If those old vertices have the same color, exactly one extension of that partition is possible.

Induct on n. For n=3 there are exactly three unordered nonmonochromatic binary assignments of a directed triangle. Suppose the claim holds on n-1. If S is not extremal then, by integrality,

    F(T) <= 2F(S) <= 2*(2^(n-3)) = 2^(n-2).

We may thus restrict to S of the extremal form, with a transitive large shore A of size m=n-3, and singleton shores B={b}, C={c}, arcs A→b→c→A.

Fix the color of b to zero to represent unordered palettes without duplication. If c has color one, each of the m entries of A can be assigned independently, giving 2^m palettes. If c has color zero, all of A must have color one, giving one more. Every pair of old vertices can be monochromatic in some valid palette. In particular the cyclic triangle through v forces at least one of the 2F(S) extensions to be absent. Consequently F(T)<=2F(S)-1<=2^(n-2)+1.

For equality all forbidden assignments must consist of exactly ONE old palette and its one excluded extension. If m>=2, the number of old palettes making a specified pair monochromatic is:
- pair {b,c}: exactly 1;
- pair {a,b} or {a,c}, a in A: 2^(m-1) >=2;
- pair of distinct A vertices: 2^(m-1)+1 >=3.

Hence every cyclic triangle containing v must use the pair {b,c}. At least one does; its orientation forces c→v→b. Also A∪{v} has no directed triangle, and is transitive. Therefore T is precisely the extremal blowup on n vertices. When m=1 (n=4), each of the three old pairs has one monochromatic palette, and these three palettes are distinct. Again all cyclic triangles through v use the same old pair; put v in the shore of the third old vertex. The same orientation and transitivity conclusion follows. This completes induction. Finally the described blowup realizes 2^(n-2)+1 by the two singleton-color cases above.

## Exact checks and implications

Exhaustive labeled tournaments through n=6:
- n=3: maximum 3, 2 labeled maximizers;
- n=4: maximum 5, 24 labeled maximizers;
- n=5: maximum 9, 120 labeled maximizers;
- n=6: maximum 17, 720 labeled maximizers.
This matches the unique rigid extremizer for n>=4, whose labeled orbit has n! elements. The directed triangle itself has automorphism group C3 and two labeled realizations.

The three-label subclass of the preceding theorem is not just a bound on these two-label options: every tournament in it has three particular coarsenings of its unique rainbow palette, but the singleton-shore extremizer has exponentially many other valid two-colorings. This is a concrete instance of how a unique fine decoder can have exponentially many coarse decoders, without changing the actual underlying strong tournament. It also locates the extreme number of two-shore options at the same chain-plus-two-anchors age used in the [ordinal rank obstruction](https://github.com/eliottcassidy2000/math/commit/5ba7e2db96ee70eeba7aab800b53c831686eb17b).

## Three archive mechanisms

- [Sevenfold all-companion Chan–Pak apex profile](https://github.com/eliottcassidy2000/math/commit/1e32276d102f6d3c619e12a5200fd6422970de00) isolates the primitive two-address core rather than inferring it from a single scalar count; here the equality condition singles out the two singleton anchors.
- [Runner-up staircase reciprocal area](https://github.com/eliottcassidy2000/math/commit/00ad561d55c0532ff23215011e682a30ae2db7a2) uses the missing optimal arrangement to expose an exact loss; here one old monochromatic pair costs one extension, while any other pair costs at least two.
- [Shared twin-sandwich marked Collatz rail](https://github.com/eliottcassidy2000/math/commit/7e65e29f6da905e3e31f3331fbb2780aee93410a) keeps actual overlap names rather than double-counting marginals. The old two-color palette restriction and its two potential extensions are actual named fibers, not independent counts of new color choices.

Next: classify the runner-up values for strong T and use the distribution of two-color decoders as another metagraph statistic. This is a finite extremal theorem on pathwise address classes, not a resolution of Collatz, Chan–Pak, or the set-theoretic manuscript.
