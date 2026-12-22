# Sharp runner-up in the two-address palette spectrum of strong tournaments

Let F(T) count unordered partitions of a strong tournament T into two transitive shores. This extends [Gauss's maximum and rigidity theorem](https://github.com/eliottcassidy2000/math/commit/6e4deeba916ad780961b573efb2f9404bb534b2d), whose unique extremizer is C3(A,b,c), with A transitive of size n−2 and cyclic arcs A→b→c→A.

**Theorem.** For every n≥5, the second-largest possible value is
```
R_n=3·2^(n−4)+2.
```
There is one attaining isomorphism class at n=5 and exactly two, mutual converses, at every n≥6.

Define the runner-up T_n as follows. Take a transitive chain A={a₀,...,a_(n−4)} of size m=n−3, two vertices b,c with A→b→c→A, and one extra v. Require a₀→v, v→b,c and v→a_j for j≥1. Its cyclic triangles are exactly {a_j,b,c} for every chain vertex, and {a₀,c,v}. Fix b's color as zero. If c=0 then every a is 1 and v is free (2 palettes); if c=1, (a₀,v) can be (0,0),(0,1),(1,0), and the remaining m−1 chain colors are independent (3·2^(m−1)). Hence F(T_n)=R_n.

## 1. The missing nonextremal induction loss

For a strong nonextremal S on N≥4 vertices and **any** specified pair x,y, there is a cyclic triangle not containing both x,y. Otherwise every other vertex must form a cyclic triangle with x,y, because every vertex of a strong tournament belongs to a cyclic triangle. (Partition its in- and out-neighbors; if no arc from an out-neighbor to an in-neighbor then the vertex cannot reach the in-shore.) The other vertices then all have the same relationship to x,y and induce a transitive tournament; that is precisely the extremal blowup.

Among the 2^(N−2) unordered binary assignments with x,y differently colored, this other cyclic triangle excludes exactly one quarter (regardless of whether it uses one or neither of x,y). Thus
```
#valid palettes with x,y different ≤ 3·2^(N−4).
```
Consequently every pair has at least F(S)−3·2^(N−4) monochromatic valid palettes. In particular a runner-up S with R_N palettes has at least two, and a near runner-up with R_N−1 has at least one. This resolves the precise loss that a bare extension-doubling argument misses.

Use Gauss's strong-vertex deletion lemma and let S=T−w be strong, |S|=N=n−1. There is a cyclic triangle through w with an old pair x,y, since T is strong. Each monochromatic valid palette on that pair forbids at least one of the two extensions. If S is nonextremal and F(S)≤R_N (induction), then:
* F(S)=R_N: at least two forbidden extensions, giving F(T)≤2R_N−2=R_n.
* F(S)=R_N−1: at least one forbidden extension, giving F(T)≤2R_N−3<R_n.
* F(S)≤R_N−2: even unrestricted doubling gives F(T)≤2R_N−4<R_n.

So equality in this branch must come from extending a runner-up with a unique old pair of minimum monochromatic-palette count (or several such pairs at the same budget, handled below).

## 2. Extension of the extremizer

If S is extremal let its large chain have m=n−3 sites and its singleton anchors be b,c. By Gauss, the sole case where all cyclic triangles through w use {b,c} is an extremal T. Otherwise some such triangle uses a nonanchor pair. If one old vertex is an anchor and the other on A, at least 2^(m−1) assignments forbid an extension; if both on A the count is 2^(m−1)+1. This bounds F(T)≤2(2^m+1)−2^(m−1)=R_n.

For equality, there is exactly one cyclic triangle through w and its old pair is one anchor and one chain vertex. Indeed the forbiddances for two different anchor-chain pairs correspond to independent different A color restrictions if their anchor is the same, or different w colors if their anchors differ; in neither case are their forbidden sets identical. The extra anchor-pair forbiddance is outside both of those sets, occurring when b=c=0, A all 1.

The case c→w→b contributes the anchor-pair triangle, so cannot attain this nonextremal equality. The case b→w→c creates a triangle with each a∈A (depending on the arc w,a), also impossible since m≥2. When w beats both b and c, the unique chain vertex that beats w must be the first a₀, else w creates a cyclic triangle with two chain vertices. This is T_n. The case w loses to both anchors is its converse.

For n=5 the deleted strong 4-vertex tournament is extremal (there is one strong order-four isomorphism class). The converse of T₅ is isomorphic to T₅: fix c and interchange a₀ with b and a₁ with v. This supplies the base.

## 3. Extension of a runner-up preserves its rigid shape

For S=T_N with m=N−3≥3, inspect the palette parameterization used at the start. The *only* old pair monochromatic in exactly two palettes is {b,c}. In the b=0,c=1 family, the pair (a₀,v) has 3 possible assignments and the other chain vertices are free. Every nonanchor pair has at least 2^(m−1) monochromatic assignments there (≥4), except none with b,c. The two b=c cases make exactly two assignments for that anchor pair. Thus equality in step 1 forces every new triangle to use {b,c}, and the orientation c→w→b. There can be no cyclic triangle through w and any other old pair. In particular the triple w,c,v forces v→w, and w,v,a₀ forces a₀→w. The extended chain is transitive and w is inserted after a₀. This is T_n again.

At N=5 (m=2), direct use of the same palette parameterization shows the only pairs costing exactly two are {b,c} and {a₀,c}. They are interchanged by the self-converse map above. If both pairs occur in new triangles, their two forbidden-extension sets differ: in the first set b=c=0,A all1, w=0 is forbidden; in the second c=a₀=1,v=0,b=0, w=1 forbidden. Hence equality uses just one pair and produces T₆ or its converse by the preceding insertion argument. For m≥3, T_n and its converse are distinct: among literal cyclic triangle incidences, c has count m+1, b count m, a₀ count 2, all uniquely determined. Any converse-isomorphism would fix them, contradicting their reversed arcs. This completes the classification.

The result sharpens the finite palette decoder rather than asserting an infinitary sealing or a Hamilton-path-count theorem.

## Archive connections
- [Walecki labeled odd-girth wiring](https://github.com/eliottcassidy2000/math/commit/b37963747f8b897719b742ec5bcf539d317c0311) retains literal cycle incidences rather than an odd-cycle count alone.
- [Opposite-edge integral clutch](https://github.com/eliottcassidy2000/math/commit/cf082e10c2d9432b770ed7651d77ed5935d89523) suggests comparing *all* old pair constraints and checking their common extension.
- [Marked flip-and-spin two-port kernels](https://github.com/eliottcassidy2000/math/commit/bdb2f8edd8d7f82d42b9cefa2d0eed0e35b8c6b7) suggests measuring the forbidden lift fiber rather than simply doubling a scalar count.
- [Mostowski finite-support DLO](https://github.com/eliottcassidy2000/math/commit/c16adbc79c0150e75aee0f08ecf10e3b55172c7e) illustrates why an actual order-preserving extension is stronger than a count equality.
