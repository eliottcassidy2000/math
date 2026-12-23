# Regular tournament on 15 vertices: a primitive-blind one-third vertex

The [105-cell harmonic-mask obstruction](https://github.com/eliottcassidy2000/math/commit/c2654fc88fb86018cc5734c2a12775ebcf9eeb70) has an exact tournament interpretation because 105=binom(15,2). Imposing score regularity does not repair the integrality loss; in fact it produces an exact denominator THREE rather than two.

Label vertices by v∈Z/15. For each d=1,...,7, let x_(v,d)∈[0,1] be the weight of arrow v→v+d, with opposite arrow weight 1−x. Every unordered pair appears exactly once. Use the CRT edge clock Z/105 with coordinates (v mod3,v mod5,d−1 mod7). Rational primitive-harmonic blindness of these 105 orientation weights is exactly the previously established 48 anchored third mixed differences. Regularity of the weighted tournament means every outscore is 7, equivalently

Σ_(d=1)^7(x_(v,d)−x_(v−d,d))=0 for all v∈Z/15.

Intersect these two exact linear constraint families with [0,1]^105. The following three 5×7 sheets give THREE times the arrow weights, in CRT row-major indexing (i mod3,j mod5,k=d−1):

```
0310302
0310302
0300303
3110303
2312302

0230330
0230330
0220331
3030331
2232330

0311032
0311032
0301033
3111033
2313032
```

There are 33 zeros, 40 ones, 16 one-third and 16 two-third arrows. All 48 mixed-difference equations and all 15 regular-score equations vanish exactly on the integer-scaled entries (direct arithmetic verification).

**Vertex certificate.** Number variables row-major from zero. The fractional columns are

`[2,6,9,13,22,23,28,30,31,34,36,43,50,51,55,62,63,64,66,72,73,76,79,80,83,87,92,93,94,98,100,104]`.

The equation rows 0..47 are the anchored mixed differences indexed lexicographically by i=1..2,j=1..4,k=1..6, assigning (−1)^(a+b+c) to entry (ai,bj,ck) for a,b,c∈{0,1}. Rows 48..62 are the regular-score equations above in order v=0..14, putting +1 on index ((v mod3)·5+(v mod5))·7+d−1 and −1 on same index with v replaced by v−d mod15. Select rows

`[1,5,7,11,12,13,18,19,20,23,0,6,21,31,17,35,42,36,44,25,26,29,37,32,47,38,49,43,48,50,52,51]`.

The resulting 32×32 submatrix on fractional columns has exact determinant −3. Thus keeping the other 73 binary entries fixed leaves a unique rational solution, namely the displayed weighted tournament. This proves it is an extreme point, not a convex combination of regular primitive-blind binary tournaments.

**Exact forced-arc gap:** force all 40 one arcs in the chart; charge cost one for each of the 33 zero arcs switched on, free elsewhere. Gray minimum zero; every regular primitive-blind binary completion must activate at least one charged arc or is infeasible, by uniqueness on the 32 fractional columns. The all-one orientation in this chosen edge chart is the cyclic regular tournament and has blind primitive harmonic, so binary feasibility is not an issue. A small positive common cost added to all arc variables keeps the strict gap.

Discovery used a randomized nullspace walk from the all-half feasible point, moving to cube faces until the free-column rank was full. This search was floating-point heuristic; all reported results are certified by the integer witness, zero residuals and exact determinant. In particular the denominator three is exact, not an approximate LP artifact.

Roots: old square-sum 15 and tournament metagraph size15/105; 105 prime wheel from Gilbreath; regular tournament Hall transport and odd three-axis arithmetic. This gives a new explicit torsion-like constraint interaction between regularity and primitive harmonic blindness, not a proof that the corresponding prime-adjacency coefficients vanish.
