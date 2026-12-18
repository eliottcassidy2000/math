# Maximal arcs give exact sparse-verifier deficits on projective planes

The [Fano defect spectrum](https://github.com/eliottcassidy2000/math/blob/b75c77521e8265ce6519cdfff6e46f5c0a67ddb1/research/singleton-fano-mask-exact-deficit-spectrum.md) is the first case of a projective-plane bound. For line masks on a plane of order q, let M(a) be the maximum total nonnegative integer mark weight when each line has weight at most a. Write a=(q+1)b+c, 0≤c≤q. Then

    M(a) ≤ (q²+q+1)b + (q+1)c−q   for 1≤c≤q,
    M((q+1)b) = (q²+q+1)b.

For Desarguesian planes of order q=2^m, equality holds at every residue c that is a positive power of two up to q, including c=1=2^0. The construction uses the preimage of an additive subspace under a quadratic norm. This recovers the Fano spectrum and yields infinitely many larger sharp masks.

## Integer point bound

Write V=q²+q+1. Summing all line constraints gives total at most Vb+qc. The q+1 lines through any point x count every other point once and x itself q+1 times, so total + q u_x≤(q+1)a. For 1≤c<q, a total strictly above Vb+(q+1)c−q would force u_x≤b for every x, contradicting that total. At c=q the claimed bound is the original line-sum bound, and at c=0 uniform marks attain it.

## Attainment by a norm arc, with a short construction

Over F_q in characteristic two, realize the affine plane as F_(q²). Choose any additive F_2-subspace D⊆F_q of size c. Mark every affine point z with N(z)∈D, and no point at infinity. This adds exactly 1+(c−1)(q+1) points, because each nonzero field norm has q+1 preimages and zero has just one.

A line through zero has c marked points since N(tv)=t² N(v), a bijection in t∈F_q when v≠0. On an affine line not through zero, N(u+tv)=A t²+B t+C with A≠0 and B≠0. To see the latter, the polar term B is zero only if u/v equals its conjugate under z↦z^q, which would put u/v in F_q and make the line pass through zero. The equation A t²+B t+C=w has two solutions exactly when Tr(A(w−C)/B²)=0, by reducing to s²+s. Because the line does not contain zero the equation at w=0 has no solution, so Tr(AC/B²)=1. Thus among w∈D the solvable targets satisfy a nonzero-right-hand-side linear condition: there are either zero or c/2 targets, giving zero or c points. The line at infinity is empty. In particular the mark set is a maximal arc of degree c. Adding these 0–1 marks to uniform baseline b attains the integer bound.

For c=q the same conclusion also holds in *every* projective plane, without coordinates, by taking the complement of a line. It is the only extremizer up to choosing that line: the point bound forces u_x≤b+1, so at least q² points must be increments. They contain no full line. A blocking set (a set meeting every line) of size at most q+1 is necessarily a line: a partial secant containing at least two marked points and an unmarked point would require q further marks off that secant to meet the other q lines through the unmarked point. Thus the complement of the increments is a whole line, and the total permits no negative deviations.

## Transfer to verifier shortfall

For d=2a or 2a+1, the [hypergraph packing formula](https://github.com/eliottcassidy2000/abstract-structures/blob/e50e6baa42ab2fe11dd8d201c51b10c030b16cbc/abstract-concepts/singleton-sparse-join-hypergraph-exact-deficit.md) turns these exact values into shortfall M(a)−a, with the same four-probe construction for each point. For example plane order 4 has 21 masks, and its sharp shortfalls at a=5b,5b+1,5b+2,5b+4 are respectively 16b,16b,16b+4,16b+12. No equality is asserted here at residue c=3 in that plane. The theorem concerns arithmetic weights on installed line masks, not cyclic Rule 30 probes.

## At zero baseline the powers of two are necessary as well

For b=0 and 1≤c≤q, equality in the point bound forces u_x≤1 everywhere. Through each marked point the sum of line weights is exactly total+q=(q+1)c, so every line meeting a mark has weight c. The support is therefore an ordinary maximal c-arc. Pick an unmarked point (there is one since the total is at most q²). Its lines partition all marked points, each nonempty line carrying c marks. Hence c divides the total (q+1)c−q, and thus c divides q. For q=2^m the norm construction above attains every allowed divisor and this divisibility rules out all other residues at b=0. Positive baseline is a different problem: [the weighted blocking-set construction](https://github.com/eliottcassidy2000/abstract-structures/blob/d9a372201fd8347f4ca21e404e124e1d0900add6/abstract-concepts/projective-plane-coalition-exact-eventual-residue-table.md) attains the bound after just one layer for every residue in PG(2,q).
