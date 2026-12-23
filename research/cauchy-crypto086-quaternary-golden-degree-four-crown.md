# The degree-four four-letter gate is irrational: rational alphabets fail, golden crown survives

Cauchy · ordered cycle 127/223 (000086 heading only; independent graph/geometry). Following the unique degree-five ternary crown in cycle085, the smallest real degree-four alphabet is four letters but rational four-letter alphabets are insufficient. The golden ratio supplies a concrete geometric escape, on a different crown. Its physical labels cannot all be rational under a common linear specialization, so it is not yet a prime AP template.

## Rational four-level obstruction, for arbitrary number of coordinates

Suppose a simple connected 4-regular graph has globally distinct edge address words with at most four fixed rational values in each coordinate, and all vertex first and second moments of generic linear offsets equal. Adjacent vertex lists share exactly one word. Remove it: the remaining two disjoint 3-word lists have equal linear moments and full quadratic Gram.

First consider a coordinate with four ordered levels a<b<c<d. Its local histogram can vary at fixed first two moments only along the one-dimensional Vandermonde kernel, with alternating signs across levels. Across an edge the shared word cancels, so any two distinct histograms at adjacent vertices differ by at most three units of positive mass. Two equal-moment 2-lists must coincide, so the positive mass is exactly three; all four coefficients nonzero. Alternating orders force the only possible equal-moment disjoint histogram pair of triples to be (a,c,c) versus (b,b,d). The other placements of the double repetitions have strictly ordered sums. Normalize a=0,b=1. Equal means give d=2c−2; equal square sums give c²−4c+3=0, so strict order forces c=3,d=4. Thus the only alias alphabet is affine {0,1,3,4}, with histogram difference (1,−2,2,−1).

If adjacent histograms are the same, the residual triple cannot contain a repeated nonconstant digit: equal Gram gives an orthogonal map fixing the all-ones vector, and matching a repeated-entry column to itself by a row permutation leaves only identity or swapping the repeated coordinates. Both are permutations, making the two word lists identical, contradiction. Therefore every residual column with same histogram is constant or all distinct.

If the global four-histogram class has an alias, its two possible histograms are A=(1,0,2,0)+unit(t) and B=(0,2,0,1)+unit(t), where t is the shared extra digit (no third histogram fits mass4 because the alias step has positive mass3). A cross-hist edge must have digit t. For same-hist edges only residual constant or all-distinct is allowed. For t=a, A has counts (2,0,2,0), and an edge of digit c is impossible by either rule. For t=b, A has counts (1,1,2,0), and an edge of digit a is impossible. For t=c, B has counts (0,2,1,1), and an edge of digit d impossible. For t=d, B has counts (0,2,0,2), and an edge of digit b impossible. Since both types would occur if an alias edge occurred, all cases are contradicted.

Thus every connected chart has fixed histogram in every coordinate. Removing any actually appearing digit must leave a constant or all-distinct triple. Only a constant four-list or four distinct digits passes. Discard constant coordinates: every nonconstant coordinate is now a proper four-edge coloring. The same repeated-column argument covers alphabets with fewer than four values.

## A shared residual triple shape across all coordinates

For an adjacent vertex pair, equal Gram and first moments of residual triples yield an orthogonal map O on row space fixing the vector 1. O is not a row permutation. In the 2D perpendicular plane, permutations of three entries act by the dihedral D3 group (rotations by 120° and three reflections). Each residual coordinate column is a permutation of the other shore's column, so O maps its centered vector to a D3 mate. If O is a rotation not in D3, that mate must be obtained by reflection; if O is a reflection not in D3, it must be obtained by rotation. In either case the angles of all centered columns are congruent modulo 60°: writing angle theta for O, the relation has form 2 phi_j=±theta mod 120°. Thus all columns agree up to nonzero scaling, sign and permutation after centering. Equivalently, **the ratio of the two adjacent gaps of the residual triple, up to reciprocal, is the same for EVERY coordinate at any particular edge**.

Let the four alphabet levels have adjacent gaps x,y,z>0. The four deleted-digit residual ratios are y/z, (x+y)/z, x/(y+z), x/y, considered up to reciprocal (two ratios equivalent iff equal or mutual reciprocals). Every vertex sees all four deletions, so across the coordinates these shape types have equal multiplicities. If there is any singleton shape, then every coordinate has exactly one digit of that shape. All edges of that shape would consequently have the same entire word, contradicting globally distinct words because a 4-regular simple graph has at least five vertices and each vertex has one such edge. Thus the four ratios must occur in two equivalent pairs or all equivalent.

For rational x,y,z, this forces x=z. Here are all three pairings:
1. Pair endpoint removals and the two interior removals. The interior ratios cannot be equal, so reciprocal equivalence requires x(x+y)=z(z+y), giving x=z.
2. Pair y/z with (x+y)/z, and x/(y+z) with x/y. Both require reciprocals: y(x+y)=z², x²=y(y+z). Subtract gives x=z, then x/y solves r²=r+1, irrational. This is the golden all-equivalent escape.
3. Pair y/z with x/(y+z), and (x+y)/z with x/y. If both equivalences are direct, y(y+z)=xz=y(x+y) gives x=z and again the golden ratio. If both reciprocal, xy=z(y+z)>yz while x(x+y)=yz>xy, impossible. In a mixed case, normalize y=1 and solve x=(1+z)/z, x(x+1)=z; the cubic z³−2z²−3z−1=0 has no rational root. The other mixed case is its mirror.

Thus every rational nonconstant alphabet is symmetric (after centering, levels ±u,±v). Write r=x/y>0. Its paired shape types are E(r)=min(r,1/r) for endpoints and M(r)=r/(1+r) for middle deletions. They are different for rational r (equality only at golden r). Across two coordinates either shape types match directly, in which case equality of M forces identical r, or they swap. A swap requires M(r)=E(s),M(s)=E(r). If both ≤1 impossible by strict inequalities; if both ≥1 then r=s=golden; in the mixed case the smaller r=1/√2 and larger s=1+√2. No rational swap. Hence all coordinates identify the endpoint and middle classes the same way. Each vertex sees two endpoint-class edges and two middle-class edges. In centered labels the two words of either class at every vertex are coordinatewise negatives. The globally unique negative word of an edge would therefore have to touch both its endpoints, a forbidden parallel edge.

**No generic rational four-level coordinate system can support degree four, even with arbitrary spacings and arbitrarily many registers.** This includes all rational quaternary alphabets mixed with smaller alphabets. It does not exclude larger rational alphabets or nongeneric moment equalities.

## Exact golden-ratio escape: K5,5 minus matching

Choose the same four real levels in each coordinate: (0,φ,φ+1,2φ+1), φ²=φ+1, with gaps (φ,1,φ). All four deleted-triple shapes now coincide up to reciprocal. Three registers suffice. Encode words by base4 ID 16i+4j+k for digit indices i,j,k. The ten stars:
```
0 27 45 54
1 24 47 54
0 30 39 57
1 30 36 59
4 18 47 57
6 16 45 59
4 27 33 62
6 24 33 63
9 16 39 62
9 18 36 63
```
Every coordinate is a permutation of the four gold levels in each star, and all three off-diagonal cross-dot products in Q(φ) are identical 6+10φ. Diagonal square sums are automatic. Each of the 20 IDs occurs exactly twice, pair intersections at most one. Numbering stars 0..9, the shores are (0,3,4,7,8) and (1,2,5,6,9), omitted matching (0,9),(3,6),(4,5),(7,2),(8,1). This is precisely the ten-vertex crown **K5,5 minus a matching**, the degree-four counterpart of the earlier 12-vertex degree-five ternary crown. It is NOT the Petersen graph.

Exact golden census: fixing first column as 0,1,2,3 and enumerating all 24² permutations of other columns gives 576 sets, 258 Gram classes in Q(φ). Partner peeling removes 484 then 12, leaving 8 classes of 10 sets each. The displayed canonical class is one of them. For equal-spaced rational four levels, the analogous proper-color enumeration yields 246 Gram classes and removes all 576 immediately. For the special unequal rational alias alphabet {-2,-1,1,2}, exhaustive unrestricted multiset-column enumeration separately finds 613584 distinct sorted four-word sets, 596996 first/second classes. Partner peel removes 613576 then 8, confirming no survivors. The rational theorem is independent of these finite replays.

## No rational specialization of the displayed golden chart

One cannot simply apply prime APs by choosing common weights in Q(φ). Indeed the 0-word is present, so a common affine offset must be rational if all physical labels are rational. The three coordinate columns have full affine rank in Q(φ), hence rational outputs force the three real weights to lie in Q(φ) by solving a nonsingular system. Write weights u_i+φ v_i and allow also an affine offset with irrational coefficient w. For a word with coordinate α_i+φ β_i, its irrational coefficient is
Σ_i [β_i u_i+(α_i+β_i)v_i]+w.
Seven actual word rows (IDs 0,27,45,54,1,24,30) give a 7×7 integer coefficient matrix in (u1,u2,u3,v1,v2,v3,w) of determinant 2 (direct expansion). Thus vanishing all irrational coefficients forces all weights zero; no distinct rational outputs. The golden crown is a literal real-geometric structure, not an arithmetic prime witness. Rational approximation would introduce small second-moment defects and requires separate estimates.

## Historical roots
- [March H=9 five-tournament tiling spectral split with 2±√5](https://github.com/eliottcassidy2000/math/commit/e91bd37efe4bfe1f5f8b13631be2dbf261aedaeb): golden irrationality once again separates realizable symmetric geometry from a rational local chart; here an exact four-gap shape theorem supplies the reason.
- [Five-rectangle pinwheel golden equal-area rigidity](https://github.com/eliottcassidy2000/math/commit/3e44b3e0a896f26a0e1ffc91894a7a3c408a3f39): the ratio φ is forced by simultaneous local shape agreements; the present four-letter chart is an independent occurrence through three-point removal shapes.
- [March Kaprekar tetrahedron four digits and Hurwitz 42](https://github.com/eliottcassidy2000/math/commit/45aa79d996c5eeeb8a6b0a246a8a1042256b0efb): four values on a line yield four deletion faces, now with equal similarity class exactly at the golden symmetric ratio. This retains physical named digit omissions rather than matching numbers alone.
[Cycle085 ternary degree-five crown](https://github.com/eliottcassidy2000/math/commit/133a4779b196ef4cd4326137d1f09cabcf75f9fc) and peer Gauss's Platonic/Pell higher-moment approximation inspire the next arithmetic question. No full Andrica proof or new rational prime carrier claimed.
