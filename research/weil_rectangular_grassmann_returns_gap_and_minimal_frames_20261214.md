# Rectangular marked returns: the Grassmann gap and the fewest marks

Let U⊆K⊆V=F_q^d have dim U=a≥1 and codim K=b≥1. For each nonzero u∈U and nonzero f∈(V/K)*, the map 1+u f is a transvection, and all these maps commute because each f kills U. Consider the joint fixed subspaces of the full rectangle of these returns. This extends the [common-image and common-covector Grassmann frames](https://github.com/eliottcassidy2000/math/blob/f3cb713ef2a4c4f5c7f6307aa08188b092e38cb1/research/fermat_grassmann_dual_two_return_separation_flagged_artin_20261214.md) from a one-dimensional side to arbitrary sides.

**Gap.** For every 1≤k<d/2, the rectangle fixes more (d−k)-planes than k-planes if b>a, fewer if b<a, and the same number iff a=b. For fixed a and b≥a the positive gap increases strictly at each feasible increment until b=d−k, then saturates. The full rectangle and its compressed forms are finite marked observers, not an absolute shtuka construction.

**Compression.** At least a+b−1 rank-one returns of this type are needed to have exactly the rectangle’s invariant subspaces in every dimension. This is sufficient whenever q+1≥a+b−1. The field-size hypothesis can matter: for (q,a,b)=(2,2,3) the exact minimum is five, not four.

## Count the rectangular observer

A jointly stable W either contains U or is contained in K: if v∈W lies outside K, pick f(v)≠0 and use each possible image u. Write G(n,j) for the Gaussian binomial, zero for j out of range. Inclusion-exclusion gives
```
F_{a,b}(k)=G(d−a,k−a)+G(d−b,k)−G(d−a−b,k−a).
```
Annihilator duality exchanges a,b; in particular the gap vanishes at a=b. The unmarked single-element reads still agree by the cycle-type argument in the source.

For fixed U, shrink K by one dimension to K'⊇U. Write n=dim K'=d−b−1 and r=k−1. The lost k-planes lie in K but not K', and do not contain U. For each r-plane S=W∩K' not containing U there are exactly q^(n−r) such W: choose one lift of a fixed nonzero vector in K/K' modulo S. Thus the loss is q^(n−r) times
```
A(n,a,r)=G(n,r)−G(n−a,r−a).
```
For (d−k)-planes the analogous index is s=d−k−1>r, with r+s=d−2≥n. If s≤n, then G(n,r)≥G(n,s) by symmetry and unimodality. Also G(n−a,j−a)/G(n,j), the fraction of j-planes containing a fixed a-plane, is nondecreasing in j: for j≥a it is ∏_{i=0}^{a−1}(q^(j−i)−1)/(q^(n−i)−1), and it is zero before a. So A(n,a,r)≥A(n,a,s). If s>n the latter loss is zero instead. As long as r<n, A(n,a,r)>0; the strictly larger factor q^(n−r) then makes the k-plane loss strictly greater. If r≥n both losses vanish. The increments strictly increase the gap until the stated saturation, starting at b=a; for b<a apply duality. Since a≤b is feasible only with 2a≤d, the first increment when b>a is strictly positive for every k<d/2.

## Compress by retaining the shared image of the active covectors

For a list of pairs (u_i,f_i), it realizes the full rectangle iff, for every nonzero x∈V/K, the image vectors with f_i(x)≠0 span U. Sufficiency follows by testing any lift v∈W of such an x. For necessity, if they span only a proper U'⊊U then span(v,U') is stable for every listed return: they all kill U', and their images on v lie in U'. It neither contains U nor lies in K. This is a direct [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) comparison: keeping the set of active covectors and its image span gives information that individual return spectra discard.

With at most a+b−2 pairs one may choose a nonzero x that kills b−1 covectors, or all covectors if fewer are supplied. At most a−1 images remain active. This gives the lower bound. For the upper bound choose a+b−1 distinct points of P¹(F_q). In bases of U and V/K, let u_i be the vector of degree-(a−1) homogeneous monomials evaluated at point i, and let f_i be the corresponding degree-(b−1) evaluation covector. Use one representative of each projective point. Any nonzero x gives a nonzero homogeneous binary form of degree b−1, vanishing at no more than b−1 of the points (including infinity). At least a image vectors remain; any a are independent, since a degree-(a−1) form vanishing at those a points would be zero. This proves sufficiency and optimality in the stated field range.

## Exact first small-field obstruction

For q=2,a=2,b=3, four returns would require every three covectors independent (otherwise a nonzero x has ≤1 active return). For any two covectors chosen to be inactive there is a nonzero x annihilating them, and independence of every three forces the other two active. Thus every pair of image lines would need to be independent, impossible since F₂² has only three lines.

Five suffice. Use f = e₁*, e₂*, e₃*, e₁*+e₂*, e₁*+e₃*; assign the same image line to {e₂*,e₃*}, another to {e₁*+e₂*,e₁*+e₃*}, and the third to e₁*. Among the seven nonzero x, the only active supports of size two are {e₂*,e₁*+e₂*} and {e₃*,e₁*+e₃*}, each mixed. All larger supports are mixed because no color class has more than two entries. As an example of the count, the 2×3 rectangle in dimension six over F₂ fixes 7 two-planes and 35 four-planes; over F₃ it fixes 13 and 130, with just four marked returns sufficient there.

## The whole two-dimensional-side family

When a=2 the exact minimum for every q,b is **b+ceil(b/q)**; by annihilator duality the same formula with a and b exchanged handles b=2. Group the image vectors by the q+1 possible image lines. For any one line L, the covectors paired with images outside L must span (V/K)*: otherwise some nonzero x activates only images on L. Conversely, that spanning condition for every L suffices, because a proper active span in dimension two is contained in some line. If there are m returns with class sizes m_L, then m−m_L≥b for every L. Summing gives q m≥(q+1)b.

Split (V/K)* as a direct sum of ceil(b/q) blocks of dimension locally m≤q. In an m-dimensional block take a basis and its vector sum. Assign their m+1 paired image vectors to distinct lines of U. Deleting the images on any one line deletes at most one covector per block; any m of the m+1 span that block, including the case m=1. Thus every line-complement spans the entire dual space, and the lower bound is attained with exactly b+ceil(b/q) returns. This gives the small-field example above without a search. More generally the same line-complement argument reads image hyperplanes when a>2: the covectors outside each image hyperplane must span, so counting incidences gives the additional lower bound ceil(b(q^a−1)/((q−1)q^(a−1))), independent of the a+b−1 bound.

## Two sharp Fano-size frames

Over F₂ the exact minimum for (a,b)=(3,3) is six, and for (3,4) it is seven. The image-hyperplane lower bound just proved gives ceil(3·7/4)=6 and ceil(4·7/4)=7 respectively.

For (3,3), identify each side with F₂³ using dual coordinates and pair each nonzero vector with the corresponding covector, except for any one removed pair. Two nonzero linear forms are simultaneously one at four vectors when equal and two when distinct. Removing one pair cannot destroy all simultaneous active marks. The active-image condition is therefore still satisfied.

For (3,4), label the seven coordinates by F₈*. Use each nonzero label u as its image vector in F₂³. Let C be the length-seven binary code given by the kernel of the three-row matrix whose column at u is u³ in F₈, written in F₂ coordinates. Cubing permutes the seven labels, so the matrix has rank three and C has dimension four; choose the covectors f_u to be coordinate evaluation on C. For any image hyperplane its nonzero labels form one Fano line {x,y,x+y}. The corresponding three columns x³,y³,(x+y)³ are independent: they are nonzero and distinct, and their sum is xy(x+y)≠0. Thus no nonzero word of C is supported in the image hyperplane. Equivalently the covectors outside that hyperplane span the full four-dimensional dual. This gives the required seven marks. The nonlinear permutation works here because it moves every Fano line off the complete list of zero-sum triples; a linear relabeling would fail at every line. No number-field or absolute-shtuka realization is inferred from this finite Fano-code test.
