# Sharp forbidden-cell crown capacity in every width: compression and the two-unit shadow

This proves the entire all-zero counterpart of the [allowed-cell frontier](https://github.com/eliottcassidy2000/math/blob/a3aa84943bc02155cc63dd871c3de578b8219909/research/gilbreath-crown-asymmetric-cap-frontier-all-width-proof.md), extending [Euler's eight-site census](https://github.com/eliottcassidy2000/math/blob/a45eae22664ec9f2688c36e0a3d27ff7ce4d4e60/research/euler-gilbreath-eight-site-zero-rectangle-frontier.md). Arbitrarily varying the forbidden color across cells cannot beat a single forbidden color.

For a three-color K-site crown with K≥3, the maximum product of independently editable integral all-zero row and column read banks is:
```
K=2h:    binomial(h+1,2) × binomial(h,2)
K=2h+1:  binomial(h+1,2)^2.
```
In particular K=8 gives 60, compared with 144 for the all-one rectangle. The proof is all-width, not a census.

## 1. Ordinary zero rectangles: two simultaneous compressions

Let A,B be families of compositions of n into three colors, such that for every a∈A,b∈B there is a color i with a_i+b_i>n (necessarily unique). We first bound their cardinality product, ignoring the hidden rank. Fix one coordinate z at i on A and j on B. If both slices are nonempty and i+j≤n, their x-coordinate sets X⊂[0,n−i], Y⊂[0,n−j] satisfy
```
|X|+|Y| ≤ n−i−j+1.    (*)
```
Indeed a pair is compatible precisely when its x sum falls between L=n−i−j and n. The union of integer intervals
```
I_b=[max(0,L−b), min(n−i,n−b)] for b∈Y
```
must avoid nonempty X. Consider any connected component of that union, formed by k of the intervals. With b_min,b_max at its ends, its size is
min(n−i,n−b_min)−max(0,L−b_max)+1.
If both ends are clamped, it is the entire x domain, impossible. If neither is clamped, its size is i+j+b_max−b_min+1≥j+k. If only the upper end is clamped, its size is j+b_max+1≥j+k. If only the lower end is clamped, its size is n−b_min+1≥j+k because the k distinct b's lie in [0,n−j]. Summing components gives union size≥|Y|+j. Subtract from n−i+1 to prove (*).

Now simultaneously compress both x-slices to their lowest |X| and |Y| values, with z held fixed (the transferred mass goes into y). When i+j>n the z violation remains; otherwise (*) gives x+x'≤n−i−j−1 and hence y+y'>n. Thus the simultaneous compression preserves every all-zero cross pair. It works with any permutation of the three colors.

Apply this operation repeatedly with fixed y and push x toward zero, then fixed x and push y toward zero, always shifting mass into z, on both shores. Sizes stay constant, the sum of all z coordinates strictly increases whenever a change occurs, so it terminates. Both resulting families are downsets in (x,y). If some cross pair violates x, decrease x in one of the downsets until the sum equals n; y is unchanged and has sum<n (since the original x sum exceeded n). The resulting z sum is at most n because the total of all three sums is 2n. That pair is compatible, contradiction. The same argument excludes y violations. Consequently every cross pair violates **the same color z** after compression.

Then for C=min a_z,D=min b_z we have C+D≥n+1, and
|A|≤binomial(n−C+2,2), |B|≤binomial(n−D+2,2).
The product is maximized by equality C+D=n+1 and balanced positive integers n−C+1,n−D+1, via log-concavity of t(t+1)/2. This proves the ordinary zero rectangle theorem.

## 2. Hidden rank reduces width by exactly two

At K sites the zero-marginal polynomial lattice is the Vandermonde Δ=(x−y)(y−z)(z−x) times homogeneous degree K−3 polynomials. Define the two-unit *squarefree shadow* of a family A as
```
Sh(A)={a−e_i−e_j: a∈A, i≠j, a_i,a_j>0}.
```
All points have width K−2. If A×B was all zero, every cross pair in Sh(A)×Sh(B) remains all zero at width K−2: a violated color lost at most one from each shore, so its count sum is still >K−2.

We claim hidden read rank(A)≤|Sh(A)| after enlarging A to any closed zero shore, i.e. the common zero-neighborhood of the opposing family. This is a geometric rather than a field-dependent statement.

In the usual triangular-grid unit-transfer adjacency, every connected component of such a closed shore is a translated simplex α+{u≥0:sum u=K−sum α}. To see this, fix an opposing b. Along a unit transfer within A, the unique forbidden color cannot change: dropping one violating coordinate to K and raising another above K would make their two previous sums exceed 2K. Therefore the forbidden color for each b is constant on a component. Fix the whole signature across all b; the constraints are precisely a_i≥max_{b assigned i}(K−b_i+1), with zero lower bound for an unused color. The resulting translated simplex is connected and contained in A, hence is exactly the component.

Distinct components have disjoint squarefree shadows: if a−e_i−e_j=a'−e_k−e_l, the two two-element subsets of three colors share an element, and a,a' are equal or differ by one unit transfer. For one translated simplex:
- If at least two coordinates of α are positive, subtract these two fixed units injectively from every inventory. Thus its ordinary size, an upper bound on hidden rank, is at most its shadow size.
- If exactly one coordinate has positive lower bound C, the component is a high-color triangle. Every coefficient read in it only involves ΔP terms with P's corresponding coordinate at least C−2 (since Δ has maximum exponent2); there are at most binomial(K−C+1,2) such monomials, including the trivial cases C=1 or C=K. The shadow contains the full width-(K−2) high-color triangle with lower bound C−1, which has exactly that cardinality.
- If α=0 the component is the full simplex; its rank is binomial(K−1,2) and its shadow is the full width-(K−2) simplex, which is larger.

Summing ranks and using disjointness proves the claim. Enlarge both shores to their common-neighborhood closure, which cannot decrease hidden ranks and preserves all zeros. The ordinary upper bound at width K−2 now bounds the product of hidden ranks at width K. At K=2h the balanced side indices are h−1,h; at K=2h+1 they are h,h. This gives exactly the theorem's upper bounds.

## 3. Attainment with one forbidden color, integrally

Choose high-color thresholds C,D with C+D=K+1 and as balanced as above. In a high-color triangle with C≥2, use the degree-(K−3) monomials P with that color exponent≥C−2, in decreasing exponent and then appropriate lexicographic order. The two highest-color-exponent terms of Δ have different x exponent; choose the leading one (say x z²). Their marked coefficients are unitriangular, as in [Hadamard's quadratic rectangle](https://github.com/eliottcassidy2000/math/blob/c116f5b0b4fb2334ca0bdfae0c49e6ff6447c0fe/research/hadamard-gilbreath-crown-mixed-edit-boolean-universality.md). This yields exactly binomial(K−C+1,2) independent row addresses, and likewise for D. All pairs violate the chosen color. Hence arbitrary Boolean additions split off integrally as B, with no loss at any prime. K=3 has C=D=2 and one mark per shore, also covered.

The two-unit shadow is the literal degree-two bridge: two distinct coordinate marks are removed while preserving every forbidden edge. It joins the Young/Ferrers corner compression, triangular/hexagon Vandermonde geometry and the two-shore tournament matrix dictionary. This is finite support geometry, not actual prime-gap realization.
