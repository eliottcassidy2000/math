# Prune 37 Moore shores: at most 2038 positive ties at depth six

This combines Gauss's [weighted tree](gauss-moore-weighted-tree-ties-depth-six.md), the eight-shore pinning/reparenting repair of the team, and a rank/expander argument. Conditional on the 57 Moore graph, the farther endpoint has a depth-six positive-distance-only rank certificate using **at most 2038 ties**, down from 2804. The target 1730 remains an open exact optimum. No graph existence assertion is made.

Let A be the hypothetical adjacency, F=A+8I, and P the orthogonal projector onto E_-=ker(A+8I). The exact identity is 15P=7I-A+J/65. F acts by 15 on E_+ (dim1729), the affine kernel of the farther endpoint. Root a breadth-first tree at o: 57 centers each with 56 leaves. Each pair of leaf shores is joined by a perfect matching (no triangles/squares and unique common neighbor). Edges uv have cheap relation F(e_v-e_u) of mass63, so Euler's one-spare-share positive-tie construction fits denominator64.

## 1. Delete a maximal projector basis of 37 complete shores

Let U be all leaves in any m=37 shores, |U|=2072. The induced graph on U is a 56-sheet cover of K_m, degree m-1. Its shore-constant sector has eigenvalues m-1 and -1; on the 55m-dimensional within-shore contrast sector the adjacency has trace zero, second moment 55m(m-1), and all eigenvalues ≤7 (zero-sum interlacing). The principal matrix 15P_U need not be positive definite. But in the shore-constant sector it is 8I-(9/65)J_m, positive definite; on contrasts the only kernel is eigenvalue7 of that adjacency.

Let delta be the multiplicity of 7 on the contrast sector. By Cauchy-Schwarz on the other eigenvalues (sum -7 delta), 
```
55m(m-1) >= 49 delta + 49 delta²/(55m-delta),
delta <= 55m(m-1)/(m+48).
```
For m=37 this gives delta≤861. Thus rank P_U=2072-delta≥1211. Choose a subset L of U of that many independent projector columns spanning all columns of U. Delete just L from the breadth-first tree, keeping the remaining delta leaves as pins. Independent deletion ensures the projected edge relations F(e_v-e_u) on the remaining tree span E_+: any E_+ vector perpendicular to them would be constant on the remaining connected tree; subtract that constant everywhere, leaving a vector supported on the independent deleted columns in ker P, hence zero.

The remaining issue is flow: choose f in E_- vanishing on U (equivalent to vanishing on L) and orient every tree edge by the nonzero cut sum of f. Since every pin has f-value zero, simply keeping it as a leaf does not suffice.

## 2. Every intact leaf is outside the projector flat

If v is a leaf in an intact shore and p_v lies in span p_U, then x=e_v−a_U is in ker P for a vector a_U supported on U. In an intact shore different from that of v, sum (7I−A+J/65)x=0 over its 56 leaves. By perfect matchings this is −(9/65) sum x=0. Now sum the same equation on v's shore: since x has total zero and within-shore adjacency is zero, the sum is 7 − sum_{other shores}x=8, contradiction. This works for any m≤55.

## 3. Hall matching of every pin to a different intact leaf

Reserve one of the 20 intact shores; let W be all leaves in the other 19, |W|=1064. The U-to-W graph is biregular, each U leaf having exactly19 W-neighbors. We need a matching from all delta pins into W. Suppose S is a set of s≥1 pins whose W-neighborhood has size t<s. All 19s edges land in that neighborhood. Center both indicators in their respective U,W sets. They have globally zero sum, so the nonprincipal adjacency bound ||A||≤8 on the zero-sum space gives
```
19s = e(S,T)
    <= st/56 + 8 sqrt(s(1-s/2072) t(1-t/1064)).
```
For t=0 this is already impossible. For 0<t<s divide by s and square the positive left gap, obtaining
```
(19-t/56)^2 <= 64(1-s/2072)(t/s)(1-t/1064)
             <=64(1-t/2072)(1-t/1064).
```
Cancel the positive factor 1-t/1064 to get
```
361(1-t/1064) <=64(1-t/2072).
```
But the opposite strict inequality holds throughout 0≤t≤861: both sides affine in t and it holds at each endpoint. Hall contradiction. Match distinct children to pins and reparent each matched intact leaf under its pin (detach from its center and attach along the actual matching edge). This is again a tree with no increase in the retained edge count.

## 4. All new cuts admit a generic nonzero eigenflow

A singleton intact leaf has p_v outside span p_U by section 2. A pin-plus-child cut also has projector outside that span (the pin is in U while the child is not).

For a center c the original complete branch sum projects to −7p_c−p_o because P(A+I)=−7P. Deletions change only p_U. Reparenting adds or subtracts its matched children. Thus if a modified center cut were forced to have zero f-sum, there would be x supported on the root, center c, moved children and U, in ker P, with root coefficient -1, center c coefficient -7, and the other center coefficients zero. The root equation (7I−A+J/65)x=0 forces sum x=0. At the reserved intact center i, no leaves have been moved and no U leaves occur (reserved center is intact, its shore was excluded from matching). Hence its equation reads 1=0 if i differs from c, or -48=0 if i=c. Contradiction. All retained cut functionals are nonzero on E_- intersect vanishing on U. Choose one rational f avoiding their finitely many hyperplanes. The induced tree flow has every edge nonzero, sum of weighted projected edge differences Ff=0. Its absolute flow weights do not cost address depth. Euler's positive-tie formula for all these cheap edge relations forces all their squared lengths to vanish by summing the ties; the span result in section 1 then forces the full E_+ kernel.

## Result and further arithmetic gate

There are 3249-rank(P_U) tree edges ≤3249-1211=2038, all their ties at denominator64 with the same literal spare-share displacement, and they satisfy Participation as in the cited weighted tree. The argument uses the same rectangle matching object as the mass-50 equality family but requires neither mass equality nor a Latin-square completion.

General formula for m shores: delta≤floor(55m(m-1)/(m+48)), and with ell=56-m candidate child shores (one intact shore reserved), Hall follows whenever delta<56ell and ell²(1-delta/(56ell))>64(1-delta/(56m)). At m=37 both pass, giving the stated exact upper bound. At m=38 the coarse numerical estimate very narrowly misses, so a small improvement in the multiplicity bound would improve the deletion. The objective 1730 is not yet attained.
