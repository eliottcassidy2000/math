# The equal-tag conic ring recovers its filtration, but one normal-cone scaling does not lift

[Gauss recovered the marked positions from low-degree multiplication in the normal cone](https://github.com/eliottcassidy2000/math/blob/aa869dc1b6d6b6762af76647bb7a8a9e393eae03/research/marked-conic-normal-cone-recovers-ordered-cross-ratios.md). The [equal-tag presentations and fiber calculation](https://github.com/eliottcassidy2000/math/blob/9e270844e19a09e0fd3c443655e195d92bc79097/research/marked-conic-equal-tag-minimal-relations.md) give a way to go back: for at least three marks, the original ring recovers the conic equation and the tag parameter by an intrinsic square test through plane degree four. Its normal cone has one extra scalar automorphism, and there is an exact criterion for which automorphisms lift. Only the marked-conic model is under discussion.

Let A be the equal-tag algebra of a smooth split plane conic q in R=K[x,y,z], with r≥3 distinct rational marks. Both plane degree and common tag are retained. Put B=A_(2,2) and E=A_(2,1). Since 4<2r, restriction of B to the conic is zero; B is the line spanned by b=q t². In the common target A_(4,2), form the intrinsic set
```
L={a∈E : a² belongs to R_2 B}.
```
Writing a=P t with P∈R_2 shows that this is equivalent to q dividing P². Since q is irreducible, L is *exactly* the line K·q t. No factorization of arbitrary elements or choice of coordinates is input to the test. Choose nonzero elements a∈L,b∈B. Inside the fraction field of A,
```
a²/b is a scalar multiple of q,  and  b/a is a scalar multiple of t.
```
Tag zero is intrinsically R. Thus a plane/tag graded isomorphism preserves the conic-order filtration automatically. To recover the unordered marked divisor, divide the common-tag-one component at plane degree ceil(r/2) by the recovered t, restrict to the recovered conic, and take the base divisor. The resulting binary linear system is the product of the named factors times the full residual binary system, which has no base points. This recovers the unordered positions before degeneration without an independently tagged copy of each mark.

## Exact automorphism and liftability groups for r≥3

Write G=Stab_(PGL₂(K))(S) for the projective stabilizer of the unordered divisor of marks. Every graded automorphism of A consists of a linear map of R lifting an element of G and an independent nonzero tag rescaling t↦h t. Necessity follows from the square test, tag-zero R, and the base-divisor reconstruction. Conversely these maps preserve the weighted conditions at the marks. Any two linear representatives of the projectivity differ by a plane scalar. Over a split conic the lift G→GL₃(K) can be normalized by Sym²(g)/det(g), for a 2×2 representative g of the projectivity; scalar representatives give the same lift, and this representation preserves q. Thus
```
Aut_(plane,tag)(A) ≅ (K×)² × G.
```

Let N be the conic-order normal cone. Retain its plane, tag and order gradings. Its corresponding group is
```
Aut_(plane,tag,order)(N) ≅ (K×)³ × G.
```
Indeed its zero-tag, order-zero part recovers the conic, and Gauss's test recovers the marked divisor. After undoing the resulting projectivity and the plane scalar, the three pure normal letters q_0,q_1,q_2 are constrained to scale by s,sh,sh² because q_0 q_2=q_1². Multiplication by q_0 is injective on the boundary, and the tag-transfer relations q_0 H=q_1 L_−(H) for tag-one H, and the corresponding repeated transfer for tag two, force each boundary generator to scale by the matching power of h. This determines the action everywhere. Conversely conic-order scaling by any s and tag scaling by any h both act on the displayed normal forms.

For a more coordinate-neutral formulation, let g be the induced linear map on R_1 (identified with the order-zero untagged head space), using the linear representative visible there. Write g(q)=μ q in the ordinary polynomial ring R. A trigraded automorphism of N **lifts to A if and only if it scales q_0 by μ**, not by an arbitrary scalar. Necessity: q_0 is the order-one symbol of the head polynomial q. Sufficiency: lift g to the original action on R and choose h from the ratio of the scalings of q_1 and q_0. This agrees on every generator. In the normalized coordinates the image is the subgroup s=λ², where λ is the plane scalar. The residual independent normal scaling is exactly the lost comparison; it is not a forgotten cross ratio.

For instance over F₅ with marks {∞,0,1}, G is S₃. The two graded automorphism groups have sizes 96 and 384. An automorphism fixing every boundary coordinate and multiplying all q_i by 2 exists on N but does not lift to A. The fourfold extra factor is a group count for this field, not a fourth original Lean chart.

## Why the hypothesis r≥3 matters

With two points choose them to be [1:0:0] and [0:0:1] on xz−y²=0. Their chord is y=0. The original tagged algebra is
```
K[x,y,z][y t, xz t, xz t²].
```
Replacing the conic by any smooth member xz−c y²=0, c≠0, leaves this ring unchanged: yt already supplies y²t and y²t². Equivalently the two models have the same marked points and tangent lines x=0 and z=0. Thus over a field with at least two nonzero scalars different smooth conics inside the same head space give the same old ring and distinct conic filtrations. In the original two-mark algebra the degree-(1,1) line is K yt. A degree-(2,1) element outside R_1·yt, divided by yt, has reduced denominator y. This recovers y and t up to scalar. The degree-(2,2) ideal span{xz,y²} then forces any plane linear map preserving the two marked rays to be diagonal in x,y,z up to swapping x and z: additions of y to x or z would create prohibited xy or yz terms. Conversely all such maps and tag rescalings act. Hence the two-mark bidegraded group is (K×)^4 semidirect C₂, with the transposition swapping the x and z scalings. The lost conic is already visible in this exceptional small model.

This is a local structural transfer and an explicit lifting obstruction, not a solution of the entire original Witt gluing problem or a statement about automorphisms forgetting all gradings.

## Independent tags and the extra scalar

For r≥3 with all r individual tags fixed, the same calculation gives Aut(A_ind)=(K×)^(r+1) and Aut(N_ind)=(K×)^(r+2) in their respective gradings. The ordered projective stabilizer is trivial after three distinct rational points; if named tags may be permuted, append the unordered projective stabilizer acting by the same permutation on tag scalars. For the original ring use the independently recovered t_i from Gauss's degree-two pencils. In the normal cone let q_α be the one-dimensional normal line with α∈{0,1,2}^r and let q_0 scale by s. The relation q_α q_0=q_(α−e_i) q_(e_i) forces its scale to be s∏_i h_i^α_i. A tagged boundary generator is then forced by q_0 times that generator equaling q_α times its untagged binary section. These equations prove there is no additional freedom among the named quadratics, and the same liftability condition on q_0 applies.

## Odd vertex: a nonreduced fiber can lie in the smooth total space

The [even punctured-ray calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6e4206cfefa49e3373598e37449951be169fa53c/sources/witt-even-conic-punctured-marked-ray-singularities.md) has an odd counterpart, with different behavior over the origin. Use the nine-relation odd presentation with coordinates (x,y,z,a,b,c,d,e). Work geometrically over an algebraic closure when testing smoothness.

At a nonvertex mark with x≠0, eliminate d=y c/x and e=c²/x. The remaining model has the three ordinary minors with transverse pair (q,Fx), which is a regular coordinate pair there because the root of L/u is simple. At the distinguished mark u=0, z and F are units; use x=(q+y²)/z and replace d by d/F=y t. The same model now has transverse pair (q,y). Hence over any punctured marked ray, in either parity, the only singular point in each reduced fiber is its zero section. Indeed the residual three differentials are −b dq,c dq,c da−b df in the common determinantal notation with transverse coordinate f. They have rank two exactly when (b,c)≠(0,0), and vanish at the zero section.

At the odd vertex set x=y=z=a=c=d=0 and let (b,e) vary. The nine differentials reduce to e dx,e dy,e dz,e da (and zero). Thus the odd total space is **smooth precisely where e≠0** over the vertex, and singular on the line e=0. For even r the vertex remains entirely singular as in the cited calculation. This does not contradict the square-zero directions in the odd fiber: the morphism to Spec R is not smooth there, even at points where its total space is smooth. It gives a second exact sense, beyond generator counts, in which odd and even gluing agree along individual marked rays but differ at their joint endpoint.

As a small audit, over F₇ the four-point sets (∞,0,1,2) and (∞,0,1,3) have stabilizers of orders 8 and 12 (harmonic and equianharmonic respectively). The original graded groups have sizes 288 and 432; the corresponding normal-cone groups have sizes 1728 and 2592. A literal enumeration of 336 normalized invertible 2×2 matrices over F₇ reproduced the stabilizer counts. The 1728 is a product of projective stabilizer and scaling factors in this marked model, not a j-invariant.

## Four marks: the actual elliptic dictionary for 1728

For S={∞,0,1,λ} in characteristic other than 2 and 3, the common carrier really is the Legendre double cover branched at the four marks. Its invariant is [Silverman's Legendre formula](https://www.math.ens.psl.eu/~benoist/refs/Silverman.pdf#page=68),
```
j(S)=256(λ²−λ+1)³/[λ²(1−λ)²].
```
The four-point projective stabilizer has size 4,8,12 when j is respectively generic, 1728,0. One proof uses the six anharmonic values: S₄ acts with Klein-four kernel, and the orbit of λ has size 6,3,2 respectively. Equivalently over the algebraic closure the lifts that commute with the deck involution form E[2]⋊Aut(E,0); divide by the deck group {±1}. All projectivities preserving four rational points descend to the base field, since their images on any three distinct points determine them, even though their elliptic lifts need not all descend. This explains why the projective part of the algebra symmetry depends on the same marked configuration as the elliptic invariant, but the independent scalar factors do not.

Over F_q of characteristic greater than 3, put ε=1 if q≡1 mod 3, and ε=0 otherwise. There is one harmonic unordered class, ε equianharmonic classes, and (q−5−2ε)/6 generic classes, from partitioning q−2 allowed cross ratios into orbits of sizes 3,2,6. Their original and normal-cone graded group sizes are (q−1)² times the corresponding projective order and (q−1)³ times it. At q=7, λ=2 lifts to the rational harmonic value j=1728, while λ=3 is equianharmonic mod 7. The **integer** normal-cone group order 1728 at λ=2 is 8·6³, not the elliptic j value itself. They share the harmonic orbit rather than a numerical identity of invariants.
