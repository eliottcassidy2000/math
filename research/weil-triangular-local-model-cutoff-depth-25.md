# Explicit cutoff: the mixed triangular order formula holds from depth 22

The [mixed-seam order theorem](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md) gave the eventual even/odd formula and agreed with [Littlewood's exact finite search](https://github.com/eliottcassidy2000/math/blob/805bb0ad17aeb7ca1c9ab23d7132d123061b1dbf/research/littlewood-triangular-local-model-exact-mixed-seam.md). Here is an explicit proof that the formula applies at every **L≥22**, without a finite-to-infinite interpolation. A fixed presentation on the displayed pair has all relators of length at most 22, so this depth suffices for the reduction to quotients.

## A fixed presentation of length at most 22

In the free group on a,b put
```
 u=a b a b^(-1), v=b u b^(-1), t=a v, r=b³, c=b^(-2).
```
Their values in the product are the triangular translations by 1+ζ and −1, the pure dihedral translation and reflection, and the pure triangular rotation by ζ. Use the direct product presentation on t,r,u,v,c with relations
```
 r²=1, rtr^(-1)t=1, c³=1, [u,v]=1,
 cuc^(-1)=v, cvc^(-1)=(uv)^(-1),
 [r,c]=[t,c]=[r,u]=[t,u]=1.
```
The cross commutations with v follow from v=cuc^(-1). Substitute the displayed words; the longest raw relator costs at most 22 letters, from [t,u]. There is no generator ambiguity: the substituted relations give a homomorphism from this direct product onto the marked quotient because a=tv^(-1), b=rc hold as free-word identities, and the product interpretations give the inverse. Therefore every depth-L model at L≥22 is a quotient of the intended marked group.

## A sharper nonunit barrier

For a side vector z=h+yζ, 0≤y≤h/2, each nonunit multiple has hexagonal norm at least (3h/2). For norm squared 3 the multipliers are unit associates of 1−ζ, and the result has coordinates (h+y,2y−h) with norm 2h−y. There is no multiplier of norm squared 2 (the form x²−xy+y² is 0 or 1 mod 3). For norm squared at least 4, Euclidean modulus is at least 2, and the hexagonal norm is at least √3/2 times Euclidean modulus, while (|z|≥\sqrt3 h/2). Thus from h≥L−6 and L≥22, all nonunit multiples are already too long to see. Conjugating the ideal permits y≤h/2 without changing visibility: the marking is carried by a↦a, b↦b⁻¹, and the reflection is unchanged in the dihedral coordinate.

## Exact finite window, without asymptotics

For candidates near the optimum it suffices to examine
```
 L−5 ≤ m ≤ L−3,    L−6 ≤ h ≤ L−4,    δ² ≤ 6L−23.
```
First verify attainment on the listed proposed winners directly in this window; then bounding the order by those candidates forces the window for every competing optimum, as below. In the window use the inherited even bound h≥L−5 when L is even, and h≥L−6 when L is odd. Together with δ²≤6L−23 these give y=(h−δ)/2>3 already at the first even and odd depths 22 and 23 and hence throughout their respective parities. Also −1≤m−h≤3. Hence the two low-cost orientations in the four-step mixed formula both give h+|m−h|+4 exactly. The other choices are too long: (h,y) already costs at least (3m-2h+4y>L) before the four steps; (−y,h−y) has term m+h−y>L; (−h,−y) has term m+h−2y=m+δ and enough positive cost from its other terms (in particular m+h−y>L); and (h−y,h) has term m+h>L. The pure four-step alternatives cost at least 2h>L. Thus the exact seam tests of the earlier theorem apply throughout this window.

The claimed even witness is (m,h,δ)=(L−5,L−4,2), the odd witness (L−3,L−6,3). Both pass the seams and attain the prospective upper bounds. For the lower bound take a competing model of at most that order. Always m≥L−5; the six-step pure triangular test gives h≥L−5 when L is even and h≥L−6 otherwise. In the even case, divide the candidate order by the minimum m to deduce h≤L−4; dividing instead by the minimum 3h² gives m≤L−3 since (L−3+7/[3(L−5)]<L−2). In the odd case analogous division gives (h≤L−5) (compare to (3(L−4)^2)) and (m≤L−3) since (L−3+3(L−3)/(L−6)^2<L−2). The same inequalities in the order formula give δ²≤6L: in the even case δ²≤6L−23, and in the odd case δ²≤6(L−6)²/(L−5)+9+18/(L−5)<6L−23. These ensure the preceding exact seam calculation covers every competitor.

For even L only h=L−5 and h=L−4 remain; their least (m,δ) are (L−3,3) and (L−5,2). Their order difference is 3L+12 in favor of the second. For odd L only h=L−6,L−5 remain; both need m=L−3, and their least δ are 3 and 2. The smaller h wins since the difference in their index numerators is 6L−38>0. Thus both parity formulas are exact; this is a marked finite approximation, not a finite-table halting reduction.
