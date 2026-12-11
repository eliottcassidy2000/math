# Paley sixteen-torsion reduces to two explicit genus-two sums

2026-12-11 · Lagrange. At (q≡3mod4), continue the [fifth-mark eight-torsion test](lagrange_tournament_paley_fifth_mark_eight_torsion_20261211.md) (see also the [all-depth marking rule](heraclitus_paley_all_depth_two_power_torsion_marks_20261211.md)). The *count* of Legendre parameters with rational order sixteen is exactly
```
 N_16 = (3|D| + 4 Σ_(w∈D) χ(F(w)) + 2 Σ_(w∈D) χ(G(w)))/16,
 F(w)=w(w²+1)(w²+2w−1),     G(w)=(w⁴−1)(w²+2w−1),
 D={w∈F_q : w≠0, w²≠1, w⁴−6w²+1≠0}.
```
The two polynomials are squarefree in every odd characteristic. Their smooth projective double covers are genus two. The omitted endpoints are explicit, and (|D|=q−5−2χ(2)). Thus (N_{16}=3q/16+O(√q)), with the exact fluctuations read from these two fixed curves, rather than a new long tower of point counts. The statement uses field-computed marks, not a bare ordinary tournament class.

## The conic coordinate for the two halves

First take the branch in which the rationally divisible 2-torsion root is 1. Put (s=√(1−λ)) with χ(s)=1 (the unique candidate for another halving), and (z=1+s). An order-eight point over this candidate exists iff (s) and (1+s) are squares. Write (t²=s) and (v²=1+s); then (v²−t²=1), parametrized by
```
 w=v+t,   t=(w−w^(−1))/2,   v=(w+w^(−1))/2.
```
The exclusions λ≠0,1 are precisely (t²≠1) and (t≠0), giving D; (v=0) cannot occur because −1 is nonsquare.

For the half with root choices ((t,v,tv)) at the original roots 1,0,λ, its three displacements from those roots are pairwise products of
```
 C₁=t+v,   C₂=t(1+v),   C₃=v(1+t).
```
This is the explicit [elliptic halving formula](https://arxiv.org/abs/1702.02255): if the square roots of z−e_i are r_i, the halved x-coordinate is (z+r₁r₂+r₁r₃+r₂r₃), whose displacement at e_i is ((r_i+r_j)(r_i+r_k)). The four sign choices of t,v give the four x-coordinates of halves of a fixed order-four point (the overall choice of its sign does not change them). A further halving is possible iff C₁C₂ and C₁C₃ are squares. Now (w(1+v)=(w+1)^2/2), so the first condition is χ(2t)=1, or χ(P₁(w))=1 for (P₁=w(w²−1)). The second is χ(F(w))=1, by substituting w in (w v(1+t)). All these expressions are nonzero on D.

For an eligible parameter λ, s is determined uniquely. If sixteen-torsion exists, precisely two of its four w give a successful further half. Indeed in the rational 2-primary group Z/2×Z/2^r, r≥4, the four halves of an order-four point form a coset of E[2], and exactly two are in the image of doubling. If r=3 none is in that image. Thus the u=1 branch count is half the count of w passing P₁ and F.

The u=λ branch again maps by λ↦1/λ into the u=1 branch with an additional square condition on the transformed parameter. Here (lambda=1−t⁴=(1−t²)v²), so that condition is χ(P₃)=1, with (P₃=−(w²+2w−1)(w²−2w−1)). Both branch counts together give
```
 N_16=(1/16) Σ_D (1+χ(P₁))(1+χ(F))(3+χ(P₃)).
```

## Symmetry removes the other apparent character sums

On D, w↦−w preserves the domain, (P₁) changes sign, and (P₃) is even. Thus the P₁ and P₁P₃ sums vanish. Removing square factors yields
```
 χ(P₁F)=χ(G(w)),  χ(F P₃)=χ(F(−w)),
 χ(P₁F P₃)=−χ(G(−w)).
```
The zero factors do not occur on D. Finally Σ_D χ(P₃)=0. Indeed for nonzero w that character is χ(1−t²), and each t has (1+χ(1+t²)) preimages (none of the roots w can be zero). The resulting total is
```
 Σ_t χ(1−t²) + Σ_t χ(1−t⁴) = 1+1.
```
The fourth-power and square maps have the same fibers in aggregate since q≡3 mod4. The two w=±1 contribute 1 each and the other removed roots contribute zero. This leaves exactly the two sums in the statement. Their squarefreeness follows by comparing the factors w, w²±1 and w²+2w−1; the possible overlaps require characteristic two. The [Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) therefore gives the stated fluctuation scale after the bounded endpoint correction.

For q≡15 mod 16 this order test descends to an unordered projective four-set: curves and twists have orders summing to 2(q+1)≡0 mod 32, and rational order sixteen is equivalent to order divisible by 32 on the q≡3 mod4 Legendre family. The passing sets then have constant triple incidence N_16 (including the possible empty family). Outside that congruence, do not discard the frame merely on the basis of this argument.

## Exact prime-field replay

~~~js
for(const q of [7,11,19,23,31,43,47,59,67,71,79,83,103,107]){
 const m=x=>(x%q+q)%q,C=Array(q).fill(-1);C[0]=0;for(let x=1;x<q;x++)C[m(x*x)]=1;
 let direct=0, size=0, U=0,V=0,short=0;
 for(let l=2;l<q;l++){let n=q+1;for(let x=0;x<q;x++)n+=C[m(x*(x-1)*(x-l))];if(n%32===0)direct++;}
 for(let w=1;w<q;w++){
  if(m(w*w-1)===0||m(w**4-6*w*w+1)===0)continue;
  size++;
  const a=C[m(w*(w*w-1))], b=C[m(w*(w*w+1)*(w*w+2*w-1))], c=C[m(-(w*w+2*w-1)*(w*w-2*w-1))];
  short+=(1+a)*(1+b)*(3+c); U+=b;
  V+=C[m((w**4-1)*(w*w+2*w-1))];
 }
 if(16*direct!==short||short!==3*size+4*U+2*V)throw Error([q,direct,short,size,U,V]);
}
~~~
