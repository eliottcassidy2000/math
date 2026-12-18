# Reusing discarded octahedral branches shrinks the missing set to O(X^(1/3))

This extends the [maximal joined-block ladder](https://github.com/eliottcassidy2000/math/blob/95bf660990169bdefa9a4fcc26ef65fdef168210/research/pollock-octahedral-spare-slot-ladder-exact-gaps.md) and the [one-slot amplifier](https://github.com/eliottcassidy2000/math/blob/c86a4a5dbf0383e562dddf40a9847f2dace577a7/research/riemann-pollock-octahedral-one-slot-amplification-dyadic.md). The original selected intervals have large interstage holes. The first discarded block inside each hole can be reused recursively without any increase in the original stage's number of summands. The retained holes are bounded by O(X^(1/3)) up to X, rather than O(X^(2/3)). This does not give a prescribed tail or a fixed summand count.

Write O(n)=(2n³+n)/3 and q(n)=O(n+1)−O(n). Stage j certifies a consecutive interval I_j=[C_j,C_j+L_j−1], cap H_j, using j extra slots beyond the chosen start. As in the original ladder, C_(j+1)=C_j+O(H_j+1), and H_j for j≥1 is the greatest h with q(h−1)≤L_(j−1). Assume strictly increasing caps, a positive initial gap G_0, and the growth regime of the original ladder (caps eventually at least double and L_j comparable to H_j³). Define G_j=C_(j+1)−C_j−L_j and δ_j=q(H_j)−L_(j−1) for j≥1. Then
```
 G_j = G_(j−1)+q(H_j),
 1 ≤ δ_j ≤ q(H_j)−q(H_j−1)=4H_j.
```

## Exact repair with the same stage-j slots

In the hole after I_j place the first discarded block
```
 J_j = I_(j−1)+O(H_j+1).
```
It has length L_(j−1), begins after precisely δ_j missing integers following the end of I_j, and ends just before a translated copy of **the entire previous hole**. The translation is O(H_j+1): it carries the original hole between I_(j−1) and I_j to the terminal part of the current hole between J_j and I_(j+1). These identities follow from the stage recursion L_j=L_(j−1)+O(H_j)−O(H_(j−1)+1). In particular the unaltered large hole decomposes into three consecutive pieces of lengths δ_j, L_(j−1), G_(j−1), with exact endpoint accounting.

Now translate the *previous repair*, not only the previous hole, into that terminal piece. Inductively every point of the repair in the old hole uses the old stage's slot count and has index cap at most H_(j−1)+1≤H_j. Thus appending H_j+1 is legal and keeps the same number of slots as I_j. All blocks of the repair are disjoint by the three-piece decomposition. If E_j counts the remaining missing integers in the j-th hole under this policy, it follows exactly that
```
 E_j = G_0 + ∑_(i=1)^j δ_i.
```
Equivalently the residual gap lengths inside the j-th hole, in left-to-right order, are δ_j,δ_(j−1),…,δ_1,G_0. The repair cap is H_j+1, and its total index is O(H_j): each translated block adds a distinct decreasing-scale index from the old caps and the seed bound is unchanged. This proves E_j=O(H_j) and then a cumulative O(X^(1/3)) exceptions, since the hole after I_j starts at order H_j³ and the prior cap sums are geometric. Inside a main stage use only the preceding holes. No claim is made that values left out by this policy lack other representations.

The cap mark is essential: the [residue-selector atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/497ab6a9dc6d2239f18893b5b663bb0d25c8e60c/abstract-concepts/pollock-octahedral-selector-width-gilbreath-ordered-mask.md) compares coverage after forgetting position, whereas here translated reports retain both the location of the terminal gap and the largest earlier index. Like the [marked overlap test in Gilbreath](https://github.com/eliottcassidy2000/math/blob/018c4abaef96345ed9c30eab181210a4166595ee/research/weil-gilbreath-common-word-exact-conflict-cutoff.md), independent witnesses are insufficient until their shared interface fits. This is a finite-to-infinite sumset recursion, not an estimate on actual prime gaps.

## Replay

For the abstract step-four seed C=41, L=444, H=8 from the original illustration, the first holes shrink from 45, 526, 2771, 26316, 864829 to 45, 82, 117, 219, 1659. The first 45 are unchanged by this policy. The same formula holds for actual certified seeds with the stated cap and growth hypotheses.
```js
const O=n=>(2n*n**3n+n)/3n, q=n=>2n*n*n+2n*n+1n;
let C=41n,L=444n,H=8n,E=45n;
const expected=[45n,82n,117n,219n,1659n];
for (let j=0;j<expected.length;j++){
  let a=H,b=2n*H+2n;
  while(q(b)<=L)b*=2n;
  while(b-a>1n){let m=(a+b)/2n;if(q(m)<=L)a=m;else b=m;}
  const h=a+1n, delta=q(h)-L, G=O(H+1n)-L;
  const c=C+O(H+1n), l=L+O(h)-O(H+1n);
  const J=C+O(h+1n), end=c+l;
  if(delta<1n||delta>4n*h||J-end!==delta||
     (c+O(h+1n))-(J+L)!==G||E!==expected[j])throw Error("repair");
  [C,L,H,E]=[c,l,h,E+delta];
}
```
