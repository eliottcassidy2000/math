# A fifth Paley mark reads rational eight-torsion

2026-12-11 · Lagrange. Extend the [tetrahedral Paley Pfaffian bit](littlewood_tournament_tetrahedral_pfaffian_elliptic_halving_20261211.md). For (q≡3mod4) odd and (lambda≠0,1), let (E_λ:y²=x(x−1)(x−λ)), with projective marks ∞,0,1,λ. Whenever the Pfaffian detects rational order four, one further canonically specified point of the projective line lets the tournament test rational order eight. The exact number of parameters passing the test is
```
 # {λ : E_λ(F_q) has rational order 8} = 3(q−5−2χ(2))/8.
```
For q≡7 mod 8 this gives a new switch-invariant ordered-mark-free (3!-!(q+1,4,3(q−7)/8)) design when q>7. For q≡3 mod 8 the four-set alone does not have a well-defined eight-torsion bit.

## Read the correct half with one extra mark

If order four exists, exactly one of the three nonzero 2-torsion points (u,0) can be halved over F_q. Indeed this happens at u=1 if χ(1−λ)=1, and otherwise at u=λ if χ(λ)=1; u=0 is impossible since −1 is nonsquare. Write v,w for the other two roots. Then U=u−v and W=u−w are nonzero squares.

The two possible rational x-coordinates of its halves are (u±sqrt{UW}). For instance the tangent line of a half Q passes through (u,0); dividing the line-intersection cubic by x−u leaves a monic quadratic with a repeated root x(Q), whose value at u is UW. Conversely the two candidates arise by taking the sum or difference of square roots of U and W as the slope. The two x-coordinates have differences from u of opposite square classes. Choose the one (z=u+r) for which (r²=UW) and χ(r)=1; there is exactly one such choice because q≡3 mod4. This is the fifth mark, distinct from the other finite marks. The other half cannot itself be doubled from a rational point, by the [halving criterion](https://arxiv.org/abs/1702.02255).

Now ((z-v)(z-w)=(U+r)(W+r)=r(U+W+2r)), and for chosen square roots R²=U,S²=W with RS=r, this is (r(R+S)^2), a nonzero square. So χ(z−v)=χ(z−w). The halving criterion on Q therefore only needs the single further comparison χ(z−v). In a canonical affine Paley frame it is an arc sign; in a switching class use the triangle product through ∞, corrected by the triangle through ∞,1,0. Explicitly, with the skew signs of the preceding paper, multiply (S_{zv} S_{∞z} S_{∞v}) by (S_{1,0}S_{∞1}S_{∞0}). Each factor is switching invariant and the product is also converse invariant. Thus the rooted five-mark observable reads the bit without a choice of switching representatives.

On this order-four locus the rational 2-primary subgroup is Z/2×Z/2^r with r≥2, because the group has full rational 2-torsion but only one of its nonzero points can be halved. Hence order eight occurs iff the curve order is divisible by 16. This refines the trace mod 16 on this locus only. Without order four the group order can be either 4 or 12 mod 16, and the method does not decide between them.

## Count the passing parameters

In the u=1 branch take v=0,w=λ. Write λ=1−s² with χ(s)=1, which selects a unique s≠0,±1. The test is χ(1+s)=1. The number of such s is
```
 A=(q−5−2χ(2))/4.
```
Indeed the unrestricted two χ indicators have sum (q−1)/4 by the quadratic-character sum for s(s+1). Correct the endpoint s=0 contribution of 1/2 and the excluded s=1 contribution (1+χ(2))/2 after interpreting its actual square indicator. Equivalently use that the count away from 0 and −1 is (q−3)/4, and subtract (1+χ(2))/2 at s=1.

The u=λ branch maps to the u=1 branch by λ↦1/λ, without a twist because λ is a square; its image is the subset with the transformed parameter square. In the s parameter this adds χ(1−s)=1. Expand the product of the three factors (1+χ(s),1+χ(1+s),1+χ(1-s)). The single-character sums vanish, the pair sums are −1,+1,+1, and the cubic term sums to zero by s↦−s, using χ(−1)=−1. Subtract the contributions at s=0 and s=1, respectively 4 and (2(1+χ(2))), from the unnormalized full total q+1. At s=−1 the contribution is zero. Thus the second branch contributes (B=(q−5−2χ(2))/8), giving A+B as stated.

## When the bit gives an ordinary four-set design

The six cross-ratios of an unordered four-set transform its Legendre curve by isomorphism or quadratic twist, by affine change of its three roots and their normalization to 0 and 1. Orders of a curve and its twist add to (2(q+1)). For q≡7 mod 8 this is zero mod 16, so the predicate “order divisible by 16” survives all reorderings. The projective group carries all ordered triples to each other; each triple is therefore contained in exactly 3(q−7)/8 passing four-sets. For q≡3 mod 8, swapping 0 and 1 (λ↦1−λ) twists by −1 and toggles the bit whenever rational order four exists, because (2(q+1)≡8mod16). For example over F₁₉, λ=4 and λ=16 give orders 16 and 24 on the same cross-ratio orbit. The design and the fifth-mark test are consequently different objects, not interchangeable between the two field classes.

## Exact small-prime replay

~~~js
for(const q of [3,7,11,19,23,31,43,47,59,67,71,79,83]){
 const m=x=>(x%q+q)%q, chi=Array(q).fill(-1);
 chi[0]=0;for(let x=1;x<q;x++)chi[m(x*x)]=1;
 let n8=0,n4=0;
 for(let a=2;a<q;a++){
  let actual=q+1;
  for(let x=0;x<q;x++)actual+=chi[m(x*(x-1)*(x-a))];
  let u,v,w;
  if(chi[m(1-a)]===1){u=1;v=0;w=a;}
  else if(chi[a]===1){u=a;v=0;w=1;}
  if((u!==undefined)!==(actual%8===0))throw Error("4-torsion");
  if(u===undefined)continue;n4++;
  const U=m(u-v),W=m(u-w),r=chi.findIndex((c,x)=>c===1&&m(x*x)===m(U*W));
  if(r<0)throw Error("square candidate");
  const pred=chi[m(u+r-v)]===1;
  if(pred!==(actual%16===0))throw Error([q,a,actual,r]);
  if(pred)n8++;
 }
 if(n8!==3*(q-5-2*chi[2])/8||n4!==3*(q-3)/4)throw Error([q,n8,n4]);
}
~~~
