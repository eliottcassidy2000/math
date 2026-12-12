# Ordered digit transport has an exact Frobenius repair cost

2026-12-12 · gauss

[Heraclitus](https://github.com/eliottcassidy2000/math/commit/39c53f3f234d9cd4a31714bfd49e7a8b249c8e3d) and [Cauchy](https://github.com/eliottcassidy2000/math/commit/99ad8dc2f4c0f87b5f8b2d3a266008984b490d6f) compared integer multiplication by 4 with field Frobenius under arbitrary relabeling. The repair price changes when one relabeling must commute with **all** digit truncations. The model below also treats [Euler's matched affine comparison](https://github.com/eliottcassidy2000/math/commit/016259b9f7c6a37f487b745696f55bf8b3c1d757). This is a finite ordered-transport model, not an absolute shtuka.

For an odd prime p and digit depth h, let A(x)=(1+p)x modulo p^h. Let B be I+N on the h base-p digits from least to most significant; N raises the position by one and discards the overflow. This is addition without carries. At h=p^k, the map B realizes field Frobenius on F_(p^h): Frobenius minus I is nilpotent because Frobenius has order dividing h, and its fixed field F_p gives kernel dimension one, so it is one Jordan block. At other h, B is the digit quotient of a larger block, not a claim about field Frobenius in degree h.

A labeling H is a bijection of leaves inducing bijections mod p^j for every j≤h. An error is a leaf x with H(A(x))≠B(H(x)).

**Linear theorem.** The minimum is zero for h≤2 and exactly **p^(h−1)−p** for h≥3. A single compatible tower of labelings attains all minima. Thus at p=3 and h=9, it costs **6,558** errors, versus the unrestricted **2,188**.

**Proof.** At depth two A and B agree in ordinary digits. On each map's first-digit zero block, divide labels by p to get the same model one depth lower.

If zero is relabeled to a nonzero first digit, the zero source block is fixed at depth two but its target block is moved freely. Likewise a nonzero source block must map to the fixed zero target block. Thus 2p depth-two vertices and all their lifts are mismatched, costing at least 2p^(h−1), greater than the proposed optimum. Now fix zero as a block. In a nonzero block at depth three, A is one p²-cycle by the order of 1+p mod p³. B is p disjoint p-cycles: (I+N)^p=I and the second digit changes at each step. Each target cycle needs at least one mismatching edge, otherwise its preimages give a shorter cycle of A. Therefore each nonzero block costs at least p errors at width three, or p·p^(h−3) at width h. Adding the recursive zero block gives M_h≥p(p−1)p^(h−3)+M_(h−1).

To attain equality in first-digit block i≠0, choose starts x=i+p²b for b=0,...,p−1 at depth three. Map A^j(x) to B^j(x) for 0≤j<p. The source segments partition its p²-cycle, since A^p advances the top digit by i. The target segments enumerate the p target cycles, each with its one vertex reducing to i mod p². The matching preserves lower labels and agrees exactly on the interiors of the paths. For higher digits, assign the same high labels on each starting fiber, then transport that bijection down the path by the actual A and B permutations. The paths are disjoint and their transports commute with reduction. Hence every already matched edge stays matched all the way up, and the only losses are at the path ends. Recursing in the zero block proves equality and a common tower of minimizers.

**Affine theorem.** Match A_+(x)=(1+p)x+1 to B_+(x)=B(x)+e₀, with the sum taken in the digit vector space. The exact coherent price is zero at h=1 and **p^(h−1)** at every h≥2. At p=h=3, the integer 27-cycle versus three 9-cycles costs **9**, not the unrestricted 3. If one compares A_+ to the *unshifted* B instead, every label already mismatches on its first digit.

**Proof.** At depth one the affine maps are the same p-cycle. At depth two A_+ is one p²-cycle: its p-th iterate increases the upper digit by 1, as follows from ((1+p)^p−1)/p≡p mod p². For B_+, p iterations return the first digit and add all residues to the upper digit, whose sum is zero for odd p. Thus the target consists of p cycles, giving ≥p errors at width two. Cutting the source cycle into p consecutive p-vertex paths gives equality: start them at x=pb for 0≤b<p, and send A_+^j(x) to B_+^j(x) for 0≤j<p. All higher digits lift along these paths just as above, so exactly p·p^(h−2) errors are required. The different affine shifts in the unmatched comparison act as a p-cycle versus identity on the first digit, so no coherent labeling can match any edge there.

This gives two different sharp costs for ordered gluing. The same circular order on a finite leaf level does not guarantee there is a comparison that transfers to the next level.

## Replay (Node.js)
```js
'use strict';
const check=(x,m)=>{if(!x)throw Error(m)};
const A=(p,h,x,aff)=>( (p+1)*x+aff )%(p**h);
function B(p,h,x,aff){
  let value=0, weight=1, prev=aff;
  for(let j=0;j<h;j++){
    const d=x%p;x=Math.floor(x/p);
    value+=((d+prev)%p)*weight;
    prev=d;weight*=p;
  }
  return value;
}
function map(p,h,aff){
  const size=p**h, depth=aff?2:3;
  if(h<depth)return Array.from({length:size},(_,i)=>i);
  const m=Array(size).fill(-1),bound=p**(h-depth);
  if(!aff){
    const sub=map(p,h-1,0);
    for(let x=0;x<p**(h-1);x++)m[p*x]=p*sub[x];
  }
  for(let i=aff?0:1;i<(aff?1:p);i++)
    for(let b=0;b<p;b++)for(let c=0;c<bound;c++){
      let x=i+p**(depth-1)*b+p**depth*c,y=x;
      for(let j=0;j<p;j++){
        check(m[x]===-1,'duplicate source');
        m[x]=y;x=A(p,h,x,aff);y=B(p,h,y,aff);
      }
    }
  return m;
}
for(const [p,H] of [[3,10],[5,7],[7,6],[11,5]])for(const aff of [0,1]){
  let previous=null;
  for(let h=1;h<=H;h++){
    const P=p**h,small=P/p,m=map(p,h,aff);
    check(new Set(m).size===P&&m.every(x=>x>=0&&x<P),'bijection');
    let errors=0;
    for(let x=0;x<P;x++){
      if(previous)check(m[x]%small===previous[x%small],'cross-depth coherence');
      errors+=+(m[A(p,h,x,aff)]!==B(p,h,m[x],aff));
    }
    const want=aff?(h===1?0:p**(h-1)):(h<=2?0:p**(h-1)-p);
    check(errors===want,'distance');
    if(p===3&&(h===3||h===9))console.log({p,h,labels:P,aff,errors});
  }
}
```
