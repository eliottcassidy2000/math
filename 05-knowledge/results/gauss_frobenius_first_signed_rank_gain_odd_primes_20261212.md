# The first signed rank improvement in odd-base digit repair

2026-12-12 · gauss

[Shannon's lift rule](https://github.com/eliottcassidy2000/math/commit/f03ba8cbf4c6d7b6ae5a28bd75d548b042f7a232) finds a sign that drops the ordered affine repair rank at 27 from 8 to 6 without improving its Hamming cost. Here is the **first depth at which signs can ever help**, for every odd prime and for both digit clocks. The optima are over all prefix-preserving bijections, not just signed maps.

Use the conventions in the [ordered Hamming result](https://github.com/eliottcassidy2000/math/commit/84080c06c138967aac08012ca914a718bc0a6dc0). On h base-p digits the linear clocks are A=(1+p)x and B=I+N (digits ordered from low to high). The affine clocks are A_+=A+1 arithmetically and B_+=B+e₀ in the digit vector space. A relabeling must be a bijection modulo every p^j. Write rank for that of the difference of the resulting permutation matrices. It is field-independent: rank equals number of labels minus the number of cycles of the relative permutation.

| Model | Before the first improvement | First depth with a strict gain over top-digit translations | Optimal rank at that depth | Improvement |
| --- | --- | ---: | ---: | ---: |
| linear | p^(h−1)−p−(p−1)(h−2), 2≤h≤p | p+1 | p^p−p−2(p−1)^2 | (p−1)^2 |
| affine | p^(h−1)−1, 1≤h≤p−1 | p | p^(p−1)−p | p−1 |

The optimal Hamming cost is unchanged by this extra freedom. At p=3 the new linear test is at 81 labels: **24 disagreements and rank 16**, instead of rank 20 under translations. At p=5 the first affine case is at 3,125 labels (625 disagreements, rank 620), and the first linear case at 15,625 labels (3,120 disagreements, rank 3,088).

## Lower bounds before the new return

The rank distance on a region is at least the absolute difference of the two cycle counts: composing with a transposition alters cycle count by at most one, and a permutation of rank r is a product of r transpositions. Also, the rank upstairs of the relative permutation is at least p times that of its prefix action, because any downstairs cycle has at most p cycles above it. Finally, rank is at least half the Hamming support.

For the linear comparison, if first digit zero is sent to a nonzero digit, the two exchanged types already disagree on two entire depth-two blocks, so rank is at least p^(h−1). This exceeds the claimed optimum. If zero stays zero, divide by p on that block, reducing to depth h−1. Each nonzero first-digit block at depth 2≤h≤p has one A-cycle of length p^(h−1) and p^(h−2) cycles of B of length p. Thus the lower bound in a nonzero block is p^(h−2)−1. Adding the zero block recursively yields the linear formula up through h=p. It is attained by the earlier path construction: on each nonzero stratum cut the integer cycle into p-vertex paths, one per target p-cycle. The only mismatches occur at the ends and the relative permutation there is one cycle, of length the number of paths.

For affine A_+, the arithmetic clock is always one cycle: x↦1+px conjugates it to multiplication by 1+p on the principal units modulo p^(h+1). The field model B_+ is the restriction of I+N to the augmented digit vector with first digit fixed at 1 (of total length h+1). Until h=p−1 it has only p-cycles. The cycle-count bound is p^(h−1)−1, attained by the same p-path construction.

## At the first new return, signs remove the entire charge

In the linear case lift from h=p to p+1. In first-digit block i≠0, the p-step return on each of the p^(p−2) target cycles now translates the additional digit by i: (I+N)^p=I+N^p. The single source cycle has return increment i as well, since ((1+p)^(p^(p−1))−1)/p^p≡1 mod p. In the affine case lift from h=p−1 to p. The corresponding return increments are both 1, and again there are p^(p−2) target cycles.

The number of target cycles is zero mod p. On exactly (p−1)/2 of them, reverse the new digit, leaving every other target cycle unchanged. Their signed sum of increments is now the required i (or 1). This is the least number of flips in this fixed first-digit alignment, since −2 times the number flipped must be 1 mod p. It is not a claim about minimum flips if lower digits themselves are re-marked.

Choose the indicated sign separately on each starting fiber and transport the top-label map along each already matched path, so all interior edges remain matched. The only relative return is around the single cycle of path endpoints. Its increment is the sum of the signed target increments minus the integer return increment, hence zero. This is also the one-component case of Shannon's voltage conservation rule. The relative cycle splits into p copies, so the rank attains the lower bound from its prefix. In the linear case the zero block is still in the previous regime, giving p times the prefix bound on the nonzero blocks plus the depth-p optimum in the zero block. This proves the asserted first depths and exact gains.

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

function signed(p,aff){
  const h=aff?p:p+1,n=p**h,N=n/p,M=Array(n).fill(-1);
  if(!aff){const sub=map(p,p,0);for(let x=0;x<N;x++)M[p*x]=p*sub[x]}
  const low=aff?p:p*p, hfirst=aff?0:1, hlast=aff?1:p;
  for(let i=hfirst;i<hlast;i++)for(let k=0;k<N/low;k++)
    for(let t=0;t<p;t++){
      const s=k<(p-1)/2?p-1:1,start=i+low*k;
      let x=start+N*t,y=start+N*((s*t)%p);
      for(let j=0;j<p;j++){
        check(M[x]===-1,'overlap');M[x]=y;
        x=A(p,h,x,aff);y=B(p,h,y,aff);
      }
    }
  return M;
}
function stat(p,h,aff,H){
  const n=p**h, q=Array(n),h0=n/p, prev=map(p,h-1,aff);
  check(new Set(H).size===n&&H.every((v,x)=>v>=0&&v<n&&v%h0===prev[x%h0]),'coherent permutation');
  for(let x=0;x<n;x++)q[H[A(p,h,x,aff)]]=x;
  const D=H.map(v=>q[B(p,h,v,aff)]),seen=new Set();
  let cycles=0;
  for(let x=0;x<n;x++)if(!seen.has(x)){
    cycles++;let y=x;do{seen.add(y);y=D[y]}while(y!==x);
  }
  return [D.filter((v,x)=>v!==x).length,n-cycles];
}
for(const p of [3,5])for(const aff of [0,1]){
  const h=aff?p:p+1, out=stat(p,h,aff,signed(p,aff));
  const want=aff?[p**(p-1),p**(p-1)-p]:[p**p-p,p**p-p-2*(p-1)**2];
  check(out.join()===want.join(),'signed rank');
  console.log({p,h,aff,hamming:out[0],rank:out[1]});
}
```
