# The full Pascal pair clique fits in less than (4/3)2^k layers

The [sharp color ladder](https://github.com/eliottcassidy2000/math/blob/e72e8602af86174aba982287c0fb65ae65c047d1/research/gilbreath_pair_sign_graph_exact_chromatic_ladder_20261214.md) realizes a clique of floor(k/2)+1 residual gates mod 2^(k+2) with separated three-bit blocks, of depth on the scale of 2^(3k/2). One *continuous* carry gives the same clique at depth less than (4/3)2^k.

Set m=floor(k/2), e=k mod 2, and d_i=2i+e for i=0,...,m. In cumulative Pascal coordinates take gates (2^d_i−1,1) and the single gauged half-source 1 at (2^k−1,1+Σ_{i<m}2^d_i), with flat reference and k≥2.

The incoming path sum has valuation d_i: adding one to 2^d_i−1 makes exactly d_i carries. Every bridge between marked gates is horizontal and has one path. For i<m the suffix has x-displacement 2^k−2^d_i, hence ones in columns d_i through k−1. Its y-displacement has a one at d_i and no bits at or above k. No lower carry is possible; the one at d_i starts a continuous run of k−d_i carries. The final mark has horizontal displacement zero and suffix valuation zero. The singleton products thus all have valuation k (invisible); the pair products for i<j have valuation d_i+k−d_j≤k−2 (visible).

The depth is 2^k+2^e(4^m−1)/3. At k=6 (mod 256) this is **85 instead of 365**. At k=8 it is 341 instead of 2925. For any full-size clique in a flat cone, prefix valuation increases by at least two at each edge and is at least 2m at the last gate. A prefix of length a has valuation at most floor(log₂ a), by binary carry counting. At even k the depth is at least 2^k+1, since a comparison gate precedes the source. At odd k the last prefix either reaches valuation k, or has valuation k−1 and needs a suffix of at least two steps to give its singleton valuation ≥k. Thus the odd lower bound is 2^(k−1)+2.

## Small exact minima without the horizontal restriction

The flat single-source minima at k=4,5,6 are **18,34,67**. Here is an exhaustive replay starting at the proved lower bounds. The capped valuation coloring puts one clique gate in each class, and their order is necessarily the color order. The actual valuations, not the colors, are used in the edge tests.

```js
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
const pc=Array.from({length:256},(_,i)=>pop(i));
const v=(x,y)=>pc[x]+pc[y]-pc[x+y];
function find(k,N){
 const m=k>>1;
 for(let X=0;X<=N;X++){
  const Y=N-X,C=Array.from({length:m+1},()=>[]);
  for(let x=0;x<=X;x++)for(let y=0;y<=Y;y++){
   if(x+y===N)continue;
   const p=v(x,y),s=v(X-x,Y-y);
   if(p+s>=k)C[Math.min(m,p>>1)].push({x,y,p,s});
  }
  function extend(a){
   if(a.length===m+1)return a;
   for(const h of C[a.length]){
    if(a.every(g=>g.x<=h.x&&g.y<=h.y&&g.x+g.y<h.x+h.y&&
      g.p+v(h.x-g.x,h.y-g.y)+h.s<=k-2)){
      const z=extend(a.concat(h));if(z)return z;
    }
   }
  }
  const gs=extend([]);if(gs)return {X,Y,gs};
 }
}
for(const [k,first] of [[4,18],[5,34],[6,67]]){
 const low=k%2?(1<<(k-1))+2:(1<<k)+1;
 for(let N=low;N<=first;N++){
  const r=find(k,N);
  if(Boolean(r)!==(N===first))throw Error(k+" "+N);
 }
}
```

At mod 256 an exact witness uses source (15,52) and marks (0,3), (2,23), (3,47), (13,51). The smaller finite minima and the asymptotic depth bound refer to an induced clique of named gates in a frozen cone, not realization by consecutive-prime signs or a claim about the prime-2 wall.
