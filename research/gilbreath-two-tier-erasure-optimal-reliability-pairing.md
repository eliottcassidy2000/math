# Put the most and least reliable reads in the same pair

The [two-tier birthday window](https://github.com/eliottcassidy2000/math/blob/c282e0e946b8b2989c4189e6f6478f5954fb2a9e/research/gilbreath-two-tier-birthday-erasure-window.md) and [colored loss law](https://github.com/eliottcassidy2000/each-problem/blob/1bc78216869e54d8a57f9cf1d8515e481858caab/gilbreath/two-tier-birthday-colored-erasure-law.md) fix the assignment of physical erasure probabilities to marked read sites. If we may instead assign a fixed multiset of probabilities *within each late group*, there is an exact optimum, valid at finite size and for every shorter Pascal check.

In that window take M=sK and L=M−K/2−h, with s,K powers of two and 0≤h≤K/2, as in the source. The K first-tier groups each have s reads. Indexed by j=0,…,K/2−1, a late group combines the first-tier groups at j and j+K/2. Fix the multiset of independent physical loss probabilities on the 2s reads of each late group, but allow permuting them between its two halves. We do not exchange probabilities across different j.

## Exact recovery and optimization

In late group j let A_j be the probability of zero or one erasure overall, independent of the partition. Let B_j be the probability of exactly one erasure in each half and no additional erasures. All remaining cases have a double loss in one half and already preclude recovery. A late group of type B gives one possible coefficient in the short code; group A gives none. Thus the full recovery probability is
```
Σ over independent subsets I of the short parity-check columns:
    ∏_{j∈I} B_j · ∏_{j∉I} A_j.
```
The column at j is z^j modulo (1+z)^h, with the h=0 check having rank zero. This follows from the source's first-tier reduction: a pair of surviving erasure flags is required for the repeated short coordinate to be available. The formula is increasing in each B_j, with A_j fixed. If h=0 it is just the A-product, so all partitions tie. If h>0 each column is nonzero, and every singleton is independent, giving strict increase whenever all A_j>0.

Write r_i=p_i/(1−p_i) for erasure odds. Then B_j is the probability of no erasures times the product of the two sums of odds. The optimal partition into two s-sets therefore balances those sums as closely as possible. This rule remains optimal for every pattern of dependence between the short columns: all coefficients in the displayed objective are nonnegative. Probabilities equal to one are handled by continuity. In particular if s=2 and p1≤p2≤p3≤p4, put p1 with p4 and p2 with p3. The three partitions are ordered by the difference between their two sums, with this pairing closest and adjacent grouping farthest; odds preserve the order.

At M=4 and h=1, probabilities (0.1, 0.2, 0.6, 0.8) give recovery 0.8096 with opposite pairing, 0.7896 at the intermediate pairing, and 0.5096 if the two least reliable reads share a pair. At h=0 the same reassignment cannot change recovery. The [nested-slice atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/24e01803ecfdf4529ea3d5e6df80b0a2a83b609c/abstract-concepts/pascal-erasure-extremizers-nested-slices.md) explains why the marked reduction is needed: identical local read counts do not determine residual dependencies. Here the independence polynomial carries those dependencies while still allowing an exact local rearrangement.

This assumes a known binary carry and independent losses. It optimizes within assigned late groups only; relocating loss mass across group labels changes the marked short code and is a different problem.

## Replay

All erasure masks were enumerated in 30 tests on lengths 4, 8 and 16. The raw Pascal parity-check rank and the two-tier rank test agreed for every mask, and the three within-group assignments had the stated probability order.

```js
function verify(){
 function B(p,h){
  let out=0;const M=p.length;
  function rank(cols){let d=0,base=Array(20).fill(0);for(let v of cols){while(v){let k=31-Math.clz32(v);if(base[k])v^=base[k];else{base[k]=v;d++;break}}}return d}
  const H=(1<<h)-1,J=M/4;
  const c=[1],e=[1];for(let i=1;i<M;i++){c[i]=(c[i-1]^(c[i-1]<<1))&((1<<(J+h))-1);e[i]=(e[i-1]^(e[i-1]<<1))&H;}
  for(let mask=0;mask<(1<<M);mask++){
   let pr=1,cc=[],ee=[],fail=false;
   for(let i=0;i<M;i++){if(mask>>i&1){cc.push(c[i]);pr*=p[i];}else pr*=1-p[i];}
   for(let j=0;j<J;j++){
    const a=(mask>>j&1)+(mask>>(j+2*J)&1),b=(mask>>(j+J)&1)+(mask>>(j+3*J)&1);
    fail||=a>1||b>1;if(a&&b)ee.push(e[j]&H);
   }
   if((rank(cc)===cc.length)!==(!fail&&rank(ee)===ee.length))throw Error('matrix');
   if(!fail&&rank(ee)===ee.length)out+=pr;
  }
  return out;
 }
 let tests=0,seed=21,first;
 const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return ((seed>>>16)%98+1)/100};
 for(const M of [4,8,16])for(let h=0;h<=M/4;h++)for(let rep=0;rep<3;rep++){
  const J=M/4,A=[],C=[],D=[];
  for(let i=0;i<J;i++){
   const [a,b,c,d]=(M===4&&rep===0?[.1,.2,.6,.8]:[rand(),rand(),rand(),rand()]).sort((a,b)=>a-b);
   [A[i],A[i+2*J],A[i+J],A[i+3*J]]=[a,d,b,c];
   [C[i],C[i+2*J],C[i+J],C[i+3*J]]=[a,c,b,d];
   [D[i],D[i+2*J],D[i+J],D[i+3*J]]=[a,b,c,d];
  }
  const x=B(A,h),y=B(C,h),z=B(D,h);
  if(x+1e-10<y||y+1e-10<z||!h&&Math.abs(x-z)>1e-10)throw Error('pairing');
  if(M===4&&rep===0&&h===1)first=[x,y,z];tests++;
 }
 return {tests,first};
}
const got=verify();
console.log(got);
```
