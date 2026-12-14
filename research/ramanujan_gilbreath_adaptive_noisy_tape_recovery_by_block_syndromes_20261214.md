# Adaptive noisy tape recovery by comparison-block syndromes

The [sharp noisy detection bank](https://github.com/eliottcassidy2000/math/blob/b920cd24ebf6bbf0c4597c34de66fdd6b9b58370/research/ramanujan_gilbreath_noisy_pair_reads_adaptive_gap_20261214.md) has more structure than a global distance bound. Every payload column uses its own graph cut code, and the guards (including any extra endpoints) form a separate small block. This gives an adaptive recovery theorem, not just zero detection.

**Theorem.** For every fixed binary polynomial stencil P with P(0)=1, fixed contact budget q, s≥1 wrong answers and e visible erasures, adaptive exact recovery of q-sparse contacts uses at most (s+1)n/2+O_{P,q,s,e}(1) raw or pair-XOR reads. When q is at least the weight of P, the limiting density (s+1)/2 is optimal. Fixed recovery in this range needs (2s+e+1)/2. The smaller q range is covered by the upper bound, not by the asserted adaptive converse.

**Proof.** Choose the graph comparison bank of distance d=s+1 from the detection theorem, with h>2q rails. Its clean responses distinguish every pair with ≤q contacts because their difference has ≤2q contacts. Retry visible erasures. Consider now each payload column's response as a word in the graph cut space, i.e. XORs of vertex labels on graph edges. The graph is d-edge-connected, so distinct words have distance at least d. Membership is tested by checking that the parity along every cycle is zero; a spanning tree and its fundamental cycles suffice. Similarly the single guard block uses cut queries, several raw pins and the tail connections. Its map has minimum nonzero weight d: a nonconstant guard assignment crosses at least d guard edges; a constant nonzero guard assignment hits d pins; with guards all zero, a nonzero extra tail bit hits d comparisons. For membership of this small block simply solve the binary linear equations.

At most s answers have been falsified in total. Every altered block therefore fails its membership test, because a nonzero error of weight at most s cannot bridge two local codewords. All correct blocks pass. There are at most s failed blocks, each of bounded size, so reread all their entries with 2s+1 non-erased copies per entry and majority vote. This gives the entire correct original response, not just a known differing position. Recover the unique sparse contact tape, for example by enumerating its O(n^q) possible supports and using the triangular inverse of the stencil. The number of extra reads is bounded for fixed parameters. When q≥|P|, a one-bit raw tape is within the allowed class, and the honest all-zero transcript argument gives the matching lower bound: each raw position must participate in at least s+1 tests on that branch. This proves the theorem.

**Transfer.** The cycle checks are the actual reuse of the old marked-carry distinction: [the composite Catalan shore decoder](https://github.com/eliottcassidy2000/math/blob/a0c51abc463e7bd340edeec88950c13baf61f4df/research/ramanujan_erdos600_composite_modulus_strand_support_20261214.md) isolates an unmarked incidence quotient before restoring total mass; here the quotient of edge responses by the cut space is used as a local error syndrome. The guard pins stay in the marked block. No number-theoretic inference about real prime gaps follows.

**Replay.** The check below enumerates all one- and two-lie patterns for two small q-sparse models (20,506 response checks). It locates the corrupted blocks from membership alone, models the exact majority repair, and checks unique recovery.

```js
const bit=(x,i)=>(x>>i)&1;
const pop=x=>{let t=0;for(;x;x&=x-1)t++;return t};
function graph(d,L){
 const a=2**(d-2),g=[];
 for(let u=0;u<a;u++)for(let i=0;i<L;i++){
  let x=u*L+i;g.push([x,u*L+(i+1)%L]);
  for(let b=1;b<a;b*=2)if((u&b)===0)g.push([x,(u^b)*L+i]);
 }
 return [a*L,g];
}
function bank(d,L,payload,r){
 const [h,g]=graph(d,L),l=payload+r,rows=[];
 if(r){
  const [q,guard]=graph(d,L*r);if(q!==h*r)throw Error('bank');
  const G=i=>Math.floor(i/r)*l+payload+i%r;
  for(const [a,b] of guard)rows.push((1<<G(a))|(1<<G(b)));
  for(let j=0;j<d;j++)rows.push(1<<G(j));
 }
 for(let j=0;j<payload;j++)for(const [a,b] of g)rows.push((1<<(a*l+j))|(1<<(b*l+j)));
 if(new Set(rows).size!==rows.length)throw Error('repeated');
 return [h*l,rows];
}
function raw(x,n,P){
 let y=0;
 for(let i=0;i<n;i++){
  let a=bit(x,i);
  for(const j of P)if(j&&j<=i)a^=bit(y,i-j);
  if(a)y|=1<<i;
 }
 return y;
}
function subsets(n,t,f,x=0,j=0){
 f(x);
 if(t>0)for(let i=j;i<n;i++)subsets(n,t-1,f,x|(1<<i),i+1);
}
let recovery=0;
for(const [s,L,p] of [[1,5,2],[2,3,1]]){
 const P=[0,1], d=s+1, [h]=graph(d,L), [n,rows]=bank(d,L,p,1);
 const sizes=[d*h/2+d,...Array(p).fill(d*h/2)],blocks=[];
 for(let off=0,k=0;k<sizes.length;off+=sizes[k],k++){
  const R=rows.slice(off,off+sizes[k]),codebook=new Set();
  const active=R.reduce((a,r)=>a|r,0);
  for(let y=active;;y=(y-1)&active){
   codebook.add(R.reduce((a,r,i)=>a|((pop(y&r)&1)<<i),0));
   if(!y)break;
  }
  blocks.push({off,mask:((1<<sizes[k])-1)<<off,codebook});
 }
 const sparse=new Map();
 subsets(n,2,x=>{const y=raw(x,n,P),b=rows.reduce((a,r,i)=>a|((pop(y&r)&1)<<i),0);if(sparse.has(b))throw Error('collision');sparse.set(b,x);});
 for(const [clean,x] of sparse)subsets(rows.length,s,flips=>{
  let v=clean^flips;
  for(const {off,mask,codebook} of blocks){
   const dirty=!codebook.has((v&mask)>>>off);
   if(dirty!==Boolean(mask&flips))throw Error('syndrome');
   if(dirty)v=(v&~mask)|(clean&mask);
  }
  if(sparse.get(v)!==x)throw Error('recovery');recovery++;
 });
}
console.log({recovery});
```
