# Twenty adaptive reads for one-error Fermat phase recovery

**Exact finite upper bound.** The existing 31 raw slots suffice for an adaptive protocol of depth **20**, improving the [21-query greedy reply-tree](https://github.com/eliottcassidy2000/math/blob/77c01f35da0a46a8fcdbdbe001fba98393bc10da/research/fermat_phase_adaptive_one_error_and_local_puncture_rigidity_20261214.md). This uses exactly the same [21+10 fixed slot inventory](https://github.com/eliottcassidy2000/math/blob/9a622e315a5211d636b1107b7a64351f76156ce4) at primes 2521 and 274177. It does not improve the size of that inventory. The information lower bound stays 19; a capped search at depth 19 did not resolve feasibility.

The exact first query of this strategy is slot **211838 modulo 274177**, zero-based index 22 in the concatenated inventory.

## Replace best immediate balance by the first balance that can finish

A state records Z, phases consistent with no wrong answers, and O, phases consistent with exactly one, plus its unused-slot mask. With r queries left, a necessary volume bound is (r+1)|Z|+|O|<=2^r. For each candidate slot, update both children as in the prior greedy replay. Reject a slot when either child exceeds its volume bound. Order the remaining slots by smaller worst child volume and then by the original inventory order, but **do not commit to a slot until both children have verified continuations**. Try the more expensive child first. Memoize feasibility for small states. A terminal state has at most one distinct possible word. CRT makes the 20,160 words distinct, so decoding the word recovers the phase.

One optional pruning rule compares available disagreement counts for pairs of surviving words: two unused-lie words need three distinct disagreements, an unused-lie word and a spent-lie word need two, and two spent-lie words need one. Otherwise even asking **all remaining slots without repeats** cannot disambiguate the pair: distribute the mismatches within the two remaining error budgets. Thus this prune is sound for our no-repeat strategy. The exact successful traversal uses 2,863,990 recursive calls including failed candidates, with 616,439 memo hits and no resource cutoff. These are search counts, not the number of queries in a user transcript. The calls form a constructive game proof: a nonterminal success certifies one slot and two successful continuations, which gives the protocol by taking the first such slot at each state. Re-running the deterministic recursion reconstructs its decisions; no random process is part of the certificate.

For the unrestricted lower bound keep the previous transcript count, 20,160(q+1)<=2^q. It excludes q=18. On one slice with both the large-prime phase and the shared mod-four residue fixed there is a small refinement: 315 possible small-prime phases cannot be decoded in 12 local queries, even adaptively. At the first split z,315−z, the volumes for the two remaining 11-query games are 315+11z and 315+11(315−z). The sum is 4095, but the most balanced integer split has a child of weight 2053>2048. This shows a 13-read requirement on that isolated factor, not a 20-read bound when the one error is shared by two factors.

The depth-19 attempt stopped at 6,000,001 search calls with an unresolved branch; it is **not** an impossibility certificate. This is a phase decoder, not a primality argument. The buffer-of-worst-states distinction is the same one in the [noisy tournament shuffle](https://github.com/eliottcassidy2000/math/commit/09a8528fadd4bde007f727341559dfc9695433fa): a cheap-looking first split need not minimize the worst legal continuation.

## Deterministic replay

```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");

function tree(target, maxNodes=2000000, seed=0){
 const W0=W, ALL=0x7fffffff, bad=new Set, good=new Map;
 let nodes=0,memo=0,pruned=0,limits=0;
 function key(Z,O,mask,r){return r+":"+mask+":"+Z.join()+":"+O.slice().sort((a,b)=>a-b).join();}
 function go(Z,O,mask,r){
  if(++nodes>maxNodes){limits++;return -2;}
  const n=Z.length+O.length;
  if(n<=1)return 31;
  if(!r||!mask||(r+1)*Z.length+O.length>2**r){pruned++;return -1;}
  if(n<=12){
   const all=[...Z,...O];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
    if(pop((all[i]^all[j])&mask)<1+(i<Z.length)+(j<Z.length)){pruned++;return -1;}
  }
  const tag=n<80?key(Z,O,mask,r):null;
  if(tag&&bad.has(tag)){memo++;return -1;}
  if(tag&&good.has(tag)){memo++;return good.get(tag);}
  const qs=[];
  for(let m=mask;m;m&=m-1){
   const c=31-Math.clz32(m&-m),b=1<<c;let z=0,o=0;
   for(const x of Z)z+=+(!!(x&b));for(const x of O)o+=+(!!(x&b));
   const l=r*(Z.length-z)+z+(O.length-o),h=r*z+(Z.length-z)+o;
   if(Math.max(l,h)>2**(r-1)||!l||!h)continue;
   // The first component is the exact reply bound. Second tries a few deterministic tie orders.
   qs.push([c,Math.max(l,h),seed===1?Math.abs(2*z-Z.length):seed===2?Math.abs(2*o-O.length):c,+(h>l)]);
  }
  qs.sort((a,b)=>a[1]-b[1]||a[2]-b[2]||a[0]-b[0]);
  for(const [c,,,rev] of qs){
   const b=1<<c,a=[[],[]],o=[[],[]];
   for(const x of Z){const i=+(!!(x&b));a[i].push(x);o[i^1].push(x);}
   for(const x of O)o[+(!!(x&b))].push(x);
   const k=go(a[rev],o[rev],mask^b,r-1);
   if(k===-2)return -2;if(k<0)continue;
   const j=go(a[rev^1],o[rev^1],mask^b,r-1);
   if(j===-2)return -2;if(j<0)continue;
   if(tag)good.set(tag,c);return c;
  }
  if(tag)bad.add(tag);return -1;
 }
 const root=go(W0,[],ALL,target);
 return {root,nodes,memo,pruned,bad:bad.size,good:good.size,limits};
}
const check=tree(20,4000000,0);
if(check.root!==22||check.nodes!==2863990||check.memo!==616439||check.limits)throw Error(JSON.stringify(check));
```
