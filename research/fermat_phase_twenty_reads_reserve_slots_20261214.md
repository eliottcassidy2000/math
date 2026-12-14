# Fermat phase: twenty adaptive reads with reserve slots

The [31-slot inventory](https://github.com/eliottcassidy2000/math/commit/9a622e315a5211d636b1107b7a64351f76156ce4) plus a fixed reserve gives deterministic recovery of all **20,160 phases with one wrong answer in at most 20 binary reads**. This improves the [21-read protocol](https://github.com/eliottcassidy2000/math/commit/77c01f35da0a46a8fcdbdbe001fba98393bc10da) when reserve slots are allowed. We do not claim 20 reads from the original inventory alone. The adaptive lower bound remains 19, by disjoint one-lie transcript balls: 20,160(q+1) ≤ 2^q.

**Follow-up:** [Ramanujan's exact search](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md) obtains the same bound from the original 31 slots alone. The reserve protocol below instead gives a greedy traversal with no backtracking.

## Proof and exact replay

The archive's two-ledger idea from [noisy tournament queries](https://github.com/eliottcassidy2000/math/commit/09a8528fadd4bde007f727341559dfc9695433fa) distinguishes phases consistent with zero lies (Z) and exactly one (O). A query has exact child ledgers: agreeing Z phases stay in Z, disagreeing Z phases move to O, and only agreeing O phases survive. With q reads left including the proposed query, each child must have q|Z_child| + |O_child| ≤ 2^(q−1). Minimize the larger of those two weights. With at most five reads left, also allow the first 28 non-inventory slots, by increasing slot index, at each prime; hence the reserve contains 56 slots. It can be ignored in all earlier queries. Every slot is used at most once on a branch.

The replay explores both realizable responses for each selected question, stopping only when at most one phase remains. The candidate ledger update makes this an exhaustive certificate for all reply paths with at most one lie. All 737,899 nodes succeed without backtracking. Leaf counts at depths 16 through 20 are 106, 14,042, 112,860, 241,162, 780. The tail reserve sharpens the adaptive bound without shortening the fixed 31-slot error-correcting bank. This is a finite phase decoder, not a primality criterion.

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

function dist(p,o,L,Q){
 const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 const word=[];
 for(let t=0;t<L;t++){
  const [a,C]=board(p,o,8+t),F=(a*a+1)%p;
  word.push(Q.reduce((w,k,i)=>{const z=(a+1+C*k)%p;return w|(sq[((z*z%p-F)+p)%p]<<i);},0));
 }
 const D=Array.from({length:4},()=>Array(4).fill(Infinity));
 for(let j=0;j<L;j++)for(let i=0;i<j;i++){
  const x=i%4,y=j%4;D[x][y]=D[y][x]=Math.min(D[x][y],pop(word[i]^word[j]));
 }
 return D;
}
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");

function expanded(H,E){
const wa=words(2521,1260,1260,E[0]),wb=words(274177,128,64,E[1]),ww=[];
for(let i=0;i<1260;i++)for(let j=i%4;j<64;j+=4)ww.push([wa[i],wb[j]]);
let nodes=0,bad=0,back=0,max=0;const depth=Array(H+1).fill(0);
function go(Z,O,M,U,V,q){
 ++nodes; if(Z.length+O.length<=1){max=Math.max(max,H-q);depth[H-q]++;return true;}
 if(q<1||(q+1)*Z.length+O.length>2**q)return false;
 let cand=[];
 function put(bit,type){
 let z=0,o=0;const g=x=>type<0?!!(W[x]&bit):!!(ww[x][type]&bit);
 for(const x of Z)z+=+g(x);for(const x of O)o+=+g(x);
 if(z+o===0||z+o===Z.length+O.length)return;
 const h=q*z+(Z.length-z)+o,l=q*(Z.length-z)+z+O.length-o;
 if(Math.max(h,l)<=2**(q-1))cand.push([Math.max(h,l),bit,type,g,h>=l]);
 }
 for(let m=M;m;m&=m-1)put(m&-m,-1);
 if(q<=5){for(let m=U;m;m&=m-1)put(m&-m,0);for(let m=V;m;m&=m-1)put(m&-m,1);}
 cand.sort((a,b)=>a[0]-b[0]); let patterns=new Set();
 for(const [_,b,t,g,hi] of cand){
  const Z0=[],Z1=[],O0=[],O1=[];
  if(q<=5){const s=Z.map(g).concat(O.map(g)).map(Number).join('');if(patterns.has(s))continue;patterns.add(s);}
  for(const x of Z){if(g(x)){Z1.push(x);O0.push(x);}else{Z0.push(x);O1.push(x);}}
  for(const x of O)(g(x)?O1:O0).push(x);
  const branch=(z,o)=>go(z,o,t<0?M^b:M,t===0?U^b:U,t===1?V^b:V,q-1);
  if(hi?branch(Z1,O1)&&branch(Z0,O0):branch(Z0,O0)&&branch(Z1,O1))return true;
  back++;
  if(q>7)return false;
 }
 return false;
}
const ok=go(W.map((_,i)=>i),[],0x7fffffff,(1<<E[0].length)-1,(1<<E[1].length)-1,H);
return {ok,nodes,max,back,depth};
}
const extras=[ [2521,A],[274177,B] ].map(([p,Q])=>Array.from({length:p},(_,i)=>i).filter(i=>!Q.includes(i)).slice(0,28));
const r=expanded(20,extras);
if(!r.ok||r.nodes!==737899||r.max!==20||r.back!==0||String(r.depth.slice(16))!=="106,14042,112860,241162,780")throw Error(JSON.stringify(r));
console.log(r);

```
