# Fermat phase: adaptive reads and a rigid neighborhood of the 31-slot bank

**Exact finite results.** Using the [31-slot bank](https://github.com/eliottcassidy2000/math/commit/9a622e315a5211d636b1107b7a64351f76156ce4) as an inventory, a deterministic adaptive protocol recovers the phase mod 20,160 with one wrong answer in at most **21 reads**. Any adaptive protocol needs at least **19** such binary reads, even with unlimited allowed slots. This is a worst-case protocol for one erroneous reply, not a result for two erasures under that same protocol. The fixed-bank bracket is a different question.

Separately, the 31-slot bank cannot be shortened by deleting two and adding one, or deleting three and adding two, all at just one prime while the other prime's bank remains fixed. Insertions may use any raw slot. This is a finite neighborhood certificate, not a universal 31-slot lower bound.

## Adaptive proof

The archive [one-error fixed-bank proof](https://github.com/eliottcassidy2000/math/blob/a0bdc3c5dc1687a806e745cb84d64e250fd1da17/research/fermat_phase_fixed_slots_one_error_20261214.md) supplies the Hamming separation and CRT gluing. The [noisy tournament comparison](https://github.com/eliottcassidy2000/math/commit/09a8528fadd4bde007f727341559dfc9695433fa) suggests retaining each candidate's lie cost, not just its membership.

For each transcript retain a list Z of words consistent with zero errors and a list O consistent with exactly one. A query sends agreeing Z words to Z and disagreeing Z words to O, then keeps precisely the agreeing old O words. Ask only unused slots. For a candidate slot choose the smallest possible maximum of the two returned state weights; classify each child's Z word with weight max(1,23−depth), each O word with weight 1, and break ties by inventory order. Stop when at most one candidate remains. The weight is a query heuristic, not a claimed certificate of remaining depth by itself. Exhaust the exact binary reply tree from all 20,160 initial words. The replay sees 746,275 nodes, 373,138 leaves and deepest transcript length 21. Every realizable branch terminates with its unique phase. CRT addresses are represented by 31-bit words; the replay checks their count and distinctness.

For the lower bound, pad every shorter branch to q reads if the worst depth is q. For every true phase, the q+1 choices of no lie or one lie at a specified read give distinct padded transcripts, even under adaptivity. Across phases the transcript sets are disjoint since the protocol must decode each. Thus 20,160(q+1)≤2^q, violated at q=18.

## Exact repair-neighborhood proof

Fix one prime's bank and use its 4×4 minimum-distance table. A pair of distinct local phases at the changing prime needs distance 3 if their shared residues match, or 3 minus the other prime's minimum in that residue pair. This is both necessary and sufficient by CRT. After deleting two or three old slots, each pair either needs no repair or demands one or two disagreements on the new slots. Reject immediately if a demand exceeds the number of new slots.

For one added slot, test every raw slot against the remaining demand-one rows. For two, retain only raw slots meeting every demand-two row, group them by their bitset of hits on demand-one rows, and ask whether two masks cover all rows. Each bin keeps up to two raw indices so two distinct slots can share a mask. Old slots not deleted cannot be added again; deleted ones can be reinstated by this check, so the neighborhood includes plain puncturing. At 2521 the quick demand bound leaves 26 of 210 two-deletions and 1,211 of 1,330 three-deletions. At 274177 it leaves 1 of 45, and 69 of 120. No remaining repair succeeds at either prime.

These statements concern phase, not primality. The next fixed-bank avenue is a coordinated trade across both primes or a more distant restart, not another isolated two-slot repair.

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
function run(H,tie){
 let max=0,nodes=0,hard="",leaves=0,atRoot;
 function go(Z,O,mask,d,trace){
  nodes++;
  if(Z.length+O.length<=1){if(d>max){max=d;hard=trace;}leaves++;return;}
  if(mask===0)throw Error("ambiguous");
  let k=-1,best=Infinity,bt=Infinity;const r=Math.max(2,H-d);
  for(let m=mask;m;m&=m-1){
   const c=31-Math.clz32(m&-m),b=1<<c;let z=0,o=0;
   for(const x of Z)z+=+(!!(x&b));for(const x of O)o+=+(!!(x&b));
   const l=(r-1)*(Z.length-z)+z+(O.length-o),h=(r-1)*z+(Z.length-z)+o;
   const val=Math.max(l,h),tv=tie===1?Math.abs(2*z-Z.length):tie===2?Math.abs(2*o-O.length):c;
   if(val<best||(val===best&&tv<bt)){best=val;k=c;bt=tv;}
  }
  if(d===0)atRoot=k;
  const Z0=[],Z1=[],O0=[],O1=[];let b=1<<k;
  for(const x of Z){if(x&b){Z1.push(x);O0.push(x);}else{Z0.push(x);O1.push(x);}}
  for(const x of O)(x&b?O1:O0).push(x);
  if(Z0.length+O0.length)go(Z0,O0,mask^b,d+1,trace+"0");
  if(Z1.length+O1.length)go(Z1,O1,mask^b,d+1,trace+"1");
 }
 go(W,[],0x7fffffff,0,"");return {H,tie,max,nodes,leaves,hard,atRoot};
}

function exact(p,o,L,bank,other){
 const Z=Array.from({length:L},()=>new Uint8Array(p)),sq=new Uint8Array(p);
 for(let x=0;x<p;x++)sq[x*x%p]=1;
 for(let i=0;i<L;i++){const [a,C]=board(p,o,8+i),F=(a*a+1)%p;for(let k=0,x=(a+1)%p;k<p;k++){Z[i][k]=sq[(x*x%p-F+p)%p];if((x+=C)>=p)x-=p;}}
 const P=[],J=[],T=[];
 for(let i=0;i<L;i++)for(let j=i+1;j<L;j++){const t=i%4===j%4?3:3-other[i%4][j%4];if(t>0){P.push(i);J.push(j);T.push(t);}}
 const X=Z.map(row=>bank.reduce((w,k,i)=>w|(row[k]<<i),0));
 const V=[];
 for(let i=0;i<P.length;i++){const f=X[P[i]]^X[J[i]],d=pop(f);if(d<=T[i]+2)V.push([f,d-T[i],P[i],J[i]]);}
 const report=[0,0,0,0],go=(left,i,M)=>{
 if(left){for(let j=i;j<=bank.length-left;j++){const o=go(left-1,j+1,M|(1<<j));if(o)return o;}return null;}
 const need=[[],[],[]],r=pop(M)-1;for(const [v,g,i,j] of V){const z=pop(v&M)-g;if(z>r)return null;if(z>0)need[z].push([i,j]);}
 report[r]++;
 const Q=bank.filter((_,j)=>!(M>>j&1));
 if(r===1){
  outer:for(let k=0;k<p;k++)if(!Q.includes(k)){
   for(const [i,j] of need[1])if(!(Z[i][k]^Z[j][k]))continue outer;
   return [...Q,k];}
 }else{
  const D=need[1],all=(1n<<BigInt(D.length))-1n,S=new Map();
  outer:for(let k=0;k<p;k++)if(!Q.includes(k)){
   for(const [i,j] of need[2])if(!(Z[i][k]^Z[j][k]))continue outer;
   let w=0n;for(let t=0;t<D.length;t++){const [i,j]=D[t];if(Z[i][k]^Z[j][k])w|=1n<<BigInt(t);}
   if(!S.has(w))S.set(w,[k]);else if(S.get(w).length===1)S.get(w).push(k);
  }
  const C=[...S.entries()].sort((a,b)=>a[0]>b[0]?-1:1);
  for(let i=0;i<C.length;i++)for(let j=i;j<C.length;j++){
   if(i===j&&C[i][1].length<2)continue;
   if((C[i][0]|C[j][0])===all)return [...Q,C[i][1][0],C[j][1][+(i===j)]];
  }
 }
 return null;
 };
 let Q=go(2,0,0)||go(3,0,0);
 return {Q,report};
}

const report=run(24,0);
if(report.max!==21||report.nodes!==746275||report.leaves!==373138)throw Error(JSON.stringify(report));
const small=exact(2521,1260,1260,A,dist(274177,128,64,B)),large=exact(274177,128,64,B,dist(2521,1260,1260,A));
if(small.Q||large.Q||String(small.report)!=="0,26,1211,0"||String(large.report)!=="0,1,69,0")throw Error(JSON.stringify({small,large}));
console.log({report,small,large});
```
