# Sharp 68 fixed and 36 adaptive bits for the one-extra-site Gilbreath model

These sharpen the [upper bounds](https://github.com/eliottcassidy2000/math/blob/e86235c4f1a6f8dfac0115e7100c1372c4e8c318/research/hadamard-gilbreath-allow-one-more-site-save-attempted-bits.md) in the **individual veto** model only. Full joint CRT consistency is not included. The charge is ceil(log2 m) for each attempted residue, with one flagged physical erasure, no physical rereads, and the planted actual transcript.

## Exact overlap search

Reconstruct G from [Weil's fixture](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) through its definition. The 29 overlap sites carry 146 rivals. For each site use each prime's individual-veto mask, discard 2 and irrelevant primes, and enumerate squarefree products <=2^18. Save only the smallest modulus with each identical mask at that site. At the final search use the proved cap 2^18 below.

Two reports cover if their masks union to all 146. For fixed width <=28, search triples on distinct sites with all three pairs covering. Minimum 28. In the minimum-representative mask list, the only optimal triples are:
    435679 mod31, 435733 mod7871, 435763 mod799 or mod893.
This is not a count of all literal choices.

For adaptive three attempts first pick a report A. If it is erased, the best remaining pair is the minimum-width distinct-site cover ignoring A's site. A single remaining full report may instead suffice: compute the minimum including this case. If A survives and is not full, a second read must cover with A; if erased, a third distinct site must cover with A. Thus use the two cheapest distinct partners. If A is full, that branch stops immediately. Add A's width to the maximum of its two branch costs. Minimum 20, with a representative starting at 435679 mod19 or mod31. The 19-start continuation is in Hadamard's note.

The smallest overlap cover by a pair costs 10 bits, exhaustively read off below: any pair beating 10 has both widths below 10, so the cap suffices to prove that lower bound without circularity. Removing any report from a 28-bit fixed triple must leave a cover, so every width is at most 18. On a competing adaptive branch every width is at most 18 as well: any width above 18 consumed after another report already exceeds 20, and erasing an opening width above 18 requires at least one further width-2 attempt. Moduli 2 and powers thereof give no veto. A zero-mask read can be discarded, since on the planted transcript it contributes nothing and a strategy may simulate its successful branch instead.

## From overlap to total costs

Eight isolated components require two fixed sites each. If three sites go to the overlap, those sixteen sites cost at least 40, giving 68. If only two go to the overlap, they cost at least 33. At most one isolated component can then have a third site, and the maximum saving is two bits: five components already cost 4, the others cost 6,6,8, and three distinct nontrivial reports cost at least 6. So that option costs at least 71.

For feedback, on a branch with the erasure in the overlap, the eight isolated successes cost at least 16, and their replies cannot remove any overlap rival. Interleaving only selects a deterministic overlap schedule on this planted transcript and cannot evade the three-overlap-attempt budget. The 20-bit minimum is forced on an erasure branch (the no-erasure cost on a given schedule is weakly dominated by its erased-follow-up branch; if first succeeds and is full, erasing first also dominates). Thus 36 is sharp for eleven attempts. These are finite-fixture results; no claim about consecutive primes beyond this certificate follows.

## Exact replay from G

```js
const H=G.filter(g=>g.p===435817||g.p===435859);
const X=[...new Set(H.flatMap(g=>g.S))], F=(1n<<146n)-1n;
const L=2**18, spf=new Uint32Array(600000), E=[];
for(let p=2;p<spf.length;p++) if(!spf[p])
 for(let t=p;t<spf.length;t+=p) if(!spf[t]) spf[t]=p;
for(const [i,x] of X.entries()){
 const pm=new Map(), by=new Map(); let k=0;
 for(const {S,C} of H){const h=S.indexOf(x);for(const c of C){
  if(h>=0)for(const t of c){const y=x+t-c[h];
   for(let n=y;n>1;){const p=spf[n];if(!p)throw Error("range");
    if(p>2&&p<y&&p<=L)pm.set(p,(pm.get(p)??0n)|(1n<<BigInt(k)));
    do{n/=p}while(n%p===0);
   }} k++;
 }} if(k!==146)throw Error("rival count");
 const a=[...pm].sort((a,b)=>a[0]-b[0]);
 function visit(j,m,z){if(z&&(!by.has(z)||by.get(z)>m))by.set(z,m);
  for(let l=j;l<a.length&&m*a[l][0]<=L;l++)visit(l+1,m*a[l][0],z|a[l][1]);}
 visit(0,1,0n);
 for(const [z,m] of by) E.push({i,x,m,z,w:Math.ceil(Math.log2(m))});
}
E.sort((a,b)=>a.w-b.w||a.m-b.m);
if(X.length!==29||E.length!==3674)throw Error("mask census");
const cover=(a,b)=>(a.z|b.z)===F;
const P=Array.from(X,()=>X.map(()=>Infinity));let pairMin=Infinity;
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 const a=E[i],b=E[j];if(a.i!==b.i&&cover(a,b)){
  const w=a.w+b.w;pairMin=Math.min(pairMin,w);P[a.i][b.i]=P[b.i][a.i]=Math.min(P[a.i][b.i],w);
 }}
let fixed=Infinity,nFixed=0;
for(let i=0;i<E.length;i++){const a=E[i];if(3*a.w>28)break;
 for(let j=i+1;j<E.length;j++){const b=E[j];if(a.w+2*b.w>28)break;
  if(a.i===b.i||!cover(a,b))continue;
  for(let k=j+1;k<E.length;k++){const c=E[k],w=a.w+b.w+c.w;if(w>28)break;
   if(c.i!==a.i&&c.i!==b.i&&cover(a,c)&&cover(b,c)){
    if(w<fixed){fixed=w;nFixed=0;}if(w===fixed)nFixed++;
 }}}}
let adapt=Infinity,nStarts=0;
for(const a of E){if(a.w>=20)break;
 let x=Infinity;for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)
  if(i!==a.i&&j!==a.i)x=Math.min(x,P[i][j]);
 for(const b of E)if(b.i!==a.i&&b.z===F)x=Math.min(x,b.w);
 let y=a.z===F?0:Infinity;
 if(y){const seen=new Set();let s=0;
  for(const b of E)if(a.i!==b.i&&!seen.has(b.i)&&cover(a,b)){
   seen.add(b.i);s+=b.w;if(seen.size===2){y=s;break;}
 }}
 const w=a.w+Math.max(x,y);if(w<adapt){adapt=w;nStarts=0;}if(w===adapt)nStarts++;
}
if(String([pairMin,fixed,nFixed,adapt,nStarts])!=="10,28,2,20,2")throw Error("optima");
```
