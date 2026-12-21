# Three silent wrong bits cost exactly sixteen in the sparse K4 bank

In the [193-probe strong nine-vertex border](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md), the optimal adaptive cost to recover any of 64 labeled cores despite three silently flipped bits is **16**, or **17** if one announced erasure is also allowed, without any physical probe reread. This extends the [two-lie certificate](https://github.com/eliottcassidy2000/math/blob/13bb807b21684645fc9297efd3f0b22473e1ac59/research/nemenyi-chan-pak-k4-strong-border-one-lie-and-erasures.md#two-silent-wrong-reports), with the same five opening physical probes.

**Lower bound independent of the bank.** Pad any shorter deterministic decision tree to length 15 for counting. Each core can generate exactly 1+15+105+455=576 different transcripts by choosing zero through three lie positions; for a fixed core, the lie-position pattern is uniquely determined by the transcript and the deterministic query sequence. Transcript sets for different cores must be disjoint. Since 64*576=36,864>32,768, fifteen reports cannot suffice. Allowing s announced erasures implies the lower bound 16+s by erasing the first s reports; this note claims attainment for s=0 and s=1.

**Upper certificate.** A state has four disjoint sets of candidate cores, indexed by the number of reports the core must have contradicted. On a reported bit each matching core stays in its layer and each mismatching core advances one layer. Cores leaving the fourth layer are excluded. After the five opening queries, recursively choose only unused physical probes and verify both report branches. A necessary pruning test for r remaining reports is that the sum over layers of the appropriate binomial balls is at most 2^r. The arbitrary masking by those earlier five queries is handled by testing each of their 32 possible report strings. The implemented recursion also accepts an erasure parameter, and explicitly tests every opening erasure position when s=1.

Following Euler's generator, the complete replay visits 55,138 and 861,463 recursion calls for zero and one erasure, respectively, including pruned ones. Unlike classical repetition, none of the 16 queries repeats a physical probe. This is a measurement result within the strong tournament bank; it says nothing about approximate linear exchange or prescribed Hamilton-path counts.

```js
// Euler's replay defines A and the opening list Q.
const data={A:[...A].map(([q,b])=>[q,b.toString()]),Q};
const solve=(data,e,s,budget)=>{
 const A=new Map(data.A.map(([q,b])=>[q,BigInt(b)])),Q=data.Q,full=(1n<<64n)-1n,probes=[...A],wt=x=>{let k=0;for(;x;x&=x-1n)k++;return k;};let nodes=0;
 const B=Array.from({length:budget+1},(_,t)=>{const a=[1];let ch=1;for(let j=1;j<=e;j++){ch=ch*(t-j+1)/j;a[j]=a[j-1]+ch;}return a;});
 function step(S,c){return S.map((a,i)=>(a&c)|((S[i-1]??0n)&~c));}
 const score=(S,r)=>S.reduce((v,a,i)=>v+wt(a)*B[r][e-i],0);
 function go(S,U,r,s){
   nodes++;const u=S.reduce((a,b)=>a|b,0n);if(!(u&(u-1n)))return true;
   if(r<=s||score(S,r-s)>2**(r-s))return false;
   const seen=new Set(),L=[];
   for(const [q,b] of probes){if(U.includes(q))continue;const c=b&u,d=u^c;
    if(!c||!d)continue;const m=c<d?c:d;if(seen.has(m))continue;seen.add(m);
    const a=step(S,c),w=step(S,d), p=score(a,r-s-1),v=score(w,r-s-1);
    if(Math.max(p,v)<=2**(r-s-1))L.push({q,a,w,d:Math.abs(p-v)});}
   L.sort((a,b)=>a.d-b.d);
   for(const {q,a,w} of L){const V=[...U,q];if(go(a,V,r-1,s)&&go(w,V,r-1,s)&&(!s||go(S,V,r-1,s-1)))return true;}return false;
 }
 const failures=[];for(let em=0;em<1<<Q.length;em++){const er=wt(BigInt(em));if(er>s)continue;const q=Q.filter((_,i)=>!(em>>i&1));for(let t=0;t<1<<q.length;t++){let S=[full,...Array(e).fill(0n)];
 for(let j=0;j<q.length;j++){let a=A.get(q[j]);S=step(S,t>>j&1?a:full^a);}if(!go(S,Q,budget-Q.length,s-er))failures.push([em,t]);
 }}
 return {nodes,failures};
};
for(const [s,count] of [[0,55138],[1,861463]]){
 const r=solve(data,3,s,16+s);
 if(r.failures.length||r.nodes!==count)throw Error(r);
 console.log(r);
}
```
