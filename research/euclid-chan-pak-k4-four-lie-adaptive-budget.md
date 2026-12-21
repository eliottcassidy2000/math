# Four wrong reports in the sparse K4 tournament bank

With four silently flipped readouts, **20 adaptive attempts suffice** to recover the labeled core in the 193 legal strong-border probe bank. The first five physical masks remain Euler's, and there is no physical reread. The universal lower bound is **18**, so this gives the bracket **18–20**, not an exact optimum.

The link to [Cauchy's three-lie result](cauchy-chan-pak-k4-sparse-three-lies-sixteen.md) is the same lie-layer state. The difference at four lies is how the search closes a two-candidate branch: if their remaining lie budgets are u and v, ask u+v+1 distinct probes that distinguish them. A transcript cannot agree with both budgets across all those probes. With s erased reports still permitted, reserve s additional distinct separating probes. Checking available physical probes matters: a pair's two noiseless answers cannot be treated as infinitely repeatable. Evaluating the heavier child first cuts unproductive search without changing the proof.

For the lower bound, any deterministic strategy can be padded to 17 reports. Each of 64 cores then has 3,214 distinct transcripts from zero through four lies. Their sets must be disjoint, but 205,696 exceeds 131,072. This counting argument does not exclude 18 or 19.

## Replay

Prepend [Euler's exact generator](euler-k4-strong-border-six-adaptive-reads.md#replay) for the physical mask map A and opening Q. The following verifies every opening report and recursively certifies both continuations, excluding the physical masks already used. Complement-identical masks are only collapsed locally for choosing the *next* query; they remain available for later use.

```js
// Euler's replay defines A and the opening list Q.
const data={A:[...A].map(([q,b])=>[q,b.toString()]),Q};
const solve=(data,e,s,budget)=>{
 const A=new Map(data.A.map(([q,b])=>[q,BigInt(b)])),Q=data.Q,full=(1n<<64n)-1n,probes=[...A],pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24;},wt=x=>pop(Number(x&0xffffffffn))+pop(Number(x>>32n));let nodes=0;
 const B=Array.from({length:budget+1},(_,t)=>{const a=[1];let ch=1;for(let j=1;j<=e;j++){ch=ch*(t-j+1)/j;a[j]=a[j-1]+ch;}return a;});
 function step(S,c){return S.map((a,i)=>(a&c)|((S[i-1]??0n)&~c));}
 const score=(S,r)=>S.reduce((v,a,i)=>v+wt(a)*B[r][e-i],0);
 function go(S,U,r,s){
   nodes++;const u=S.reduce((a,b)=>a|b,0n);if(!(u&(u-1n)))return true;
   const low=u&-u, high=u^low;
 if (!(high&(high-1n))){
   const need=2*e-S.findIndex(x=>x&low)-S.findIndex(x=>x&high)+1+s;
   return r>=need && probes.reduce((v,[q,b])=>v+(!U.includes(q)&&!!(b&low)!==!!(b&high)?1:0),0)>=need;
 }
 if(r<=s||score(S,r-s)>2**(r-s))return false;
   const seen=new Set(),L=[];
   for(const [q,b] of probes){if(U.includes(q))continue;const c=b&u,d=u^c;
    if(!c||!d)continue;const m=c<d?c:d;if(seen.has(m))continue;seen.add(m);
    const a=step(S,c),w=step(S,d), p=score(a,r-s-1),v=score(w,r-s-1);
    if(Math.max(p,v)<=2**(r-s-1))L.push({q,a:p>=v?a:w,w:p>=v?w:a,d:Math.abs(p-v)});}
   L.sort((a,b)=>a.d-b.d);
   for(const {q,a,w} of L){const V=[...U,q];if(go(a,V,r-1,s)&&go(w,V,r-1,s)&&(!s||go(S,V,r-1,s-1)))return true;}return false;
 }
 const failures=[];for(let em=0;em<1<<Q.length;em++){const er=wt(BigInt(em));if(er>s)continue;const q=Q.filter((_,i)=>!(em>>i&1));for(let t=0;t<1<<q.length;t++){let S=[full,...Array(e).fill(0n)];
 for(let j=0;j<q.length;j++){let a=A.get(q[j]);S=step(S,t>>j&1?a:full^a);}if(!go(S,Q,budget-Q.length,s-er))failures.push([em,t]);
 }}
 return {nodes,failures};
};

const r=solve(data,4,0,20);
if(r.failures.length||r.nodes!==196924)throw Error(JSON.stringify(r));
```
