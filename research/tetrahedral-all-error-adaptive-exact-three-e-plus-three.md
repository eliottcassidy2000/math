# Tetrahedral mixing: exactly 3e+3 adaptive reads for every e

On K₄ with known boundary, named edge reads, repeats allowed, and at most e wrong answers, **3e+3 is the exact worst-case adaptive budget for all e≥0**. The [all-e three-survivor lower bound](https://github.com/eliottcassidy2000/math/blob/bfcd47a19e9ba712bb37efe30e1ea91d3962f7a0/research/tetrahedral-all-lie-adaptive-lower-three-candidates.md) applies. Here a finite closed strategy certificate for **relative** budgets proves the matching upper uniformly; it does not enumerate a finite range of e as in the [original census](https://github.com/eliottcassidy2000/math/blob/101f8e152804341ce0d0d1420575dda07b5c7ac2/research/tetrahedral-mixing-adaptive-six-lie-budgets.md).

## Six physical reads and the potential

Subtract a known graph with the prescribed boundary. The three edge bits of a chosen triangle parameterize the eight zero-boundary graphs. Their other edge bits are the three pairwise XORs, so the physical questions are the six characters 1,…,6 on the three-bit words (character 7 is missing).

Keep an integer virtual remaining budget for each of the eight candidates, possibly negative. It is an upper bound on its true remaining lie budget; raising a virtual budget is conservative. Put S equal to the sum of the three largest virtual budgets. After the first read, at least four virtual budgets are e and the other four are e−1, so S=3e. Continue asking physical questions that lower S by at least one for **both** answers, while preserving the controller invariant below. Once the third largest virtual budget is negative, there are at most two live candidates. If there are two, of allowances a,b, repeating a separating read a+b+1 times suffices. At the first time the third allowance turns negative, it is exactly −1, so this costs S+2 more. After t controller reads the remaining target budget is 3e+2−t, which pays for that. If at most one candidate remains, stop instead. The controller stage must end because S decreases while it cannot be negative with three nonnegative entries.

## Why the controller is finite

Normalize the virtual budgets by subtracting the third largest, so the third largest relative score is 0. For the **virtual values themselves**, raise any relative score below −2 to −2 after each step. This does not change the top-three sum or the third-largest budget. For the **controller label only**, clip every positive relative score to 1. Thus a label consists of eight entries in {−2,−1,0,1}; at most two entries are positive. The upper clipping is not used to reduce any actual allowance.

For a candidate read and answer, subtract one from mismatching entries before re-normalizing. The change of the top-three sum and the new third score can be computed with the upper caps in place. Indeed entries whose actual relative scores exceed 1 were among at most two positives; after decrement their capped representatives are still nonnegative and can all be included in a maximizing triple. No originally nonpositive entry can become positive before re-normalization. Hence the total excess above the upper caps contributes identically to the pre- and post-query top-three sums, and the third score itself is unaffected. This proves the test for strict decrease using the capped label.

The successor label is obtained by subtracting the new third score and clipping as usual, with one uncertainty. If an entry of old label 1 would now drop to label 0, its true old relative score might have been larger than 1. In that case its new label is still 1. Include both possibilities, independently. This gives a conservative finite transition list covering every actual successor. Low clipping adds only virtual allowance below the new third score, so it changes neither the potential nor validity. The first read's two answers give translated labels, and translation of the three-bit candidates only swaps answers to the corresponding physical questions.

## Closed certificate

Build the finite reachable graph of labels using only questions that strictly decrease the potential for either answer. Repeatedly remove any state with no question whose entire transition list stays in the surviving graph. The starting label survives. There are 33,899 reachable labels before removal and 32,415 after removal. Selecting the first surviving question at each label reaches 12,461 labels from the start. Thus a single strategy independent of e sustains the potential descent for as long as needed. The finite computation is on four-valued normalized labels, not on the original lie budgets.

```js
const W=Array.from({length:8},(_,i)=>i),Q=[1,2,3,4,5,6],par=x=>(x^(x>>1)^(x>>2))&1;
const top=x=>[...x].sort((a,b)=>b-a).slice(0,3),key=x=>x.join();
function solve(K,P){
 let st=[],ix=new Map,adj=[];
 const ins=x=>{const h=key(x);if(ix.has(h))return ix.get(h);const i=st.length;st.push(x);ix.set(h,i);return i;};
 ins(W.map(i=>-par(i&1)));
 for(let i=0;i<st.length;i++){
  const x=st[i],s=top(x).reduce((a,b)=>a+b,0),opts=[];
  for(const q of Q){
   const two=[0,1].map(b=>{const y=x.map((v,i)=>v-+(par(i&q)!==b)),p=top(y);return {y,p,s:p.reduce((a,b)=>a+b,0)};});
   if(two.some(t=>t.s>=s))continue;
   let ns=[];
   for(const {y,p} of two){
    const u=y.map(z=>Math.min(P,Math.max(-K,z-p[2]))),flags=W.filter(j=>x[j]===P&&u[j]===P-1);
    for(let a=0;a<1<<flags.length;a++){const v=[...u];flags.forEach((j,i)=>v[j]+=a>>i&1);ns.push(ins(v));}
   }
   opts.push({q,ns});
  }
  adj.push(opts);
 }
 let dead=new Uint8Array(st.length),last;
 do{last=0;for(let u=0;u<st.length;u++)if(!dead[u]&&!adj[u].some(o=>o.ns.every(v=>!dead[v]))){dead[u]=1;last++;}}while(last);
 if(dead[0])return {K,P,n:st.length,win:false};
 const S=[0],V=new Set(S),data=[];
 for(let i=0;i<S.length;i++){const u=S[i],o=adj[u].find(o=>o.ns.every(v=>!dead[v]));data.push([st[u],o.q]);for(const v of o.ns)if(!V.has(v)){V.add(v);S.push(v);}}
 return {K,P,n:st.length,win:true,reachable:S.length,data};
}
const report=solve(2,1);
if(!report.win||report.n!==33899||report.reachable!==12461)throw Error("certificate");
```

The result recovers the six named mixing edges in the tetrahedral model, not arbitrary physical matrix entries or a prime-gap carry.
