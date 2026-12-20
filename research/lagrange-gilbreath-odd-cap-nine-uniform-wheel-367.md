# The odd cap-nine gap alphabet has uniform wheel ceiling 367

Adding gap 18 to {2,6,10,14} [breaks the four-step integer Rule 90 reduction](https://github.com/eliottcassidy2000/math/blob/ee4146fc2468058ac7944bf73e83177902365d0d/research/riemann-gilbreath-odd-cap-nine-integer-rule90-break.md). Independently of cooling, **every actual consecutive-prime run using only {2,6,10,14,18} has at most 367 gaps**, at any height. This contrasts with the supplied finite-height estimates for other cap-nine problems, which bound positive multiples in a difference row, not runs in this odd alphabet.

Write prime sites as 2j+1. The steps on j are {1,3,5,7,9}. On the fixed wheel 3·5·7·11=1155 there is a cyclic path: start at j=0 and follow the following 165 steps (each character is a half-gap). They sum to 1155 and every vertex avoids the blocked residue (p−1)/2 at each wheel prime.

    957599739579579599399757579579597959739579579597599759973579993599739579579597599759379597597995759919579597599939975379597599739579939597599759975997357999339579579

Adding 13 changes the qualitative behavior. On the base wheel M=15015, indices 4720 through 4728 are blocked, and this nine-index barrier repeats each period. No step can jump across. Therefore the full path lies in one period cut from 4729 onward. For each further prime q, enumerate the blocked class of local j in that cut. The different translates of a period give exactly one tuple of blocked residues, and CRT guarantees all tuples occur in the periodic wheel. Preserving named residues is the same mechanism as the [cap-seven fixed-wheel graph](https://github.com/eliottcassidy2000/abstract-structures/blob/2be7471719fa8832df3dd094f4ea4321d2612a4a/abstract-concepts/gauss-periodic-wheel-directed-cycle-test.md), but the first finite wheel is different.

On each residue tuple compute the maximum path ending at every allowed index by looking back at the five allowed distances. An allowed index with no predecessor has length zero. The exact results are:

| Primes applied through | Cut phases | Maximum gaps | Phases attaining the maximum |
|---:|---:|---:|---:|
| 13 | 1 | 945 | 1 |
| 17 | 17 | 639 | 2 |
| 19 | 323 | 479 | 2 |
| 23 | 7,429 | 367 | 2 |

The traceback for one maximizing phase at 23 starts at local j=11345 with blocked residues (1,14,0) at (17,19,23) and spans 1723 half-units. The witness shown by the replay does not pass 29, so 367 is sharp only for the stated wheel and is an upper bound for actual runs, not an admissible all-prime maximum. For actual starts ≤23 the longest run has three gaps by direct enumeration over the required prefix. As a separate check, through 5,000,000 starts the exact maximum is 14, attained at 521–613, 4201–4289, and 819583–819739; the first and last use 18.

## Replay

```js
const out=(()=>{
const base=[3,5,7,11,13],M=15015,G=[1,3,5,7,9],A=new Uint8Array(M);A.fill(1);
for(const p of base)for(let j=(p-1)/2;j<M;j+=p)A[j]=0;
let cut=0,run=0;for(let i=0;i<M;i++)if(A[i])run=0;else if(++run===9){cut=i+1;break;}
if(cut!==4729)throw Error("cut");
const X=Array.from({length:M},(_,i)=>i+cut).filter(i=>A[i%M]);
const D=new Int16Array(M), V=new Uint8Array(M);
const summaries=[];
for(const Q of [[],[17],[17,19],[17,19,23]]){
 let best=0,winners=0,phases=0,maxResidue=null,maxEnd=0, winningD=null;
 function scan(R) {
   phases++;V.fill(0);
   for(const x of X){let yes=true;for(let k=0;k<Q.length;k++)if(x%Q[k]===R[k]){yes=false;break;}if(yes)V[x-cut]=1;}
   D.fill(-1);let max=0,end=0;
   for(let i=0;i<M;i++)if(V[i]){
     let z=-1;for(let k=0;k<5;k++){const g=G[k];if(i>=g&&D[i-g]>z)z=D[i-g];}
     D[i]=z+1;if(D[i]>max){end=i;max=D[i];}
   }
   if(max>best){best=max;winners=0;maxResidue=R.slice();maxEnd=end;winningD=D.slice();}
   if(max===best)winners++;
 }
 function recur(R){if(R.length===Q.length){scan(R);return;}for(let q=0;q<Q[R.length];q++)recur([...R,q]);}
 recur([]);
 let end=maxEnd,steps=[];
 while(winningD[end]>0){const g=G.find(g=>end>=g&&winningD[end-g]===winningD[end]-1);steps.push(g);end-=g;}
 summaries.push({Q,best,winners,phases,maxResidue,start:end+cut,span:maxEnd-end,steps:steps.reverse().join("")});
}
return summaries;
})();
if(String(out.map(o=>o.best))!=="945,639,479,367"||
   String(out.map(o=>o.winners))!=="1,2,2,2")throw Error("wheel");
let x=0,count=0;
for(const a of "957599739579579599399757579579597959739579579597599759973579993599739579579597599759379597597995759919579597599939975379597599739579939597599759975997357999339579579"){
 x+=+a;count++;
 if([3,5,7,11].some(p=>(2*x+1)%p===0))throw Error("cycle");
}
if(x!==1155||count!==165)throw Error("cycle length");
const scan=(()=>{
const N=5000000,C=new Uint8Array(N+18*368+1);for(let p=2;p*p<C.length;p++)if(!C[p])for(let j=p*p;j<C.length;j+=p)C[j]=1;const G=new Set([2,6,10,14,18]);let prev=2,run=0,st=0,max=0,starts=[],small=0;
for(let p=3;p<C.length;p+=2)if(!C[p]){if(G.has(p-prev)){if(!run)st=prev;run++;if(st<=23)small=Math.max(small,run);if(st<=N){if(run>max){max=run;starts=[];}if(run===max)starts.push([st,p]);}}else run=0;prev=p;}
return {small,max,starts};
})();
if(JSON.stringify(scan)!=='{"small":3,"max":14,"starts":[[521,613],[4201,4289],[819583,819739]]}')throw Error("actual scan");
```
