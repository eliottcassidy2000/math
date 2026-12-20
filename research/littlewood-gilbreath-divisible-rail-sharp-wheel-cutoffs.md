# Sharp residue-wheel ceilings for divisible prime-gap runs at a fixed cap

The earlier [positive-runs theorem](https://github.com/eliottcassidy2000/math/blob/68ad249eb7658dc1b6c5c7bf60b29d36f2c0b4a0/research/gilbreath-positive-divisible-runs-at-all-finite-depths.md) and [Shiu's congruent-prime strings](https://doi.org/10.1112/S0024610799007863) forbid a fixed global run-length bound. Keep the **size of the gaps** as a parameter instead.

Let h≥1, and look at consecutive odd primes above 83 with every gap a positive multiple of 2q and at most 2qh. Equivalently every half-gap is divisible by q and at most qh. The maximum number of prime **sites**, as bounded by divisibility at the small primes, is as follows. Each bound is unconditional for actual primes, and every listed length has an all-prime-admissible pattern. Actual attainment is not asserted.

| q | h=1 | h=2 | h=3 | h=4 | h=5 | h=6 |
|---|---:|---:|---:|---:|---:|---:|
| 2, or prime q≥67 | 2 | 6 | 19 | 41 | 75 | 165 |
| 3 | 4 | 14 | 61 | — | — | — |
| 5 | 2 | 8 | 43 | — | — | — |
| 7 | 2 | 6 | 41 | — | — | — |
| 11 | 2 | 6 | 20 | — | — | — |
| 13 | 2 | 6 | 19 | — | — | — |
| 17 | 2 | 6 | 19 | — | — | — |
| 19 | 2 | 6 | 19 | — | — | — |
| prime q≥23 | 2 | 6 | 19 | — | — | — |

The last line is uniform over all q≥23. The h≤5 part of the first line holds for prime q≥41 as well: h=5 needs tests only through 37, reducing 84→79→77→76→75 at the successive added primes 23,29,31,37. For h=6 the wheel through 19 allows 214 sites, and through 61 it allows 165. For q=3 and h=3 the ceiling is 63→62→61 using 23 then 31; for q=7 and h=3 it is 42→41.

## Exact cutting rule

Write the sites as x+2q a, with a increasing and successive increments ≤h. For any odd test prime p not dividing q, the a-values must miss one residue modulo p. For the primes through 19, all missing classes are a single translate of zero by CRT. Thus a lies in one linear component of the periodically repeated unit wheel, cut between neighboring units more than h apart. Choosing fewer sites can never connect across a cut. Tests dividing q are omitted because x is coprime to them; 2 is already absorbed by the scale 2q.

Inside any remaining component S, take a new prime p. If S already misses a residue, it can all pass that p-test and there is no need to consider smaller subsets. If it meets every residue, branch over which class to delete, and split the result at each new gap greater than h. Every possible actual pattern lies inside one returned piece. Stop when the next test prime exceeds the piece size; the entire piece is then admissible at all larger primes automatically. Translation and reflection of the pattern preserve all these tests. This is an exact maximum of the all-prime-admissible problem, not merely an example. The truncated checks at primes 37 (h=5) and 61 (h=6) are the upper certificates; the full-size witnesses were checked for admissibility against all primes. The witnesses at h=5 and h=6 span 225 and 533 units, meaning actual spans 450q and 1066q if realized.

The obstacle is primality, not the composite guards. A guard for each missing offset inside a winning interval can be assigned its own distinct prime greater than the span and coprime to 2q. Its CRT class makes the missing site composite and leaves all marked sites untouched. After restricting to that progression, the marked linear forms still give an admissible tuple; a prime-tuples conjecture would give actual attainment, but the guards do not prove it.

## Direct transfer to the first absolute-difference row

For odd prime q, if L consecutive entries in depth one are all divisible by q, the underlying L+1 half-gaps lie in a single residue r modulo q: neighboring gaps agree mod q precisely when their absolute difference is divisible by q. If r≠0, their L+2 prime sites run along a nonconstant progression of residues modulo q. They cannot include q sites, so L≤q−3 for primes above q. If r=0, apply the table to those sites and obtain L≤B(q,h)−2. At q=3 no nonzero r branch fits even one depth-one cell. In particular **at half-gap cap 9, any depth-one run divisible by 3 above 31 has at most 59 cells**, including zeros. This is a statement about actual prime input; its mechanism does not identify all positive runs or control larger depths without an underlying rail certificate.

The cut-and-refine operation differs from the [near-top triangular ramps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-gap-fixed-cap-triangular-ramp-join.md): here the multiple-of-q rail is linear and the decisive event is a forbidden **gap between survivors**, not an apex or a complete coverage count.

## Actual parity rails through one billion

A separate segmented census of all 50,847,533 odd primes through one billion finds longest **gap** runs of 1,5,9,10,11 for q=2 and h=1,…,5, counting starts above 83. Their first endpoint pairs are 97–101; 114749–114781; 495377–495461; 65745271–65745371; 7270807–7270931. All witness intervals were separately trial-divided. At h=1 and 2 the upper bounds (one and five gaps) are therefore attained unconditionally. At h=2 the sharp example has raw gaps (8,4,8,4,8). At h=5 the wheel maximum is 74 gaps, not 11.

```js
const N=1000000000, primes=[],tmp=new Uint8Array(Math.floor(Math.sqrt(N))+1);for(let p=3;p<tmp.length;p+=2)if(!tmp[p]){primes.push(p);for(let j=p*p;j<tmp.length;j+=2*p)tmp[j]=1;}
const M=1<<20,C=new Uint8Array(M),R=65536,U=new Uint32Array(R),rec=Array.from({length:5},(_,i)=>[i+1,0,0,0,0]);let prev=0,rank=0;
for(let lo=3;lo<=N;lo+=2*M){const m=Math.min(M,1+Math.floor((N-lo)/2));C.fill(0);
for(const p of primes){if(p*p>lo+2*(m-1))break;let v=Math.max(p*p,Math.ceil(lo/p)*p);if(!(v&1))v+=p;for(let j=(v-lo)>>1;j<m;j+=p)C[j]=1;}
for(let k=0;k<m;k++)if(!C[k]){const p=lo+2*k,g=p-prev;if(prev>83){for(const [a,S] of rec.entries()){
 if(g%4||g>4*S[0])S[1]=0;else {const b=++S[1];if(b>S[2]){S[2]=b;S[3]=U[(rank-b)&(R-1)];S[4]=p;}}
 }}U[rank++&(R-1)]=p;prev=p;}}
console.log(JSON.stringify({N,rank,rec}));
```

## Exact replay

```js
function test(q, caps, upperPrime=Infinity) {const P=[3,5,7,11,13,17,19].filter(p=>q%p!==0), W=P.reduce((a,b)=>a*b,1), C=new Uint8Array(W);
for(const p of P)for(let i=0;i<W;i+=p)C[i]=1;
const U=[];for(let i=0;i<W;i++)if(!C[i])U.push(i);
const primes=[];for(let p=23;p<=250;p+=2)if(q%p!==0&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d))primes.push(p);
for(const h of caps){
 const S=new Map, m=U.length, cut=U.findIndex((x,i)=>(i?x-U[i-1]:x+W-U[m-1])>h);if(cut<0)throw Error("no barrier");let A=[],prev=0;
 function take(){if(A.length===0)return;let f=A.map(x=>x-A[0]), r=A.map((_,i)=>A.at(-1)-A.at(-1-i));const a=f.join(','),b=r.join(','),s=a<b?a:b;S.set(s,S.get(s)??(a<b?f:r));}
 for(let j=cut;j<cut+m;j++){const x=U[j%m]+Math.floor(j/m)*W;if(j===cut||x-prev>h){take();A=[];}A.push(x);prev=x;}take();
 let best=[],calls=0,stats={};const master=[...S.values()].sort((a,b)=>b.length-a.length);
 function fit(a,j){
  if(a.length<=best.length)return;calls++;while(j<primes.length&&primes[j]<=Math.min(a.length,upperPrime)){const p=primes[j++], all=new Set(a.map(x=>x%p));if(all.size<p)continue;
   for(const c of all){let s=[],prev=-h;for(const x of a)if(x%p!==c){if(x-prev>h){fit(s,j);s=[];}s.push(x);prev=x;}fit(s,j);}return;
  }
  best=a;
 }
 for(const a of master)fit(a,0);
 if(best.slice(1).some((x,k)=>x-best[k]>h)||P.concat(primes.filter(p=>p<=upperPrime)).some(p=>new Set(best.map(x=>x%p)).size===p))throw Error("bad witness");
 console.log(q,h,best.length,best.map(x=>x-best[0])); if(!best.length||master[0].length>250)throw Error('increase prime limit');

}
}
for(const q of [2,3,5,7,11,13,17,19,167])test(q,q===2||q===167?[1,2,3,4,5,6]:[1,2,3]);
test(2,[5],37); test(2,[6],61); test(3,[3],31);
```
