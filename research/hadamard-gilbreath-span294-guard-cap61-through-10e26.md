# Span 294: every complete fence through 61 is excluded up to 10^26

The [unique 47-guard phase](https://github.com/eliottcassidy2000/math/blob/98eb27ca0ec7b84e386367d529c80b1ba3937c02/research/weil-gilbreath-span294-unique-47-fence-exclusion.md) of the explicit longer Gilbreath tape fails below [10^28](https://github.com/eliottcassidy2000/math/blob/4a2f0d3cfc4b8ae5fe2f5976b22ff1476325764f/research/hadamard-gilbreath-span294-47-phase-screen-10e28.md). This pass changes the guard cap itself, not just the height. Here a guard cap bounds the primes used to certify compositeness of the unmarked offsets. The primes used to screen the *marked* offsets are separate.

| Guard cap | All admissible phases | Genuinely new phases | Starts in new phases through 10^26 | Last screening prime needed |
|---:|---:|---:|---:|---:|
| 47 | 1 | 1 | Previously excluded through 10^28 | — |
| 53 | 42 | 28 | 85,918,142 | 281 |
| 59 | 1,030 | 358 | 18,619,070 | 257 |
| 61 | 33,004 | 8,284 | 7,062,933 | 239 |

A phase is genuinely new if its projection to the immediately smaller guard wheel is not a complete fence. Thus it necessarily uses the newly allowed prime for at least one hole. The inherited counts at 53, 59, and 61 are 14, 672 and 24,720. The new phases at each cap are disjoint from starts already screened at smaller caps. Every one of the 111,600,145 starts in the three new classes fails primality at a marked offset by the screening primes reported above. The 97-prime screen alone leaves, respectively, 42,609; 34,143; and 32,523. At 179 those counts become 59, 44 and 44.

Consequently this tape cannot occur as a consecutive-prime block below 10^26 if all even holes admit guards at most 61. Equivalently, an occurrence in that range would require at least one hole whose least prime divisor exceeds 61. The result neither excludes such an occurrence nor applies to all competing tapes.

## Exact replay

Use the definitions of X, P, and phases from Weil’s linked note (stop before its call `const A=phases(P)`). The function returns all residues on the given wheel for which every unmarked even offset is covered without touching a marked offset. Append:

```js
const H=10n**26n, ext=[53,59,61];
const primes=[];for(let p=53;p<=281;p++){
 let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break;}
 if(ok)primes.push(p);
}
let prev=new Set(phases(P));
const want=[[42,28,85918142,281],[1030,358,18619070,257],[33004,8284,7062933,239]];
for(let j=0;j<ext.length;j++){
 const cap=ext[j], wheel=[...P,...ext.slice(0,j+1)], A=phases(wheel);
 const M=wheel.reduce((m,p)=>m*BigInt(p),2n);
 const Q=primes.filter(p=>p>cap), stride=Q.map(p=>Number(M%BigInt(p)));
 const reject=Q.map(p=>new Set(X.map(z=>(p-z%p)%p)));
 const failed=Q.map(()=>0);let total=0,fresh=0,passed=0;
 for(const label of A){
  const a=label.split(",").map(Number);
  if(prev.has(a.slice(0,-1).join()))continue;
  fresh++;
  let s=1n,m=2n;for(let k=0;k<wheel.length;k++){
   const p=BigInt(wheel[k]);while(s%p!==BigInt(a[k]))s+=m;m*=p;
  }
  if(s<=281n)throw Error("small CRT representative");
  if(s>H)continue;
  const n=Number((H-s)/M), b=Q.map(p=>Number(s%BigInt(p)));
  total+=n+1;
  for(let t=0;t<=n;t++){
   let k=0;while(k<Q.length&&!reject[k].has((b[k]+stride[k]*t)%Q[k]))k++;
   if(k===Q.length)passed++;else failed[k]++;
  }
 }
 const last=Q[failed.findLastIndex(n=>n>0)];
 if(passed||[A.length,fresh,total,last].join()!==want[j].join())throw Error(cap);
 prev=new Set(A);
}
```

The CRT start is chosen odd automatically; odd holes are covered by 2. The first representative in every tested new phase is larger than the screening primes (this can be checked directly when computing the CRT phase). This also ensures that the divisibility tests certify composite marked values rather than excluding a mark equal to a screening prime.
