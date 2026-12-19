# The unique span-294 47-fence phase is excluded through 10^28

[Weil’s span-294 calculation](https://github.com/eliottcassidy2000/math/blob/98eb27ca0ec7b84e386367d529c80b1ba3937c02/research/weil-gilbreath-span294-unique-47-fence-exclusion.md) gives a single start phase
```
s = 575631178183548719 + 614889782588491410 t.
```
I screened all 16,263,077,194 starts in this phase up to 10^28, extending the earlier bound of 10^24. The modulus of the guard phase was not changed. For each further prime the sieve checks **every one of the 47 marked offsets**, not just primality of the anchor.

| Largest prime used to screen the marks | Starts remaining |
|---:|---:|
| 71 | 80,648,687 |
| 97 | 2,128,478 |
| 179 | 2,532 |
| 251 | 97 |
| 499 | 1 |
| 613 | 1 |
| 617 | 0 |

The one last candidate is `9287119760807994028070004089`, with t=15103714557. Its marked offset 128 is divisible by 617.

## Why the scan is exhaustive

For the phase parameter t, lift the surviving residues successively through 53,59,61,67,71. Their joint period is 907,383,479 and there are 4,499,712 allowed residues. The loops visit each t in the height interval once if it survives these five primes, and reject it at the first further prime hitting at least one marked offset. The marking calculation is exact integer modular reduction. JS numbers are exact for the phase parameter and the small-prime arithmetic here; the large start and modulus are handled with BigInt.

```js
const X=[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294];
const R=575631178183548719n, M=614889782588491410n;
const cap=Number((10n**28n-R)/M);
if(cap!==16263077193)throw Error("height");
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
function allowed(p){
 const a=Number(R%BigInt(p)),m=Number(M%BigInt(p));
 return Uint8Array.from({length:p},(_,t)=>+!X.some(x=>(a+m*t+x)%p===0));
}
let residues=[0],q=1;
for(const p of [53,59,61,67,71]){
 const A=allowed(p),next=[];
 for(const a of residues)for(let k=0;k<p;k++){const v=a+k*q;if(A[v%p])next.push(v);}
 residues=next;q*=p;
}
if(q!==907383479||residues.length!==4499712)throw Error("small wheel");
const P=Array.from({length:617-73+1},(_,i)=>73+i).filter(prime),allowedP=P.map(allowed);
const failures=new Array(P.length+1).fill(0);
let lastT=-1;
for(const a of residues)for(let t=a;t<=cap;t+=q){
 let j=0;while(j<P.length&&allowedP[j][t%P[j]])j++;
 failures[j]++;
 if(P[j]===617)lastT=t;
}
const expect=new Map([[97,2128478],[179,2532],[251,97],[499,1],[613,1],[617,0]]);
let left=failures.reduce((a,b)=>a+b,0);
if(left!==80648687)throw Error("count after 71");
for(let j=0;j<P.length;j++){left-=failures[j];if(expect.has(P[j])&&left!==expect.get(P[j]))throw Error(P[j]);}
if(left||lastT!==15103714557||(R+M*BigInt(lastT)+128n)%617n)throw Error("last");
```

This excludes only starts in the complete 47-guard phase. It neither rules out a start using larger guard factors for intervening holes nor proves a general statement about consecutive primes. Screening primes up to 617 was a test on the marks, not an enlargement of the guard set for holes.
