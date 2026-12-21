# Four reset histories: exact union law and limiting site gain

Reduce [Euler's four-bit CRT overlap recursion](https://github.com/eliottcassidy2000/math/blob/b56572c5932a68cc07228cb64e5c2ec808d26612/research/euler-wheel1155-four-history-crt-site-law.md) to five counters and a closed tail law. Fix core residue 1066 modulo 1155 as in that note. In order 1324, 3324, 2424, 2154, the four 23-position retained unions are obtained from the **same** 24-position set by respectively deleting -24, -20, -18, -12 (physical offsets relative to the core). Thus the union of any two marked position sets is already the entire 24-position set. At a physical site, admissibility of any two histories implies admissibility of all four, on every wheel. Exactly two or three histories can never coexist there, not just through 29.

Write S_i for the sites accepting history i and J for the sites accepting all four. Then the number of sites accepting at least one is exactly N = sum_i S_i - 3J, and the four singleton counts are S_i-J. Each counter is the product over new primes of the number of residues not hit by the corresponding position set, by CRT. This replaces the mask recursion even when hundreds of primes are added.

In a primorial wheel through y ≥ 47, 2154 remains the best single history. Relative to its count S_4, the individual counts are exactly
```
1125/1664, 675/1064, 5625/7904, 1.
```
In the same units the fully shared count is exactly
```
J/S_4 = (25/52) product_{47<p<=y} (p-24)/(p-23).
```
The finite factors are replayed below. Beyond 100 all offsets are distinct mod p since the full support has diameter 100. The remaining primes between 47 and 100 have the same distinctness, checked directly.

Consequently the gain in log base 5 of the number of independent path choices (relative to fixing 2154 everywhere) is precisely
```
N/S_4 = 51449/17024 - (75/52) product_{47<p<=y} (p-24)/(p-23).
```
It increases strictly at every new prime beyond 47 and tends to 51449/17024, about 3.02215, rather than 4. This follows because the logarithm of the product is at most minus the sum of 1/(p-23), which diverges by divergence of the sum of prime reciprocals. The fraction of all usable sites accepting more than one history tends to zero. The counting is for the wheel carrier with a history fixed at each site before the branch varies. It does not equate divisibility survival with consecutive primes.

## Exact replay

```js
const W=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
const H=[[1046,"1324"],[1042,"3324"],[1042,"2424"],[1042,"2154"]];
const U=H.map(([r,h])=>new Set(W.flatMap(w=>{let s=r-1066;return [s,...[...h+w].map(g=>s+=2*+g)];})));
const F=new Set(U.flatMap(x=>[...x]));
const gcd=(a,b)=>b?gcd(b,a%b):a;
const ratio=(a,b)=>{let g=gcd(a,b);return String(a/g)+"/"+String(b/g)};
const C=[-24,-20,-18,-12];
if(F.size!==24||U.some((A,i)=>A.size!==23||A.has(C[i]))||C.some(x=>!F.has(x)))throw Error("four deletions");
let A=Array(5).fill(1n);
const primes=[13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
for(const p of primes){
 const r=[...U,F].map(S=>new Set([...S].map(x=>(x%p+p)%p)).size);
 if(p>47&&r.join()!=="23,23,23,23,24")throw Error("stabilization");
 if(p<=47)A=A.map((t,i)=>t*BigInt(p-r[i]));
 if(A.slice(0,4).some(t=>t>A[3]))throw Error("best history");
}
if(Math.max(...F)-Math.min(...F)!==100)throw Error("diameter");
if(A.slice(0,4).map(a=>ratio(a,A[3])).join()!=="1125/1664,675/1064,5625/7904,1/1")throw Error("ratios");
if(ratio(A[4],A[3])!=="25/52")throw Error("all-overlap ratio");
if(ratio(A.slice(0,4).reduce((a,b)=>a+b,0n),A[3])!=="51449/17024")throw Error("limit");
```
