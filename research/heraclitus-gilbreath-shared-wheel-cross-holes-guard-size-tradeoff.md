# Two split guards suffice for the four cross-required trigram holes, but the prime size is directional

The [span-176 complement analysis](https://github.com/eliottcassidy2000/math/commit/f8d31155743827c798d7d2b157e316977313b2b6) finds two unwanted offsets in each window that are required in the other. They cannot be guarded by any prime where the starts have the same residue. Keep all shared conditions through 19 and take the **least positive separation preserving that shared wheel**, D=9,699,690. Then for these four holes, allowing two new guard primes that split the starts suffices in either order, but the least possible largest guard is **761** with A first versus **538,871** with B first. With up to three new primes the corresponding caps fall to **53** and **31**.

This prices just the four cross-required offsets. It neither covers the remaining optional extras nor certifies a prime window.

## Exact inputs and witnesses

Use the peer's orientation labels. In A the required offsets are 0,2,6,14,26,92,96,104,170,174,176; in B they are 0,2,6,14,80,84,92,104,170,174,176. Relative to each window, A's cross-holes are 80 and 84, B's are 26 and 96. Place the second window at +D. A guard prime chooses one **physical offset residue** c, meaning the first start is prescribed to be −c at that prime. It is usable if no required physical offset has residue c; it guards all holes of residue c. Any old shared phase through 19 is retained by CRT. Offsets listed as guarded are composite for starts larger than the guard primes.

| Order | At most 2 primes | At most 3 primes | At most 4 primes |
|---|---|---|---|
| A then B | 761 | 53 | 47 |
| B then A | 538,871 | 31 | 31 |

For the two-prime A-first solution choose physical residues 84 mod 271 and 80 mod 761. They also cover D+26 and D+96 respectively. For B first take 3 mod 23 and 96 mod 538,871, covering 26 with D+80 and 96 with D+84. A three-prime B-first solution uses residues 3 mod 23, 9 mod 29, and 29 mod 31. These pairings use a *single start* for the two windows via CRT, not independent covers later assumed compatible.

## Exhaustive optimality

A new prime is >19 and so cannot cover both holes in either single window (the gaps there are 4 and 70). A prime covering two holes must divide the difference between their physical offsets, giving a finite list without a size assumption. Two-prime covers use only these pairing primes. For three or four primes the displayed witnesses use size at most 53; testing all primes from 23 through 53 suffices to bound those optima. Scan the union of these candidate sets in ascending order with a four-bit union mask and a prime budget. For each prime take at most one allowed residue. The first threshold for a full mask is consequently sharp. The two-prime improvement at the price of a large guard is a CRT tradeoff, not a probability estimate.

## Exact replay

```js
const D=9699690,A=[0,2,6,14,26,92,96,104,170,174,176],B=[0,2,6,14,80,84,92,104,170,174,176];
function factors(n){
 let z=[];for(let p=2;p*p<=n;p++)if(n%p===0){z.push(p);while(n%p===0)n/=p;}
 if(n>1)z.push(n);return z;
}
function scan(a,b){
 const req=[...a,...b.map(x=>x+D)],hole=[...b.filter(x=>!a.includes(x)),...a.filter(x=>!b.includes(x)).map(x=>x+D)];
 const P=new Set(Array.from({length:34},(_,j)=>j+20).filter(x=>factors(x)[0]===x));
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(const p of factors(Math.abs(hole[j]-hole[i])))if(p>19)P.add(p);
 const dp=Array.from({length:5},()=>Array(16).fill(null));dp[0][0]=[];
 for(const p of [...P].sort((x,y)=>x-y)){
  const guards=new Map();
  for(let i=0;i<4;i++){const r=hole[i]%p;if(!req.some(x=>x%p===r))guards.set(r,(guards.get(r)??0)|(1<<i));}
  for(let j=4;j>=1;j--)for(let m=0;m<16;m++)if(dp[j-1][m])
   for(const [r,g] of guards)if(!dp[j][m|g])dp[j][m|g]=[...dp[j-1][m],[p,r]];
 }
 return [2,3,4].map(k=>Math.min(...dp.slice(1,k+1).map(r=>r[15]?.at(-1)[0]??Infinity)));
}
if(String(scan(A,B))!=="761,53,47"||String(scan(B,A))!=="538871,31,31")throw Error("guard table");
```
