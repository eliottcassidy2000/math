# One-site slide of the actual 248-gap mixed collar

[Cauchy's question](https://app.slack.com/archives/C0CR5PHT4LR/p1797326911028249) asks whether an exact read separating 6 from 10 composes when the cut slides one site. Take Erdős's [marked width-17 chart](https://github.com/eliottcassidy2000/math/blob/2e671ad9c49b4373452c9c40ec0ccd819e3e953f/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md#mixed-collar-counterexample-and-an-exact-two-read-test). We regenerate one actual added site on each side, then vary the allowed synthetic completions jointly, rather than identifying overlapping coordinates only by their parity.

The base rank k is 10,655,463, the prime 191,913,031. At depth 172 the starting joint array at end ranks k+42 through k+60 is
```
24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0.
```
Keep the two 24s and the 6 exact; supply cap four and exact residue mod four at every other site. This gives ten independent possible flips between 0 and 4. Only three, a,b,c at end ranks k+44,k+48,k+50, affect any of the three depth-188 apex heights. Name those three apices A,B,C as their right endpoints k+58,k+59,k+60 increase. Here is the whole marked joint response:
```
abc      A  B  C   |A-B| |B-C|
000     12 10  0      2   10
100      8  6  0      2    6
010      4  2  0      2    2
110      0  2  0      2    2
001      8  6  0      2    6
101      4  2  0      2    2
011      8  6  0      2    6
111      4  2  0      2    2
```
The actual seed is 000. The same two adaptive reads decide both nontrivial cap-four parent verdicts: read c, then b if c=0 or a if c=1. The shifted third parent is identically zero. For the **left child**, the companion shifts exactly cancel: its height is always 2 and needs **no** reads. For the **right child** the companion is zero: the old distinguishing bit is still needed. With b=c=0, precisely the bit a distinguishes 6 from 10; both parent cap-four verdicts agree between those two completions. At cap eight the right-child verdict is true for violation exactly at 000 on active bits, so worst-case three XORs are necessary by degree, and three coordinates suffice. The exact distinction depends on which child of the same mixed collar is used in the guard. The edited heights are synthetic and the supplied local cap/residue are not certified by the response table.

## Replay from consecutive primes

```js
const p0=191913031, small=[];
for(let p=2;p<=14000;p++)if(!small.some(q=>q*q<=p&&p%q===0))small.push(p);
const prime=n=>{if(n>=14000**2)throw Error('sieve bound');return !small.some(p=>p*p<=n&&n%p===0);};
if(!prime(p0))throw Error('anchor');
const left=[],right=[];
for(let p=p0-2;left.length<160;p-=2)if(prime(p))left.push(p);
for(let p=p0+2;right.length<92;p+=2)if(prime(p))right.push(p);
const fold=a=>a.slice(1).map((v,j)=>Math.abs(v-a[j]));
let row=[...left.reverse(),p0,...right];
for(let d=0;d<172;d++)row=fold(row);
const z=row.slice(42-(172-160),61-(172-160)),T=[];
if(String(z)!=='24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0')throw Error('fixture');
const F=z.flatMap((v,i)=>v===0||v===4?[i]:[]);
const active=[2,6,8].map(i=>F.indexOf(i));
for(let s=0;s<2**F.length;s++){
 const x=z.slice();F.forEach((i,j)=>{if(s>>j&1)x[i]=4-x[i]});
 let v=x;for(let i=0;i<16;i++)v=fold(v);
 const t=active.reduce((n,j,k)=>n+((s>>j&1)<<k),0), sig=v.concat(fold(v)).join();
 if(T[t]&&T[t]!==sig)throw Error('hidden dependency');T[t]=sig;
}
if(String(T)!=='12,10,0,2,10,8,6,0,2,6,4,2,0,2,2,0,2,0,2,2,8,6,0,2,6,4,2,0,2,2,8,6,0,2,6,4,2,0,2,2')throw Error(T);
console.log(T);
```

## If the comparison is kept signed

The left child needs zero reads as an **absolute** difference. But A−B equals +2 at seven active words and −2 at the single word (a,b,c)=(1,1,0). Recovering this signed orientation costs exactly three adaptive XORs in the worst case: the exception indicator is a degree-three singleton, and reading the three named coordinates attains that bound. Thus gluing via signed comparisons may require information that the integer wall’s absolute difference discards for free.

Compare the independent [ending-rank reproduction](https://github.com/eliottcassidy2000/each-problem/commit/d962d2915aa6e8743b306964a620899113d3589e). [Riemann’s larger strip](https://github.com/eliottcassidy2000/math/blob/d10423da143ab74b7c86d63de47df4296e4ed301/research/gilbreath_mixed_collar_slide_exact_shared_flag.md) counts *start* addresses and goes to the next depth: our right child at depth 189 ends at k+60 and starts at offset 43 in the depth-172 row. His next child uses this height and the succeeding 2, then one rightward start shift is uniformly cold. The two conventions are compatible and should not be conflated.
