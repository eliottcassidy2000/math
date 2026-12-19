# A universal integer bank optimal at the punctured-simplex distance

The [three-erasure bank](https://github.com/eliottcassidy2000/math/blob/d026082cdb3d7ac5b9462480b95357114c6a750f/research/primewise-row-combinations-three-erasures-binary-cutoff.md) attains a binary lower bound while working at every prime. Here is a further exact family. In rank **four**, the minimum integer bank for **four erasures**, if 2 is among the primes, has **eleven rows**, and the same eleven work over Z. Any seven of them generate Z^4. More generally the construction is optimal in rank d≥4 at erasure count 2^(d−1)−4, and uses 2^d−5 rows.

## Construction and all-prime check

Use all nonzero Boolean rows of length d except e_1, e_2, e_1+e_2, and e_3. It suffices to show that every nonzero coefficient vector over each prime field has at least D=2^(d−1)−3 nonzero evaluations on the retained rows.

Before deletion there are at least 2^(d−1) nonzero evaluations: pair the Boolean vertices across any bit with nonzero coefficient and at least one vertex of each pair survives. Removing the zero vertex does not affect this statement. If there were more than 2^(d−1), the four deletions still leave D. It remains to check equality.

In characteristic two, the three rows e_1,e_2,e_1+e_2 cannot all evaluate nonzero. In odd characteristic, choose one nonzero coefficient a. Equality means exactly one endpoint of every pair across its bit is zero. Thus every subset sum of the other coefficients lies in {0,−a}. There is at most one other nonzero coefficient, because two copies of −a would sum to −2a outside this set. A minimum-weight word is therefore either one coordinate or the difference of two coordinates, up to a scalar. Every coordinate has a zero among the four deleted rows. Likewise every pair has equal coordinates on at least one deleted row: for {1,2} use e_3, and otherwise choose e_1 or e_2 outside the pair. Consequently at most three nonzero evaluations are deleted in every case. This proves distance D over every prime, hence spanning over Z after up to D−1 erasures: the surviving full-rank matrix has no prime dividing its maximal-minor gcd.

## Optimality at the same distance

Reducing any proposed integer bank mod 2 gives a dimension-d binary linear code of distance ≥D. For completeness, the binary Griesmer bound follows by induction: outside the support of a minimum-weight word of weight s, the punctured code loses exactly one dimension, and has distance at least ceil(s/2). Indeed for a word not in the minimum word's span, one of that word and its sum with the minimum word has at most floor(s/2) ones on the deleted support and still has total weight at least s. In particular no extra dimension disappears. Summing the inductive distance bounds gives length at least sum_{j=0}^{d−1} ceil(D/2^j). At D=2^(d−1)−3 this equals 2^d−5. In rank four it reads 5+3+2+1=11.

All 330 seven-row subsets in rank four were verified independently via integer minor gcds, not just by testing the first few primes.

```js
console.log((() => {
const J=[1,2,3,4],rows=Array.from({length:15},(_,i)=>i+1).filter(x=>!J.includes(x)).map(x=>[0,1,2,3].map(i=>x>>i&1));const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function det(a){if(a.length===1)return a[0][0];return a[0].reduce((s,x,j)=>s+(-1)**j*x*det(a.slice(1).map(r=>r.filter((_,k)=>j!==k))),0)}
let checks=0;
for(let mask=0;mask<1<<rows.length;mask++){
 const b=rows.filter((_,i)=>mask>>i&1);if(b.length!==7)continue;
 let g=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)for(let l=k+1;l<7;l++)g=gcd(g,det([b[i],b[j],b[k],b[l]]));
 if(g!==1)throw Error(String(mask));checks++;
}
return {checks,rows};
})());
```

This is synthesis of an integer row bank for erasures; it is not a statement about independently specified Frobenius data or a repair for fixed physical rows.
