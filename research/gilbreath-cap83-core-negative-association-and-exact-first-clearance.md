# The 25-site cap-83 core has all-order clearance domination

The [52-pair obstruction graph](https://github.com/eliottcassidy2000/math/blob/160f183cd2b98c9d4e12419e9fa8d4bd52055591/research/gilbreath-cap83-permanent-pair-collision-graph.md) gives a sharp 25-site subset with no bad two-site marginal. In fact its vertex-cover complement has a simultaneous, all-order guarantee: **every subprojection has complete-clearance probability at most the product of its individual clearance probabilities, and hence at most its matched-mean binomial clearance**. This holds under any subset or ordering of subsequent primes. No 26-site projection can guarantee the inequality on every subprojection, because it must contain a persistent bad pair.

The core is
```
15,48,63,69,102,105,117,120,123,132,147,159,183,
189,198,204,207,222,228,237,258,288,294,300,303.
```
Endpoint-blocked residues are allowed in this argument; they merely give zero chance of deleting that site at that prime. What the core lacks is a legal bucket shared by two of its sites.

## Why the absence of shared buckets suffices

Each prime's hit indicators on the core form a categorical vector: at most one is one. This vector is negatively associated, meaning for increasing functions of disjoint groups of its coordinates their covariance is nonpositive. Indeed each function is its value on zero plus a nonnegative increment supported on hits in its own coordinate group. Those increments have product zero. Independent concatenation preserves this property: condition on one vector, apply the property to the other, then apply it to the conditional expectations, which are still increasing on their disjoint coordinate groups. Iteration handles all primes.

For each site, its final deletion indicator is the OR of the hits at that site. These ORs use disjoint coordinate groups, so they preserve negative association. Apply this repeatedly to the product of indicators to get the claimed upper bound on complete clearance. The same reasoning gives a matched-binomial moment-generating-function upper bound for the survivor count, for both signs of the transform parameter: use a product of positive monotone functions in the common direction, then AM–GM on their expectations. In particular the usual Chernoff upper bounds are valid on this core. This is not a claim that its count polynomial has real roots.

## At the first possible clearance cap

Through 223 there are exactly 25 secondary primes. At any smaller cap they cannot clear all 25 core sites, since each kills at most one. At 223 every successful clearance must assign a different prime to each site. Form a 25-by-25 board of forbidden entries: prime p cannot remove site x if x mod p is an endpoint residue. Legal entries correspond to exactly one CRT class choice at their prime. The count is the permanent of the complementary board.

The forbidden board has just 23 entries. If r_k counts k disjoint forbidden entries (no repeated site or prime), inclusion–exclusion gives Σ(−1)^k r_k(25−k)!. The exact result is **5,967,142,467,438,939,476,659,200 classes**. The first clearance probability for this core is about 3.17712·10⁻²⁹, versus 5.14452·10⁻²⁰ from the matched binomial. This roughly billionfold gap is the one-prime-per-site constraint, not just an unequal-marginal effect. The [whole-row cap-223 calculation](https://github.com/eliottcassidy2000/math/blob/af0f7788220a3efc0ae00a9a93974681c7684eae/research/littlewood-gilbreath-cap83-first-clearance-matching.md) instead uses legal double hits to clear the other fourteen sites too.

```js
const A=[15,48,63,69,102,105,117,120,123,132,147,159,183,189,198,204,207,222,228,237,258,288,294,300,303];
const E=[0,30,62,99,137,167,215,245,275,305,335];
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
const P=Array.from({length:252},(_,i)=>84+i).filter(prime);
for(const p of P){
 const H=new Set(E.map(e=>e%p)),V=A.map(x=>x%p).filter(x=>!H.has(x));
 if(new Set(V).size!==V.length)throw Error("shared legal site bucket");
}
const F=P.filter(p=>p<=223).map(p=>A.flatMap((x,i)=>E.some(e=>(x-e)%p===0)?[i]:[])).filter(x=>x.length);
let r=Array(26).fill(0n);
function f(i,b,k){if(i===F.length){r[k]++;return}f(i+1,b,k);
 for(const j of F[i])if(!(b&(1<<j)))f(i+1,b|1<<j,k+1);}
f(0,0,0);
let fac=[1n];for(let j=1;j<=25;j++)fac.push(BigInt(j)*fac[j-1]);
let count=r.reduce((a,c,k)=>a+(k%2?-1n:1n)*c*fac[25-k],0n);
if(P.filter(p=>p<=223).length!==25||r[1]!==23n||count!==5967142467438939476659200n)throw Error("count");
console.log(count.toString());
```

Only the finite CRT wheel is modeled here. No conclusion is drawn about actual prime runs.
