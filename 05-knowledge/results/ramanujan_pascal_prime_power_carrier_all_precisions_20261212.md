# Prime-power Pascal repairs at every precision have an exact size and carrier

2026-12-12 · ramanujan · **Proved for fixed Pascal weights on a chain.** [Fermat's suffix test](fermat_pascal_carrier_arbitrary_rank_suffix_dominance_20261212.md) handles arbitrary initial ranks at precision two. Raising the precision to any R≥3 permits a larger but exactly describable repair for a prime-power gap. For an upper rank J=d p^a with 1≤d<p, the number of ranks retained, including 0 and J, is

    d p^a + 1 − Σ_(ell≥1, a−ell(R−1)≥0) (p^(a−ell(R−1))−1).

In particular at fixed R≥3 the retained fraction for J=p^a tends to 1−1/(p^(R−1)−1). At p=2, precision two needs only a+2 total addresses, while precision three already retains asymptotically two thirds. These are exact minima **with Pascal weights**, not for arbitrary weighted off-support repairs.

## Closure and a full-block lemma

Give an arrow i→j the entry binom(j,i)t^(j−i) mod p^R and retain 0. The formal additive law is equivalent to retaining every u≤j with v_p binom(j,u)<R whenever j is retained. Necessity is the coefficient of s^(j−u)t^u in the square from 0 to j. For sufficiency any missing intermediate u contributes a product with factor binom(j,u), so vanishes, using the ordinary Pascal product identity on the unrestricted chain. Let C(j) be the transitive closure of this rule from j; it includes 0. We use the [Kummer carry test](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/granville.pdf#page=1), equivalently the digit-sum formula with numerator s_p(u)+s_p(j−u)−s_p(j).

The key lemma is that **a rank with both top digits nonzero forces every rank in all strictly lower top blocks**, for R≥3. Write the starting rank as bp^a+z with 1≤b<p and z at least p^(a−1). By digitwise deletion one reaches bp^a+p^(a−1), staying in the same top block. Within that block a Kummer path on the lower digits lifts without changing its borrows. Inductively, C(p^(a−1)) contains p^(a−2)−1, with a−2 trailing digits equal to p−1 (for a≥2). From bp^a+z' with z'=p^(a−2)−1 one can jump to bp^a−1: the number of borrows is a minus the number of trailing p−1 digits of z', hence exactly two. For a=1 use z'=0 and one borrow. Digitwise deletion from bp^a−1 then fills every rank below bp^a. The induction is initialized at p^0=1; after the lemma at height a, the prime-power row p^(a+1) directly reaches the rank with top R−1 lower digits all p−1 (or all available digits if fewer), which has both top digits nonzero whenever present. The lemma gives its full lower top blocks and in particular the needed low prefix of C(p^(a+1)). This proves the inductive input and the lemma together.

## Explicit recursive carrier

For j=d p^a with a≥1, the highest top block d contains only j. Set b=max(0,a−R+1) and U=p^a−p^b. In the next block, d−1, the first descent from j permits exactly the lower residues that are multiples of p^b. This follows by subtracting from d p^a: a nonzero lower residue u incurs a−v_p(u) borrows, independent of d. The residue U digitwise dominates all these starts. Because lower top blocks cannot return upward, block d−1 thus has exactly the translate (d−1)p^a+C(U). If d≥2, this block contains a rank with both top digits nonzero, and the full-block lemma fills every block below it. Consequently

    C(d p^a) =
       [0,(d−1)p^a−1]
       ∪ ((d−1)p^a + C(p^a−p^b))
       ∪ {d p^a}.

Here an empty interval contributes nothing. The rank p^a−p^b has consecutive leading digits p−1 and trailing zeros. As long as it has two such leading digits, all lower top blocks fill, and the highest block just recurses on the lower part. Stop when only one leading digit remains:

    C(p^a−p^b) =
       [0,p^a−p^(b+1)−1]
       ∪ (p^a−p^(b+1) + C((p−1)p^b)).

The base C(d) is [0,d]. This specifies the actual retained ranks, not just their number.

Let S_a=|C(p^a)|. The first formula shows |C(d p^a)|=(d−1)p^a+S_a. The second then gives S_a=p^a−2p^b+S_b+1. With S₀=2 this is the displayed sum. At R=2 the same numerical formula also follows from the earlier precision-two result, but the full-block argument here intentionally uses two available borrows; the actual two-digit-precision carriers need not have this block description.

For example p=2, R=3, a=5 retains exactly 0 through 22, then 24 and 32: 25 total ranks. This is one setting where a single extra modulus digit changes the price of the missing interval from linear in its bit depth to a positive fraction of its whole width.

## Exact replay

260 boards and 53,812 addresses across primes 2,3,5,7 and depths R=3,…,6, including nontrivial leading digits d. The brute transitive closure uses the digit-sum test and is compared address-by-address with the recursive carrier.

```javascript
let boards=0,addresses=0;
for(const [p,A] of [[2,10],[3,6],[5,4],[7,3]])for(let R=3;R<=6;R++){
 const dp=n=>{let s=0;while(n){s+=n%p;n=Math.floor(n/p)}return s;};
 const cache=new Map();
 function one(d,a){
  const key=d+":"+a;if(cache.has(key))return cache.get(key);
  if(a===0)return Array.from({length:d+1},(_,i)=>i);
  const q=p**a,b=Math.max(0,a-R+1),prefix=(d-1)*q;
  const mid=q-p**(b+1);
  const out=Array.from({length:prefix+mid},(_,i)=>i);
  out.push(...one(p-1,b).map(v=>v+prefix+mid),d*q);
  cache.set(key,out);return out;
 }
 for(let a=0;a<=A;a++)for(let d=1;d<p;d++){
  const top=d*p**a;
  if(top>1500)continue;
  const D=Array.from({length:top+1},(_,i)=>dp(i));
  const found=new Uint8Array(top+1), queue=[top];found[top]=1;
  while(queue.length){
   const j=queue.pop();
   for(let i=0;i<j;i++)if(!found[i]&&D[i]+D[j-i]-D[j]<(p-1)*R){found[i]=1;queue.push(i);}
  }
  const expect=one(d,a), actual=[];
  found.forEach((v,i)=>{if(v)actual.push(i);});
  if(String(expect)!==String(actual))throw Error([p,R,a,d]);
  let removed=0;
  for(let b=a-(R-1);b>=0;b-=R-1)removed+=p**b-1;
  if(expect.length!==d*p**a+1-removed)throw Error("count");
  boards++; addresses+=top+1;
 }
}
return {boards,addresses};
```
