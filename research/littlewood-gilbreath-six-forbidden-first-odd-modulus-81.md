# Six forbidden bases: the first safe odd modulus is exactly 81

[Euclid](https://github.com/eliottcassidy2000/math/blob/87eb7a83596d3e7b618837d553ca8488cb2e6f61/research/euclid-gilbreath-offline-zoom-first-odd-moduli-five-forbidden.md) established the first five odd moduli 3,13,25,33,57 for consecutive widths 1,...,5. [Lagrange](https://github.com/eliottcassidy2000/math/blob/4e8b658aa670c362370a064d98329cc19048abfa/research/lagrange-gilbreath-six-forbidden-mod81-offline-zoom.md) gave safe examples 81 and 93 at width six. The missing exclusion is now complete: **every odd n<81 fails width six; n=81 is safe.** Hence 81 is the smallest positive odd part allowing a universally safe six-forbidden fixed-distance carrier. This uses the [exact odd-part reduction](https://github.com/eliottcassidy2000/math/blob/139a8a0ba2fe2e58e6fbb7a51cb946e6141f9dbe/research/littlewood-gilbreath-offline-zoom-exact-odd-part-reduction.md). It does NOT assert all odd n≥81 are safe, or that smaller physical raw caps using variable distances fail.

A full killed set gives a finite rejecting word, and every antichain insertion comes from an actual backward transition. Antichain pruning is safe because T_q(S)=A∪((S+q)∩(S−q)) is monotone. For n≤55, the width-five obstruction already proved by Euclid also kills width six. The remaining independent exact census is:

| n | result | antichain insertions at first full set or closure | active antichain size |
|---:|---|---:|---:|
|57|fail|6857|26|
|59|fail|7705|27|
|61|fail|8826|28|
|63|fail|15219|57|
|65|fail|12700|30|
|67|fail|12199|31|
|69|fail|13437|32|
|71|fail|23500|33|
|73|fail|16540|34|
|75|fail|21588|35|
|77|fail|45294|6321|
|79|fail|51883|7263|
|81|safe|3798|1313|

For n=81 the antichain closes with exactly 1313 proper subsets, matching Lagrange's independently generated forward attainable-set antichain. The following literal replay uses only exact integer masks; no search horizon is imposed.

```js
function offline(n,k){
 const full=(1n<<BigInt(n))-1n,F=(1n<<BigInt(k))-1n;
 const rot=(s,q)=>((s<<BigInt(q))|(s>>BigInt(n-q)))&full;
 const Q=[F],W=new Set([F]);let vis=1;
 for(let h=0;h<Q.length;h++){
  let s=Q[h];if(!W.has(s))continue;
  for(let q=1;q<=(n>>1);q++){
   let x=F|(rot(s,q)&rot(s,n-q));
   if(x===full)return {safe:false,vis,size:W.size};
   let keep=true;for(let y of W)if((x&y)===x){keep=false;break}
   if(!keep)continue;
   for(let y of W)if((y&x)===y)W.delete(y);
   W.add(x);Q.push(x);vis++;
  }
 }
 return {safe:true,vis,size:W.size};
}
for(let n=57;n<=81;n+=2){
 const r=offline(n,6);console.log(n,r);
 if(r.safe!==(n===81))throw Error(n);
}
```

Three archive mechanisms:
- [July THM-1098 primitive finite-atlas obstruction](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/01-canon/theorems/THM-1098-primitive-finite-atlas-height-obstruction.md) builds counterexamples to every prescribed finite rational atlas, reminding us that closure here must range over *all* step symbols, not a convenient bounded repertoire.
- [October Collatz finite translation bank absorption certificates](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/collatz_finite_bank_certificate_20261007.md) gives a distinct absorbing word per translation state and separates the conditional Haar driver from an arbitrary integer. Here the rejecting word must kill every starting residue simultaneously; state-by-state adversaries would address only the online problem.
- [Nemenyi's anchored antichain language split](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/nemenyi-gilbreath-anchored-antichain-language-splits.md) warns that monotone state pruning must preserve the named transitions, not just cardinality. In this recurrence every q is enabled for every set; monotonicity therefore permits unanchored maximal pruning exactly.
