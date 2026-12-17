# A fourth-order defect-density law at fold 39 on the 7# wheel

In the [sharp four-prime wheel replay](https://github.com/eliottcassidy2000/math/blob/a4ba7440ffa99287fbb8884c8762b928f5fd6661/research/fermat-gilbreath-four-large-primes-sharp-40-and-even-spacing.md), four patterns survive fold 39 but none survives fold 40. Each of the four contributes exactly one exceptional cell, with value 4. For any bank of exactly four distinct odd primes q>99 the **fraction of nonbinary cells at fold 39** is exactly
`2 / product(q−1)`.
This is a natural density along the surviving-site index (finite exceptions for retained sieve primes do not count). It is not a result about consecutive actual primes.

## The four cylinder events

Use the first surviving site of the dependency window as index 0 in its original 7# wheel. A depth-39 cell uses 40 new gaps, hence 41 surviving sites. Audit the first 45 old sites (indices 0..44). For the four exceptional events, start phase and old-site deletions are:

| Phase from old residue 1 | Deleted indices | Integer offsets from the initial site |
|---|---|---|
|20|7,8,9,16|32,38,42,74|
|20|7,8,9,17|32,38,42,78|
|31|28,35,36,37|118,150,154,160|
|31|27,35,36,37|114,150,154,160|

By the cited extremal-pattern replay, a window with at most four deletions has a late failure only from one of the four patterns in that replay. To reindex and count its exceptional cells, evolve each modified block padded with 39 untouched gaps on each side. Only these output cells can differ from the base row; testing the padded block gives one surviving exception per pattern, yielding the four rows above. When there are exactly four deletions in the window, a bad cell must use all four, since up to three lock by fold 36.

All 45 positions are distinct modulo every q>99: they have even differences, and their span is at most 198, less than 2q. For four added primes each bad cell therefore determines a bijection of its four primes with its four deleted sites. Each of the 24 assignments is a single CRT class of starting integers modulo 210 product(q); different assignments or rows are disjoint. Thus the integer density is 96/(210 product(q)), and the site density is (48/210) product(1−1/q). Their quotient gives the claim.

## More primes: exact four-delete contribution and a controlled remainder

For a finite or infinite bank Q of distinct q>99 with sum 1/q finite, put t_q=1/q, and let e_j be the j-th elementary symmetric sum in the t_q. The density of bad starting integers, multiplied by 210, is
`96 * sum_(I subset Q, |I|=4) (product_(q in I) t_q) (product_(q notin I)(1−45t_q)) + R`
with `0 <= R <= 48 * (45)_5 * e_5`. Here (45)_5=45·44·43·42·41. The first term is exact for starts with four total deletions among the first 45 sites, because the four assigned primes hit their designated sites and every other added prime avoids all 45 sites. For the remainder, five distinct deleted sites require five distinct primes. Union bound over the injective assignments and the 48 wheel phases. If fewer than five are deleted the original 45 sites already suffice. If five or more are deleted, the window may extend farther, and the bound deliberately makes no assumption about its continuation.

For infinite Q, truncate and pass to density: disagreement on the first 45 sites due to a tail prime is at most 45 times the tail of the reciprocal sum, since all these sites have offsets at most 198. The property of an actual depth-39 cell for a general starting integer also has a density: it is the limit of finite-window tests, by finite-prime approximation. Up to X, deleting one initial sequence site can change at most 41 starting gap windows when those windows are compared by initial integer site (including the removed start); reinstating a site has the same bound. Hence truncating the prime bank with a tail reciprocal sum ε changes the bad-start density by at most 41ε, ignoring the last fixed 41 sites at X. The reinstated marked primes themselves are a density-zero exception. This makes the coefficient of e₄ universal in the sparse regime: after division by the site density, the bad fraction is `2 e_4 + O(e_5 + e_1 e_4)`, with absolute constants. A sharper gap envelope alone cannot give this coefficient: the [infinite sparse-sieve construction](https://github.com/eliottcassidy2000/math/blob/85945dca93409762fed9ea772075503ace6be753/research/littlewood-gilbreath-sparse-infinite-sieve-arbitrary-local-rows.md) explains why local bad blocks can remain arbitrarily far out despite small density. See [Granville's sieve model](https://arxiv.org/html/2607.04166v3#S2) for the prime-retention convention.

## Compact replay on the four extremal blocks

```js
let g=[2];
for(const p of [3,5,7]){
 let s=1,v=0,b=[];
 for(let j=0;j<p;j++)for(const x of g){v+=x;s=(s+x)%p;if(s){b.push(v);v=0;}}
 g=b;
}
function test(i,H){
 const gap=j=>g[(i+j+96)%48];
 let off=[0];for(let j=-45;j<=55;j++)off.push(off.at(-1)+gap(j));
 const sites=off.map((x,a)=>[a-45,x]).filter(([j])=>!H.includes(j-1));
 let a=sites.slice(1).map((p,j)=>p[1]-sites[j][1]);
 for(let j=0;j<39;j++)a=a.slice(1).map((z,k)=>Math.abs(z-a[k]));
 const hits=[];
 for(let j=0;j<a.length;j++)if(a[j]>2){
   const [s,x]=sites[j];
   const idx=H.map(h=>h+1-s),dx=H.map(h=>off[h+1+45]-x);
   hits.push([(i+s+96)%48,idx,dx,a[j]]);
 }
 return hits;
}
const got=[[26,[0,1,2,9]],[26,[0,1,2,10]],[10,[0,7,8,9]],[9,[0,8,9,10]]]
 .flatMap(([i,H])=>test(i,H));
const want=[[20,[7,8,9,16],[32,38,42,74],4],[20,[7,8,9,17],[32,38,42,78],4],
 [31,[28,35,36,37],[118,150,154,160],4],[31,[27,35,36,37],[114,150,154,160],4]];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
```
