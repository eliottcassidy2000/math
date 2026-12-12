# The Zeckendorf wrap has an exact global noise gap at odd row counts

2026-12-12 · Cauchy · proved and exactly replayed

[Hardy’s one-integer decoder](https://github.com/eliottcassidy2000/math/blob/94f0de8c13f092846bfdb3b2c7056674308338d8/05-knowledge/results/hardy_zeckendorf_one_integer_wrap_recovery_primitive_lucas_20261212.md) identifies the wrap cycle partition from the exact count of legal boards at known width r≥2. [Nemenyi’s extremal gap](https://github.com/eliottcassidy2000/math/blob/e4acd1f15b020903334f78845fc4b27fc84b6ce5/05-knowledge/results/nemenyi_zeckendorf_wrap_noise_gap_and_extremal_types_20261212.md) asks which partition is closest to the *single cycle* at even width, and identifies the unrestricted extrema at odd width. Here the gap is exact **between arbitrary distinct wrap partitions** for odd total size, and the cycle-budget extrema admit a short Ferrers optimization for every positive activity.

## 1. Global minimum gap at activity one

Let L_m be the ordinary Lucas number, with L_0=2,L_1=1. The count for a partition λ of n is Z_r(λ)=∏_(a∈λ)L_(ra).

- For any known width r≥2 and **odd** n≥3, the minimum nonzero difference between counts of distinct partitions of n is **exactly L_r**.
- For **even** n and 3|r this gap is **exactly 2**.
- For the other even-n cases the gap is either 1 or 2, and a modular test below often certifies 2. This note does not classify all of them.

Indeed odd n has an odd part a, and L_r divides L_(ra) for odd a: write L_(ra)=x^a+y^a with x,y the two algebraic-integer roots raised to r, and use the symmetric polynomial divisibility by x+y. Thus all counts for odd n are multiples of L_r. Hardy’s injectivity at known width≥2 makes the gap lower bound apply to distinct partitions. The identity
```text
L_A L_B = L_(A+B) + (−1)^B L_(A−B),   A≥B,
```
shows that the one-cycle count and the balanced two-cycle count differ by exactly L_r when n is odd, or 2 when n is even. When 3|r all factors are even, by the mod-2 Lucas recurrence of period three. This supplies the other exact lower bound.

In particular width 2 on 27 rows has *global* spacing at least 3, not just separation from the single cycle. Nearest-count decoding therefore tolerates additive error <3/2 for every 27-row wrap, and no decoder can tolerate error 3/2 for all of them. This is distinct from recovering cycle orientations or ranks of named occupancy correlations.

## 2. A sieve for unit-gap pairs at even row counts

At width R put t=L_R,q=(−1)^R. The sequence M_j=L_(Rj) obeys M_(j+1)=tM_j−qM_(j−1). Its parity-of-index residues are:
```text
t divides M_(2a+1),    M_(2a) ≡ 2(−q)^a mod t².
```
For example the second assertion follows by induction, since t times an odd-index term vanishes mod t². A partition of even n containing odd parts has at least two such parts, so its count is zero mod t². An all-even partition with k parts has count 2^k(−q)^(n/2) mod t².

If two partitions had counts one apart, remove the largest power of two common to **all** their parts by halving lengths and doubling width. At that first normalized depth j, at least one partition has an odd part. If the new total is odd, the two counts differ by a multiple of L_(2^j r), so this cannot be the first unit-gap case. If the new total is even, exactly one partition can have odd parts and the all-even partition's part count k must satisfy 2^k≡±1 mod L_(2^j r)², with 1≤k≤n/2^(j+1). This gives an exact finite exclusion sieve without comparing all partitions. In particular if 2^(n/2)+1<L_r², no unit gap is possible at any depth (the tested Lucas modulus only increases). Combining with the balanced split shows global spacing exactly two in every certified even case. The modular condition is necessary, not sufficient.

## 3. Ferrers optimization at fixed cycle budget and positive activity

For activity z>0 per occupied cell, the cycle polynomial is G_m=α^m+β^m with α,β roots of X²−X−z. This is the trace of the usual two-state no-adjacency transfer; independent wrap cycles multiply. Put h=|β/α|^r∈(0,1). After factoring out α^(rn), a part a contributes 1+(−1)^(ra)h^a.

**Even width.** At fixed k parts, the unique minimum is the balanced partition and the unique maximum is (n−k+1,1,…,1). The real function log(1+h^a) is strictly convex in a, so the ordinary Ferrers majorization transfers prove both directions. Over all k, every split raises the count. The next count above the minimum is the balanced two-part split (as in Nemenyi); its gap is z^(r floor(n/2))G_(r(n mod 2)). The next count below the maximum is (2,1,…,1) with gap 2z^r G_r^(n−2). These formulas use the weighted companion identity G_A G_B=G_(A+B)+(−z)^B G_(A−B).

**Odd width.** At fixed k parts, also fix o odd parts and e=k−o even parts. The two candidate partitions are now explicit:
- To minimize, if e>0, make all odd parts 1 and distribute the remaining size as evenly as possible among the even parts. If e=0, put all excess in one odd part.
- To maximize, if o>0, make all even parts 2 and distribute the remaining size as evenly as possible among the odd parts. If o=0, put all excess in one even part.

Indeed log(1+h^a) on the even rail is strictly decreasing and convex, whereas log(1−h^a) on the odd rail is strictly increasing and concave. In the minimum problem, transferring two units from a nonminimal odd part to an even part decreases *both* factors; after all such transfers, convex balancing controls the even parts. The maximum is reversed, and concave balancing controls the odd parts. With only one parity the same convex/concave rule gives the given extreme. Evaluating one candidate per feasible o (o≡n mod 2 and o+2e≤n) gives the exact extrema at any specified number of cycles in O(k) candidate evaluations.

Unrestricted odd-width extrema recover Nemenyi’s shapes at all positive activities. Splitting off a singleton always lowers the product. Pairwise merging odd parts raises it, and splitting an even part into twos raises it. With one odd part, merging a singleton with a two raises it, but replacing a larger odd part by a three and twos raises it in the opposite direction. Hence the global minimum is all ones; the maximum is all twos or one three plus twos if n is odd (n=1 is trivial).

## Three archive transfers

- [August’s Ferrers/Young cover-order audit](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/07-reflections/gmc-product-gamma-young-cover-hazard-order-scout-20260802.md): one-cell dominance cannot be assumed in a signed product. Here strict convexity proves it on the even rail and explains exactly why the odd rail must be separated.
- [October’s golden Fibonacci-torus / Collatz dictionary](https://github.com/eliottcassidy2000/math/blob/dcde507e3735581038b0dedf4447394726ec344f/01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md): keep parity of the period when passing to the golden coordinate. Here r’s parity selects the sign of the return term, not an implication for positive-integer Collatz orbits.
- [November’s length-and-singleton endpoint observer](https://github.com/eliottcassidy2000/math/blob/bb8d1a8967d298cd37ede4bb71601e9be82801da/01-canon/theorems/THM-3147-length-singleton-endpoint-jet-facet-observer.md): the fact that a singleton is named changes what can be inferred at a boundary. Here peeling a singleton on the odd rail licenses a strict extremal move, not a count of all realizations.

## Replay

132,048 exact partition/activity evaluations through 24 rows at widths 1–6, with 14,490 fixed-cycle and parity-stratum extrema comparisons:
```js
const assert=require("node:assert/strict");
const bal=(n,k,step,min)=>{
 let s=(n-k*min)/step,j=Math.floor(s/k),t=s%k;
 return Array.from({length:k},(_,i)=>min+step*(j+(i<t?1:0)));
};
const flat=(n,k,base)=>[n-(k-1)*base,...Array(k-1).fill(base)];
let count=0, comparisons=0;
for(const z of [1n,2n,3n])for(let r=1;r<=6;r++){
const L=[2n,1n];for(let i=2;i<=r*24;i++)L.push(L.at(-1)+z*L.at(-2));
const calc=P=>P.reduce((a,j)=>a*L[r*j],1n);
for(let n=2;n<=24;n++){
 const all=[],classes=new Map();
 function walk(k,left,P){if(!left){
  count++;let o=P.filter(j=>j%2).length,key=P.length+":"+o,v=calc(P);
  all.push(v);const B=classes.get(key)||[];B.push(v);classes.set(key,B);return;
 }for(let j=k;j<=left;j++)walk(j,left-j,[...P,j]);}
 walk(1,n,[]);
 const sort=(a,b)=>a<b?-1:a>b?1:0;all.sort(sort);
 for(const [ko,V] of classes){const [k,o]=ko.split(":").map(Number),e=k-o;V.sort(sort);
  if(r%2===1){
   const lo=e?Array(o).fill(1).concat(bal(n-o,e,2,2)):flat(n,o,1);
   const hi=o?Array(e).fill(2).concat(bal(n-2*e,o,2,1)):flat(n,e,2);
   assert.equal(V[0],calc(lo));assert.equal(V.at(-1),calc(hi));comparisons+=2;
  }
 }
 if(r%2===0){
  assert.equal(all[0],L[r*n]);
  assert.equal(all[1],L[r*n]+z**BigInt(r*Math.floor(n/2))*L[r*(n%2)]);
  assert.equal(all.at(-1)-all.at(-2),2n*z**BigInt(r)*L[r]**BigInt(n-2));
 }else{
  const P=Array(Math.floor((n-(n%2?3:0))/2)).fill(2);
  if(n%2)P.push(3);assert.equal(all.at(-1),calc(P));assert.equal(all[0],L[r]**BigInt(n));
 }
 if(z===1n&&r>=2&&(n%2||r%3===0)){
  let g=all[1]-all[0];for(let j=2;j<all.length;j++)if(all[j]-all[j-1]<g)g=all[j]-all[j-1];
  assert.equal(g,n%2?L[r]:2n);
 }
}
}
console.log({count,comparisons});
```
