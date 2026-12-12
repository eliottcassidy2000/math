# Extremal Zeckendorf wraps and an exact single-cycle noise gap

[Hardy](https://github.com/eliottcassidy2000/math/commit/94f0de8c13f092846bfdb3b2c7056674308338d8) recovers wrap cycle type from a single exact count. [Fermat](https://github.com/eliottcassidy2000/math/commit/5b5a8006e5cf05ee40f2178788e034110c87865a) gives a low-weight two-report alternative. Here is the exact count separation for detecting a split at **any even width**, with a separate reversal of the global extremal order at odd widths. The number of rows is known for these tests.

With positive integer activity a, write V_0=2, V_1=1, V_(j+2)=V_(j+1)+aV_j. A wrap of width r≥2 and cycle-type partition λ of N rows has total T(λ)=∏ V_(rλ_i). This is the finite independent-set tape model.

## Even width: the exact cheapest split

At every even width r and N≥2 the unique minimum type is the single cycle (N). Among all other types the unique minimum is the balanced two-cycle split (`⌊N/2⌋,⌈N/2⌉`). Put m=⌊N/2⌋. The exact gap is

    a^(rm) · V_(r(N mod 2)).

Thus at activity one it is 2 for an even number of rows and V_r for an odd number. In particular the closest count to the single 27-cycle at width two really is Hardy's 13+14 split, **three** higher; no split into more cycles can come closer. A measurement of the total with absolute error strictly less than half the gap distinguishes one cycle from any split. It does not decode an arbitrary noisy partition.

More generally, at fixed k cycles, the minimum is the balanced integer partition into k parts, and the maximum is (N−k+1,1,…,1), uniquely as unordered types. Let α>0>β be the roots of x²−x−a, and ρ=(|β|/α)^r in (0,1). Divide the count by the same factor α^(rN) for all types. At even width the remaining product is ∏(1+ρ^λ_i). Merging any two factors strictly lowers the count since (1+x)(1+y)>1+xy. The function log(1+ρ^x) is strictly convex in x, so smoothing two parts separated by at least two strictly decreases the product; transferring a unit from a smaller non-singleton part to a larger part strictly increases it. These moves prove the fixed-k statement. Merge down to two cycles and use its balanced minimizer. Finally

    V_(ru)V_(rv)−V_(r(u+v)) = (−a)^(r min(u,v)) V_(r|u−v|)

follows by expanding the two roots, giving the gap.

## Odd width: the four outer types

For odd r≥3 the normalized product is ∏(1+(−ρ)^λ_i). The exact two extremes on each side are:

| Rows | Smallest | Second-smallest | Largest | Second-largest |
| --- | --- | --- | --- | --- |
| N even, N≥4 | all ones | one 2, rest ones | all twos | one 4, rest twos |
| N odd, N≥5 | all ones | one 2, rest ones | one 3, rest twos | one 5, rest twos |

At N=2 the only types are (1,1) and (2); at N=3 the order is (1,1,1), (1,2), (3).

For the minimum, splitting an even length into two odd parts lowers the product; splitting an odd length ≥3 into (1,1,length−2) also lowers it. The only possible predecessors of the minimum replace either two ones by a 2 or three ones by a 3. Their ratios to the minimum have common denominator (1−ρ)² and numerators 1+ρ² and 1+ρ+ρ², respectively, so the 2 goes first.

For the maximum, pair and merge any two odd parts, then split any even length ≥4 into a 2 and the remaining even part. Both improve the normalized count. If one odd part remains, split off a 2 from it when it is ≥5, and if it is 1 merge it with an available 2 to obtain 3. For the first of these odd adjustments the gain has sign ρ²−ρ^(length−2)>0; for the second it has sign ρ−ρ²>0. The allowed moves give increasing paths to the unique maximum, so the second-largest is among immediate predecessors of that maximum. Possible changes and their relative losses are:

    two 2s → 4: 2ρ²/(1+ρ²)²
    2 → two 1s: 2ρ/(1+ρ²)
    3 → 1 and 2: ρ/(1+ρ+ρ²)
    3 and 2 → 5: ρ²/[(1+ρ+ρ²)(1+ρ²)]

Among available changes the first beats the second; the last beats all the others when available. This gives the table. It does not give the nearest competing type to a single cycle at odd widths.

The 27 split uses the same **13+14** as the diametral arcs in the earlier [Collatz–Moore bridge](https://github.com/eliottcassidy2000/math/commit/5ff409e83bb070ca7c00e9470cfde3d0fe2d96e7). Both splits minimize imbalance of two integer lengths, but the observed quantities differ: one is an independent-set count difference; the other concerns the odd cycle and Euclid parameters. There is no transfer to prime-gap dynamics, Collatz, or proof of absolute shtuka.

## Replay

Checks 176,064 weighted partition totals over six widths and four activities, including 3,588 fixed-cycle-count strata at even widths.

```js
function* parts(n,k=1){if(!n){yield [];return;}for(let j=k;j<=n;j++)for(const x of parts(n-j,j))yield [j,...x];}
function lucas(t,a){const V=[2n,1n];for(let j=2;j<=t;j++)V.push(V[j-1]+a*V[j-2]);return V;}
const fill=(n,k)=>Array(n).fill(k), sort=p=>p.sort((a,b)=>a-b), eq=(a,b)=>a.join()===b.join();
let checks=0,groups=0;
for(const r of [2,3,4,5,6,7])for(const a of [1n,2n,8n,20n]){
 const V=lucas(r*24,a), price=p=>p.reduce((z,j)=>z*V[r*j],1n);
 for(let N=2;N<=24;N++){
  const all=[...parts(N)].map(p=>[price(p),p]).sort(([a],[b])=>a<b?-1:a>b?1:0);
  checks+=all.length;
  const m=N>>1,P=sort([m,N-m]), even=N%2===0;
  if(r%2===0){
   const gap=a**BigInt(r*m)*V[r*(N%2)];
   if(!eq(all[0][1],[N])||!eq(all[1][1],P)||all[1][0]-all[0][0]!==gap)throw Error("even nearest");
   for(let k=1;k<=N;k++){
    const X=all.filter(v=>v[1].length===k),h=N%k,j=Math.floor(N/k);
    if(!eq(X[0][1],[...fill(k-h,j),...fill(h,j+1)])||!eq(X.at(-1)[1],[...fill(k-1,1),N-k+1]))throw Error("fixed count");
    groups++;
   }
  }else{
   const max=even?fill(m,2):[...fill(m-1,2),3];
   const second=even?(N===2?[1,1]:[...fill(m-2,2),4]):(N===3?[1,2]:[...fill(m-2,2),5]);
   if(!eq(all[0][1],fill(N,1))||!eq(all[1][1],[...fill(N-2,1),2])||
      !eq(all.at(-1)[1],max)||!eq(all.at(-2)[1],second))throw Error("odd extrema");
  }
 }
}
console.log({checks,groups});
```
