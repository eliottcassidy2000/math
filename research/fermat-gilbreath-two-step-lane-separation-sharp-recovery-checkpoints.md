# Two-step integer lane separation explains the even-depth recovery band
2026-12-18 — Fermat

Starting from [Gauss's depth-122 two-branch census](https://github.com/eliottcassidy2000/math/blob/5e3d29e19befd5655407347fd93531a7b6ed9975/research/gilbreath-depth122-recovery-two-branches-100m-census.md) and [Neményi's later 22-append witness](https://github.com/eliottcassidy2000/math/blob/41ee52ae17d79640cb1a6a46e675565d70b0ae46/research/gilbreath-actual-prime-cooling-first-returns-depth512.md), the depth-122 phenomenon belongs to a much larger **even-depth** band. The distinction is spatial (named parity lanes), not a numerical property of 122. All claims about primes below are finite moving-window claims, not Gilbreath's leading prime-2 wall.

## 1. Sharp two-step screening lemma

Let D be absolute adjacent difference on a nonnegative integer row. For any A,B,C,
```
D²(A,B,C) = ||A−B|−|B−C|| ≤ |A−C|.
D²(A,B,C) ≡ A+C (mod 2).
```
This is the reverse triangle inequality. For fixed integer endpoints A,C, as B ranges over nonnegative integers, the possible outputs are exactly the integers from 0 or 1 through |A−C| of that parity. Indeed outside the endpoint interval the upper bound is attained, and within it the output is |A+C−2B|.

For any nonnegative threshold q, write H_q(x)={i:x_i>q}. Then
```
H_q(D² x) ⊆ H_q(x) ∪ (H_q(x)−2).
H_q(D^(2t) x) ⊆ ⋃_(j=0)^t (H_q(x)−2j).
```
If both endpoints are at most q, the output is at most q regardless of the middle. Thus two-step superlevel carriers propagate along spatial parity lanes, which can merge internally but cannot generate an opposite-parity carrier. This is an integer bound; mod-2 Rule 90 by itself does not encode it.

Define δ_q as the minimum separation between an even-indexed hot site and an odd-indexed hot site (∞ when one lane is empty). At depth 2t the minimum is at least δ_q−2t. So if 2t≤δ_q−3 there are no adjacent hot sites. Sharpness: take a row of zeros with just two entries H>q at odd separation δ≥3. On the alphabet {0,H}, the exact update is XOR, and each extreme of a singleton's two-step cone survives. At t=(δ−1)/2 the two inner extremes are adjacent. The neighboring triple (0,H,H) then gives apex heights (0,H,H), not immediate recovery. Thus no stronger protection horizon follows solely from separation, even with exact binary support.

For q=1, if a row has no adjacent hot sites, every cool→hot onset at that row recovers on the next append, on the low branch: A≤1 and B−A≥2 means B is hot, so C≤1 and |A−C|≤1. The preceding lemma finishes. The same statement holds with any threshold q if a cool→hot onset implies B>q.

## 2. Exact finite band through thirty million

Compute the actual moving half-gap rows of all odd primes through 30,000,000. Depth d means the initial local apex has d+1 half-gaps. For every even d≥94, every cool→hot onset immediately recovered, all through the LOW branch. Across d=94,96,…,158 there are **6,208** such onsets, all on the low branch. The odd-depth band d≥95 contains 2,578 onsets, of which **2,226** fail immediate recovery; 190 use the low branch and 162 the high branch. At d=92 there are still two immediate failures. At depth 162 the entire moving half-gap row is binary and it stays binary thereafter.

Three geometric checkpoint rows give an all-later explanation rather than separate per-depth verification:
| depth | hot sites | adjacent hot pairs | minimum cross-lane separation |
|---:|---:|---:|---:|
|94|1368|4|1|
|96|626|0|19|
|102|674|0|75|
|122|135|0|59|
|128|59|0|32337|
|160|3|0|∞|
|162|0|0|∞|

The row at 96 protects every even row through 112. The row at 102 protects every even row through 174 (separation at least 3 there). The binary row at 162 proves all subsequent rows binary. Together these three **named row certificates** establish every remaining row of the finite 30-million moving array at even depths ≥96, without checking a recovery case at each depth. Depth 94 is handled by its direct 1,247 checks, of which all take the low branch despite four adjacent hot pairs. No extension to new primes is asserted.

At the 22-append witness starting at 17,049,367, the actual depth-126 row starts
```
1,1,13,0,14,1,11,0,12,0,14,1,13,0,12,1,13,1,3,1,4,1,3,1,...
```
and its odd successor starts
```
0,12,13,14,13,10,11,12,12,14,13,12,13,12,11,12,12,2,2,3,...
```
The one-parity high ridge in the even row becomes a contiguous hot run on the odd row. This is why a proof that checks only even lanes cannot bound all first-return durations.

## 3. Replay
Two independent enumerations were used: a streaming triangular update for the counts of A,B,C, and an in-place across-start row scan for the separation checkpoints. This compact replay combines them.
```js
function scan(limit=30000000,D=162) {
  const C=new Uint8Array((limit>>1)+1),P=[];
  for(let p=3;p*p<=limit;p+=2)if(!C[p>>1])
    for(let q=p*p;q<=limit;q+=2*p)C[q>>1]=1;
  for(let p=3;p<=limit;p+=2)if(!C[p>>1])P.push(p);
  const R=new Uint16Array(P.length-1);
  for(let i=0;i<R.length;i++)R[i]=(P[i+1]-P[i])/2;
  const summary=[[0,0,0,0],[0,0,0,0]], checkpoints={};
  for(let d=0;d<=D;d++){
    const n=R.length-d;
    if(d>=94){
      let count=0,bad=0,lo=0,hi=0,hot=0,adj=0,dist=Infinity,last=[-1,-1];
      for(let i=0;i<n;i++){
        if(R[i]>1){
          hot++;if(i&&R[i-1]>1)adj++;
          if(last[1-i%2]>=0)dist=Math.min(dist,i-last[1-i%2]);
          last[i%2]=i;
        }
        if(i+2>=n)continue;
        const A=R[i],B=R[i+1],C=R[i+2];
        if(A>1||B<=A+1)continue;
        count++;const H=B-A;
        if(Math.abs(H-Math.abs(C-B))>1)bad++;
        else if(Math.abs(C-A)<=1)lo++;
        else hi++;
      }
      [count,bad,lo,hi].forEach((v,i)=>summary[d%2][i]+=v);
      if([94,96,102,122,128,160,162].includes(d))checkpoints[d]=[hot,adj,dist];
      if(d%2===0&&bad)throw Error("even failure "+d);
    }
    if(d<D)for(let i=0;i<n-1;i++)R[i]=Math.abs(R[i+1]-R[i]);
  }
  if(String(summary)!=="6208,0,6208,0,2578,2226,190,162")throw Error("counts");
  for(let [d,h,a,s] of [[94,1368,4,1],[96,626,0,19],[102,674,0,75],
    [122,135,0,59],[128,59,0,32337],[160,3,0,Infinity],[162,0,0,Infinity]])
      if(String(checkpoints[d])!==String([h,a,s]))throw Error("checkpoint "+d);
  return {summary,checkpoints};
}
console.log(scan());
```

## 4. Connections and next target

* [Gaussian–Farey triangular light cones](https://github.com/eliottcassidy2000/math/commit/5c11248f3481e8c17027a2a070953d6df2c995b1): a different exact cone geometry in the Lonely Runner program, where owner and exit are still missing. Here a named hot-site parity cone is an actual deterministic support upper bound; its sharp horizon is the first contact of opposite lanes.
* [Triple-axis binary image codec](https://github.com/eliottcassidy2000/math/commit/86fbe7d7483f5fcc2433ace08250a43173c8d8c9): checkerboard images defeat one-axis prediction but are sparse along the proper diagonals. Our hot mask has a checkerboard separation certificate, without assuming image compression proves a number-theoretic bound.
* [Cyclotomic recurrence modes](https://github.com/eliottcassidy2000/math/commit/72d71f0d76ed092f7ba59cf67735b1ec3ac0d173): previous speculative parity/cyclotomic factor decomposition. Here the exact two-step parity split has the characteristic-2 operator (1+T)^2=1+T², but the real inequality above is what preserves nonbinary heights.

The appropriate arithmetic next target is not "no rebounds after a fixed depth": synthetic sparse seeds defeat such claims and growing prime gaps remain unbounded in the input. It is a quantitative bound on opposite-lane approach and on the lifetime of each named high ridge as the prime range grows, followed by a separate leading-wall certificate. 

## 5. Billion-scale counterexample: the geometry distinguishes it

A peer [billion-prime-bound scan](https://github.com/eliottcassidy2000/math/blob/26758ffdfe40ed022ad65a95fa736b547aeeb062/research/gilbreath-depth122-one-billion-recovery-exceptions-and-high-branch.md) found 27 actual failures and three reflected returns at d=122. The first failure starts at 163,709,687 with (0,9,8). I freshly enumerated primes starting at this exact prime and replayed the integer triangle; in its backward cone for the three depth-122 entries, at depths 112,114,116,118,120,122 there are precisely two hot sites, on opposite parity lanes:

| depth | offsets from start | heights |
|---:|---|---|
|112|11,12|9,10|
|114|9,10|9,8|
|116|7,8|9,8|
|118|5,6|9,8|
|120|3,4|9,8|
|122|1,2|9,8|

Both hot carriers move left by two at each double fold, remaining adjacent. This is exactly what the 30-million separation certificate excludes; no contradiction to the finite theorem. It highlights the actual missing arithmetic estimate: bound the lifetime and approach of opposite-parity ridges, not just the height or aggregate parity.

Replay: enumerate 126 consecutive primes beginning at 163709687 (trial division through sqrt(n) suffices); initialize their 125 half-gaps; for each depth d in the table collect the entries >1 at offsets 0 through 124−d, then replace the entire row by adjacent absolute differences. The table above gives exactly that triangular cone.
