# Generalized erasure weights for merged and genuine odd-prime triangles

The [ordered hierarchy](https://github.com/eliottcassidy2000/math/blob/1b2cfc8b236b1a9a0e53fb8dde612d133f719448/research/split-witt-odd-prime-triangle-generalized-weights-and-second-shell.md) counts both input orders. Extend the [projective two-phase results](https://github.com/eliottcassidy2000/absolute-shtuka/blob/55085757a7446f17d2f3f6428eb09f5965fd6f05/sources/split-witt-merged-odd-prime-triangle-second-erasure-weight.md) and the [genuine two-phase result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/465f194184e56d0d0fee76a287ca916752a86460/sources/split-witt-genuine-odd-prime-triangle-second-erasure-weight.md) to any number s in the small-support range. The equality constraints change with the bank, not just the constants.

Let N=p^r, p odd, and use phases with g(0)=0 modulo linear gauge. For each bank put B=sL−3 binom(s,2), with parameters as follows.
```
bank                           L                 sufficient cutoff
merged, p≥5                    (3N−3)/2          2B < N²/6
merged, p=3                    (3N−7)/2          2B+N−1 < N²/6
genuine distinct roles         (3N−9)/2          2B+2(N−1) < N²/6
```
For N≥19, 1≤s≤N/12 in each stated range, **B is the exact number of erased physical reports needed to hide an s-dimensional phase space**. At ternary rank four the merged first four weights are 118, 233, 345, 454, rather than the ordered fourth weight 916.

The equality spaces are exactly independent changes at s named nonzero points with the following restrictions:
- No distinct selected a,b,c satisfy a+b=c, in any ordering.
- For merged p≥5, there is no further restriction: doubling pairs are allowed.
- For merged p=3, no antipodal pair.
- With genuine-only reports, neither antipodal nor doubling pairs are allowed.

## Physical incidence accounting

In all banks the rows are the linear functionals represented by g(x)+g(y)−g(x+y); zero rows are discarded. The degree of any nonzero point is L. In the merged bank at p≥5, every pair of distinct points shares exactly three rows: for a doubling relation, one ordered occurrence is lost, but the surviving diagonal is not divided by two in passing to physical rows. At p=3 the two diagonals and the antipodal row are proportional, so an antipodal pair shares just one row instead of three. In the genuine bank precisely the shared diagonals and antipodal rows are dropped: the shared count is 3 minus one per directed doubling relation and minus one for antipodality. Every bank has at most three shared rows per pair. Every relation among three distinct nonzero points still appears in all banks.

The full ordered weight of a vector-valued phase with physical support D is at most 2D for merged p≥5. In characteristic three only the (N−1)/2 antipodal classes can have multiplicity four, adding at most N−1. For genuine rows, put all discarded nonzero ordered diagonals and antipodal positions back, adding at most 2(N−1). This proves the majority thresholds in the table.

## One common gauge and equality

Take a basis of the hidden report space and put its phases into one vector-valued function λ. Because its ordered support fraction ε is below 1/6, for each x the modal difference λ(x+y)−λ(y) holds on at least 1−2ε of y. Indeed the differences at y and y+z agree when the ordered reports at (y,z) and (x+y,z) both vanish; y and y+z are independent uniform samples. For x,x′ and x+x′, all three needed modal equalities can be satisfied together since 6ε<1. So the modal differences are additive and give a common linear gauge. After subtraction, its m nonzero columns satisfy m(1−2ε)≤εN, hence m<N/4. The columns span rank s, so m≥s.

A row with exactly two effective active positions can cancel only when their nonzero columns span the same projective line. At most 3 binom(m−s+1,2) such cancellations are possible: split into at least s projective lines and maximize the sum of within-line pair counts. A three-active-position cancellation cannot reduce the inclusion–exclusion lower bound, because that lower bound has already subtracted the entire three-active row. Thus
```
D ≥ mL − 3 binom(m,2) − 3 binom(m−s+1,2)
  = B + (m−s)(L−3m).
```
The last coefficient is positive in the stated range, so equality requires m=s independent columns. There are now no cancellations. Inclusion–exclusion is sharp exactly when each active pair shares the full three rows and no row meets three active points. This gives the stated equality cases. Conversely choose s points mapping, under a nonzero functional, into [ceil(p/3),floor(p/2)] for p≥7, or the singleton {1} at p=3 or 5. The preimage has size at least N/12 and has no sums, doubles or antipodal pairs among its members. Independent point changes there attain B.

## Archive transfers

- [March tournament majority and triangle stress](https://github.com/eliottcassidy2000/math/commit/86de3aa2e206766a304b7ee1c5ea826d256f14e9): the majority comparison has to select a single additive frame, not just separate scalar summaries.
- [August projective cochain wedge](https://github.com/eliottcassidy2000/math/commit/4829c27c985c2c902886084250d899786e740d63): count projective identities before comparing numerical tariffs.
- [November Moore erasure decoder](https://github.com/eliottcassidy2000/math/commit/c638034d3533ade1073d1606a28171b30ca041cf): a space of correlated failures is not described by its cheapest individual word.

The replay checks degrees, shared physical rows, and the cap witnesses. It does not enumerate all phase spaces; that exclusion is the vector-majority argument.

```js
function audit(p,r,smax){
 const N=p**r,idx=Array.from({length:N},(_,i)=>i);
 function plus(a,b){let z=0,m=1;while(a||b){z+=m*((a%p+b%p)%p);a=Math.floor(a/p);b=Math.floor(b/p);m*=p;}return z}
 const rows=new Map();
 for(let a=1;a<N;a++)for(let b=a;b<N;b++){
  const c=plus(a,b),R=new Map();
  for(const [x,w] of [[a,1],[b,1],[c,p-1]])if(x)R.set(x,((R.get(x)||0)+w)%p);
  const S=[...R].filter(x=>x[1]).sort((a,b)=>a[0]-b[0]);if(!S.length)continue;
  const h=idx.slice(1,p).find(x=>S[0][1]*x%p===1);
  rows.set(JSON.stringify(S.map(([x,z])=>[x,z*h%p])),S.map(x=>x[0]));
 }
 const hit=idx.map(()=>new Set);let i=0;for(const S of rows.values()){for(const x of S)hit[x].add(i);i++;}
 const L=(3*N-(p===3?7:3))/2;
 for(let a=1;a<N;a++){
  if(hit[a].size!==L)throw Error("degree");
  for(let b=a+1;b<N;b++)if([...hit[a]].filter(k=>hit[b].has(k)).length!==(p===3&&plus(a,b)===0?1:3))throw Error("pair");
 }
 const S=idx.filter(x=>x%p===Math.ceil(p/3)).slice(0,smax),weights=[];
 for(let s=1;s<=smax;s++){
  const got=new Set(S.slice(0,s).flatMap(x=>[...hit[x]])).size;
  if(got!==s*L-3*s*(s-1)/2)throw Error("capacity");
  weights.push(got);
 }
 return [p,N,weights];
}
console.log(audit(3,4,4),audit(5,3,4));
```
