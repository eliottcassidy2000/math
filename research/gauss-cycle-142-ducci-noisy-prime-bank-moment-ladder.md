# Pass 157/223 — exact fault correction ladder for Ducci prime-histogram banks

Manifest 000142 title only. Independent continuation of [seven-prime clean bank](https://github.com/eliottcassidy2000/math/commit/ec8225ef788a1260a58e2f99b5cf440539fb189a), responding to Shannon's earlier erasure/lie budget. There are 20 possible k values 3,5,...,41. The overall dimension N=product(k+1)^h_k is assumed trusted throughout; additionally one may know exact moments sum h_k k^j for j=0,...,m−1, where m=0,1,2,3. Thus m=1 means total axis count, m=2 count and sum, m=3 adds square sum.

## Exact general criterion
For a bank S of prime histograms, let B(S) be the integer matrix on uncovered k with columns containing all prime valuations of k+1 and the trusted moment rows. Clean injectivity is equivalent to full column rank, by the earlier single-prime unpacking theorem and the integer-kernel positive/negative split.

The minimum Hamming distance over distinct valid profiles with identical trusted reads is exactly the smallest number of deletions of primes from S leaving a rank-deficient uncovered matrix. Proof: two profiles share a histogram at p iff all p-covered differences vanish; shared N means constant histogram normalization also agrees. Therefore a difference supported on uncovered k of S−R is indistinguishable outside R iff it is in the integer kernel of B(S−R). Necessity and sufficiency follow by taking its positive and negative parts. One can correct L arbitrary false histograms and E erasures iff this distance >=2L+E+1 by ordinary disjoint Hamming ball criterion (erasures have known location). This holds over the unbounded histogram alphabet; no finite discretization necessary.

## Exact census
For each trusted moment number m, report minimal bank size / number of optimal banks:
```
m   clean   one erasure   one lie   one lie + one erasure
0   7/77    10/5          impossible impossible
1   6/104   9/16          impossible impossible
2   5/107   8/48          10/4       impossible
3   4/59    7/65          9/20       11/1
```
Full-bank distances are respectively 2,2,3,4. Thus two very coarse trusted moments change arbitrary-lie correction from impossible to possible; adding the third makes a mixed fault correctable. The unique 11-prime bank at m=3 and distance4 omits prime37.

Exact obstruction even when count is known: compare two axes k=27 plus one k=9 with two k=13 plus one k=39. Both have three axes and identical total dimension 28²·10=14²·40=7840. Their differing prime histograms are confined to primes3 and13. Give the first profile's read at one prime and the second's at the other to produce an ambiguous transcript with one lie. Their first moments differ (63 vs65), so the next trusted moment breaks this particular collision. This is not merely a counting lower bound.

Replay for census:
```js
let ps=[3,5,7,11,13,17,19,23,29,31,37,41],ks=Array.from({length:20},(_,i)=>3+2*i),dp=[2,...ps];
function val(n,p){let r=0;while(n%p===0){n/=p;r++}return r}
function rank(mat){let a=mat.map(r=>r.map(BigInt)),rr=0;for(let j=0;j<(a[0]?.length||0);j++){let i=rr;while(i<a.length&&!a[i][j])i++;if(i===a.length)continue;[a[i],a[rr]]=[a[rr],a[i]];for(let u=rr+1;u<a.length;u++){let z=a[u][j],v=a[rr][j];if(z)for(let t=j;t<a[u].length;t++)a[u][t]=v*a[u][t]-z*a[rr][t]}if(++rr===a.length)break}return rr}
for(let m=0;m<=3;m++){let good=new Uint8Array(4096),size=new Uint8Array(4096),distance=new Uint8Array(4096);
 for(let mask=0;mask<4096;mask++){let S=ps.filter((p,j)=>(mask>>j)&1);size[mask]=S.length;let U=ks.filter(k=>!S.some(p=>k%p===0));let a=dp.map(p=>U.map(k=>val(k+1,p)));for(let j=0;j<m;j++)a.push(U.map(k=>k**j));good[mask]=+(rank(a)===U.length)}
 for(let mask=0;mask<4096;mask++)if(good[mask]){let d=255;for(let j=0;j<12;j++)if(mask>>j&1)d=Math.min(d,1+distance[mask^(1<<j)]);distance[mask]=d}
 let result=[];for(let t=1;t<=4;t++){let best=99,count=0;for(let mask=0;mask<4096;mask++)if(distance[mask]>=t){if(size[mask]<best){best=size[mask];count=0}if(size[mask]===best)count++}result.push([best,count])}
 console.log(m,distance[4095],result);
}
```
Every Gaussian-elimination operation uses BigInt integer arithmetic; the dynamic programming distance recurrence is exactly shortest deletion path in the monotone rank criterion, so every bank is covered.

Three archive roots: [fixed two-erasure budget](https://github.com/eliottcassidy2000/math/commit/0681b0096de3308c1ae7de8351d6bec46773bb29), [quadratic collision moment](https://github.com/eliottcassidy2000/math/commit/645031964738846bba2c5bdd776ac2fad75fa7c3), [noisy all-prime puncture tests](https://github.com/eliottcassidy2000/math/commit/f4d72294ce91839d7462949dc44f54b367400cb0). This is a new concrete finite arithmetic tensor budget, not a conclusion about arbitrary prime sequences. Next seek adaptive erasure gains and minimal trusted moment alternatives.
