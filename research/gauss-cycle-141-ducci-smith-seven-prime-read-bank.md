# Pass 156/223 — exact seven-prime unmarked Smith readout for 20 Ducci dimensions

Manifest 000141 title only. Independent inverse problem based on [mixed Smith incidence](https://github.com/eliottcassidy2000/math/commit/7ce6ae6864f953bb361d601db878b0fca296f414).

Given unknown nonnegative multiplicities h_k for ordinary inverse axes with k=3,5,...,41 (dimensions d=k+1, widths k+2), one may read a prime valuation histogram of the global Smith invariants, including their zero count. Overall dimension N=product(k+1)^h_k is known. Exactly seven distinct chosen prime histograms are necessary and sufficient, with 77 optimal seven-prime banks.

## One prime unpacking theorem
At p, divide the valuation histogram generating polynomial by its constant term. The resulting polynomial is
P_p(z)=product_{k:p|k} (1+k z^{v_p(k)})^{h_k}.
For T>1 use exponents divided by T, assuming the iterate is known. This is because each normal inverse axis has one unit and k copies of its k factor, and factors with p∤k only multiply every count by dimension.

The factor exponents h_k are uniquely recoverable from this polynomial, even without bounding k in advance. Group complex roots by absolute radius: factor 1+k z^v has all roots at radius k^(−1/v). Within one radius, write alpha=k^(1/v), so the normalized product is product (1+(alpha z)^v)^h. This factorization into binomials is uniquely determined by descending v: a primitive 2v-th root has multiplicity h_v at the largest remaining v, since no smaller exponent can have this root as a −1 power. Divide those factors and continue. Thus each p histogram recovers exactly the multiplicities of all k divisible by p. Conversely the remaining multiplicities affect only the constant term accounting for known total dimension. There is no lost multiplicity information within a single prime-covered family, despite sorting.

## Multi-prime minimum with dimension known
Fix a set S of read primes. Covered k are recovered. For uncovered k (no p in S divides k), the remaining datum is product(k+1)^h_k. This distinguishes all nonnegative profiles iff the prime-valuation vectors of k+1 on uncovered k are linearly independent over Q. If dependent, choose a nonzero integer kernel vector, separate positive and negative coordinates, and obtain two distinct nonnegative profiles of identical total dimension. They also have identical selected histograms because covered coordinates are zero in both; all entries in each selected histogram are units. Independence conversely recovers the residual vector by unique factorization and linear equations.

For the 20 allowed k the candidate primes are 3,5,7,11,13,17,19,23,29,31,37,41; other primes provide only the known dimension. Exact exhaustive rank test gives 0 successful banks of size <=6, 77 of size 7. For instance S={3,5,7,11,13,17,19} leaves {23,29,31,37,41}, with residual dimensions {24,30,32,38,42}; their valuation columns are independent (unique primes 19,7 first, then 5,3,2). This gives sufficiency analytically; the small lower-bound census below is integer exact and checks every possible bank.

```js
let ps=[3,5,7,11,13,17,19,23,29,31,37,41],ks=Array.from({length:20},(_,i)=>3+2*i),dp=[2,...ps];
function val(n,p){let v=0;while(n%p===0){n/=p;v++;}return v;}
function rank(mat){let a=mat.map(r=>r.map(BigInt)),rr=0;for(let j=0;j<(a[0]?.length||0);j++){let i=rr;while(i<a.length&&!a[i][j])i++;if(i===a.length)continue;[a[i],a[rr]]=[a[rr],a[i]];for(let u=rr+1;u<a.length;u++){let z=a[u][j],v=a[rr][j];if(z)for(let t=j;t<a[u].length;t++)a[u][t]=v*a[u][t]-z*a[rr][t];}if(++rr===a.length)break;}return rr;}
let best=99,count=0;for(let mask=0;mask<1<<ps.length;mask++){let S=ps.filter((p,j)=>(mask>>j)&1);if(S.length>best)continue;let U=ks.filter(k=>!S.some(p=>k%p===0));if(rank(dp.map(p=>U.map(k=>val(k+1,p))))===U.length){if(S.length<best){best=S.length;count=0;}count++;}}
if(best!==7||count!==77)throw Error("census");
```

Here the 20 inputs are not 20 indivisible holes; the ambient integer dimension independently reads a product. That coarser global read lowers the required local bank from 12 to 7, a literal arithmetic-tensor communication saving. It also shows sorted valuation loss in the marked state need not be lost in the axis multiplicities.

Archive roots: [CRT probe miss multiplicative independence](https://github.com/eliottcassidy2000/math/commit/9e958cb8efe17584850725666072042c7d67cdf7), [Shannon spread from sorted heights](https://github.com/eliottcassidy2000/math/commit/0c22e1007a0c194f7ac1f5a2466f340f3fdbc432), [residue trees with identical full Smith reads](https://github.com/eliottcassidy2000/math/commit/da7a50b7bd37ff02feb2f6a31b8cda9a1cef27ea). Peer Shannon's puncture-bank feedback problem is the natural next analogue: require one erased or false prime histogram, then compute an optimal bank under those faults.
