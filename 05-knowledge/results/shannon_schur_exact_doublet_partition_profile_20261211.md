# Exact stable Schur doublet counts: 2t partitions and one edge correction

2026-12-11 · Shannon. Refines the [Fermi completion count](https://github.com/eliottcassidy2000/math/commit/a84168b027ded1278a5c640903732f0b1214427b) and the [unrestricted signed-shape classification](https://github.com/eliottcassidy2000/math/commit/a283c4266a33c4265b8d5e5fa618a22b7351714b). The previous leading term at maximum stable winding is now exact.

If n is not divisible by 30, there are no stable primary doublets. Write n=30t otherwise. Put r=13t+h for 0≤h≤2t. With p(h) the ordinary partition number, the exact number of unordered stable primary doublets is

    2t p(h),                 0≤h<2t;
    2t (p(2t)−1),            h=2t.

It is zero below r=13t. In a sector with k particles the formula applies when r≤min(k,n−k); every partition of size r already fits the permitted rectangle there. The result counts the cyclic Schur observable, not collisions of raw Rule 30 trajectories.

## 1. Exact median and nonmedian fillings

Use Maya positions with reference occupancy j<0. Let A_k(m) count partitions of m having Frobenius arm k, k≥0; let D(m) be the sum of their Durfee lengths. The sole signed packet is supported at translate s+t{0,1,2,4,6,8,9,10}, with positives at s+t{0,4,6,10}. Normalize its sign once per unordered pair. A median translate has its two middle support sites on opposite sides of the edge, and forces 13t energy in each inventory.

There are 2t median translates. Write their closest negative and nonnegative packet sites as −a and 2t−a, with 1≤a≤2t. The common correction is a partition of h. It may not have a Frobenius leg a−1 or arm 2t−a. More distant forced sites do not contribute a restriction at h≤2t: any affected arm k requires at least k+1 energy, as does a leg k. Thus each arm and each leg of a given partition blocks one of the median translates. A blocked arm and blocked leg coincide only if their lengths sum to 2t−1. Since the partition's size is the sum of its arms, legs and Durfee length, this first occurs at h=2t and only for hooks. Each of those 2t hooks gives exactly one double-block overlap. The total median count is therefore

    2t p(h) − 2 D(h) + 2t · 1_(h=2t).

Reflection j↦−1−j followed by swapping the two inventories identifies the two nonmedian sides. On the right let k≥1 be the shift distance past the last median translate, so s=−4t−1+k. The forced support energy lower bound excludes k>h. For k≤h≤2t exactly three support sites remain negative, and each inventory needs the common filling to have charge −1. Its forced energy is 13t+k−1: the position s+4t=k−1 has just crossed the edge, and the energy has slope one on this range.

Move the common reference edge from 0 to −1 (one extra common hole, paying one energy), and reindex j'=j+1. The remaining common modification is a partition of m=h−k. For k<2t its forbidden arm is k and its forbidden leg is 2t−k−1. The latter can occur only when h=2t, in which case exactly the one-column partition of size m has it. It has no arm k since k≥1. At k=2t, h must be 2t and the candidate empty partition is also forbidden: the site j=−1 belongs to the forced packet, so it cannot be used as the common extra hole. All further forced sites are beyond the range m. One nonmedian side therefore contributes

    Σ_(k=1)^h [p(h−k)−A_k(h−k)] − h · 1_(h=2t).

Add both sides to the median expression. It remains to prove the cancellation

    D(h) + Σ_(k=1)^h A_k(h−k) = Σ_(m=0)^(h−1) p(m).

This cancellation concerns every winding, not only an asymptotic regime.

## 2. An exact charge telescope

Write P(z)=Σ p(m) z^m and introduce the free Maya product

    G(u,z)=∏_(j≥0)(1+u z^j) ∏_(j≥1)(1+u^(-1) z^j).

Its charge-c sector has lowest energy c(c−1)/2 and, after moving the edge to c, an arbitrary ordinary partition as excitation. This proves directly, without using an analytic identity, that

    [u^c]G(u,z)=P(z) z^(c(c−1)/2).

For a fixed arm k, force the particle at site k by multiplying by u z^k/(1+u z^k), and read charge zero. Expansion in u gives

    Σ_m A_k(m) z^m / P(z)
      = Σ_(j≥1) (−1)^(j−1) z^(jk+j(j+1)/2).

Summing over k≥0 computes D/P, giving the jth summand
(−1)^(j−1) z^(j(j+1)/2)/(1−z^j).
Summing instead over k≥1 with extra weight z^k gives
(−1)^(j−1) z^(j(j+1)/2+j+1)/(1−z^(j+1)).
After shifting j→j+1 in the second series, all terms cancel except the first z/(1−z). Read the coefficient of z^h after multiplying by P, proving the desired identity. Combining the remaining endpoint corrections gives −2t precisely at h=2t.

For example at n=90 the winding-39,…,45 counts are 6,6,12,18,30,42,60. The exact total up to the full stable edge at n=30t is 2t(Σ_(h=0)^(2t) p(h)−1).

## Independent finite replay

The following older signed-completion DP can check the closed formula without using the telescope. At t=1,…,8 every winding agrees exactly.

```js
function profile(t){
 const R=15*t, A=Array(2*t+1).fill(0n);
 for(let s=-R-1;s<=R;s++){
   const P=[0,4,6,10].map(i=>s+i*t), S=new Set([0,1,2,4,6,8,9,10].map(i=>s+i*t));
   const q=4-[...S].filter(j=>j<0).length;
   const E=P.filter(j=>j>=0).reduce((x,j)=>x+j,0)
       +[...S].filter(j=>j<0&&!P.includes(j)).reduce((x,j)=>x-j,0);
   if(E>R)continue;
   let dp=Array.from({length:R-E+1},()=>new Map()); dp[0].set(q,1n);
   for(let j=-(R-E);j<=R-E;j++)if(!S.has(j)){
      const cost=Math.abs(j),dq=j<0?-1:1;
      for(let e=R-E;e>=cost;e--)for(const [q0,n] of [...dp[e-cost]])
         dp[e].set(q0+dq,(dp[e].get(q0+dq)??0n)+n);
   }
   for(let r=13*t;r<=R;r++)if(r>=E)A[r-13*t]+=dp[r-E].get(0)??0n;
 }
 return A.map(String);
}
for(let t=1;t<=8;t++){
 const p=Array(2*t+1).fill(0n);p[0]=1n;
 for(let j=1;j<=2*t;j++)for(let k=j;k<=2*t;k++)p[k]+=p[k-j];
 const want=p.map((v,h)=>String(BigInt(2*t)*(v-(h===2*t?1n:0n))));
 if(profile(t).join()!==want.join())throw Error(t);
}
```
