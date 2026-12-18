# The full circular-cap tournament: small spectrum and factorial growth

Use the [literal radius-tip chord tournament](https://github.com/eliottcassidy2000/math/blob/3f31d8ae7278d4b1bee15c984203fe14ccdb74a4/research/outer-chord-gauss-tournament-collatz-triangle-cutoff.md) T_R on 0,…,R: i<j points forward unless i+j>R and i²+j²≤R². This uses **all** cap reversals; it is not the matching-only or the single-apex hook construction.

**Exact small range:** the only Hamilton-path totals at most 25 in this full-cap family are 1,3,9,19. In particular it misses 5,11,13,15,17,23,25 in addition to the Chan–Pak exceptions. Nevertheless log H(T_R) is of order R log R, rather than the O(R) growth that a single long back-arc test would suggest.

## A height fence requiring no path enumeration at large R

For R≥6 there is a reversed arc R−1→2. Set L=floor(sqrt(2R−1)). Each intermediate vertex t∈[L+1,R−2] satisfies

    2 → t → R−1,

since 2+t≤R and t²+(R−1)²>R². For each subset S of this middle interval, take any Hamilton path on S and any Hamilton path on its complement; empty paths are allowed. Prepend the first path to R−1→2 and append the second after 2. Every concatenation is a Hamilton path on the induced board. Distinct subsets give distinct paths since S can be read off before R−1. A path in an induced subtournament extends to the full tournament by repeatedly inserting a missing vertex (the initial, terminal and first switched pair cover the cases); choosing one extension for each original path is injective under restriction. Thus

    H(T_R) ≥ 2^(R−2−L).

For R≥11, R−2−L≥5 and is nondecreasing. Exact subset DP gives the remaining totals at radii 1,…,10:

    1,1,1,1,1,3,9,19,49,115.

This proves the claimed finite spectrum of the infinite geometric family.

## Why the growth is factorial, not just exponential

Choose k vertices from each of the intervals
     
    I/R=[.21,.31],  J/R=[.59,.69],  K/R=[.81,.91].

Here k can be floor(R/10). The inequalities are strict where necessary: I+J≤1; min(I+K)=1.02>1 while max(I²+K²)=.9242<1; min(J²+K²)=1.0042>1. Thus every cross comparison is oriented I→J→K→I. An alternating path can independently permute the k vertices in each shore; there are three starting shores and (k!)³ assignments. These paths all extend injectively to T_R. In particular H(T_R)≥3(k!)³ for k≥1 and log H≥(3/10)R log R−O(R). The upper bound (R+1)! gives the stated order. No within-shore comparison enters this proof.

This explains one separation from the Gauss-circle statistic: it counts a quadratic number of arcs, whereas three separated interval comparisons already create room for factorially many orders. It is not a lower bound for every tournament with the same number of reversed arcs, nor a proof about which large individual counts the full-cap family attains.

```js
function H(R){
 const n=R+1,lim=1<<n,a=new Float64Array(n*lim);
 const rev=(i,j)=>i+j>R&&i*i+j*j<=R*R;
 for(let i=0;i<n;i++)a[(1<<i)*n+i]=1;
 for(let mask=1;mask<lim;mask++)for(let i=0;i<n;i++){
   const v=a[mask*n+i];if(!v)continue;
   for(let j=0;j<n;j++)if(!(mask&(1<<j))&&(i<j?!rev(i,j):rev(j,i)))a[(mask|(1<<j))*n+j]+=v;
 }
 return a.subarray(n*(lim-1)).reduce((a,b)=>a+b,0);
}
const got=Array.from({length:10},(_,i)=>H(i+1));
if(got.join()!=="1,1,1,1,1,3,9,19,49,115")throw Error(got);
```
