# The two Gilbreath spike counts read the opposite row's binary fiber

Keep the fixed prime ancestry through 80,420,113 and the two positive synthetic terminal half-gaps u,v. Set M=2,345,738 and m=2,346,260. Let A=1,376,361,802,287 and B=1,375,049,050,961 be the eventual numbers of v giving height zero at the odd and even apex, respectively. Their eventual height-one counts are A+m and B+m.

For every h≥2 the exact number of v giving apex height h is:

| u | Odd row 4,692,519 | Even row 4,692,520 |
|---|---:|---:|
| 1 through M+h−1 | 1 | 1 |
| M+h | B | A+1 |
| M+h+1 | B+m−1 | A+m+1 |
| M+h+2 onward | 2m | 2m+1 |

Thus the odd spikes give exactly the *even* row's zero count and one below its one count. The even spikes give one above the *odd* row's zero and one counts. This is an identity from complementary weighted charges, not a numerological analogy. It concerns finite synthetic replacements, not prime adjacency or infinite Gilbreath.

## Verification by complementary charge weights

Use the two [odd-row band and envelope formulas](https://github.com/eliottcassidy2000/math/blob/1c38d1587388990f2882b3f432fb9d77e3826846/research/cauchy-gilbreath-adjacent-apex-recentered-sharp-height.md) and [Euclid’s even-row two-tick table](https://github.com/eliottcassidy2000/math/blob/7a3837754422016e376036663d58ac9e9fe026a5/research/euclid-gilbreath-higher-apex-fiber-two-tick-window.md). Write n=2m−1 and let E[j], 0≤j<n, be the old diagonal, with E[n−1]=0. Let P[i]=Σ(j<i) E[j], and W_e be the even-index sum. Here W_e is odd. The two sparse sublevel counts, counting outputs with parity h and value at most h, are A+mh and B+mh+floor(h/2). The two zero counts are
```
A = m + Σ(j odd) ((j+1)/2) E[j]
B = m + Σ(j even) (j/2) E[j] + (W_e+1)/2.
```
The odd formula follows because the odd bands all keep both ends, whereas the even stationary band counts only positive v. Therefore
```
(n(M+1) − Σ(0≤i<n) P[i])/2
  = (n + Σ(0≤j<n) (j+1) E[j])/2
  = A+B−m−1.
```

On either row the dense sublevel count is the number of positive v of the matching parity through T(u)+h, namely ceil((T(u)+h)/2), where T sums its centers. It is dense through M+h+1. Below M+h, both sublevels h and h−2 are dense and their count differs by one. At the two mixed ticks the lower sublevel is sparse. Above them both are sparse, giving 2m and 2m+1 by subtraction.

On the odd row at the *second* mixed tick u=M+h+1 the dense sublevel count is A+B−m−1+mh. Subtract A+m(h−2) to get B+m−1. Moving back one tick reduces the odd dense count by m−1 (its top decreases by n=2m−1 from an even top), so the first spike is B. On the even row the additional center at u=M+h is h. The dense sublevel count is A+B−2m+mh+floor(h/2). Subtract B+m(h−2)+floor((h−2)/2) to get A+1, and the second mixed tick adds m. This proves all four reciprocal counts simultaneously.

As archive parallels, [THM-143's complementary arc counts](https://github.com/eliottcassidy2000/math/blob/fcfe141f76226fd11f774a3b4a24a98ace0f0b97/01-canon/theorems/THM-143-general-co-occ-linearity.md) use complementary contributions to eliminate a mark-dependent quantity; [the Pascal-Hankel edge](https://github.com/eliottcassidy2000/math/blob/68de46b4a7214baaf1c268cc06d82bb6321b1dd9/05-knowledge/results/hadamard_cusp_hankel_zero_multiplicity_pascal_model_20261211.md) makes clear which boundary register is being kept; [the even-apex Brier phase crosswalk](https://github.com/eliottcassidy2000/abstract-structures/blob/eb7573e3c0fad50a822e47d6a86c8a1b33f4ef1c/abstract-concepts/gilbreath-row8192-all-penultimate-gaps-and-fano-equality.md) supplies the independent parity-pair mechanism. Here the shared ledger is the weighted prefix sum, so there is a literal arithmetic transfer.

```js
const A=1376361802287n,B=1375049050961n,m=2346260n,M=2345738n,n=2n*m-1n;
const pSum=5504610158305n-M; // odd-depth prefix sum, removing the last prefix
if((n*(M+1n)-pSum)/2n!==A+B-m-1n)throw Error('cross-row ledger');
for(const h of [2n,3n,10n,1000000000000n]){
 for(const j of [0n,1n]){
  const u=M+h+j, TO=n*u-pSum, TE=TO+(u-M);
  const oddDense=(TO+h+1n)/2n, evenDense=(TE+h+1n)/2n;
  const odd=oddDense-(A+m*(h-2n));
  const even=evenDense-(B+m*(h-2n)+(h-2n)/2n);
  if(odd!==B+(m-1n)*j||even!==A+1n+m*j)throw Error([h,j]);
 }
}
```
