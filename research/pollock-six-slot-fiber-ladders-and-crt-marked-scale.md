# Six-slot tetrahedral interval ladders with CRT-marked scales

The [sparse-gap ladder](https://github.com/eliottcassidy2000/math/blob/4ac63e1366dd3526f4c17a338cfac0621a22aeb8/research/pollock-sparse-digit-gap-ladder.md) works with smaller fibers. Put T(x)=(x³−x)/6, S=Σx and Q=Σx². Each row is a sorted output chain; "distinct" also requires distinct indices within a representation.

| Slots | Max index | (S,Q) | Endpoints | Outputs | Max gap g | 1+W/g |
|---|---:|---|---|---:|---:|---:|
| 5, repeats allowed | 55 | (140,4974) | 30389,35663 | 128 | 126 | 300/7 |
| 6, repeats allowed | 42 | (129,3527) | 17077,18957 | 343 | 18 | 949/9 |
| 6, distinct | 40 | (117,2935) | 12975,14559 | 155 | 24 | 67 |

These yield intervals of M consecutive sums using 6 log_(949/9) M+O(1) slots with repetition and 6 log_67 M+O(1) without: coefficients 1.2881 and 1.4270 per natural log. The five-slot bank gives 5 log_(300/7) M+O(1), not a five-total theorem. Bootstrap from the earlier consecutive block until it spans the maximum gap. All choices in a final interval have common S and Q.

## Compatible congruences on one physical scale

For an interval of L consecutive sums let X=(L/g)^(1/3). If simultaneous congruences prescribe one scale class mod P, choose the largest s≤X in that class, assuming X≥2P. Differences on the fixed moment fiber scale by s³. A common translation of all indices in the block changes all its outputs by the same constant because S and Q are fixed. As g s³≤L, adjacent translated intervals overlap or touch (as integer intervals), so the exact new length is L'=L+Ws³. In particular

    1 + (W/g)(1−P/X)^3 ≤ L'/L ≤ 1+W/g.

At fixed P the seed reserve L≥g(2P)³ is enough for arbitrary compatible phases thereafter. The ratio is at least 1+W/(8g) and the relative losses O(P/L^(1/3)) are summable, so the required number of rungs changes by only O(1). Varying P works under the same per-rung lower bound on X/P and summability of P/X. Across all blocks the total index is O(M^(1/3)), since the lengths grow geometrically and each selected scale is O(L^(1/3)); in the distinct case shift each block beyond the last occupied index, bounding its translation by the sum of preceding block widths plus endpoint spacings. Conversely, length M requires common total index Ω(M^(1/3)) because the sum of cubes is at most S³.

For the residue class 0 mod P, no positive scale works on the full chain if L<gP³: at the largest gap the scaled translates do not touch. Thus one can keep the actual common scale without losing the asymptotic radix, but CRT existence by itself gives no small initial height. This is a finite model for marked gluing, not a construction of the arithmetic chart in Project Zeros.

## Replay
```js
function check(k,S,Q,b,d,lo,hi,N,g) {
  const h=new Set();
  function go(i,n,s,q,t) {
    if(!n){if(!s&&!q&&lo<=t&&t<=hi)h.add(t);return;}
    if(s*s>n*q||s>n*b||q>n*b*b)return;
    for(let x=i;x<=b&&x*n<=s&&x*x<=q;x++)
      go(x+d,n-1,s-x,q-x*x,t+(x**3-x)/6);
  }
  go(1,k,S,Q,0);
  const a=[...h].sort((x,y)=>x-y);
  if(a.length!==N||a[0]!==lo||a.at(-1)!==hi||
     Math.max(...a.slice(1).map((x,i)=>x-a[i]))!==g)throw Error("certificate");
}
check(5,140,4974,55,0,30389,35663,128,126);
check(6,129,3527,42,0,17077,18957,343,18);
check(6,117,2935,40,1,12975,14559,155,24);
```
