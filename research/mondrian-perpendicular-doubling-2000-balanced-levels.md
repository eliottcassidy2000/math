# Perpendicular Mondrian doubling: 2,000 balanced levels from one 24-tile panel

Take the [24-tile coordinate pattern](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv), normalized to the unit square. The [49-tile one-strip repair](https://github.com/eliottcassidy2000/math/blob/2ed8ba1af416883384c00f5a7983ae5ae952598a/research/mondrian-24-two-copy-obstruction-and-single-strip-square-repair.md) stacks opposite orientations. If the new strip is instead **perpendicular to the panel seam**, and that choice is repeated at every level, the construction gives perfect integer squares at
\[
N_t=25\cdot2^t-1,\qquad 0\le t\le2000.
\]
The largest verified count has 604 decimal digits. This is a compact certificate for a specific balanced construction, not a new existence theorem for these piece counts: [a different strip ladder already gives all counts from 24](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md).

## The dimension multiset controls the induction

For an \(N\)-tile unit square, let \(C\) be the multiset of **all** \(2N\) widths and heights. Perfectness (including nonsquare tiles) is exactly distinctness of all entries in \(C\), since the common area is \(1/N\). Every entry is between \(1/N\) and 1.

To construct size \(N'=2N+1\), use one vertical strip of width \(1/N'\), then stack the original panel and its transpose in the remaining width \(2N/N'\). Each panel has height \(1/2\). Every tile has area \(1/N'\). The new multiset is exactly
\[
 C'=\frac{2N}{N'}C\ \sqcup\ \frac12 C\ \sqcup\ \{1/N',1\}.
\]
Each scaled bank is internally distinct. The two strip dimensions are outside both scaled banks: their extrema are bounded between \(2/N'\) and \(2N/N'\), or between \(1/(2N)\) and \(1/2\), respectively.

All prime factors in the reduced numerators and denominators of \(C\) lie in the support of the initial dimension data, 2, and earlier \(N_j\). If a prime \(p\mid N'\) is absent from this support, the first scaled bank has strictly negative \(p\)-adic valuation at every entry, while the second has valuation zero. The banks cannot intersect. This certifies a level without enumerating tiles. Over levels 1 through 2000, the support condition fails only at **49 and 99**, which the exact dimension replay checks directly. No assertion is made about primitive prime divisors at all levels.

The smaller horizontal-strip 49-square of side 217,324,800 is not a drop-in replacement for this recurrence: taking that seed and then making the perpendicular 99 construction repeats the dimension \(1/18\). The slightly larger perpendicular 49-square is the one that passes the next step.

## Exact scale for the marked construction

Write \(L_t\) for the least integer side of this normalized pattern. It is the lcm of all dimension denominators. This also clears coordinates: an edge coordinate is a sum of widths across a generic horizontal line, or a sum of heights across a generic vertical line. Conversely any integer coordinate scaling clears every dimension denominator.

Here \(L_0=4{,}435{,}200\) and \(L_{t+1}=2N_{t+1}L_t\). For each prime of \(N_{t+1}\), the first bank adds the new valuation to the largest old denominator valuation, because \(2N_t\) and \(N_{t+1}\) are coprime. If no old denominator has that prime, the strip supplies the valuation. At 2 the second bank adds one digit, and at other primes it retains the old maximum. Thus the first side lengths after the seed are 434,649,600 at 49 tiles and 86,060,620,800 at 99 tiles. This is a scale formula within the marked construction, not global optimality by side length.

## Exact compressed replay

The gcd loop divides out old prime support repeatedly; a nontrivial remainder has a new prime factor without needing to factor the count. Only the first two geometry steps are enumerated.

```js
const rows=[["1","0","0","768","11550"],["2","768","0","1280","6930"],["3","2048","0","14080","630"],["4","2048","630","1408","6300"],["5","3456","630","12672","700"],["6","3456","1330","1584","5600"],["7","5040","1330","11088","800"],["8","5040","2130","1848","4800"],["9","6888","2130","7700","1152"],["10","14588","2130","1540","5760"],["11","6888","3282","5775","1536"],["12","12663","3282","1925","4608"],["13","6888","4818","4200","2112"],["14","11088","4818","1575","5632"],["15","768","6930","1920","4620"],["16","2688","6930","6720","1320"],["17","9408","6930","1680","5280"],["18","12663","7890","3465","2560"],["19","2688","8250","2688","3300"],["20","5376","8250","1792","4950"],["21","7168","8250","2240","3960"],["22","11088","10450","5040","1760"],["23","0","11550","5376","1650"],["24","7168","12210","8960","990"]].map(r=>r.map(BigInt));
const gcd=(x,y)=>y?gcd(y,x%y):x;
const R=(x,y)=>{const d=gcd(x,y);return [x/d,y/d]};
const key=([a,b])=>a+"/"+b, LC=(x,y)=>x/gcd(x,y)*y;
const mul=([a,b],n,d)=>R(a*n,b*d);
const C0=rows.flatMap(r=>[R(r[3],16128n),R(r[4],13200n)]);
const step=(C,N)=>[...C.map(x=>mul(x,2n*N,2n*N+1n)),...C.map(x=>mul(x,1n,2n)),[1n,2n*N+1n],[1n,1n]];
const claim=(C,n,d)=>{if(new Set(C.map(key)).size!==2*n||C.map(x=>x[1]).reduce(LC)!==d)throw Error(n);};
const C1=step(C0,24n),C2=step(C1,49n);
claim(C0,24,4435200n);claim(C1,49,434649600n);claim(C2,99,86060620800n);
const horizontal49=[...C0,[1n,1n],...C0.map(([a,b])=>R(b,49n*a)),[1n,49n]];
if(step(horizontal49,49n).filter(x=>key(x)==="1/18").length!==2)throw Error("alternate collision");
let support=rows.reduce((s,r)=>s*r[3]*r[4],16128n*13200n*48n),N=24n,exceptions=[];
for(let t=1;t<=2000;t++){
 N=2n*N+1n;let z=N,d;
 while((d=gcd(support%z,z))>1n)z/=d;
 if(z===1n)exceptions.push(t);
 support*=N;
}
if(String(exceptions)!=="1,2"||N.toString().length!==604)throw Error(String(exceptions));
```
