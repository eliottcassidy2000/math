# Counting the optimal elliptic orientations, not merely their costs

[Euler's price diagram](https://github.com/eliottcassidy2000/math/blob/ee7db8c9b22893758995fba42563e1ca08bf879d/research/euler-elliptic-doubling-tripling-supported-frontiers.md) shows that all four levels of required translation symmetry have the same critical prices. The **number** of optima behaves very differently. Here it is for every positive price, with vertices labeled and only simultaneous reversal of all arrows identified. It is not a count of unlabeled isomorphism classes.

Use the same group, Frobenius action and objective λ D₂+D₃ as in the [all-subgroup frontier](https://github.com/eliottcassidy2000/math/blob/3b331db60419ce360c04c72466f61718e339bb0b/research/elliptic-level11-all-translation-subgroup-joint-frontiers.md). Let A(λ) be the count with full translations. Then:
```
λ interval or value       (0,1/9)  1/9  (1/9,1)  1   (1,9)  9   (9,∞)
A(λ)                      40       1240 1200     3840 240   248 8

required translations      count modulo simultaneous reversal
G                          A(λ)
C31                        A(λ) · 2^4 · R(λ)
C5                         A(λ) · 2^30 · 60
trivial                    A(λ) · 2^111 · 60 · R(λ)
```
Here R(1)=2^20 and R(λ)=2 otherwise. Thus at the common central price a surviving one-dimensional midpoint sector supplies a whole free 20-bit register, invisible to the critical-price list.

## Zero midpoint

Count up to reversal separately in each of the three sectors, then multiply by 2² to restore their relative sign choices. The pure-five sector contributes two: all four assignments on two bits attain the same pair. The pure-31 sector contributes 1,10,5 at its three Pareto positions, since an arbitrary even subset of changes around a five-cycle defines its sign pattern up to reversal. At λ=1 it contributes their sum 16.

In the mixed sector the endmost positions each contribute one (constant and alternating, respectively). At the middle (2,2) orbit-unit position, two doubling changes force one cyclic interval of ones. A nine-slot shift on a twenty-cycle changes twice the lesser of 9, interval length and complement length; the tripling defect is two exactly for interval lengths 9,10,11. This gives 60 patterns, or 30 modulo reversal. At the critical endpoint prices the appropriate pure and mixed contributions add, proving the table for A.

## Nonzero midpoints with disjoint supports

For a five-midpoint and a pure-31 difference, the two costs complement on the 20-cycle. At λ=1 every bit pattern is optimal; away from 1 only the two constant or the two alternating patterns are optimal. This sector contributes R without an extra reversal quotient because reversal has already been taken globally.

For a 31-midpoint and pure-five difference, simultaneous minima occur exactly 60 times before reversal. The following finite certificate checks just 400 candidates: doubling has two anti-cycles of length ten, and on each the single defect location and first bit determine the rest.

~~~js
const edges=[1,3].map((d,k)=>Array.from({length:20},(_,i)=>{
  const a=i%2,b=i>>1;
  return [2*((b+(k?1:4))%10)+(a+d)%2,((a+d)>>1)&1];
}));
const cycles=[], seen=new Set();
for(let i=0;i<20;i++)if(!seen.has(i)){
  let v=[],j=i; while(!seen.has(j)){seen.add(j);v.push(j);j=edges[0][j][0]}
  cycles.push(v);
}
const assignments=cyc=>cyc.flatMap((_,defect)=>[0,1].map(first=>{
  let word=0,x=first;
  cyc.forEach((i,j)=>{word|=x<<i; x^=edges[0][i][1]^(j===defect?1:0)});
  return word;
}));
let count=0;
for(const a of assignments(cycles[0]))for(const b of assignments(cycles[1])){
  const w=a|b;
  const loss=edges[1].reduce((t,[j,s],i)=>t+(((w>>i)^(w>>j)^s)&1),0);
  if(loss===2)count++;
}
if(count!==60)throw Error(count);
~~~

## Overlapping support: count the zero-cost orbits

In exponents mod (4,30), doubling and tripling have steps (1,24) and (3,1). They generate all componentwise scalars: their sum has second component 25 and zero first component; four triples have second component 4 and zero first component; these generate the second cyclic factor, then doubling gives the first. Thus a nonzero component shared by midpoint and difference is classified by the named ratio d/m; when only one of them is nonzero that component has one orbit. Simultaneous sign reversal negates all existing ratios, with no fixed signed orbit as soon as support overlaps. Each unsigned orbit has two independent zero-cost sign choices.

If only the C5 midpoint remains, overlap supplies (4/2)·2=4 orbits, with the second factor the two possibilities for the C31 difference support. If only the C31 midpoint remains it supplies (30/2)·2=30. If both midpoint components remain, the cases with exactly one nonzero midpoint component give 4+30 as before; the case with both nonzero gives (4+30+4·30)/2=77 additional orbits. Their sum is 111. Multiplying the independent sector counts gives the table.

These are finite labeled orientation counts, not BSD rank or a claim of extra geometric symmetry.
