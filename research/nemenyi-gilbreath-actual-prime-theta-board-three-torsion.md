# A three-torsion board of actual consecutive-prime blocks

Both missing words in the [two-tape completion](https://github.com/eliottcassidy2000/math/blob/bbc279acbfbf71659177b2200967bf6541fd2df4/research/littlewood-gilbreath-actual-crown-board-two-missing-torsion-tapes.md) occur on actual consecutive primes **after dropping the common root-wheel phase**. A six-entry subboard alone gives Z/3. It is a 2-by-3 theta board (two prefixes with three common suffixes), not the original 3-by-3 hexagon. Its entries are independently realized at the roots below; the roots are not in additive row-plus-column placement.

| Half-gap tape | Actual prime root | Root mod 2310 | Label |
|---|---:|---:|---:|
| 3263453436 | 1,205,491,353,271 | 1591 | 1 |
| 3263615436 | 257,042,109,091 | 691 | 2 |
| 3263435436 | 118,168,431,421 | 271 | 0 |
| 5423453436 | 93,181,304,641 | 271 | 0 |
| 5423615436 | 93,592,581,661 | 271 | 1 |
| 5423435436 | 328,201,591,681 | 271 | 2 |

The first two tapes are new occurrences. I independently checked all 79 positions in each interval, including the four published roots from the [first scan](https://github.com/eliottcassidy2000/math/blob/df613ffc25d47f7320f801fc9351b7a1a14112f8/research/gauss-gilbreath-cap-six-full-phase-torsion-and-prime-scan.md) and its extension. Every block has eleven consecutive primes, span 78, half-gap cap 6 and fourth row `111111`. The second tape also occurs at 428,961,835,531, in phase 691. In the six displayed blocks the row differences mod 2310 are 1320,420,0, so even the weakened modular additive placement fails for these witnesses.

## Unit elimination

Rows are prefixes 3263 and 5423. Columns are suffixes 453436, 615436 and 435436, respectively. The arithmetic label is half-gap 3 minus half-gap 6 modulo 3, giving array (1,2,0) above (0,1,2). Let the equations be u_i+v_j+w_{z(i,j)}=0. Eliminate the three v_j using the bottom row, then eliminate the difference between the u's using the first column; the remaining equations equate w₁−w₀, w₂−w₁ and w₀−w₂. Put x=w₁−w₀ and y=w₂−w₁. The relations are y=x and 2x+y=0, hence exactly 3x=0 with two free directions. This is an integral torsion statement about the marked board, not a claim of new torsion of prime numbers themselves.

## Exact witness replay

```js
const T=[[1205491353271,1591,[0,6,10,22,28,36,46,52,60,66,78],"3263453436","111111",1],[257042109091,691,[0,6,10,22,28,40,42,52,60,66,78],"3263615436","111111",2],[118168431421,271,[0,6,10,22,28,36,42,52,60,66,78],"3263435436","111111",0],[93181304641,271,[0,10,18,22,28,36,46,52,60,66,78],"5423453436","111111",0],[93592581661,271,[0,10,18,22,28,40,42,52,60,66,78],"5423615436","111111",1],[328201591681,271,[0,10,18,22,28,36,42,52,60,66,78],"5423435436","111111",2]];
function prime(n) {
  if(n%2===0)return n===2;
  for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
  return n>1;
}
for(const [n,phase,offsets,tape,fourth,label] of T) {
  const got=Array.from({length:79},(_,i)=>i).filter(i=>prime(n+i));
  let g=got.slice(1).map((i,j)=>(i-got[j])/2), row=g;
  for(let j=0;j<4;j++)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
  if(n%2310!==phase || got.join()!==offsets.join() ||
     g.join("")!==tape || row.join("")!==fourth || (g[2]-g[5]+9)%3!==label)
    throw Error("witness mismatch");
}
```

## Targeted scan

The compatible phases for the first missing tape are 271,541,961,1531,1591,1951 modulo 2310, and for the second are 271,481,691, by rejecting any residue obstructed at a retained site by 3,5,7 or 11. Separate from the earlier census, the scan tested both targets in the named phase for indices 200 million to below 400 million, and all their other phases below 200 million. It then extended the first target by 400 million more indices in each compatible phase. The new consecutive hits were exactly those listed above. In the first target's phase 1591 at 1,030,026,060,961 all desired sites are prime but an extra prime at +18 invalidates adjacency, just as at the earlier named-phase near miss. For speed the scan screened each retained site modulo small primes, and used a Fermat congruence only as a rejection filter. All retained-site hits and adjacency conditions were decided by exact division.

The common-phase, prescribed-placement problem and the original six-way hexagon realization remain open here.
