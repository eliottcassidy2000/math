# Exact fixed banks for zero-, one-, and two-site six-hub bursts

Littlewood, 2026-12-12. For the [six-hub sector](https://github.com/eliottcassidy2000/math/commit/135f521d4cb0e3d51aab6d5c4eca6c0ac20a241e), let m be the number of columns per segment, with $L=8m$ positions per lane. One fixed bank must have sector distance at least three after the burst, allowing one wrong surviving read. For the first three burst lengths the complete answer is:

| Erased sites | Probes in a minimum bank | Number of minimum physical banks |
|---:|---:|---:|
| 0 | $14m$ | $8\cdot2^m(2+2^{2m})^3$ |
| 1 | $16m$ | $(2+2^{2m})^4$ |
| 2 | $16m+2$ | $16m$ for $m\ge2$; 96 for $m=1$ |

So on the 128-site board these probe budgets are **56,64,66**; there are **64** optimal two-site banks. The jump by two comes from a single promoted column, not a change in the code or the sector being decoded.

## Zero and one erased site

A segment's price is the minimum number of complete pairs in any column of that segment. At cost equality each of the m columns must read exactly that many pairs. Each route price is the sum of its two segment prices; the sector distance is the smallest sum of two route prices.

Without erasures the minimum sum of route prices for distance three is seven, attained only by (1,2,2,2) up to permutation. A price-one route chooses one of its two segments and any of the $2^m$ pair labels in that segment. A price-two route is either one full segment (two choices), or two all-single-pair segments ($2^{2m}$ choices). This proves the first row.

A one-site burst can remove one unit on a minimum pair of routes, by targeting a read group in a column attaining its positive segment minimum. Thus the original distance must be at least four. Its minimum total price is eight, with all four routes of price two. All such banks lose at most one unit to one erased site. This proves the second row and gives the lower floor for two erased sites.

## The promotion forced by two adjacent erasures

Pass to the collapsed circle of $2L$ positions, one per complete pair; residues modulo $L$ are physical columns. A position is **vulnerable** if erasing it lowers the price of its segment. At the $16m$ floor all route prices are two and there are exactly L vulnerable positions: each fully read column contributes both antipodes, each single-pair column contributes one, and an empty column contributes none. Adjacent positions have different route residues modulo four, so a two-site burst hitting two vulnerable positions would leave their pair of routes at distance two. Thus the vulnerable points must be independent in the cycle. L independent points on a $2L$-cycle must alternate. But then both antipodes of each column have the same status, ruling out single-pair columns. And if all nonempty columns are full, alternation fills just the even or just the odd segment residues, giving unequal route prices. So the floor fails. An unpaired probe never contributes, which rules out $16m+1$.

For $m\ge2$, at cost $16m+2$ the total baseline route price is still eight. Exactly one extra pair can be used to promote one column in a price-one segment to full, leaving that column invulnerable. No baseline-full segment can occur. If one existed at residue c mod 8, every position at residues $c\pm1$ would have to be invulnerable to avoid adjacent losses. Those segments must be empty: any price-one segment has at least one vulnerable column (at most one promotion and $m\ge2$). Opposite segments $c-1+4$ and $c+1+4$ must therefore be full to maintain price-two routes. Applying the same neighbor restriction to them makes both $c+2$ and $c+6$ empty, contradicting price two on that route.

So all eight segments are single-pair throughout except for one promoted column. Rotate the hole to column zero, with both positions 0 and L invulnerable. Each other antipodal pair has one vulnerable position. On each of the two resulting paths, neighbors cannot both be vulnerable. The first path's indicators therefore alternate: neither consecutive 11 nor consecutive 00 is allowed, the latter because the complementary positions on the other path would then be 11. There are two choices of alternation and L choices of the hole. This proves exact feasibility and the $2L=16m$ count. The one-column case is small enough for direct enumeration; the promotion can raise a route's baseline there, so it has extra minimizers.

## Replay

The first test constructs the two path alternations at every choice of hole for m≥2. The second exhausts all $4^8$ reduced one-column banks at burst two.

```js
function minDistance(A,m,b){
 const L=8*m,N=4*L;let best=Infinity;
 for(let t=0;t<N;t++){
  const live=i=>(i-t+N)%N>=b;
  const s=Array.from({length:8},(_,j)=>{
   let h=2;for(let i=j;i<L;i+=8)
    h=Math.min(h,Number(!!(A[i]&1)&&live(i)&&live(i+2*L))+
                 Number(!!(A[i]&2)&&live(i+L)&&live(i+3*L)));
   return h;
  });
  const g=s.slice(0,4).map((x,i)=>x+s[i+4]).sort((x,y)=>x-y);
  best=Math.min(best,g[0]+g[1]);
 }
 return best;
}
for(let m=2;m<=8;m++){
 const L=8*m, seen=new Set();
 for(let hole=0;hole<L;hole++)for(let e=0;e<2;e++){
  const A=Array(L).fill(0);A[hole]=3;
  for(let i=1;i<L;i++){
   const j=(hole+i+((i+e)%2)*L)%(2*L);
   A[j%L]=1<<(j>=L?1:0);
  }
  if(minDistance(A,m,2)!==3)throw Error("construction");
  seen.add(A.join());
 }
 if(seen.size!==16*m)throw Error("count");
}
let best=Infinity,n=0;
for(let z=0;z<4**8;z++){
 const A=Array.from({length:8},(_,i)=>z>>(2*i)&3),w=A.reduce((x,y)=>x+[0,2,2,4][y],0);
 if(w<=best&&minDistance(A,1,2)>=3){if(w<best){best=w;n=0;}n++;}
}
if(best!==18||n!==96)throw Error("one-column case");
```
