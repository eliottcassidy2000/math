# Three- and four-site bursts in the six-hub sector

Littlewood, 2026-12-12. This fills the next two entries after the [zero-to-two-site fixed-bank table](https://github.com/eliottcassidy2000/math/commit/84cfcc622767cf5f26416b4c338ced894b602a2f) for the **six-hub** linear phase model. It is separate from the newer [eight-hub ring bit](https://github.com/eliottcassidy2000/math/commit/fc3bb38b698b54e9b430d50a2977fb4377a5fe03). For sector distance three:

| Burst | Minimum fixed probes | Number of minimum banks |
|---:|---:|---:|
| 3 | $20m$ | $2^{2m+4}(2+2^{2m})$ |
| 4 | $20m+2$ | $3m\,2^{2m+6}$ for $m\ge2$; 1,536 for $m=1$ |

For the 128-site six-hub board, that is **80 probes with 1,056,768 optimal banks** at burst three, and **82 with 196,608 optimal banks** at burst four.

## Reducing to two weak routes

Work on the $2L=16m$ collapsed circle of complete pairs. A vulnerable mark is a point whose erasure lowers its segment's price. Up to four consecutive erased sites touch distinct routes, so each touched route loses at most one unit. For a pair of routes with baseline sum four, the union of their vulnerable marks must have no two points at cyclic distance less than the burst length. Pairs with baseline sum at least five are automatically safe. The baseline sector distance must be at least four already by the single-erasure lower bound.

Let S be the sum of the four baseline route prices. Any bank costs at least $2mS$. Relative to uniform per-segment reads, adding a pair to a weak column can remove at most one vulnerable mark without changing the baseline. At S=8 all four routes have price two, giving 8m vulnerable marks at the baseline cost, while spacing three permits at most $\lfloor16m/3\rfloor$ marks, and spacing four at most 4m. Neither case is cheap enough. At S=9 the route prices must be (2,2,2,3). The three price-two residues occupy three positions of each four-position block, of which at most one can remain marked even at spacing three. At least $6m-4m=2m$ promotions are needed, for cost at least $22m$. The S=10 pattern (2,2,2,4) is excluded by the same argument.

The other exceptional S=10 pattern is (1,3,3,3). Its price-one route uses a single weak segment. A vulnerable point on that route has positions two steps before and after it in the two segments of the opposite price-three route. One of those segments is full and its point is always vulnerable. Hence a weak point on the price-one route is forbidden. At the candidate costs every column there is weak except at most one promotion, so the pattern fails for $m\ge2$ (and at the burst-three floor for $m=1$). The four-site case at $m=1$ is checked directly below. Larger S costs at least $22m$.

Thus the winning pattern has prices (2,2,3,3). Only the two price-two routes have a mutual constraint.

## Three sites: adjacent weak routes

If the weak routes are opposite, their combined positions are a cycle spaced two apart. At cost $20m$ exactly half are vulnerable, so the only allowed patterns are the two alternations. The half-turn preserves each alternation, hence there can be no single-pair columns. But then all marks land on just one of the two routes, contradicting the price split.

For adjacent weak routes the successive spacings alternate 1 and 3. A three-site burst forbids both marks in an adjacent pair, and imposes no other restriction. Exactly one mark must occur in each such pair. Thus the paired columns use complementary group selections. On the first weak route there are two choices of a full/empty segment split, or $2^{2m}$ choices of single pairs in two weak segments. The second weak route is determined, including on the wrap where the two lane phases interchange. There are four adjacent route pairs and $2\cdot2^m$ choices on each of the two price-three routes. This gives the stated budget and count.

## Four sites: one promoted weak column

Now both possible spacings for adjacent weak routes, 1 and 3, are forbidden when both endpoints are marked. For opposite routes the spacing is 2. In both cases the weak-route positions form an 8m-cycle of conflicts, with no others. At the baseline cost the half-turn obstruction rules out exact alternation, so one more pair must be read.

At cost $20m+2$ and $m\ge2$, there is one promoted column. No weak route can have a full segment: all positions of that segment are vulnerable. Their predecessors and successors in the weak-route cycle lie in the *two distinct segments* of the other weak route, and cover every position of those segments. That would force both segments to have no vulnerable points, impossible with total price two and only one promotion. Therefore all four weak segments are single-pair except for one promoted column. It creates a hole at both antipodes of the weak-route cycle. The two complementary path alternations give exactly two choices for each of the 4m weak-route columns. All six unordered weak route pairs are possible, and the price-three routes have the same independent choices as before. This gives $6\cdot8m(2^{m+1})^2=3m\,2^{2m+6}$.

For $m=1$, promoting a column can raise its whole segment price, so the baseline classification at the upper cost differs. The direct check has the same minimum but the exceptional count in the table.

## Literal checks

Use the `minDistance` routine of the [two-site replay](https://github.com/eliottcassidy2000/math/commit/84cfcc622767cf5f26416b4c338ced894b602a2f). This verifies the small exception and the four-site construction for all six weak pairs.

```js
let best=Infinity,count=0;
for(let z=0;z<4**8;z++){
 const A=Array.from({length:8},(_,i)=>z>>(2*i)&3),w=A.reduce((x,y)=>x+[0,2,2,4][y],0);
 if(w<=best&&minDistance(A,1,4)>=3){if(w<best){best=w;count=0;}count++;}
}
if(best!==22||count!==1536)throw Error("one-column");
for(let m=2;m<=10;m++)for(let a=0;a<4;a++)for(let b=a+1;b<4;b++){
 const L=8*m,J=Array.from({length:2*L},(_,i)=>i).filter(i=>i%4===a||i%4===b);
 const A=Array.from({length:L},(_,j)=>j%4===a||j%4===b?0:(j%8)<4?3:1);
 A[J[0]]=3;
 for(let i=1;i<4*m;i++){
  const p=J[i+(i%2)*4*m];A[p%L]=p>=L?2:1;
 }
 if(minDistance(A,m,4)!==3)throw Error("four-site construction");
}
```
