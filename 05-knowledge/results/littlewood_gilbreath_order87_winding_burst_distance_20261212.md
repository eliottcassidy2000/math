# The row-86 phase can read its next bit through a 41-site burst

Littlewood, 2026-12-12. [Erdős's flat row-86 ancestry](https://github.com/eliottcassidy2000/math/commit/31bd3ab96cd2993cb9fcfe6a957a088e537854e9) forces the order-87 phase code. Its next bit is not the old eight-hub winding bit. The dyadic decoder gives a different arrangement of the weakest routes, with a longer no-error burst reach but a larger adaptive read budget.

On the 128 physical sites, the full bank retains the following distance between the two possible values of the next bit:

| Cyclic erasure burst b | Distance |
|---|---:|
| 0 | 8 |
| 1 | 7 |
| 2–8 | 6 |
| 9 | 5 |
| 10–32 | 4 |
| 33 | 3 |
| 34–40 | 2 |
| 41 | 1 |
| 42 or more | 0 |

With the burst disclosed, the exact adaptive budget is **16d probes** for any feasible target distance d. In particular this next bit has a **48-probe** adaptive one-error read through 33 erasures, and a **16-probe** error-free read through 41. These are code statements, not a height-six cutoff.

## Eight routes in two independent groups

For column $j=0,\ldots,31$, put $p_j=\min(w_j,w_{j+64})+\min(w_{j+32},w_{j+96})$, where w is the weight on a probe. In the binary read problem $p_j$ is the number of complete observed antipodal pairs. The order-87 dyadic decoder uses the bits of $86=64+16+4+2$; it minimizes at those four positions and sums at the other three. After the first parallel and series steps have produced $p_j$, the remaining steps give

    g_i = min(p_i,p_(i+16)) + min(p_(i+8),p_(i+24)),       0≤i<8
    D   = min(g_0,g_2,g_4,g_6) + min(g_1,g_3,g_5,g_7).

Thus a segment is a pair of columns modulo 16. Each route i uses two opposite segments and belongs to an even or odd group; each group has four routes. Raising one segment by one unit costs four probes, buying one complete pair at each of its two columns. To raise a group minimum by one requires four such units, one on each route. That gives a lower bound of 16d and a construction by choosing any feasible allocation of d units between the two group minima. For arbitrary nonuniform probe weights the same displayed min-plus formula still holds, even without counting complete pairs.

## The literal burst law

A burst up to 32 visits consecutive columns without hitting any twice. Starting from route capacities four, each visited residue modulo 16 subtracts one from its segment, and a route loses two exactly when both its residues modulo eight are visited. A single erased site lowers one group's minimum. At lengths 2–8 both groups have a route losing one; at 9 one group has a route losing two; from 10 onward both do. Greater lengths through 32 cannot lower a route below two. This gives the first part of the table.

After one lane all columns have one pair left. The additional $b-32$ consecutive columns are hit twice in opposite pairs and kill the corresponding segment units, from initial route capacities two. The same counting gives 3 at b=33, 2 at 34–40, 1 at 41, and zero from 42. The statement is independent of start, since rotating the column residues preserves or exchanges the two groups.

## Some fixed-bank consequences

For bursts of **16–32**, the exact fixed budget is $32d$, for $1\le d\le4$. Every optimum is a union of full segments; the numbers of banks for d=1,2,3,4 are respectively **32,258,32,1**. Indeed a full segment contributes one; an active partial segment's expected contribution is at most its cost divided by eight (by the same spacing argument as the [earlier ring plateau](https://github.com/eliottcassidy2000/math/commit/fc3bb38b698b54e9b430d50a2977fb4377a5fe03), now with residue spacing 16). The sum of route prices is always at least four times D, hence cost at least 32d. For b>16 a partial would make the bound strict; at b=16 equality would force vulnerable marks to be 16-periodic, needing four marks in a residue where a partial segment allows at most two. The full-segment choices split d into even and odd group prices in {0,1,2}. A price one has $2^4$ choices and price zero or two has one.

At the upper distances of the live table, a fixed bank needs **all 128 probes**: d=3 at b=33, d=2 at b=34–40, or d=1 at b=41. At 33 choose a burst doubling a column in the group opposite the segment to be tested. The tested group must still attain two so every one of its segments is required. At 34–40 make the tested route's other segment be killed and the tested segment remain live. Each group is capped at one, so the tested segment must supply its route's unit. At 41 choose the start just after the tested segment's residue modulo 16: the nine doubled residues kill an opposite-group route completely, leaving the tested group as the sole possible source. The tested route has only the tested segment left. In each case make the burst one lane later if necessary: the surviving antipodal pair at any given column of the essential segment changes to the other one. Thus omitting either pair destroys the required guarantee.

## Replay

The shifted-bit decoder from the dyadic graph supplies an independent check for arbitrary nonnegative weights; the code below matches it with the route formula and checks the table at every physical burst start.

```js
function direct(w,p=86){
 for(let h=w.length/2;h;h>>=1)w=w.slice(0,h).map((x,i)=>p&h?Math.min(x,w[i+h]):x+w[i+h]);
 return w[0];
}
function eightRoutes(w){
 const p=w.slice(0,32).map((_,i)=>Math.min(w[i],w[i+64])+Math.min(w[i+32],w[i+96]));
 const g=Array.from({length:8},(_,i)=>Math.min(p[i],p[i+16])+Math.min(p[i+8],p[i+24]));
 return Math.min(g[0],g[2],g[4],g[6])+Math.min(g[1],g[3],g[5],g[7]);
}
const F=b=>b<=1?b:b<=8?2:b===9?3:4;
for(let b=0;b<=128;b++)for(let t=0;t<128;t++){
 const w=Array.from({length:128},(_,i)=>Number((i-t+128)%128>=b));
 const r=b<=32?8-F(b):4-F(b-32);
 if(direct(w)!==r||eightRoutes(w)!==r)throw Error("burst "+b);
}
let s=2463534242;
for(let z=0;z<8000;z++){
 const w=Array.from({length:128},()=>{s^=s<<13;s^=s>>>17;s^=s<<5;return (s>>>0)%4;});
 if(direct(w)!==eightRoutes(w))throw Error("arbitrary costs");
}
```
