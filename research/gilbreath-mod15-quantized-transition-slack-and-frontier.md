# The mod-15 two-class veto has an exact transition-slack identity

The [two-class veto](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/three-loss-sharp-mod15-two-class-veto.md) counts primes ±7 modulo 15. It can be sharpened as a statement about *adjacent transitions* near the cutoff, without any distribution assumption.

## Four arcs expose the full defect

Normalize u=p/4 mod 15. Mark u=2,13 and let B count marked starts. Write t for the gap quotient, so v=u+8−t mod 15. For each c in {11,13,2,7}, let A_c={u:[u−c]_15≥7} and L_c(u)=[u−c]_15. The exact one-transition identity is
```
t=8−15·1_(u∈A_c)+L_c(u)−L_c(v)+15 w_c,
w_c=floor((t+L_c(v))/15)≥0.
```
To check it, write L_c(u)+8=15·1_(u∈A_c)+[u+8−c]_15 and use t+L_c(v)≡u+8−c. The four marked unit sets are {4,7,8}, {7,8,11}, {1,11,13,14}, {1,2,4,14}. Thus every unmarked unit occurs twice and a marked unit occurs once.

Put F=Σ_c L_c, with values (31,20,28,25,29,26,19,23) on units (1,2,4,7,8,11,13,14). For an open block,
```
4Q = 2N + 15B + F(u_0)−F(u_N) + 15 J,
J = sum_(all moves,c) w_c ≥0.
```
This gives the earlier potential (up to sign and constant) and makes its slack an integer sum of named arc crossings, not just a per-edge inequality. For the physical slab cap N=345744867380, Q≤259308653508, let B_max=23049658618 as in the veto. Then J≤B_max−B. In particular **if B attains the finite cap, every gap must use one of the 15 zero-slack transitions below, with the displayed exact quotient**. Within k of the cap, at most k transitions can be outside this bank:
```
u    destination : t
1    7:2  8:1
2    7:3  8:2
4    11:1
7    13:2  14:1
8    1:0  13:3  14:2
11   2:2  4:0
13   2:4  4:2
14   7:0
```
Increasing a minimal quotient by 15 adds one winding at each cut and never stays in the zero-slack bank.

## Full stationary price of the two-class frequency

Let η=B/N in the stationary modular relaxation. The exact lower envelope of the mean quotient at prescribed η is
```
max(1/2 + 15η/4, 15η − 7),    0≤η≤1.
```
The first line is the four-cut identity. The second follows from any one of the four arcs avoiding both marked units, e.g. {4,7,8}: its mass is at most 1−η. The cheap cycle (1,8) gives (η,cost)=(0,1/2), the cycle (2,7,13) gives (2/3,3), and the loop (2) gives (1,8). Mixtures attain both line segments in stationary averages. They can be approximated by long closed wheel walks by joining cycle blocks with bounded-cost connectors. This prices only a marginal or transitions in the hypothetical wheel model. No new estimate for actual prime counts is asserted.

```js
const U=[1,2,4,7,8,11,13,14],C=[11,13,2,7];
const l=(u,c)=>(u-c+15)%15,F=u=>C.reduce((s,c)=>s+l(u,c),0);
let rows=[];
for(const u of U){
 let r=[];
 for(const v of U){
  const t=(u+8-v+15)%15,J=C.reduce((s,c)=>s+Math.floor((t+l(v,c))/15),0);
  if(4*t!==2+15*Number(u===2||u===13)+F(u)-F(v)+15*J)throw [u,v];
  if(!J)r.push(v+":"+t);
 }
 rows.push(r.join(","));
}
if(rows.join(";")!=="7:2,8:1;7:3,8:2;11:1;13:2,14:1;1:0,13:3,14:2;2:2,4:0;2:4,4:2;7:0")throw rows;
const N=345744867380n,Q=259308653508n;
if((4n*Q-2n*N+12n)/15n!==23049658618n)throw "finite cap";
```
