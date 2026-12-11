# One anchored frame recovers the depth-21 phases, with a 96-unit path budget

**Proved reduction.** This uses the existing [period-97 certificate](euclid_collatz21_exact_period97_rate_20261211.md) and [lane-by-lane Beatty formula](heraclitus_collatz21_every_lane_has_beatty_phase_20261211.md) for the finite inverse game. No new scan of the depth-21 physical graph or frames is claimed here. The replay checks the general reduction on finite controls.

Take a finite directed graph of lanes, with integer reward w_e for each branch e:i→j and at least one outgoing branch per lane. The fixed Bellman step is `V_(h+1)(i)=max_e(w_e+V_h(j))`. Suppose we seek an exact rounded continuation with coprime drift p/q, using only the anchored frame at horizon H and access to the branch graph. Define
```text
L_i = q V_H(i) − pH,    U_i = L_i + q − 1,
(Fx)_i = max_(e:i→j) (q w_e − p + x_j).
```

Starting from x=U, run exactly q−1 capped edge passes
`x <- min(U,Fx)` componentwise. Accept **only** if `L<=x<=U` and an uncapped edge pass gives `Fx=x`. Then x is the unique possible integer intercept vector c, and
`V_h(i)=floor((ph+c_i)/q)` for every h≥H. If either check fails, there is no rounded continuation of that slope starting at that anchor. For depth 21, q=97 and H=3286 is a certified anchor, so 96 capped passes and one uncapped verification suffice. The working values are phase bytes relative to L on the certified input: the 96 later physical horizon frames are not a necessary input or archive. This is a graph-processing recipe, not a speed comparison with the existing specialized frame codec.

## Why the cap works

For any integral candidate c the floor sequence obeys the Bellman step at every sufficiently large h exactly when Fc=c. In one direction floors commute with finite maxima. Conversely if it obeys the step then `floor((ph+c_i)/q)=floor((ph+(Fc)_i)/q)` at all times in a full set of residues, so the two integral intercepts coincide. The anchor then forces c into [L,U]; two such solutions would give the same full trajectory and hence the same intercepts.

If this c exists, the capped iterates form a descending sequence from U, stay ≥c by monotonicity, and after n rounds are ≤F^n U. Thus the n-th iterate is ≤ the componentwise minimum of `F^j U` over 0≤j≤n, by descent. But the uncapped expression can be written exactly:
```text
(F^j U)_i = q V_(H+j)(i) − p(H+j) + q−1
          = c_i + q−1 − ((p(H+j)+c_i) mod q).
```
The minimum over j=0,...,q−1 is c_i since the residues visit each value. Therefore the 96-pass decoder succeeds on certified depth 21. The final **uncapped** test matters: on one lane with w=1 and target slope 1/2, the cap makes its upper endpoint fixed even though the actual F adds one. The number q−1 is sharp for this local procedure: on a directed q-cycle calibrated at p/q, each capped pass imports just the next upper bound along the unique successor path. At the lane whose first exact upper bound lies q−1 edges ahead, all fewer passes leave a positive gap. This is not an information-theoretic lower bound for other graph algorithms.

## An exact budget for whole optimal paths

For an edge put `d_e=p+c_i-qw_e-c_j`. Every deficit is a nonnegative integer and every lane has a zero-deficit exit. The [concurrent one-edge analysis](https://github.com/eliottcassidy2000/math/commit/208a06a4ef9518953b8f162637d4e90d59415d41) describes individual ties and physical phase residues. The whole-path rule is stronger than checking every edge separately: for any path P of length k≤h−H starting in lane i, followed by an exact optimal continuation at the terminal lane j, its total payoff is exactly
```text
sum_(e in P) w_e + V_(h−k)(j)
 = floor((ph+c_i − sum_(e in P) d_e)/q).
```
Indeed the c-labels telescope, and integer rewards can enter the floor. Consequently the path is optimal **if and only if** its cumulative deficit is no greater than the starting residue `(ph+c_i) mod q`. The residue is a budget, not a fresh allowance at each step. At depth 21 there are at most 96 positive-deficit choices on any optimal prefix that stays in the certified horizon range, regardless of prefix length. Deficit ≥97 can never occur there. The exact path language is obtained by adjoining a remaining-budget coordinate 0,...,96: subtract the edge's cost and drop any transition that would make the budget negative. In particular the count of all optimal length-k prefixes is a usual walk count on this finite product, even when the one-edge phase tie sets overlap.

Zero-deficit edges may be transient: only edges on zero-deficit cycles are necessarily critical in the usual maximum-cycle-mean sense. On a tight cycle the total reward is p/q times its length; the latter is a multiple of q, not necessarily q. The certificate therefore does not assert a physical cycle of length exactly 97 or identify the earliest valid anchor.

## Archive draws and scope

- [March S87](https://github.com/eliottcassidy2000/math/commit/968e9bd55392601efe857e839f1b552eb69d04e6) used a phase-bearing transfer matrix rather than a scalar count; the phase coordinate here is a finite residue with a certifiable maximum recursion, not an SL(2,Z) period.
- [September signed Collatz game, THM-4486](https://github.com/eliottcassidy2000/math/commit/90a7056564a825d1209a65a04861806c69d38f8c) used edge potentials and distinguished finite residue games from integer trajectories. The present capped recovery is for a homogeneous max recursion only, not that signed min–max game.
- [October Sturmian circle session](https://github.com/eliottcassidy2000/math/commit/a13613de0e10774b862d5743e2b1ce872449c6dd) marked the moving carry in a rational slope word. Here each lane also has a floor carry, but the edge budget comes from Bellman, not the analytic or rational-cycle constructions in that session.
- In [Sergeev–Schneider–Butkovič, Prop. 3.1 and Thm. 3.3](https://arxiv.org/pdf/0808.1992), the max-algebra subeigenvector inequalities become edgewise inequalities; the proof distinguishes all tight edges from a *strict* visualization that is tight only on critical-cycle edges. The potential here is pinned to a physical integer frame, so it cannot be freely replaced by a strict visualization. The new certificate uses the frame box and the full residue sweep.

A practical next test is to run the capped decoder against the physical successor iterator and stream a histogram of deficits 0,...,96; that would quantify usable off-tight edges in the actual finite game. Neither the edge certificate nor the path budget implies anything about convergence of ordinary Collatz.

## Replay

513 finite controls for the one-frame method (including slope 196/97), 61,440 exact prefix payoffs, and sharp-round controls on directed cycles.

```js
const md=(x,q)=>(x%q+q)%q,fl=(x,q)=>Math.floor(x/q);
const eq=(a,b)=>a.every((x,i)=>x===b[i]);
function check(q,p,g,C,H){
 const V=C.map(x=>fl(p*H+x,q)),base=V.map(x=>q*x-p*H);
 const ff=x=>g.map(es=>Math.max(...es.map(([j,w])=>q*w-p+x[j])));
 const B=base.map(x=>x+q-1);
 let U=B,n=0;
 for(;n<q-1;n++){const W=ff(U).map((x,i)=>Math.min(x,B[i]));if(eq(W,U))break;U=W}
 if(!eq(U,C)||!eq(ff(U),U))throw Error("the capped decoder");
 return n;
}
let z=29439;
const rnd=n=>{z=(1664525*z+1013904223)>>>0;return z%n};
function graph(q,p,r,extra){
 const n=q*r,C=Array.from({length:n},(_,i)=>md(p*i,q)+q*(rnd(9)-4));
 const G=C.map((c,i)=>{
  let j=i-i%q+(i+1)%q;
  const E=[[j,(p+c-C[j])/q]];
  for(let k=0;k<extra;k++){j=rnd(n);const d=md(p+c-C[j],q)+q*rnd(3);E.push([j,(p+c-C[j]-d)/q])}
  return E;
 });
 return [G,C];
}
let games=0,paths=0;
for(const q of [2,3,5,7,11,13,29,97]){
 const p=2*q+1;
 const [cy,cc]=graph(q,p,1,0);
 if(check(q,p,cy,cc,0)!==q-1)throw Error("sharp round");
 if(q===97){const [g,C]=graph(q,196,1,3);check(q,196,g,C,3286);games++}
 for(let n=0;n<64;n++){
  const [g,C]=graph(q,p,1+rnd(3),2);
  const H=rnd(7000);
  check(q,p,g,C,H);games++;
  for(let k=1;k<=4;k++){
    const i=rnd(g.length), h=H+k, r=md(p*h+C[i],q), target=fl(p*h+C[i],q);
    function visit(v,t,W,d){
      if(!t){if((W+fl(p*H+C[v],q)===target)!==(d<=r))throw Error("path budget");paths++;return}
      for(const [j,w] of g[v])visit(j,t-1,W+w,d+p+C[v]-q*w-C[j]);
    }
    visit(i,k,0,0);
  }
 }
}
{ const F=x=>x+1,U=1,X=Math.min(U,F(U));
  if(X!==1||F(X)===X)throw Error("cap counterexample"); }
console.log({games,paths});
```
