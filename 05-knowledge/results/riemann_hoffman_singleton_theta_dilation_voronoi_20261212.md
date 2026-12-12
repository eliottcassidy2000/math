# A Hoffman–Singleton filling simplex with a seven-step rounding law

The [mass-five census](https://github.com/eliottcassidy2000/math/commit/a3610f6b2fea8f548b05da88cddeaf1d54dfac6a) finds the first triple fibers on a (1,5,5) theta. At dilation t this face has **(t+1)(t+2)/2 integral fillings**. The least-Euclidean-norm rational filling is integral exactly when 7 divides t. The optimal integral filling is unique except at t ≡ ±1 mod 7, when exactly three tie. This is a rounding obstruction, not a positive cone hole.

## State flow and the coordinate face

Use labels {2,13,33,148,153} from the [five-label census](https://github.com/eliottcassidy2000/math/commit/ca5803c68f1e425a8415428632a18622514998e5). The replay checks the following routes exhaust the switches on the marked states and labels.
```
291 — 303
291 — 5 — 320 — 294 — 40 — 303
291 — 173 — 30 — 314 — 48 — 303
```
Give all those states and labels demand t and all other sites zero. Write a,b,c for the three first-edge weights. Degree-two states force weights alternating x and t−x on a route whose first weight is x. Both branch equations are a+b+c=t since all routes are odd. Each unit vertex uses the five labels once, so all three charts agree on the entire dilated simplex. Counting nonnegative integer compositions gives the formula.

For arbitrary integer margins on an odd theta with zero label change, each path instead gives an integer-ended interval [L_i,U_i] for its first edge, after any tree edges have been forced. The remaining branch constraint is a prescribed sum S. The filling count is the coefficient of z^(S−ΣL_i) in ∏(1+z+…+z^(U_i−L_i)). This is an exact count, including when some intervals collapse.

## Exact geometry of 3 → 5

For the abstract (1,2m+1,2m+1) odd theta, m≥1, put D=2m+3. The squared flow norm is a²+(m+1)(b²+c²)+m[(t−b)²+(t−c)²]. The real minimizer is (t/D,(m+1)t/D,(m+1)t/D). Completing the square gives the exact excess
```
[(D a−t)² + D(D−2)(b−c)²] / (2D).
```
The plane a+b+c=t is a translate of the triangular A₂ lattice. The rectangular coordinates (a,b−c) give a checkerboard grid with b−c ≡ t−a mod 2 and the stated anisotropic metric.

Choose the integer a of parity t nearest t/D. It is unique: a tie would mean t/D is an integer of opposite parity to t, impossible for odd D. This choice is in [0,t], since t is an allowed endpoint and the smallest allowed a is 0 or 1. Let δ=|a−t/D|, so Dδ is even and at most D−1. The best imbalance b−c for this parity is 0. The best possible opposite-parity numerator is at least D²(1−δ)²+D(D−2), using imbalance ±1. The balanced numerator D²δ² is no larger, with equality exactly at Dδ=D−1, i.e. t≡±1 mod D. At those residues the closest opposite-parity a is either the floor or ceiling of the noninteger t/D; it is at least 0 and at most t−1 (for t=1 it is 0), so both signs are realized. Thus the three-way ties are genuine nearest-lattice ties. Equivalently, the optimal excess is r²/(2D), where r is the representative of (D−1)t mod 2D in [−D+1,D−1].

Extending the two long paths from 3 to 5 leaves the simplex count unchanged but changes the exact rounding denominator from 5 to 7. The (1,3,3) graph is only an abstract control: it contains a 4-cycle, so it is not an actual Hoffman–Singleton switch face. In the actual face the excess by t mod 7 has numerators (0,36,4,16,16,4,36) over 14. At t=1 the three integral fills have norm squared 5; the least-norm real fill has norm squared 17/7. This is the least-norm read **restricted to the face**, not the full-chart canonical inverse or a global shtuka identification.

## Archive connections

- [Marked honeycomb clearance detours](https://github.com/eliottcassidy2000/math/commit/e9ade2c75b5cc770d78f2231f8cea8fc91ecdce5) eliminate route variables before a planar lattice minimization; here the fixed checkerboard and its quadratic metric replace the random lattice and linear detour.
- [Ferrers variance and diagonal agreement](https://github.com/eliottcassidy2000/math/commit/f4d5c0dbec06998e6ab488e10a15d833ac226720) keeps the parity correction in a quadratic read; here parity changes the rounding but not the simplex count.
- [Lonely Runner envelope crossings](https://github.com/eliottcassidy2000/math/commit/3c8823c0e08baf9f2a1609bb84fb106d9e863bbf) suggested solving the exact crossover, not just bounding the lower envelope of the two parity families.

## Replay

Append to the [switch generator](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633) after the definition of `choices` and before `const l=[176,304]`. Checks the exact face, both state halves, all three label lists, and 408 dilation cases.

```js
const routes=[[291,303],[291,5,320,294,40,303],[291,173,30,314,48,303]];
const labels=[2,13,33,148,153], states=[...new Set(routes.flat())];
const actual=states.flatMap((v,i)=>states.slice(0,i).flatMap(u=>labels.includes(Sw[u][v])?[[Math.min(u,v),Math.max(u,v)].join(",")]:[])).sort();
const expect=routes.flatMap(r=>r.slice(1).map((v,i)=>[Math.min(v,r[i]),Math.max(v,r[i])].join(","))).sort();
if(states.length!==10||states.filter(i=>types[i]===0).length!==5||actual.join(";")!==expect.join(";"))throw Error("face");
for(let a=0;a<3;a++){
 const es=routes.flatMap((r,b)=>r.slice(1).flatMap((v,i)=>i%2===+(a!==b)?[Sw[v][r[i]]]:[])).sort((u,v)=>u-v);
 if(es.join(",")!==labels.join(","))throw Error("labels");
}
for(let m=1;m<=8;m++)for(let t=0;t<=50;t++){
 const D=2*m+3;
 let r=(D-1)*t%(2*D);if(r>D)r-=2*D;
 let best=Infinity,n=0,total=0;
 for(let a=0;a<=t;a++)for(let b=0;b<=t-a;b++){
  const c=t-a-b,q=(D*a-t)**2+D*(D-2)*(b-c)**2;
  if(q<best){best=q;n=0;}if(q===best)n++;total++;
 }
 if(best!==r*r||n!==(Math.abs(r)===D-1?3:1)||total!==(t+1)*(t+2)/2)throw Error([m,t]);
}
```
