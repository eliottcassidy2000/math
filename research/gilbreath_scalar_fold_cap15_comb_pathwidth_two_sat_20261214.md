# The cap-15 scalar SAT fold remains hard on a subcubic comb

[Gauss's star construction](https://github.com/eliottcassidy2000/math/blob/faa2a74e3a0bb9f29ca295d12b642b66fe422a56/research/gilbreath_scalar_fold_constant_height_star_quotient_sat_20261214.md) shows that the quotient graph alone can be a tree. The [cap-15 literal machine](gilbreath_scalar_fold_unit_target_driver_cap_15_20261214.md) gives a sharper joint restriction: **fixed seed 1, wheel 3, radius 3, all drivers and heights at most 15, and the simple quotient graph is a comb of maximum degree three and pathwidth at most two.** Exact span locks identify named prefix positions; the quotient graph keeps an undirected edge wherever a driver goes between distinct names, ignoring multiplicities and stays. The input remembers the order of the walk, which is critical.

Use a backbone P_1,...,P_n, with the bit vertex X_i attached only to P_i. The initial P_1 perturbation is zero. Pin every P_i to residue zero with the same two locked stays (baseline 2 then 1, labels starting in reference phase 1) used to pin bit residues. Traverse the backbone fully in both directions with baseline 3 on every edge. At radius 3, each such physical driver must be positive; for a perturbation difference divisible by 3 this makes it nonnegative. Since both directions occur, each adjacent backbone difference is zero. This **forces** all P_i to have perturbation zero without identifying their names; merging them would destroy the degree bound. Exact span locks only identify repeated occurrences within each individual P_i or X_i.

Guard X_i by a local excursion from P_i, baseline 3 going and 6 returning, with the usual two fixed-edit phase stays at X_i. Then X_i is 0 or 3. The finite reset to height 1 is unchanged. In the clause program travel from the current backbone site to the next literal's attachment point. For every corridor step, choose baseline 15 on the backbone edge and then 15 on a locked stay at the destination. Both edits are zero. For any 0≤h≤15, | |h−15|−15|=h, so transporting a state along the backbone does not change it. At the appropriate P_i execute the existing literal word, with every constant step a stay and every bit excursion on the sole edge to X_i. At a clause end perform the two reset steps as stays at the current site. All pin and return phase calculations are unchanged; all actual and reference half-gaps and scalar heights stay at most 15. Backbone navigation can use O(n) steps per literal, so the reduction is polynomial.

Bags {P_i,X_i} and {P_i,P_(i+1)} already form a path decomposition in alternating order; in fact the underlying comb is a caterpillar of pathwidth one. Neither bound constrains the number of times a variable's name must be remembered along the **chronological** walk, which is why bounded open-lock width or the laminar solver does not contradict the reduction. To bound bit-leaf visits as well, replace each occurrence of a variable by a fresh bit and enforce equality along its cyclic list via clauses (not x_i or x_(i+1)); each fresh bit occurs in at most three clauses. The two-literal clause uses the same machine and reset. Each leaf then needs at most seven incoming excursions (one guard and two per literal occurrence). The backbone can still be traversed often.

Replay verifies all 2,048 clause-bank/assignment pairs and checks that the quotient is exactly the six-vertex comb in that test. Wheel pins and the bidirectional positivity guard justify using zero backbone values in the exhaustive replay. This is not a consecutive-prime right-edge construction.

```js
const mod=x=>(x%3+3)%3;
function make(n,clauses){
 let t=[{v:0,d:0}],hub=0;
 function add(v,d){t.push({v,d});}
 function pin(v){add(v,2);add(v,1);}
 pin(0);
 for(let u=1;u<n;u++){add(u,3);pin(u);}
 for(let u=n-2;u>=0;u--)add(u,3);
 function move(v,neutral){
  for(;hub!==v;){hub+=Math.sign(v-hub);add(hub,neutral?15:6);if(neutral)add(hub,15);}
 }
 for(let v=0;v<n;v++){move(v,false);add(n+v,3);pin(n+v);add(v,6);}
 let parity=t.reduce((s,j)=>s+j.d,0)%2;
 for(let i=0;i<6+parity;i++)pin(hub);
 for(const c of clauses){
  for(const [v,p] of c){
   move(v,true);
   if(p){add(v,12);add(n+v,12);add(v,12);add(n+v,12);add(v,12);add(v,12);}
   else{add(v,12);add(n+v,12);add(v,6);add(n+v,9);add(v,15);}
  }
  add(hub,3);add(hub,9);
 }
 return t;
}
function play(t,A){
 let h=1,l=7,z=0;
 for(const {d,v} of t.slice(1)){
  const y=v<A.length?0:3*A[v-A.length],g=d+y-z;
  if(g<=0||Math.abs(y-z)>3||g>15)throw Error("gap");
  l+=2*g;z=y;if(mod(l)===0)throw Error("wheel");
  h=Math.abs(h-g);if(h>15)throw Error("cap");
 }
 return h===1;
}
let comparisons=0,solvable=0;
const pool=Array.from({length:8},(_,k)=>Array.from({length:3},(_,i)=>[i,Boolean(k>>i&1)]));
for(let M=0;M<256;M++){
 const clauses=pool.filter((_,j)=>M>>j&1),t=make(3,clauses);
 let yes=false;
 const edges=new Set(t.slice(1).map((v,j)=>[v.v,t[j].v].sort((a,b)=>a-b).join(",")).filter(p=>p[0]!==p[2]));
 if(String([...edges].sort())!=="0,1,0,3,1,2,1,4,2,5")throw Error("comb");
 for(let a=0;a<8;a++){
  const x=Array.from({length:3},(_,i)=>a>>i&1);
  const value=clauses.every(c=>c.some(([v,p])=>Boolean(x[v])===p));
  if(play(t,x)!==value)throw Error("SAT mismatch");
  comparisons++;yes||=value;
 }
 solvable+=yes;
}
console.log({comparisons,solvable});
```
