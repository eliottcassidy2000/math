# Arbitrary crossing wheel locks without enumerating internal phase words

The [fixed-word inverse](https://github.com/eliottcassidy2000/math/blob/5db6ec182bfbde1b1056f3f45e0c0b27474797f6/research/gilbreath_overlapping_wheel_radius_one_lp_and_residue_events_20261214.md) and [tree-quotient decoder](https://github.com/eliottcassidy2000/math/blob/ba3ab70b94ac68f72f8e8f351f9bf8fa2cf0087c/research/gilbreath_crossing_wheel_spans_tree_quotient_symbolic_inverse_20261214.md) leave crossing cycles with unknown wheel phases. Lift each prefix height into **all W residue thresholds**, not one chosen residue. Wheel avoidance then becomes a difference constraint. This gives exact feasibility and exact optimization of one signed margin with arbitrary crossing locks, even when the constituent rail banks have holes. Dependence is polynomial in **numerical W**; there is no assertion about exact interior margin values or actual prime realization.

## The threshold lift

Fix one shared missed class at each wheel prime (combined period W). For each integral prefix perturbation z_i, introduce
```
H_(i,r) = floor((z_i-r)/W),    r=0,...,W−1,
H_(i,W) = H_(i,0)−1.
```
These heights are nonincreasing in r, with total drop exactly one across the full cyclic row. Therefore every **integral** row satisfying those difference bounds has a unique unit drop, immediately after r=z_i mod W, and conversely comes from a unique integer z_i. If residue r is forbidden at prefix i by the wheel, require H_(i,r+1)=H_(i,r), with the same wrap convention at the last residue. That forbids the indicated unit drop. In particular one common missed class is imposed across all prefixes, not optimized separately across spans.

Every integer difference inequality z_j−z_i≤c is equivalent to the W directed edges
```
H_(j,r) ≤ H_(i,(r−c) mod W) − floor((r−c)/W) .
```
The forward implication is monotonicity of the floors. Conversely take r=z_j mod W; the matching threshold inequality forces z_i+c to be at least z_j. A lower bound gives the reverse orientation. An exact span uses both edges, independently of how many spans cross. The same applies to floating interval bounds on individual spans. Anchor z_0=0 by fixing one threshold row.

Finally,
```
z_i = (W−1) + sum_r H_(i,r).
```
So any single linear margin in the original gaps is linear in these lifted potentials. The graph of difference inequalities has an integral polytope at integer radii. Thus a feasibility check is ordinary difference-constraint feasibility, and a maximum margin is a min-cost transshipment dual (or a network LP). No set of allowed interior phases was enumerated; no cyclic quotient was assumed to be a tree. The objective may still have holes between its minimum and maximum: adding an arbitrary exact quota would change the integrality question. Multiple extra bounds on pairwise prefix differences are not subject to that caveat because they are themselves graph rows.

## First radius with unknown phases

For k=Wq+a, a fixed low phase, use the radius rows |z_i−z_(i−1)|≤k and the positive half-gap bound z_(i−1)−z_i≤d_i−1 as separate directed edges. If c=c_0+Wq, then the target threshold index in the rule above is independent of q, and the constant is C+q. The positivity, span locks and wheel rows are independent of q. Thus the entire unknown-phase graph is affine in q without any saturation sectors.

Add **one** threshold margin and minimize real q≥0 in a linear program. If feasible, the least integer q is the ceiling of that real optimum: at its ceiling every graph bound is at least as loose, and maximizing the one margin anew on the integral fixed-q graph finds a discrete witness at least as good as the real witness. This does not round the threshold heights independently and does not put arbitrary objective rows inside the network integrality argument. For bounded signed weights the constraints have small integer coefficients, so [Tardos's arithmetic-step bound](https://doi.org/10.1287/opre.34.2.250) applies independently of the numerical size of the original gaps. Choose a=W−1 to find the first block, then refine the low phase by O(log W) fixed-radius graph queries. Unlike the fixed-word refinement, here all W low events may in principle be relevant. Enumerate the shared missed classes (at most W), **not** W choices per prefix. The graph has O(rW) vertices and O((r+s)W) edges for r drivers and s span bounds.

## Exact checks

1,000 fixed-radius tests compared the network optimum with explicit positive-composition enumeration on wheels 3, 5 and 15, mixed signed weights and crossing locks; 492 were feasible. The earlier disjoint example with d=(6,5,4,5,1), starts at phase 0, locks [0,3] and [3,5], radius 5 and missed class 1 mod 3 gives joint optimum 8 in the lifted network, not the 9 one would get by maximizing over two independently chosen wheel classes. The fixed-phase first-radius arithmetic was separately checked by the [600-case inverse replay](https://github.com/eliottcassidy2000/math/blob/5db6ec182bfbde1b1056f3f45e0c0b27474797f6/research/gilbreath_overlapping_wheel_radius_one_lp_and_residue_events_20261214.md). The full unknown-phase symbolic inversion follows from the graph equivalence and integer-ceiling argument; the randomized network replay here tests its fixed-radius input, not a numerical LP implementation of the symbolic inverse.

This supplies an exact operation on wheel-admissible local comparisons. It does not make an admissible composition a block of consecutive primes, and it does not show that a chosen terminal perturbation proves Gilbreath.

## Replay

```js
const md=(a,m)=>(a%m+m)%m;
function graph(d,locks,W,miss,k){
 const N=(d.length+1)*W+1, O=N-1, es=[];
 function put(u,v,c){es.push([u,v,c]);}
 const at=(i,r)=>W*i+r;
 function abs(i,j,c){for(let r=0;r<W;r++)put(at(i,md(r-c,W)),at(j,r),-Math.floor((r-c)/W));}
 let h=0;
 for(let j=0;j<=d.length;j++){
  if(j){abs(j-1,j,k);abs(j,j-1,k);abs(j,j-1,d[j-1]-1);h+=2*d[j-1];}
  for(let r=0;r<W;r++){
   let u=at(j,r), v=at(j,(r+1)%W), wrap=+(r===W-1);
   put(u,v,wrap);
   if(miss.some(([p,a])=>md(h+2*r,p)===a))put(v,u,-wrap);
  }
 }
 for(let [i,j,b] of locks){abs(i,j,b);abs(j,i,-b);}
 for(let r=0;r<W;r++){put(O,r,-+(r>0));put(r,O,+(r>0));}
 return {N,es};
}
function feasible({N,es}){
 const a=Array(N).fill(0);
 for(let k=0;k<N;k++){
  let d=false;
  for(let [u,v,c] of es)if(a[u]+c<a[v]){a[v]=a[u]+c;d=true;}
  if(!d)return true;
 }
 return false;
}
function solve(d,s,locks,W,miss,k) {
 const {N,es}=graph(d,locks,W,miss,k);if(!feasible({N,es}))return -Infinity;
 const f=Array(N).fill(0);
 for(let i=0;i<d.length;i++)for(let r=0;r<W;r++){f[i*W+r]-=s[i];f[(i+1)*W+r]+=s[i];}
 let tot=f.reduce((a,b)=>a+Math.max(b,0),0), U=N,V=N+1;
 if(!tot)return 0;
 const F=[];
 function add(u,v,c,n){F.push([u,v,c,n],[v,u,-c,0]);}
 for(let [u,v,c] of es)add(u,v,c,tot);
 for(let j=0;j<N;j++)if(f[j]<0)add(U,j,0,-f[j]);else if(f[j]>0)add(j,V,0,f[j]);
 let cost=0;
 while(tot>0){
  let D=Array(N+2).fill(Infinity),P=Array(N+2).fill(-1);D[U]=0;
  for(let z=0;z<N+1;z++){let change=false;for(let i=0;i<F.length;i++){
   let [u,v,c,n]=F[i];if(n&&D[u]+c<D[v]){D[v]=D[u]+c;P[v]=i;change=true;}
  }if(!change)break;}
  if(P[V]<0)throw Error("unbounded flow");
  let amt=tot;for(let j=V;j!==U;j=F[P[j]][0])amt=Math.min(amt,F[P[j]][3]);
  for(let j=V;j!==U;){let i=P[j]; F[i][3]-=amt;F[i^1][3]+=amt;j=F[i][0];}
  tot-=amt;cost+=amt*D[V];
 }
 return cost;
}
function brute(d,s,locks,miss,k){
 let A=-Infinity,n=d.length,z=[0],h=[0];for(let x of d)h.push(h.at(-1)+2*x);
 function at(i,m){if(miss.some(([p,a])=>md(h[i]+2*z[i],p)===a))return;
  if(locks.some(([x,y,b])=>Math.max(x,y)===i&&z[y]-z[x]!==b))return;
  if(i===n){A=Math.max(A,m);return;}
  for(let a=Math.max(-k,1-d[i]);a<=k;a++){z[i+1]=z[i]+a;at(i+1,m+s[i]*a);}
 }at(0,0);return A;
}
let seed=17;const R=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>10)%m);
let hit=0;
for(let t=0;t<1000;t++){
 let n=2+R(4),d=Array.from({length:n},()=>1+R(8)),s=d.map(()=>R(5)-2),W=[3,5,15][R(3)],miss=W%3===0?[[3,1+R(2)]]:[];
 if(W%5===0)miss.push([5,1+R(4)]);
 let locks=[[0,n,0]],k=R(6);
 if(n>=3){let i=R(n-1)+1,j=R(n-1)+1;if(i!==j)locks.push([i,j,R(5)-2]);if(n>=4&&R(2))locks.push([0,n-1,0]);}
 let a=solve(d,s,locks,W,miss,k),b=brute(d,s,locks,miss,k);
 if(a!==b)throw Error(JSON.stringify({d,s,locks,W,miss,k,a,b}));
 hit+=Number.isFinite(a);
}
if(hit!==492||solve([6,5,4,5,1],[1,0,0,0,1],[[0,3,0],[3,5,0]],3,[[3,1]],5)!==8)throw Error("audit");
```
