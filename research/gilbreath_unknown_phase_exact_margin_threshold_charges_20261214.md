# Exact wheel margins without fixing internal phases: contract the threshold graph

**Proved at a fixed radius**, with any crossing span bounds and one shared CRT omission. The full union over compatible internal phase words has successive exact-margin gaps at most the maximum absolute free-class charge in the lifted threshold graph. If each nonzero charge is ±g, the full union is one g-step rail, in physical units. This gives a polynomial test in numerical wheel size on the certified unit-charge subclass, even on crossing graphs of unbounded treewidth. It does not decide arbitrary exact margins or prime realization.

## Proof and algorithm

Combine [Euclid's unknown-phase threshold lift](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md) with [Erdős's fixed-chart rail theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/1ef39dd5054b26707d420ae1eb38e8f0c5729a48/abstract-concepts/gilbreath-overlap-unit-marked-rail-and-zero-cycle-torsion.md). Keep every threshold H_(i,r) = floor((z_i−r)/W). For a margin Σ_i a_i(z_i−z_(i−1)), each threshold of a given prefix has the same coefficient b_i = a_i−a_(i+1), with the appropriate endpoint coefficients. The reconstruction z_i = W−1 + Σ_r H_(i,r) shows that the objective has these coefficients in **physical units**; there is no extra factor of W. The feasible integral threshold vectors represent exactly the wheel-legal potentials for the chosen missed class, rather than a single prefix phase word.

Use any feasible integral threshold potential and retain its tight directed edges in the difference network, including the reference node. The strongly connected components are intrinsic: a directed tight cycle has weight zero and hence is tight at every feasible point. Conversely, any zero-weight cycle is tight at the potential used. Each component has one free integer translation with forced relative offsets, except the reference component. Sum the objective coefficients of **all threshold vertices in each free component**. Let G be the maximum absolute class charge and g the gcd of the nonzero charges. If all charges vanish the margin is constant.

Every two integral quotient potentials connect by moves that increment or decrement one component by one. For a feasible x and a target y, a tight edge entering a component that must increase has its tail also needing an increase. Tight cycles were contracted, so some component needing increase has no such incoming edge. Increasing it by one preserves all difference bounds. Repeat to the coordinatewise maximum, then reverse the same argument from y. Thus every consecutive pair of attained sorted margins has difference at most G, and all margins are congruent to the minimum mod g. If G=g the margin set is exactly the entire g-step rail between network extrema. A constructive witness need not walk any large numerical height: interpolate the minimizing and maximizing quotient potentials to the target score, use common-shift flooring, then split any tied jumps in the topological order of tight incoming edges. Each component moves at most once during this sweep. Averaging brackets the target; when class charges are 0 or ±g no jump skips the desired point on its rail.

One positive result across *all* missed classes follows immediately: if each feasible class passes the G=g test, membership for an exact target is a disjunction of arithmetic-interval tests. It is not a single maximization over independently chosen phases. If some class fails, the bound is still valid for that class, but its internal holes require another test. Besides the existing wheel graph and extrema solves, the certificate needs only one tight-edge SCC decomposition.

### A first-radius certificate from two one-sided inverses

At a fixed missed class, compute the first radius admitting a margin at least T and the first admitting a margin at most T, by the existing two one-sided inverses (reverse the objective for the second). The larger of those radii is the earliest possible exact radius: the feasible set grows with the radius. At that candidate radius, if the threshold-charge test certifies a rail and T lies on it, the candidate is **the** first exact radius. In particular, unit charges suffice. No assumption about charges at smaller radii is required. Across multiple allowed missed classes the minimum of their bracket radii is a global lower bound, attained if one of its minimizing classes passes the charge test. If none passes, further arithmetic is needed; this is a certificate, not a complete exact inverse.

## Actual-prime reference examples

* For (19,23,29), fix endpoints and allow half-gap radius 1. Reject residue 0 mod 3. The exact plus-change rail is {0,1}: the middle can be 23 or 25, so the successful witnesses use different internal phases. The free charge is 1.
* On Erdős's (313,317,331,337,347) crossing example, the hole at 3 survives when *all* internal phases are allowed, with the common omission of 0 mod 3. Write z_1=z_3=t. The two corresponding labels start in residues 2 and 1, so avoiding 0 forces t=0 mod 3. The lifted free charge is 6 in physical units, the exact margin set is {0,6}, and the gap bound is sharp. A real threshold interpolation achieves 3 but is not an integer witness. The nonzero edited tuples are wheel-legal, not necessarily prime.

## Historical draws

- [August Mahler odd-unit chart](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/01-canon/theorems/THM-4082-mahler-renormalized-linear-chart-and-exact-bit-defect.md) retains a transport invariant after reducing to a nearby chart, while the first different bit still detects loss. Here a fixed residue sheet can hide wheel-legal witnesses; keeping all thresholds restores the union, not the original prime distribution.
- [October six-colour port extension](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/05-knowledge/results/six_colour_core_doubling_20261012.md) distinguishes preservation of an entire marked relation from preservation of its cardinality. Here the exact margin set is that relation; read off an interval only after proving the unit-charge criterion.
- [November local Hopf roundable-action notes](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/05-knowledge/results/local_hopf_roundable_wilson_20261126/README.md) distinguish a continuous relaxed range from transporting a marked discrete fold. Here a fractional solution at an interior score can miss every integer witness; no geometric curvature claim transfers.

The real-network method for one arbitrary score, the bounded-treewidth proximity method for exact targets, and the nested quota inverses handle different domains. The result here concerns exact scalar targets in the charge-certified subclass at a given radius. It does not assert magnitude-free first-radius search for arbitrary exact targets, nor resolve the original Gilbreath conjecture.

## Replay

The threshold graph construction in the replay is adapted from Euclid's linked proof. The tight-component check is new here, and independent exhaustive composition enumerations check all phase words on the chosen wheel. Of 1,500 small tests, 676 were feasible, 72 had a nontrivial unit-charge interval, and 214 attained a sharp gap bound greater than one.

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

function charges(d,s,locks,W,miss,k){
 const {N,es}=graph(d,locks,W,miss,k),a=Array(N).fill(0);
 let changed;
 for(let i=0;i<N;i++){changed=false;for(const [u,v,c] of es)if(a[v]>a[u]+c){a[v]=a[u]+c;changed=true;}if(!changed)break;}
 if(changed)return null;
 const R=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j));
 for(const [u,v,c] of es)if(a[u]+c===a[v])R[u][v]=true;
 for(let z=0;z<N;z++)for(let i=0;i<N;i++)if(R[i][z])for(let j=0;j<N;j++)if(R[z][j])R[i][j]=true;
 const B=new Map;
 for(let j=0;j<N-1;j++){
  const v=R[j].findIndex((b,i)=>b&&R[i][j]);
  if(R[j][N-1]&&R[N-1][j])continue;
  const i=Math.floor(j/W),f=(s[i-1]??0)-(s[i]??0);
  B.set(v,(B.get(v)??0)+f);
 }
 return [...B.values()].filter(Boolean);
}
function exact(d,s,locks,miss,k){
 const A=new Set,n=d.length,z=[0],h=[0];for(let x of d)h.push(h.at(-1)+2*x);
 function at(i,m){
  if(miss.some(([p,a])=>md(h[i]+2*z[i],p)===a))return;
  if(locks.some(([x,y,b])=>Math.max(x,y)===i&&z[y]-z[x]!==b))return;
  if(i===n){A.add(m);return;}
  for(let a=Math.max(-k,1-d[i]);a<=k;a++){z[i+1]=z[i]+a;at(i+1,m+s[i]*a);}
 }
 at(0,0);return [...A].sort((a,b)=>a-b);
}
function audit(d,s,locks,W,miss,k){
 const C=charges(d,s,locks,W,miss,k),A=exact(d,s,locks,miss,k);
 if((C===null)!==(A.length===0))throw Error("feasibility");
 if(!C)return null;
 const L=Math.max(...C.map(Math.abs),0),gap=Math.max(0,...A.slice(1).map((x,i)=>x-A[i]));
 if(gap>L)throw Error(JSON.stringify({d,s,locks,W,miss,k,A,C,gap}));
 return {L,gap,A,C};
}
console.log(audit([2,7,3,5],[1,0,1,0],[[0,2,0],[1,3,0],[0,4,0]],3,[[3,2]],3));
console.log(audit([2,3],[1,0],[[0,2,0]],3,[[3,2]],1));
let seed=241,rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%m);
let tested=0,feasible=0,unit=0,sharp=0;
for(let i=0;i<1500;i++){
 const n=2+rand(3),d=Array.from({length:n},()=>1+rand(9));
 const s=d.map(()=>rand(3)-1),W=[3,5,15][rand(3)],k=rand(5);
 const miss=W%3===0?[[3,1+rand(2)]]:[];
 if(W%5===0)miss.push([5,1+rand(4)]);
 const locks=[[0,n,0]];
 if(n>2&&rand(2))locks.push([0,n-1,rand(3)-1],[1,n,rand(3)-1]);
 const a=audit(d,s,locks,W,miss,k);
 tested++;if(a){feasible++;if(a.L===1&&a.A.length>1)unit++;if(a.L>1&&a.L===a.gap)sharp++;}
}
console.log({tested,feasible,unit,sharp});

```
