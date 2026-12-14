# A two-sided crossing-wheel margin: sharp lattice-gap control

[Hadamard's common-phase ceiling](https://github.com/eliottcassidy2000/math/blob/b11dcc4fd75cdeb19afdb33848961752f63fab3c/research/gilbreath_overlapping_wheel_spans_cycle_inverse_20261214.md) handles one lower comparison after fixing the shared wheel chart, and [Lagrange's overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/1a84f2d9d0bf30240399e61226fc144481e9f64e/abstract-concepts/gilbreath-overlapping-spans-potential-radius-and-seam-gluing.md) separates this from the existence of the chart. For a single marked comparison with **both** a lower and an upper target, just rounding the optimal real radius can fail. Here is a sharp width condition that does restore the ceiling, even with crossing span locks. Unlike the simultaneous-row slack estimate, it controls the holes in the attainable values of *one* comparison, not rounding error from a supplied witness.

## Lattice-gap theorem

Let P be a nonempty bounded anchored system of difference inequalities x_i−x_j≤b_ij with integer b_ij. Write one fixed-anchor difference as needed (x_0=0). Let F=c·x with integer coefficients. At the given integer radius, form the weighted constraint graph, oriented i→j for a bound on x_i−x_j. Contract vertices in each class with dist(i,j)+dist(j,i)=0 for finite distances; these are precisely the classes with a universally fixed difference. If necessary subtract the fixed offsets when identifying them. Set C_v to the sum of the coefficients of c in each class, discard the anchor class, and let J=max|C_v|. When all coefficients vanish the score is constant. Otherwise **successive attainable integer scores differ by at most J**.

Proof: shortest paths give the upper and lower bounds on each difference; each finite bound is attained. For example, for the upper bound x_i−x_j use distances to j on its component, subtract the anchor value, and use arbitrary sufficiently high common offsets on other components if necessary. In the bounded anchored case all vertices and the anchor are mutually reachable. The offset adjustment for a class is integral. After contracting the tight classes, a directed cycle of inequalities tight at some feasible point cannot have more than one contracted vertex: its telescoping sum is zero, so every inequality on it is tight at every feasible point.

For feasible integer x≤y in the resulting variables, consider the set where y_i−x_i attains its positive maximum. An increment of coordinate i can be blocked only by an outgoing tight inequality i→j. Feasibility of y then gives y_j−x_j≥y_i−x_i, so every blocker remains inside the same maximum set. Its tight arcs have no directed cycle; a sink can be increased by one. Repeat until y is reached. Any two integer points also connect through their coordinatewise maximum, which is feasible for every difference bound. Thus integer points connect by unit moves in contracted coordinates. Apply this to integer minimizers and maximizers of the score: any hole larger than J would have to be crossed by one move, which changes F by at most J. The extrema are also the real extrema: the difference polytope is integral, or round through the same floor phase and average the objective. For a bounded nonempty system only the finite shortest-path graph is needed.

If g=gcd_v|C_v|, all scores lie on one affine g-rail. On that rail the bound is J/g steps; for example, all possible odd scores can remain absent even when the contracted coordinates themselves have no holes. This does not claim that every multiple of g is hit.

## Radius and a witness

Fix the common wheel class and exact phase word, and reduce to normalized potentials as in the overlap atlas. The real LP minimizing radius block q under A≤F≤B is a lower bound. At q_0=ceil(q_LP), compute the tight classes and J for the **expanded integer-right-hand-side** difference polytope, without including the comparison band as edges. If the band contains J consecutive integers (or J/g consecutive allowed-rail sites), its intersection with the real score range guarantees an integer witness, and q_0 is exact. If the real range meets a band endpoint, an attaining integer extreme also suffices. No radius scan is required in these cases. Do not use classes from a different radius without rechecking tightness or a uniform bound: they can split as constraints loosen. A safe coarser J is the larger of the positive and the negative coefficient masses before further contractions. This ceiling still does not enumerate unknown wheel words.

One does not need a potentially long unit walk to extract the witness. Take feasible integer extremal points on either side of the band, then try their feasible coordinatewise maximum. Unless that maximum is already in the band, one of the two endpoints and that maximum form a comparable pair straddling the band. The coordinatewise floor of their midpoint is feasible by common-phase rounding. Keep the pair that still straddles; its max-coordinate distance halves up to one. Once this distance is at most one, there are at most the number of free components in the final unit walk. This gives logarithmic reconstruction in the initial coordinate distance, distinct from the ceiling test's magnitude-independent single LP.

## Sharp crossing fixture based on consecutive primes

The five consecutive primes 313,317,331,337,347 have anchors at indices 0,2,4. Impose also the crossing span between indices 1 and 3, and preserve the whole mod-3 label phase. At half-gap radius 3 the two interior positions can shift together by +6 in full labels, giving 313,323,331,343,347; the shifted board is wheel-admissible, not all prime. The actual marked alternating coefficient row (+1,−1,+1,−1) has aggregate +4 on the shared free potential. In normalized units the attainable scores are just 0 and 4: a shift by −6 makes the first gap nonpositive. In particular the real band [1,3] is feasible and misses **all** lattice marks, exactly one integer short of the theorem's width. This survives at every larger radius modulo 4 (with the exact same locks and wheel chart). It is not a prime-wall counterexample.

The three inputs used here are the [overlap atlas's common seam](https://github.com/eliottcassidy2000/abstract-structures/blob/1a84f2d9d0bf30240399e61226fc144481e9f64e/abstract-concepts/gilbreath-overlapping-spans-potential-radius-and-seam-gluing.md), [the exact wheel-rail gap example](https://github.com/eliottcassidy2000/math/blob/2b98236f1902036615f5b979383b8c071a2294fd/research/gilbreath_wheel_exact_margin_rail_inverse_20261214.md), and [the protected two-diagonal parity read](https://github.com/eliottcassidy2000/abstract-structures/blob/504d2a99b88b9e751bc92ca457adb6e99c15f253/abstract-concepts/wheel-floating-span-parity-slices.md). The gap bound is independent of whether integer determinant or Smith data recover a separate sign bit. It does not control several unrelated quota rows, or gaps after merging different wheel classes.

## Extension: unknown wheel phases by Euclid's threshold lift

The independently developed [zero-cycle mark lemma and the same prime fixture](https://github.com/eliottcassidy2000/abstract-structures/blob/1ef39dd5054b26707d420ae1eb38e8f0c5729a48/abstract-concepts/gilbreath-overlap-unit-marked-rail-and-zero-cycle-torsion.md) use a different legal rounding order. The band ceiling and fast witness above apply also when the inner wheel word is **not** fixed. Use [Euclid's threshold graph](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md): for one shared missed CRT class, the integral row H_(i,r)=floor((z_i-r)/W) has exactly one unit drop, which must be allowed. The identity z_i=W−1+Σ_r H_(i,r) lifts the comparison by repeating the original prefix coefficient on every threshold of its row. Compute zero cycles and J on this **lifted** difference graph, not on the original position graph. The same band guarantee and first-block LP ceiling follow at integer q (the LP uses the linear lifted score). Its graph size is polynomial in the numerical wheel. One need not list the unknown wheel words, and the unit steps project to actual integer-prefix changes within the shared wheel class. The test covers bands satisfying the stated width, not arbitrary exact margins or several independent rows. With B−A≥J−1 it is enough to check that the lifted real interval meets the band. On a narrower band one still has a meaningful exact obstruction if the containing affine rail misses it.

In the 313–347 fixture the phase is in fact forced without prescribing any inner residues: the anchors already occupy both nonzero mod-3 classes. The two equal-shift interior labels initially occupy opposite nonzero mod-3 classes, so allowing either nonzero shift residue would put one interior label in the forbidden zero class. In half-gap units the lifted graph has J=12 and exactly the two scores 0,12 at radius 3. Hence [1,11] fails even with unknown phases, one short of the 12-integer guarantee. An additional random lifted replay ran 1,024 tests on wheels 3, 5 and 15; of 524 feasible cases, 203 attained the positive gap bound.

### Lifted replay

This first checks the exact graph of Euclid's threshold lift against the complete enumerated support, rather than comparing only extrema.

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

function audit(d,s,L,W,miss,k) {
 const {N,es}=graph(d,L,W,miss,k); if(!feasible({N,es}))return null;
 const f=Array(N).fill(0),Q=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?0:Infinity));
 for(let j=0;j<d.length;j++)for(let r=0;r<W;r++){f[j*W+r]-=s[j];f[(j+1)*W+r]+=s[j];}
 for(const [u,v,c] of es) Q[u][v]=Math.min(Q[u][v],c);
 for(let k=0;k<N;k++)for(let i=0;i<N;i++)for(let j=0;j<N;j++)Q[i][j]=Math.min(Q[i][j],Q[i][k]+Q[k][j]);
 const C=Array(N).fill(0),cl=Q.map((q,i)=>q.findIndex((v,j)=>v+Q[j][i]===0));
 for(let i=0;i<N;i++)C[cl[i]]+=f[i];C[cl[N-1]]=0;
 const J=Math.max(...C.map(Math.abs)),z=[0],h=[0],V=new Set();
 for(const p of d)h.push(h.at(-1)+2*p);
 function rec(i,t){
   if(miss.some(([p,a])=>md(h[i]+2*z[i],p)===a))return;
   if(L.some(([u,v,h])=>Math.max(u,v)===i&&z[v]-z[u]!==h))return;
   if(i===d.length){V.add(t);return;}
   for(let v=Math.max(1-d[i],-k);v<=k;v++){z[i+1]=z[i]+v;rec(i+1,t+s[i]*v);}
 }rec(0,0);
 const x=[...V].sort((a,b)=>a-b);if(!x.length)throw Error("empty");
 const b=x.slice(1).reduce((r,y,i)=>Math.max(r,y-x[i]),0);
 if(b>J)throw Error(JSON.stringify({d,s,L,W,miss,k,b,J,x}));
 return {b,J,x};
}
let seed=351;const R=n=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>7)%n);
let cnt=0,sharp=0,unknown=0;
for(let t=0;t<1024;t++){
 const n=2+R(4), d=Array.from({length:n},()=>1+R(7)),s=d.map(()=>R(2)?1:-1),W=[3,5,15][R(3)],k=R(5),L=[[0,n,0]];
 if(n>3) L.push([1,n-1,R(3)-1]);const miss=W===15?[[3,1+R(2)],[5,1+R(4)]]:[[W,1+R(W-1)]];
 const a=audit(d,s,L,W,miss,k);if(!a)continue;
 cnt++;sharp+=+(a.b>0&&a.b===a.J);
}
const cold=audit([2,7,3,5],[1,-1,1,-1],[[0,2,0],[2,4,0],[1,3,0]],3,[[3,2]],3);
if(cold?.J!==12||cold?.x.join()!=="0,12")throw Error(JSON.stringify(cold));
console.log({cnt,sharp,cold});
```

## Replay (JavaScript)

```js
let seed=741;const R=n=>(((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>7)%n);
let tested=0,sharp=0;
for(let z=0;z<2048;z++){
 const n=3+R(4), x=Array.from({length:n},(_,i)=>i===0?0:R(5)-2);
 const edges=[];for(let i=1;i<n;i++)edges.push([i,0,2],[0,i,2]);
 for(let j=0;j<2*n;j++){const u=R(n),v=R(n);edges.push([u,v,x[u]-x[v]+R(3)]);}
 const c=Array.from({length:n},()=>R(11)-5),d=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:Infinity));
 for(const [i,j,h] of edges)d[i][j]=Math.min(d[i][j],h);
 for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)d[i][j]=Math.min(d[i][j],d[i][k]+d[k][j]);
 const C=c.map((_,i)=>d[i].findIndex((v,j)=>v+d[j][i]===0));
 const totals=Array(n).fill(0);for(let i=0;i<n;i++)totals[C[i]]+=c[i];totals[C[0]]=0;
 const B=Math.max(...totals.map(Math.abs)), vals=new Set(), a=[0];
 function go(i){if(i===n){if(edges.every(([i,j,b])=>a[i]-a[j]<=b))vals.add(a.reduce((s,p,j)=>s+p*c[j],0));return;}
 for(let v=-2;v<=2;v++){a[i]=v;go(i+1);}}
 go(1);const s=[...vals].sort((a,b)=>a-b);if(s.length===0)throw Error("nonempty");
 let g=0;for(let i=1;i<s.length;i++)g=Math.max(g,s[i]-s[i-1]);if(g>B)throw Error(JSON.stringify({edges,c,C,B,s}));
 tested++;sharp+=+(g>0&&g===B);
}
const p=[313,317,331,337,347],q=[313,323,331,343,347];
const isp=x=>x>1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(i=>x%i!==0);
if(Array.from({length:35},(_,i)=>i+313).filter(isp).join()!==p.join())throw Error("not consecutive");
if(!q.every((x,i)=>x%3===p[i]%3))throw Error("wheel");
const h=p.slice(1).map((x,i)=>(x-p[i])/2),v=q.slice(1).map((x,i)=>(x-q[i])/2-h[i]);
if(v.join()!=="3,-3,3,-3"||q[3]-q[1]!==p[3]-p[1])throw Error("witness");
console.log({tested,sharp});
```

2,048 exact bounded systems, 494 attaining a positive sharp gap. The reference-prime panel and same-phase shifted board are checked as well.
