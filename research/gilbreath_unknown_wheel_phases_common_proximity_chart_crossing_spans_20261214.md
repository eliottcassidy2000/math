# One bounded chart contains every viable wheel phase, even with crossing spans

The [fixed-word flow inverse](https://github.com/eliottcassidy2000/math/blob/9ff3b7b35892a565198fc79569a8f419a282eaa1/research/gilbreath_fixed_wheel_word_overlapping_span_symbolic_radius_by_flow_slopes_20261214.md) and the [fixed-phase LP inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/1a84f2d9d0bf30240399e61226fc144481e9f64e/abstract-concepts/gilbreath-overlapping-spans-potential-radius-and-seam-gluing.md) solve arbitrary span overlaps without searching the physical radius. This gives a different reduction for **unknown** phase words: one unrestricted potential chart contains a representative of *every* feasible phase fiber. On a bounded-treewidth overlap graph, it yields a fixed-radius decoder even with cycles and without requiring the atomic banks to be intervals.

## Common chart theorem

Let P on r+1 potential vertices be defined by integral difference bounds x_v−x_u≤b_uv, with x_0=0. Include all applicable radius, positivity, and overlapping total-span bounds. Assume P bounded and nonempty; the wheel path with a finite radius makes it bounded. Fix modulus W and a linear signed margin c^T x, with integer c and Σc_i=0. Write D=Σ max(c_i,0). This is small for a shared plus/minus comparison.

1. Let x* be **any integral optimum** maximizing the margin over P without wheel constraints. For each nonempty phase fiber x mod W, some optimum in that fiber satisfies
```
        ||x−x*||∞ ≤ r(W−1).
```
This is sharp for general difference systems.
2. For a **prescribed exact margin** T, instead let x* be any real solution of P∩{c^T x=T}. Every phase fiber containing an integral exact solution contains one within
```
        ||x−x*||∞ ≤ W[r+(r+3)D].
```
This handles gaps in the attainable margin that would be missed by optimizing its endpoints. Real feasibility is only used for the common center, not as sufficient evidence for an integer or wheel-compatible witness.

The phase may be any allowed word; an unknown phase means each vertex has a prescribed unary set of allowed residues for the common missed wheel class. The result also covers unique/linked prefix locks. It does not impose several independent signed-margin equalities at once.

## A cut shift proves the maximum-margin case

Among optimum elements y of a given phase take one minimizing the sum of distances to x*. Inspect d_i=y_i−x*_i in increasing order; d_0=0. If some positive d_i>r(W−1), the ordered list between zero and that d_i has a gap of size at least W. Let U be all indices above that gap. Lower y by W on U. Feasibility is preserved: an incoming edge becomes easier, and on an outgoing edge its old difference was at least W below the bound satisfied by x*, because d fell across the gap. The residues stay fixed. Conversely raising x* by one on U is feasible, using the slack at x* on incoming edges from feasibility of y. Optimality of x* therefore implies c(U)≤0, so lowering y on U cannot worsen its margin. The distance decreases, a contradiction. The negative side uses the opposite shift. An integral x* exists by the incidence-matrix integrality of difference constraints. Sharpness: require a nondecreasing chain starting at 0, with sufficiently loose upper steps, maximize −x_r, and in one fiber require x_i≡−i mod W. The unrestricted optimum is the zero chain, but the fiber needs x_r≥r(W−1).

## Preserve an exact margin by cancelling cut charges

For the second claim take a closest integral solution y of that phase with the exact quota. Decompose d=y−x* by its successive height gaps above and below zero, using at most r nested cut directions η_j (signed indicator vectors) with nonnegative lengths g_j. Write g_j=W h_j+e_j, 0≤e_j<W. Shrinking any collection of up to h_j copies of a W-step in these directions preserves residues and difference feasibility: the order of the d_i is unchanged and every difference d_v−d_u moves toward zero without crossing it. Therefore each new edge difference lies between those of y and x*, both feasible. Shrinking any nonempty collection strictly decreases the distance from x*.

Each cut copy has an integer margin charge a_j=c·η_j in [−D,D]. The multiset of these charges (h_j copies for each j) has no nonempty zero-sum submultiset, since removing it gives a closer feasible y of the same exact quota. Moreover |Σ h_j a_j|≤rD because Σ g_j a_j=c^T(y−x*)=0 and 0≤e_j<W. To bound the number of copies, order their nonzero charges by repeatedly adding a charge opposite in sign to the current partial sum whenever both signs remain. Include the initial partial sum 0. This keeps the partial sums in [−D,D] until one sign is exhausted. None can repeat, as the intervening block would be a nonempty zero-sum submultiset. So at most 2D copies are used in that stage. The remaining charges have one sign; their count is at most |Σ h_j a_j|+D≤(r+1)D. If D=0 no full steps can be present. The coordinate bound follows by summing the remaining gaps. This is not independently rounding vertices: the cuts are the joint moves that preserve integrality, inequalities, phase and quota.

## Consequence for crossing-span optimization

With a tree decomposition of width t of the undirected difference graph, restrict each potential to the integers in its common chart interval, rejecting forbidden residues locally. Each bag has at most (2B+2)^(t+1) assignments, where B is the applicable radius above. Check local edges and merge consistent bag states by ordinary dynamic programming. For an exact margin, retain an additive sum register, counted once per vertex; subtract integer centers floor(x*_i). Its numerical range is O(D(B+1)), not the potentially huge absolute target. Thus for any fixed t the decoder runs in time polynomial in r and numerical W (and D for an exact margin) and does not enumerate W^r phase words. With arbitrary crossing graphs this is an exact bounded-domain reduction, not a polynomial-time claim without the width bound. One may enumerate the common CRT missed residue as usual; one may not optimize each subproblem under a different class.

This extends cyclic bounded-width cases beyond the [tree-quotient inverse](https://github.com/eliottcassidy2000/math/blob/ba3ab70b94ac68f72f8e8f351f9bf8fa2cf0087c/research/gilbreath_crossing_wheel_spans_tree_quotient_symbolic_inverse_20261214.md), and differs from the [crossing atomic-rail solver](https://github.com/eliottcassidy2000/math/blob/71f3813298c85045c9450ab88c96c3bb79510c0a/research/hardy_gilbreath_crossing_landmarks_convex_atomic_rails_20261214.md): no interval-filling or atom convexity is assumed. The bound on the common chart is independent of the physical radius and gap sizes, but this note does not provide a magnitude-free inverse for the unknown-phase problem. Nothing assumes wheel admissibility implies consecutive-prime realization. The [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) reappears here as an actual finite chart around a common potential, with exact phase preservation under cut moves.

## Replay

The replay compares every feasible phase optimum on small crossing graphs with its restricted-chart counterpart; checks 14,162 explicit cut repairs (18,317 shifts); and checks 2,586 exact-margin phase fibers against common centers given by interpolation. It also verifies the sharp chain example over multiple sizes and moduli.

```js
const mod=(u,W)=>(u%W+W)%W;
let state=6319;const rnd=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>16)%n;};
function shrink(E,x,y,W,c){
 const R=(x.length-1)*(W-1);
 const feasible=z=>E.every(([u,v,w])=>z[v]-z[u]<=w);
 const val=z=>z.reduce((a,z,i)=>a+z*c[i],0);
 const g=y.slice(),zs=val(g);let moves=0;
 while(g.some((v,i)=>Math.abs(v-x[i])>R)){
  const D=g.map((v,i)=>v-x[i]),b=D.slice().sort((a,b)=>a-b);
  let cut=null;for(let i=1;i<b.length;i++)if(b[i]-b[i-1]>=W){
   if(b[i-1]>=0){cut=[b[i],1];break;}
   if(b[i]<=0){cut=[b[i-1],-1];break;}
  }
  if(!cut)throw Error("no gap");
  const [j,s]=cut,I=D.map(v=>s*(v-j)>=0);
  const xp=x.map((v,i)=>v+(I[i]?s:0));
  if(!feasible(xp)||val(xp)>val(x))throw Error("center optimum");
  for(let i=0;i<g.length;i++)if(I[i])g[i]-=s*W;
  if(!feasible(g)||val(g)<zs||g.some((v,i)=>mod(v-y[i],W)))throw Error("wrong move");
  moves++;
 }
 return {g,moves};
}
let tests=0,steps=0;
for(let trial=0;trial<1250;trial++){
 const n=3+rnd(4),K=2+rnd(6),W=1+rnd(5),E=[],v=[0],c=[0],star=Array(n).fill(0);
 for(let i=1;i<n;i++){v.push(rnd(2*K+1)-K);E.push([i-1,i,K],[i,i-1,K]);c.push(rnd(7)-3);}
 for(let z=1;z<n;z++)star[z]=star[z-1]+v[z];
 for(let a=0;a<n;a++)for(let b=a+2;b<n;b++)if(rnd(3)!==0){
  const u=star[b]-star[a];E.push([a,b,u+rnd(4)],[b,a,-u+rnd(4)]);
 }
 const y=[0],all=[];let best=-Infinity,x;
 function walk(i,F){if(i===n){if(F>best){best=F;x=y.slice();}all.push([F,y.slice()]);return;}
  for(let d=-K;d<=K;d++){y[i]=y[i-1]+d;if(E.every(([a,b,w])=>Math.max(a,b)>i||y[b]-y[a]<=w))walk(i+1,F+c[i]*y[i]);}
 }walk(1,0);
 const R=(n-1)*(W-1),F=new Map(),G=new Map();
 for(const [a,y] of all){const p=y.map(z=>mod(z,W)).join();F.set(p,Math.max(F.get(p)??-Infinity,a));
   if(y.every((z,i)=>Math.abs(z-x[i])<=R))G.set(p,Math.max(G.get(p)??-Infinity,a));}
 for(const [k,z] of F)if(G.get(k)!==z)throw Error("proximity optimum");
 for(let i=0;i<Math.min(12,all.length);i++){
  const y=all[rnd(all.length)][1];steps+=shrink(E,x,y,W,c).moves;tests++;
 }
}
for(let n=2;n<=20;n++)for(let W=2;W<=9;W++){
 const E=[],x=Array(n).fill(0),c=Array(n).fill(0),y=Array.from({length:n},(_,i)=>i*(W-1));
 c[n-1]=-1;for(let i=1;i<n;i++)E.push([i,i-1,0],[i-1,i,n*W]);
 if(shrink(E,x,y,W,c).g.at(-1)!==(n-1)*(W-1))throw Error("sharp");
}
console.log({tests,steps});
let exactTests=0;
for(let trial=0;trial<440;trial++){
 const n=3+rnd(3),W=1+rnd(4),c=[0],E=[],pin=[0];
 for(let i=1;i<n;i++){c.push(rnd(5)-2);E.push([i-1,i,6],[i,i-1,6]);pin.push(pin.at(-1)+rnd(7)-3);}
 c[0]=-c.reduce((a,b)=>a+b,0);
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)if(rnd(2)){
  const z=pin[j]-pin[i];E.push([i,j,z+rnd(5)],[j,i,-z+rnd(5)]);
 }
 const f=y=>y.reduce((s,k,i)=>s+k*c[i],0),A=[],y=[0];
 function gen(i){if(i===n){A.push(y.slice());return;}
  for(let j=-6;j<=6;j++){y[i]=y[i-1]+j;if(E.every(([u,v,w])=>Math.max(u,v)>i||y[v]-y[u]<=w))gen(i+1);}
 }gen(1);
 let L=A[0],U=A[0];for(const v of A){if(f(v)<f(L))L=v;if(f(v)>f(U))U=v;}
 const T=f(L)+rnd(f(U)-f(L)+1),mix=f(U)===f(L)?0:(T-f(L))/(f(U)-f(L));
 const x=L.map((v,i)=>v+mix*(U[i]-v)),D=c.reduce((u,x)=>u+Math.max(0,x),0),r=n-1;
 const radius=W*(r+(r+3)*D),F=new Set(),G=new Set();
 for(const v of A)if(f(v)===T){
  const k=v.map(z=>mod(z,W)).join();F.add(k);if(v.every((u,i)=>Math.abs(u-x[i])<=radius))G.add(k);
 }
 if([...F].some(k=>!G.has(k)))throw Error("exact margin phase left the common chart");
 exactTests+=F.size;
}
console.log({exactTests});
```
