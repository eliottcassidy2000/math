# A Marcus permanent bound for branching choice pseudoforests

In block \(i\) take \(e_i\) and a vector \(w_i\) supported on one or two distinct coordinate neighbors of \(i\), with no self option. Let \(A\) be the full Gram matrix and \(G_{ij}=\operatorname{per}(A_{ij})\) for its \(2\times2\) blocks. Use two graphs on the coordinate labels:

- The **mutual graph** joins \(i,j\) when each is an allowed option of the other. Let its matching number be \(\nu\).
- The **choice multigraph** places one edge between the two options of each two-option block. Its edge does not generally meet the block's anchor \(i\). A one-option block gives no edge here. Assume the choice multigraph is a pseudoforest (each component has at most one cycle); let \(b\) count the components with a two-edge cycle of parallel edges.

Then
\[
 \operatorname{per}(A)\ \ge\ 2^{n-\nu}(3/4)^b\,\operatorname{per}(G).
\]
In particular this proves the Marcus inequality for this sector, with factor at least \((3/2)^{n/2}\), and factor \(2^{n-\nu}\) if the choice graph is simple. This generalizes the branching-free physical estimate in [Cauchy's even-cycle result](https://github.com/eliottcassidy2000/math/commit/2c43f712bd00aae1bd6ca7bf3353e07edfbc16fd), not the sharp ratio on every family: the square and odd cycle have sharper coupled estimates in Cauchy and [Nemenyi](https://github.com/eliottcassidy2000/math/commit/999dd61f628e515fc47257cc5325783a6a445c67).

## Packet bound: pay one matching edge per genuine ambiguity

Write \(X=\prod_i\|w_i\|^2\). In the homogeneous Fock inner product the monomials \(z^\alpha\) are orthogonal with squared norm \(\prod_u\alpha_u!\). The permanent of a Gram matrix is the squared Fock norm of the product of its linear forms, by expanding the inner product over matchings of the linear factors. The block vectors \(z_iw_i(z)\) have Gram matrix \(G\) in degree two. As every available degree-two monomial \(z_i z_j\) has norm one, use independent packet variables \(Y_{\{i,j\}}\) for them. The packet polynomial is \(\prod_i\sum_j w_{ij}Y_{\{i,j\}}\) and its squared Fock norm is \(\operatorname{per}(G)\).

A term chooses one outgoing edge from each vertex \(i\). Its undirected occupation multigraph has one cycle per connected component (counting a doubled edge as a 2-cycle), because each vertex contributes one edge. All branches are uniquely oriented towards the cycle. A doubled edge gives factorial weight two with no orientation ambiguity; a simple cycle gives ambiguity two only when all cycle edges are mutual, otherwise at most one orientation is available. For any fixed occupation, Cauchy–Schwarz bounds the combined squared coefficient by the sum of its individual squared magnitudes times the number of orientations. The product of that number and its factorial weight is at most \(2^\nu\): charge a doubled edge or a reversible cycle to one mutual edge within that component, and these edges form a matching. Sum over occupations to obtain \(\operatorname{per}(G)\le 2^\nu X\), without any pseudoforest assumption for the choice graph.

## Physical bound: peel branches, then pay for the cycle collisions

The physical polynomial is \(\prod_i z_i\prod_i w_i(z)\). A term for a two-option block chooses one endpoint of its edge in the choice graph. The orientation is determined from the resulting numbers of choices at each vertex on a tree: peel a leaf to recover the endpoint selected on its incident edge. In a unicyclic component the same peeling uniquely recovers all branch choices; only the cycle is left. One-option blocks give fixed additional loads, so do not affect this reconstruction.

Thus all terms belonging to different branch orientations are orthogonal. Fix one branch orientation. For each vertex, \(d\) is its load from the cycle and \(l\) its load from branches and one-option choices. Since
\[
 (1+d+l)!\ \ge\ 2^l(1+d)!,
\]
its factorial weight is bounded below by the pure cycle weight times two for each non-cycle factor. This also works in tree components where \(d=0\).

On a simple cycle of length \(m\ge3\), all monomials are distinct except the pair of constant directions. Relative to the baseline \(2^m\), nonconstant directions have factorial weight at least \(3/2\) (at least one vertex has load two and one has load zero). Write \(r\) for the product of the absolute values of the two constant coefficients. Combining them loses at most \(2r\). Pairing the nonconstant choices with complements makes their total squared coefficient mass at least \((2^m-2)r\); half this is enough to pay for the loss. Therefore the cycle earns at least the baseline factor \(2^m\) times its coefficient mass.

For a parallel two-edge cycle, normalize both linear forms to norm one. If the two constant-direction masses sum to \(x\), their absolute coefficient product \(r\) obeys \(r\le\min(x,1-x)/2\): it is also the geometric mean of the other two masses. The norm divided by four is at least \(x-2r+\tfrac32(1-x)\ge3/4\), the last inequality following separately for \(x\le1/2\) and \(x\ge1/2\). Thus this cycle pays the factor \(3/4\) relative to baseline. Multiplying over components, then summing the branch coefficient masses, gives \(\operatorname{per}(A)\ge2^n(3/4)^b X\). This proves the claimed ratio. Zero vectors give the trivial zero case.

## A sharp branching example

With labels \(0,\dots,5\), let \(p=(0\,3)(1\,4)(2\,5)\), and let \(f\) have values \((1,2,0,2,3,4)\) in label order. Give block \(i\) options \(p(i)\) and \(f(p(i))\). The choice graph is the triangle \(0,1,2\) with the tail \(2,3,4,5\) attached. The mutual graph has a perfect matching. Taking the pure first option yields physical load one everywhere and packet occupation two at each matching edge, attaining the factor \(2^{6-3}=8\). More generally this achieves equality for any simple choice pseudoforest whose mutual graph has a perfect matching. This does not classify equality when some blocks have two nonzero coefficients.

## Replay

The occupation formulas below verify both separate bounds and the ratio over 2,494 complex-integer pseudoforest cases, including 765 with a parallel cycle, and the branching sharp example.

```js
const Z=[0n,0n],ONE=[1n,0n];
const add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const abs=([a,b])=>a*a+b*b,pc=x=>x?1+pc(x&(x-1)):0;
const fac=n=>n===0?1n:BigInt(n)*fac(n-1);
const range=n=>Array.from({length:n},(_,i)=>i);
function graph(n,P){
 const both=P.map((p,i)=>p.reduce((a,j)=>a|(P[j].includes(i)?1<<j:0),0));
 function match(S){if(!S)return 0;const a=S&-S,i=31-Math.clz32(a),T=S^a;
  let r=match(T);for(let t=T&both[i];t;t&=t-1)r=Math.max(r,1+match(T^(t&-t)));return r;}
 const adj=range(n).map(()=>[]),mult=new Map();
 P.forEach(p=>{if(p.length===2){const [u,v]=p;adj[u].push(v);adj[v].push(u);
  const k=[u,v].sort((a,b)=>a-b).join();mult.set(k,1+(mult.get(k)||0));}});
 let seen=new Set();
 for(const i of range(n))if(!seen.has(i)){
  const K=[i];seen.add(i);let d=0;
  for(const u of K){d+=adj[u].length;for(const v of adj[u])if(!seen.has(v)){K.push(v);seen.add(v);}}
  if(d>2*K.length)return null;
 }
 return [match((1<<n)-1),[...mult.values()].filter(v=>v===2).length];
}
function norm(M){let out=0n;for(const [k,v] of M)out+=abs(v)*k.split(",").reduce((a,b)=>a*fac(+b),1n);return out;}
function run(P,V,sharp=false){
 const n=P.length,[nu,b]=graph(n,P),phys=new Map(),packet=new Map(),
 E=[...new Set(P.flatMap((vs,i)=>vs.map(j=>[i,j].sort((a,b)=>a-b).join())))],
 d=Array(n).fill(1),o=Array(E.length).fill(0);
 const put=(M,k,c)=>M.set(k,add(M.get(k)||Z,c));
 function rec(i,c){
  if(i===n){put(phys,d.join(),c);put(packet,o.join(),c);return;}
  P[i].forEach((j,k)=>{
   const e=E.indexOf([i,j].sort((a,b)=>a-b).join());
   d[j]++;o[e]++;rec(i+1,mul(c,V[i][k]));d[j]--;o[e]--;
  });
 }
 rec(0,ONE);
 const F=norm(phys),G=norm(packet),X=V.reduce((a,v)=>a*v.reduce((s,c)=>s+abs(c),0n),1n);
 const two=i=>2n**BigInt(i);
 if(F*4n**BigInt(b)<two(n)*3n**BigInt(b)*X||G>two(nu)*X)throw Error(["components",P]);
 if(F*4n**BigInt(b)<G*two(n-nu)*3n**BigInt(b))throw Error(["ratio",P]);
 if(sharp&&F!==two(n-nu)*G)throw Error(["sharp",P]);
}
let seed=7897654, rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
const count=[0,0,0];
for(let trial=0;trial<3000;trial++){
 const n=3+rnd(7);
 const P=range(n).map(i=>{
  const p=range(n).filter(j=>i!==j),a=p.splice(rnd(p.length),1);
  if(rnd(5))a.push(p[rnd(p.length)]);return a;
 });
 const g=graph(n,P);if(!g)continue;
 const V=P.map(p=>p.map(()=>{const c=[BigInt(rnd(9)-4),BigInt(rnd(9)-4)];return abs(c)?c:ONE;}));
 run(P,V);count[0]++;if(g[1])count[1]++;
}
const p=[3,4,5,0,1,2], f=[1,2,0,2,3,4], P=p.map(j=>[j,f[j]]);
run(P,p.map(()=>[ONE,Z]),true);count[2]++;
console.log(count);
```
