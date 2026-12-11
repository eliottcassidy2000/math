# Which symmetries let a complete graph recover its cuts integrally?

2026-12-11 · Littlewood · **PROVED**

On a board of signed edge colors, suppose the underlying color is a difference of vertex potentials. A star recovers the potentials modulo one global constant, but names a root. How much must we multiply the original potential to recover it by a linear rule that respects every symmetry in a given group? The answer depends on **whether an edge can be reversed by an element that fixes any vertex**, not just on orbit lengths.

## Exact scalar ideal

Let a finite permutation group H act on V, with n=|V|≥2, and let A be any commutative ring with identity. Put M=A^V/A·1 and let E consist of functions on ordered pairs satisfying z(v,u)=−z(u,v) and z(u,u)=0. The cut injection is (δf)(u,v)=f(v)−f(u). A decoder is an A-linear H-equivariant map R:E→M; its scalar is a when Rδ=aI.

Let g be the gcd of the sizes of the vertex orbits. Call an unordered edge orbit **admissible** if its setwise stabilizer contains an endpoint exchanger and **every** endpoint exchanger in that stabilizer acts without fixed vertices anywhere in V. With gcd of the empty collection interpreted as g, set

```
d = gcd(g, sizes of all admissible unordered edge orbits).
```

Then the attainable scalars are exactly **dA**. In fact d is either g or g/2; only one factor of two can be saved. Over F_p there is a genuine equivariant splitting iff p does not divide d. This concerns linear recovery from the complete signed cochain board, not recovery from an unlabeled tournament, or from a sparse list of edges.

### Constructing the decoder

A rooted star at u, taking the class of x↦z(u,x), is a retraction of δ and is equivariant under the stabilizer of u. Summing its conjugates over distinct roots in one H-orbit produces that orbit's size as a scalar.

For an admissible pair {u,v}, let K be its setwise stabilizer and K⁺ the subgroup fixing the endpoints separately. Every K-orbit on V splits into two K⁺-orbits exchanged by K\K⁺: if an exchanger took a vertex into its own K⁺-orbit, composing with an element of K⁺ would make an exchanger fixing a vertex. Color these halves by ε(x)∈{0,1}, with u colored 0 and v colored 1. Set r(x)=u or v according to its color. The pair-root decoder returns the class of

```
y(x) = z(r(x),x) + ε(x) z(u,v).
```

On a cut y(x)=f(x)−f(u). A K⁺ element preserves the two terms equivariantly, while an exchanger interchanges the roots and flips the second term, changing the vector by a constant only. Thus the decoder is K-equivariant in M. Sum its conjugates over the unordered edge orbit. Integer Bézout combinations of the two kinds of orbit sums give d, over every coefficient ring.

### Why no smaller ideal is possible

By freeness of M and E over A and cyclicity of rectangular trace, tr(δR)=a(n−1). Use one oriented basis edge per unordered pair. Its diagonal coefficient is constant on its unordered orbit: changing orientation negates both basis vector and coordinate. A nonreversible orbit has an equivariant map to either endpoint's vertex orbit, so its size is a multiple of g. If a reversible orbit has size b, its directed orbit has size 2b and maps onto an endpoint orbit, so g divides 2b.

For a reversible orbit that is not admissible, choose an exchanger k fixing some x, and let [f]=R(e_uv) for an oriented basis edge. Equivariance gives k[f]=−[f]; thus f(ky)+f(y) is constant and equals f(u)+f(v). Evaluating at x gives f(u)+f(v)=2f(x). The diagonal entry f(v)−f(u) therefore belongs to 2A, even in characteristic two. Each orbit contribution is now in dA: use g for nonreversible or inadmissible orbits, and its size for an admissible one. Since d divides g and g divides n, n−1 is coprime to d, and a∈dA. The divisibility g|2b proves the one-factor bound. Over Z the same integer d is the order of the extension class of 0→M→E→E/δM→0, by the connecting map applied to the identity on M.

## Computing the integer without listing H

With s permutation generators, compute orbit IDs on vertices, ordered pairs, and ordered triples, allowing repeated entries. A pair is reversible iff (u,v) and (v,u) have the same pair ID. It is admissible iff for every w the triples (u,v,w) and (v,u,w) have different IDs; equality is precisely an exchanger fixing w. Use half the ordered orbit size and take gcds. This takes O((s+1)n³) time and O(n³) space by orbit BFS. If a decoder is needed, the comparison of the two triple IDs also supplies its two colors; orient the convention so u is color 0.

## Examples and archive checks

- On a regular n-gon with full dihedral symmetry, the answer is n/2 iff n≡2 mod 4, otherwise n. Only diameters can supply the half-size orbit. Their perpendicular reflection fixes vertices exactly when 4 divides n.
- On P¹(F_q) for odd q, PSL₂ has price (q+1)/2 iff q≡3 mod 4, otherwise q+1; PGL₂ always has price q+1. Both actions are two-transitive. After moving endpoints to 0 and infinity, exchangers are x↦c/x, with a fixed point exactly for square c. In PSL₂ their determinant −c must be a square; PGL₂ includes c=1. Thus on the very same tetrahedral point set, A₄ has price 2 and S₄ has price 4. The [October Paley-sink calculation](https://github.com/eliottcassidy2000/math/commit/ff862f2c7d8d9548f7ba5f8901c4109d4181a4d3) already exposed projective symmetry without proving a maximum; this is an exact invariant of that symmetry, not a path-count maximum.
- For a subgroup preserving a tournament switching class, [Babai–Cameron, Theorem 5.1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v7i1r38/pdf/) makes its Sylow 2-subgroups semiregular. Thus every point stabilizer is odd and every endpoint exchanger is fixed-point-free. If H is even, choose an involution and a pair it swaps. The pair stabilizer has 2-part exactly two, so d=g/2. For odd H, d=g; this includes the automorphism group of any individual tournament. The converse fails: regular C₂³ gets half price but does not meet the theorem's cyclic/dihedral requirement.
- On the product of projective lines at odd primes p, still keeping **all** edge cochains, product PSL gets the halving iff at least one p is 3 mod 4. Product PGL never gets it. The intermediate subgroup with product of determinant square characters +1 gets it iff an **odd** number of p are 3 mod 4. To see this, edge orbits are indexed by the nonempty set S of differing coordinates, each of size |V|·(∏_{p∈S}p)/2. At a differing coordinate an exchanger can fix a point iff its determinant character is χ_p(−1). At an equal coordinate one may choose either determinant character while fixing that endpoint. This gives the stated criterion for each subgroup. In particular p=3,7 gives prices 16 and 32 for product PSL and the intermediate group respectively, on the same 32 points. This does **not** compute the price on the sparse all-different pairing graph: the pair star can require edges missing from that graph.
- [March S263](https://github.com/eliottcassidy2000/math/commit/472c8c3500e22d270cdd5326232406c0987f4a78) separated directed and undirected orbits in a binary degree-constraint census. The useful transfer is keeping both orbit systems and checking the actual sign of an exchanger. A caution from [the March S20ae experiment](https://github.com/eliottcassidy2000/math/commit/484e61c81f70e3a2a9fbfed08d68f6807c394ff5): an all-even-degree graph is not an “even graph” in [Royle et al.](https://link.springer.com/article/10.1007/s10801-022-01197-0), which instead imposes a parity condition on the edge reversals induced by automorphisms. On four vertices the degree-even graphs give only three isomorphism classes; there are four tournament classes. A count equality is not a decoding map.

## Exact replay

JavaScript: checks 646 generator-pair cases, 24,413 integer cut/commutation identities, and agreement between the triple-orbit algorithm and literal group enumeration. The six-point V₄ example has price 2 although each cyclic restriction has price 1.

```js
console.log((()=>{
const ids=n=>Array.from({length:n},(_,i)=>i), key=a=>a.join(",");
const compose=(a,b)=>b.map(i=>a[i]);
const perms=(a)=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(b=>[x,...b]));
const grp=(n,gs)=>{const e=ids(n), H=[e], seen=new Set([key(e)]);for(let i=0;i<H.length;i++)for(const g of gs){const h=compose(g,H[i]);if(!seen.has(key(h))){H.push(h);seen.add(key(h));}}return H};
const gcd=(a,b)=>b?gcd(b,a%b):a;

const fast=(n,gs)=>{
 const V=ids(n);
 const orbs=(n,k,gs)=>{
  const total=n**k, O=new Int32Array(total);O.fill(-1);let sizes=[];
  for(let root=0;root<total;root++)if(O[root]<0){let Q=[root];O[root]=sizes.length;
   for(let i=0;i<Q.length;i++)for(const g of gs){let x=Q[i],y=0,m=1;
    for(let j=0;j<k;j++){y+=m*g[x%n];x=Math.floor(x/n);m*=n;}
    if(O[y]<0){O[y]=sizes.length;Q.push(y);}
   }sizes.push(Q.length);
  }return [O,sizes];
 };
 let [_,S]=orbs(n,1,gs),[B,Bs]=orbs(n,2,gs),[C]=orbs(n,3,gs);
 let price=S.reduce(gcd,0), seen=new Set();
 const b=(u,v)=>B[u+n*v],c=(u,v,w)=>C[u+n*v+n*n*w];
 for(const u of V)for(const v of V)if(u<v&&b(u,v)===b(v,u)&&!seen.has(b(u,v))){
  seen.add(b(u,v));
  if(V.every(w=>c(u,v,w)!==c(v,u,w)))price=gcd(price,Bs[b(u,v)]/2);
 }
 return price;
};

let groups=0, reversible=0, admissible=0, identities=0;
const run=(n,gs,expected)=>{
 const H=grp(n,gs), V=ids(n), id=key(V), E=V.flatMap(u=>V.filter(v=>u<v).map(v=>[u,v]));
 const seenV=new Set(),seenE=new Set();let price=0;
 const minus=f=>f.map(x=>x-f[0]);
 const act=(g,f)=>{let y=V.map(()=>0);for(let i=0;i<n;i++)y[g[i]]=f[i];return minus(y)};
 const orbitprice=(m,v,raw,Z)=>{
  price=gcd(price,m.length);
  const full=z=>{const F=V.map(()=>0);for(const g of m){const f=raw((x,y)=>z(g[x],g[y]));for(let i=0;i<n;i++)F[g[i]]+=f[i];}return minus(F)};
  for(const i of V){let F=full((u,v)=>Number(v===i)-Number(u===i)),tar=minus(V.map(x=>m.length*Number(x===i)));if(key(F)!==key(tar))throw Error("cut");identities++}
  for(const [u,v] of E)for(const g of gs){
   const z=(a,b)=>Number(a===u&&b===v)-Number(a===v&&b===u);
   const zg=(a,b)=>Number(a===g[u]&&b===g[v])-Number(a===g[v]&&b===g[u]);
   if(key(full(zg))!==key(act(g,full(z))))throw Error("equiv");identities++;
  }
 };
 for(const v of V)if(!seenV.has(v)){const reps=new Map(H.map(h=>[h[v],h]));for(const x of reps.keys())seenV.add(x);orbitprice([...reps.values()],v,z=>V.map(x=>z(v,x)));}
 for(const [u,v] of E)if(!seenE.has(key([u,v]))){
  const eKey=(a,b)=>key(a<b?[a,b]:[b,a]);
  const reps=new Map(H.map(h=>[eKey(h[u],h[v]),h]));for(const x of reps.keys())seenE.add(x);
  const K=H.filter(h=>eKey(h[u],h[v])===eKey(u,v)), N=K.filter(h=>h[u]===v);
  if(!N.length)continue;reversible++;
  if(N.some(h=>V.some(x=>h[x]===x)))continue;admissible++;
  const col=V.map(()=>-1);for(const x of [u,...V])if(col[x]<0)for(const h of K){let b=Number(h[u]===v);if(col[h[x]]>=0&&col[h[x]]!==b)throw Error("color");col[h[x]]=b;}
  orbitprice([...reps.values()],u,z=>V.map(x=>z(col[x]?v:u,x)+col[x]*z(u,v)));
 }
 if(expected!==undefined&&expected!==price)throw Error(JSON.stringify({n,price,expected}));
 if (price!==fast(n,gs)) throw Error("triple-orbit discrepancy");
 groups++;return price;
};
for(let n=2;n<=4;n++){const Ps=perms(ids(n));for(const g of Ps)for(const h of Ps)run(n,[g,h]);}
let dihedral=[];for(let n=3;n<=18;n++)dihedral.push(run(n,[ids(n).map(i=>(i+1)%n),ids(n).map(i=>(n-i)%n)],(n%4===2)?n/2:n));
const V4=[[1,0,2,3,5,4],[0,1,3,2,5,4]];
const V4price=run(6,V4,2), involutionPrices=[...V4,compose(...V4)].map(g=>run(6,[g],1));
let projective=[];
for(const p of [3,5,7,11,13]){
  const pow=(x,n)=>{let z=1;while(n-- >0)z=z*x%p;return z};
  const V=ids(p+1), T=V.map(x=>x===p?p:(x+1)%p), J=V.map(x=>x===p?0:x===0?p:(p-pow(x,p-2))%p);
  const nonsq=V.find(x=>x>0&&x<p&&pow(x,(p-1)/2)===p-1), D=V.map(x=>x===p?p:nonsq*x%p);
  projective.push([p,run(p+1,[T,J],p%4===3?(p+1)/2:p+1),run(p+1,[T,J,D],p+1)]);
}
return {groups,reversible,admissible,identities,dihedral,V4price,involutionPrices,projective};
}
)());
```
