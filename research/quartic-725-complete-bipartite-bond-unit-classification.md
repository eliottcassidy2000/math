# Complete bipartite bond-unit classification over the discriminant-725 quartic

Over K=Q(t), t⁴−t³−3t²+t+1=0, signed integral bond-unit charges on complete bipartite graphs K_(a,b), a≤b, exist **exactly** for stars, for 2=a≤b≤5, and for 3=a≤b≤4. The two missing boundary cases are K₃,₅ and K₄,₄. This is a classification in *this* quartic, not a nonexistence theorem over every quartic.

[Euler's exact K₂,₅ bank](https://github.com/eliottcassidy2000/math/blob/8ff497e1447d1b64e73ae2f1499b47430701c598/research/k25-sharp-quartic-bond-units-discriminant-725.md) already supplies K₂,₅ and excludes K₂,₆. In the same quartic there is a direct K₃,₄ bank: give its three small-shore vertices 1 each, and its four other vertices the vectors
```
(-1,-3,-1,1), (-2,-1,1,0), (1,3,0,-1), (-1,1,0,0).
```
These sum to −3 and are individually units. For each nonempty proper selection of the four, its sum shifted by 1 and by 2 is a unit (exact norm check); these are the remaining bonds. Contracting an edge and, if needed, deleting edges gives the smaller cases. Stars have unit leaves and only bridge bonds. Any nonstar with b≥6 has K₂,₆ as a minor. Any with a≥4 and b≥4 has K₄,₄ as a minor. Minors preserve the tests: on contraction add the charges, and on edge deletion only old tests remain. The cited exclusions and the two below cover every other pair.

## Finite search with all possible charges

Normalize one small-shore vertex to 1. Every opposite vertex b_i is a unit and 1+b_i is a unit, so the larger-shore charges belong to the negatives V of the [complete 162 exceptional-unit menu](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md), which uses [Lorenzini's published count](https://dinolorenzini.franklinresearch.uga.edu/sites/default/files/Lorenzini2024August1.pdf) for completeness. Retain multisets, since duplicate charges can matter.

Let Q be the sums of nonempty proper subsets of the larger shore. The condition on mixed bonds is precisely that each sum of a nonempty proper subset of the smaller shore, plus each member of Q, be a unit. We **do not** require 1 plus the full larger-shore sum to be a unit: when the smaller shore has at least three vertices, that union is not a bond. This leaves 200 and 3013 possible opposite multisets in the two cases.

Fix one opposite charge b₀. Every additional singleton x on the small shore has x/b₀∈V, since x and b₀ are units and x+b₀ is a unit. Filter this finite list by testing x+Q; choose a−2 entries and balance the last. For a=3, proper pair tests follow by complement from singleton tests. For a=4, test the three pairs not involving the last entry, and the other three again follow by complement. No assignment survives in either case.

## Exact BigInt replay

Append the following to the [162-menu verifier](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md), just after constructing U and before the later clique enumeration. The output must be `[3,5,200,0]` and `[4,4,3013,0]`.

```js
const V=U.map(v=>v.map(z=>-z)), add=(a,b)=>a.map((x,i)=>x+b[i]), neg=a=>a.map(x=>-x);
const memo=new Map();
function ok(v){const k=key(v);if(!memo.has(k))memo.set(k,unit(v));return memo.get(k)}
for(const [a,b] of [[3,5],[4,4]]){
 let count=0,hits=0;const W=[];
 function test(S){
  count++;const Q=S.slice(1,-1),s=S.at(-1);
  const good=x=>ok(x)&&Q.every(y=>ok(add(x,y)));
  const C=V.map(x=>mul(W[0],x)).filter(good);
  const fits=x=>Q.every(y=>ok(add(x,y)));
  for(let u=0;u<C.length;u++){
   const x=C[u],p=add(O,x);
   if(a===3){if(good(neg(add(p,s)))){hits++;return}}
   else if(fits(p))for(let v=u;v<C.length;v++){
    const y=C[v];
    if(fits(add(x,y))&&fits(add(O,y))&&good(neg(add(add(p,y),s)))){
     hits++;return
    }
   }
  }
 }
 function visit(start,S){
  if(W.length===b){test(S);return;}
  for(let i=start;i<V.length;i++){
   const T=S.map(x=>add(x,V[i]));
   if((W.length+1===b?T.slice(0,-1):T).every(x=>ok(add(O,x)))){
    W.push(V[i]);visit(i,S.concat(T));W.pop()
   }
  }
 }
 visit(0,[Z]);console.log([a,b,count,hits])
}
const W0=[[-1,-3,-1,1],[-2,-1,1,0],[1,3,0,-1],[-1,1,0,0]]
  .map(v=>v.map(BigInt));
let T0=[Z];
for(const x of W0){if(!ok(x))throw Error("singleton");T0=T0.concat(T0.map(y=>add(y,x)));}
if(String(T0.at(-1))!=="-3,0,0,0")throw Error("balance");
for(const s of T0.slice(1,-1))if(!ok(add(s,O))||!ok(add(add(s,O),O)))throw Error("mixed");
```

Related distinctions: [the binary coordinate minimum](https://github.com/eliottcassidy2000/math/blob/ea2cef0a484d1ff6a278456518fc84cbffd27649/research/gauss-complete-bipartite-bond-residue-dimension.md) is a necessary but not sufficient unit test; [the ternary nonempty-menu obstruction](https://github.com/eliottcassidy2000/math/blob/d667a66977f88d1690382fa1a9e0c720d95b6558/research/graphic-charge-ternary-clone-projective-sharp-caps.md) suggests distinguishing the full selection from a proper one with the same sum; [the sharp real cubic K₃,₄ model](https://github.com/eliottcassidy2000/math/blob/2ea2c7936a3ae01f8d8a02ac01220dfe17a571a5/research/k33-k34-sharp-cubic-bond-units-one-frobenius-exception.md) shows that the residue field and the number of allowable Frobenius lifts are separate further tests. No Frobenius lift or positivity at a marked embedding is assumed here.
