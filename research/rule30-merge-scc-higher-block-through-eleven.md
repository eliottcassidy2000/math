# The recurring 3/5 merge component is a higher-block presentation

The [stride-nine replay](https://github.com/eliottcassidy2000/math/blob/c5d5c593263b3d6e223f6a2a13aa6b13a4e9c568/research/rule30-stride-four-through-seven-collision-entropy.md) shows that the 3/5 rate stops winning the **full** collision problem, but survives in the merge branch. Through every stride from 3 to 11 inclusive, the largest merge SCC is not just isospectral to the stride-three component. It is exactly that component's higher-block presentation, on the same named difference words. Its sizes are 6,8,12,17,24,34,49,70,99. Thus the repeated polynomial 1−z³−z⁵ is coming from the very same shift language.

The inclusion holds at any stride t≥3. A full difference row in the stride-three component reconstructs a binary row up to global complement. Their two evolutions agree everywhere at time three, hence forever. Its higher-block vertices and edges are thus in the merge graph for t. The higher-block presentation is strongly connected, because the original one is; to prove equality at a given t it suffices to verify that the SCC containing one of its vertices has exactly the higher-block size. Beyond stride eleven the reverse inclusion is not asserted.

At strides 10 and 11 the complement branch wins, with certified growth in (1.406894,1.406895) and (1.242456,1.242459), respectively. The other nontrivial merge branch still has determinant 1−z⁵−z⁶ at both strides. The finite verifier below uses functions components, bound and det from the [stride-four-through-seven replay](https://github.com/eliottcassidy2000/math/blob/93fbd81458045fd064e0c99a5b0e0e791fdb88d1/research/rule30-stride-four-through-seven-collision-entropy.md), immediately before its final for loop.

```js
const base=components(3)[0][0], target=[6,8,12,17,24,34,49,70,99];
let W=base.c.slice();
for(let t=3;t<=11;t++){
 const E=components(t), S=E[0].find(s=>s.c.includes(W[0]));
 const C=new Set(S.c);
 if(W.length!==target[t-3]||C.size!==W.length||!W.every(x=>C.has(x)))throw Error(t);
 if(t>=10){
  const bounds=E[1].map(bound);
  const want=t===10?[1406894,1406895]:[1242456,1242459];
  if(String(bounds[0])!==String(want)||bounds.slice(1).some(x=>x[1]>=want[0]))throw Error(bounds);
  if(JSON.stringify(det(E[0][1]))!==JSON.stringify([[0,"1"],[5,"-1"],[6,"-1"]]))throw Error("secondary component");
 }
 const append=(W,L)=>W.flatMap(w=>base.e[(w>>>(L-5))&31].map(v=>w|((v>>4)<<L)));
 W=append(append(W,2*t-1),2*t);
}
```

The distinction is relevant to cross-session gluing: a larger stencil may add physical states without enlarging the persistent language. Comparing only the Perron roots would not distinguish this from two different languages of the same entropy. This is for the random-row complement comparison, not a resolution of a fixed-seed prize.
