# Identical apex counts and spectra can hide different metagraph fibers at 81

Consider a tournament T with a new apex whose contact mask is S⊆V(T). Keep the apex pointed. The marked attachment fiber uses Aut(T)-orbits of the masks as vertices; two are adjacent when one apex contact can be flipped to pass between them. Also consider the weighted quotient operator, whose entry counts the one-contact flips from a representative into the other orbit. These are fibers over a fixed marked deletion, not the ordinary unpointed arc-flip graph.

**There are explicit uncolored 81-vertex tournaments A and B with identical apex orbit counts in every degree and identical spectra of the weighted contact-flip operator, but different rooted attachment graphs even after removing the weights.** Each individual cyclic restriction of the underlying two automorphism actions agrees. An integral group transfer still distinguishes them.

## 1. The apex polynomial is the weighted-quotient spectrum

For G=Aut(T), the polynomial whose coefficient o_k counts G-orbits on k-contact masks is, by Burnside,

    O_T(z) = (1/|G|) Σ_g product over cycles C of g of (1+z^|C|).

Fourier characters of the Boolean cube are indexed by subsets. A character supported on k coordinates has eigenvalue n−2k for the one-contact flip operator, and the group permutes the characters through its action on k-subsets. Passing to invariant functions gives the quotient eigenvalue n−2k with multiplicity o_k. Thus knowing the full apex orbit polynomial determines this weighted spectrum, not necessarily the graph. This complements the [pointed attachment multiplicities](https://github.com/eliottcassidy2000/math/commit/26f96f436bb67bdf42d40d4c8c2b4f0df45402ee).

## 2. Build two actual tournament automorphism actions

Let G=F₃² act by translation. Compare the two G-sets

    X_A = G plus three fixed points,
    X_B = disjoint union of G/H for the four lines H≤G.

Both have size twelve. A nonzero translation fixes three points in either case: the fixed points in A, the one quotient orbit for its own line in B. The other nine points form three 3-cycles. The underlying permutation-character identity is the elementary abelian rank-two [Brauer relation](https://ems.press/content/serial-article-files/7095#page=21). Its use here requires both actions to be realized by full automorphism groups of tournaments, not merely included as subgroups.

Add three nine-point frame blocks F₀,F₁,F₂ indexed by G to each side, giving a 39-vertex core. For j=1,2, set F₀(x)→F_j(y) iff y=x. Set F₁(x)→F₂(y) iff y−x∈{e₁,e₂}, where e₁,e₂ are the coordinate vectors. Inside F₁, use a translation-invariant tournament in which e₁ is a winning difference and e₂ is a losing difference. The other two frames also have translation-invariant internal orientations. For an added orbit G/H, set F₀(x)→v iff v=x+H; likewise use H=0 for a regular orbit and H=G for a singleton. Let all F₂ sites beat all added-orbit sites; choose the rest of the unused cross-block comparisons uniformly in each block pair. Inside each orbit choose any translation-invariant tournament of its odd size.

The blocks initially have seven distinct colors (three frames and four added blocks). The matching to F₀ forces any color-preserving automorphism to act by the same bijection σ on the three frames. In the F₁-to-F₂ relation the two possible differences e₁ and e₂ are distinguished by the orientation between their endpoint labels inside F₁. Therefore σ(x+e_i)=σ(x)+e_i for i=1,2; σ is a translation. The F₀ contacts then force the corresponding quotient action on every remaining block. Conversely each translation preserves all choices.

Remove the external colors by adding a transitive chain of 42 tags. The first three tags give the three bits of the old block color, by their arrows to core sites. The last 39 tags beat every core site. Every tag therefore has outdegree at least 39 (each bit tag beats all 39 later tags). Every core site has internal indegree at least four (in a frame it is already four; otherwise F₂ supplies nine) so its final outdegree is at most 38−4+3=37. This detects the tag set from the uncolored tournament itself. Its transitive order fixes each tag and recovers all seven colors. Thus both full automorphism groups are exactly G on these 81 vertices.

## 3. Same data for each element, different arrangement

Every nonidentity element now has type 1^45 3^12 in both tournaments. Their common polynomial is

    [(1+z)^81 + 8(1+z)^45(1+z³)^12]/9.

But the size lists of coordinate orbits are different:

    A: four orbits of size nine and 45 fixed coordinates;
    B: three of size nine, four of size three, and 42 fixed coordinates.

At the all-zero root of a contact fiber these are exactly the multiplicities of arcs to the level-one vertices. Even without weights the difference survives: both fibers have 49 vertices at level one. A level-one vertex corresponding to a fixed coordinate has exactly 48 upward neighbors, one for pairing with every other coordinate orbit. For any moving orbit there is at least one upward neighbor from every other coordinate orbit, **plus** at least one from a pair within that same orbit. Thus the ordinary rooted graph has 45 versus 42 level-one vertices attaining the minimum upward degree. There is no need to keep vertex names or weights to distinguish the two arrangements.

## 4. An exact integral joint mark

The restrictions to every cyclic subgroup of G are isomorphic as permutation sets, and all complex permutation characters agree. Nevertheless for the integer permutation lattices M_A,M_B, form the quotient of invariant vectors by norms, where N_G=Σ_g g maps M into M^G. For an orbit of size s the invariant generator is its orbit sum, and its norm image is (9/s) times that generator. Hence

    M_A^G / N_G M_A ≅ (Z/9)^45,
    M_B^G / N_G M_B ≅ (Z/9)^42 ⊕ (Z/3)^4.

This is a concrete integral obstruction to identifying the simultaneous actions, even after completing at 3. Passing every cyclic test separately does not supply their joint identification. This is a finite descent test, not a construction over different primes or an absolute shtuka.

The same frame and tag argument works for every odd prime p using G=F_p² and p+1 lines, with core size c=4p²+p and total size 2c+ceil(log₂(p+4)). The frame internal indegree (p²−1)/2 exceeds the number of color bits for p≥5 and exceeds it by one at p=3. Distinct e₁,e₂ signs suffice to recover the translations in all these cases.

Three archive routes: the apex cycle inventory (Burnside averages by single group elements); the 27-versus-81 ternary diagrams (three regular frame blocks plus one orbit defect); and integral marked norm reads (a collective transfer reveals orbit stabilizers invisible to cyclic tests).

## Replay of the 81-vertex construction

```js
const F=Array.from({length:9},(_,i)=>i), mod=x=>((x%3)+3)%3;
const add=(x,y)=>mod(x%3+y%3)+3*mod((x/3|0)+(y/3|0));
const neg=x=>mod(-(x%3))+3*mod(-(x/3|0)), sub=(y,x)=>add(y,neg(x));
const wins=new Set([1,4,7,6]);
const id=x=>x,zero=()=>0;
const forms=[x=>x%3,x=>x/3|0,x=>mod(x%3+(x/3|0)),x=>mod(x%3+2*(x/3|0))];
function atlas(B){
 const maps=B?[id,id,id,...forms]:[id,id,id,id,zero,zero,zero];
 const sizes=B?[9,9,9,3,3,3,3]:[9,9,9,9,1,1,1];
 const pts=sizes.flatMap((s,j)=>Array.from({length:s},(_,x)=>({j,x})));
 const C=pts.length;for(let x=0;x<C+3;x++)pts.push({j:7,x});
 function raw(u,v){
  if(u.j===v.j){
   if(u.j===7)return u.x<v.x;
   return sizes[u.j]===9?wins.has(sub(v.x,u.x)):mod(v.x-u.x)===1;
  }
  if(u.j===7)return !raw(v,u);
  if(v.j===7)return v.x<3&&!!(u.j>>v.x&1);
  if(u.j>v.j)return !raw(v,u);
  if(u.j===0)return maps[v.j](u.x)===v.x;
  if(u.j===1&&v.j===2)return [1,3].includes(sub(v.x,u.x));
  return true;
 }
 const A=pts.map((u,i)=>pts.map((v,j)=>i!==j&&raw(u,v)));
 if(A.some((row,i)=>row.some((b,j)=>i!==j&&b===A[j][i])))throw Error("not a tournament");
 let deg=A.map(row=>row.filter(Boolean).length);
 if(pts.length!==81||deg.some((s,i)=>(s>=39)!==(i>=39)))throw Error("rigid tags not visible");
 const pos=new Map(pts.map(({j,x},i)=>[j+":"+x,i]));
 const P=F.map(t=>pts.map(({j,x})=>pos.get(j+":"+(j===7?x:sizes[j]===9?add(x,t):mod(x+maps[j](t))))));
 for(const p of P){
  if(A.some((row,i)=>row.some((b,j)=>b!==A[p[i]][p[j]])))throw Error("action");
  if(p!==P[0]&&p.filter((j,i)=>j===i).length!==45)throw Error("cycle character");
 }
 const O=new Set(),R=[],ord=[];
 for(let i=0;i<81;i++)if(!O.has(i)){let s=new Set(P.map(p=>p[i]));R.push(i);ord.push(s.size);for(let j of s)O.add(j);}
 const pair=(i,j)=>Math.min(i,j)*81+Math.max(i,j);
 const up=R.map(i=>new Set(pts.flatMap((_,j)=>i===j?[]:[Math.min(...P.map(p=>pair(p[i],p[j])))] )).size);
 const res={roots:R.length,min:Math.min(...up),minCount:up.filter(x=>x===Math.min(...up)).length};
 if(res.roots!==49||res.min!==48||res.minCount!==(B?42:45))throw Error(res);
 return res;
}
console.log([atlas(false),atlas(true)]);
```
