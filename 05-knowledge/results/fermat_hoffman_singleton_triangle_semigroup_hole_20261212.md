# A 14-unit hole in the Hoffman–Singleton triangle semigroup

**The 525-object triangle lattice is saturated, but the nonnegative integer triangle semigroup is not.** There is an explicit nonnegative integer marginal with mass 14 in each of the three charts. It is in the nonnegative rational cone and satisfies all 23 balances, but is not a nonnegative integer sum of triangles. On its coordinate face, the missing condition is exactly one binary digit.

Use the Hoffman–Singleton [switch construction](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) with two parity charts of 175 states and a physical-edge chart of 175 objects. Its 1,750 triangles contain the two states of a switch and its retained edge. Write C for the 0/1 incidence matrix. The [full signed integer-span theorem](https://github.com/eliottcassidy2000/math/commit/098ded0614cc21b0f5c521e443a0639fe8444e33) says the entire column lattice is saturated; this does not imply saturation after intersecting the nonnegative cone with coordinate hyperplanes. This example is also compatible with the single-edge positive result: it uses 14 distinct retained edges.

## 1. The hole is forced by an odd cycle

The finite certificate below selects 28 triangles whose 42 used objects are each incident to exactly two selected triangles. Crucially, the full 1,750-triangle bank has **no additional triangle entirely on those 42 objects**. Let y put one unit on each used object and zero elsewhere. All nonnegative representations are necessarily supported on the selected triangles, and taking their weights all equal to one half realizes y. Thus 2y is an ordinary sum of the 28 triangles, and y is a signed integer sum by full lattice saturation.

On this face, make an auxiliary graph with one vertex per selected triangle and one edge per used object, incident to exactly the two triangles through it. The graph is cubic, connected, and contains the 7-cycle with triangle indices
```
4 — 19 — 6 — 7 — 25 — 26 — 5 — 4
```
(indices start at zero). A representation of y obeys x_i+x_j=1 on each edge. Alternating around the odd cycle forces x_i=1/2 there, and connectedness forces 1/2 everywhere. The unique nonnegative real lift is therefore fractional. Equivalently the seven objects on that cycle give a mod-two functional: every triangle allowed by the support meets them an even number of times, but y has odd total on them.

## 2. All holes on this face have the same source

For the unsigned edge–vertex incidence of any connected graph with an odd cycle, the column map is injective over Q: a homogeneous solution alternates signs and the odd cycle forces it to zero. Given an integer target in its real column span, any lift has integer edge sums. Propagating fractional parts through the connected graph and around the odd cycle shows that the coordinates of the lift are either all integers or all half-integers. The all-half vector realizes the second case. Consequently the face column lattice has exact index two in its saturation (Smith factors: 27 ones and one two). This calculation belongs to the restricted face; the full C has no such Smith factor.

On the nonnegative cone of this face, a half-integer lift has every coordinate at least 1/2. Subtracting the all-half lift leaves a nonnegative integer vector. Thus every integer hole on this face is **y plus a nonnegative integer sum of the 28 selected triangles**. In particular, ky is realizable by nonnegative integers exactly when k is even. This is a positive-versus-signed gluing distinction, not extra torsion in the global signed lattice or a claim of global minimality.

## Replay

Append this block to the pentagon/pentagram construction in the linked Hadamard note immediately after R (before `const P=Array(7)`). State indices are matching indices in S; physical-edge indices are 350 plus their index in E. The replay checks the support against every triangle, not just the chosen list.
```js
{
const chosen=[[8,151,514],[8,325,425],[9,317,374],[9,318,467],[15,197,408],[15,313,423],[23,117,518],[23,336,407],[42,304,425],[42,336,368],[43,111,518],[43,337,355],[44,154,514],[44,318,490],[85,304,408],[85,317,491],[107,228,467],[107,289,374],[111,131,472],[117,197,490],[121,154,472],[121,252,368],[131,325,453],[151,185,491],[185,337,423],[204,228,407],[204,313,453],[252,289,355]];
const keep=new Set(chosen.flat());
const all=[];
for(let u=0;u<350;u++)for(let v=u+1;v<350;v++)if(R[u][v]===1){
  const e=S[u].filter(k=>S[v].includes(k));
  if(e.length!==1)throw Error("retained edge");
  all.push([u,v,350+e[0]]);
}
const inds=all.filter(t=>t.every(v=>keep.has(v)));
const canon=a=>a.map(t=>t.join(",")).sort().join(";");
if(all.length!==1750||inds.length!==28||keep.size!==42||
   canon(inds)!==canon(chosen))throw Error("induced face");
const inc=new Map();
chosen.forEach((t,i)=>t.forEach(v=>{
  if(!inc.has(v))inc.set(v,[]);inc.get(v).push(i);
}));
if([...inc.values()].some(x=>x.length!==2))throw Error("degree");
const seen=new Set([0]), queue=[0];
for(let i of queue)for(let v of chosen[i])for(let j of inc.get(v))
  if(!seen.has(j)){seen.add(j);queue.push(j);}
if(seen.size!==28)throw Error("connected");
const cycle=[4,19,6,7,25,26,5];
const marks=[197,117,23,407,204,313,15];
for(let i=0;i<7;i++)if(![cycle[i],cycle[(i+1)%7]].every(q=>chosen[q].includes(marks[i])))
  throw Error("odd cycle");
}
```
