# Weighted stabilizer spectrum raises the rational double-Gewirtz Moore bound to 199

This is conditional on both Gewirtz marks at the rooted edge, not a disproof of Moore-57. It improves the [185 bound and its 36-slot row orbit](https://github.com/eliottcassidy2000/math/blob/ed9fb80d6abde40ccb6ca61dac22c431896f81fc/research/weil-moore57-double-gewirtz-orbit-stabilizers-rational-rank-134.md) by bounding all rows of that orbit simultaneously, not by reducing the worst single row.

Remove the \(m\le36\) persistent colors and write \(E\) for the remaining square reshuffle of order \(n=56(55-m)\). Use the [two-repeat cap](https://github.com/eliottcassidy2000/math/blob/5bbfedb030b1dab62814da15a031157afa96b13e/research/moore57-double-gewirtz-stabilizer-orbits-rank-157.md) and the [448 star cap](https://github.com/eliottcassidy2000/math/blob/f5733b82e8dc58e47e158663cfa64fa5639d8ed0/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-150.md). For a strip \(P\) appearing twice, its 56 transpose strips, normalized by one of them, form a multiset in the pointwise adjacent-pair stabilizer \(K\), with multiplicity vector \(w\in\{0,1,2\}^{144}\), sum 56, and squared norm at most 112. All transpose strips here are nonpersistent. Let \(O\) be the 36-slot orbit of \(K\). At slot \(j\) the intersection sizes with its row star are exactly the multiplicities of the various images \(g(j)\), weighted by \(w_g\). Consequently the sum of squared intersections **across all 36 slots** is
\[
w^T D w,\qquad D_{g,h}=|\{j\in O:g(j)=h(j)\}|.
\]

The replay below proves exactly that \(D\) has two connected components of 72, with constant row sum 144, and is annihilated by \(z(z-18)(z-54)(z-72)(z-144)\). Thus eigenvalue 144 consists of the two component constants (the graph Laplacian identity proves simplicity within each connected component), and all other eigenvalues are at most 72. If the component masses are \(b_1,b_2\), the squared norm of the constant projection is \((b_1^2+b_2^2)/72\). Therefore
\[
w^TDw\le72\|w\|^2+b_1^2+b_2^2\le 72\cdot112+56^2=11200.
\]
Do not replace the two component constants by a single constant.

A doubled strip therefore contributes at most \(2\cdot56^2+11200+18\cdot448=25536\) to its squared Gram row. A singleton contributes at most \(56^2+55\cdot448=27776\). If fraction \(u\) of the remaining Gram rows are doubled (count both copies), the trace of the Gram square is at most \(n(27776-2240u)\). Removing the all-ones eigenline of eigenvalue \(56^2\) and applying Cauchy–Schwarz gives
\[
\operatorname{rank}(E_{\rm full})\ge m+1+\left\lceil
\frac{(56n-56^2)^2}{n(27776-2240u)-56^4}
\right\rceil.
\]
Minimizing exactly over \(m=0,\ldots,36\) gives **199** without a repeat assumption, **209** if at least half of remaining rows are doubled, and **221** if all are doubled. With at most 35 persistent colors the unconditional-under-both-marks bound is 203. This is separate from finite-characteristic tests, bank decomposition tests, and existence.

## Exact replay (JavaScript)

The generator labels are those in the cited degree-56 GAP model. Point transitivity and one 10-element adjacent orbit at slot zero make the normalized adjacent pair representative valid. The matrix kernel is invariant under simultaneous left multiplication, so verifying the annihilator on the identity column verifies every column.

```js
const generators=["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const id=Array.from({length:56},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[],seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++)for(const g of gens)add(all[i].map(v=>g[v]));
if(all.length!==80640)throw Error("group size");


const K = all.filter(p=>p[0]===0&&p[6]===6);
const H = all.filter(p=>p[0]===0);
if (new Set(all.map(p=>p[0])).size!==56 ||
    new Set(H.map(p=>p[6])).size!==10 || K.length!==144) throw Error("orbit");
const O = [...new Set(K.map(p=>p[1]))];
if(O.length!==36) throw Error("36 orbit");
const D=K.map(g=>K.map(h=>O.filter(i=>g[i]===h[i]).length));
if(D.some(row=>row.reduce((a,b)=>a+b,0)!==144)) throw Error("row sums");
const left=new Set(K.map((_,i)=>i)), sizes=[];
while(left.size){
  const j=left.values().next().value, seen=new Set([j]);
  left.delete(j);
  for(const x of seen) for(const y of left) if(D[x][y]){
    left.delete(y);seen.add(y);
  }
  sizes.push(seen.size);
}
if(sizes.join()!=="72,72") throw Error("components");
const ei=K.findIndex(g=>g.every((x,i)=>x===i));
let v=K.map((_,i)=>BigInt(i===ei));
for(const lam of [0n,18n,54n,72n,144n])
  v=D.map((row,j)=>row.reduce((s,d,i)=>s+BigInt(d)*v[i],0n)-lam*v[j]);
if(v.some(Boolean))throw Error("annihilator");
function lower(B,max=36){
 let l=Infinity;
 for(let m=0;m<=max;m++){
  const n=56n*BigInt(55-m), a=(56n*n-56n**2n)**2n, b=BigInt(B)*n-56n**4n;
  l=Math.min(l,m+1+Number((a+b-1n)/b));
 }
 return l;
}
if([lower(27776),lower(26656),lower(25536),lower(27776,35)].join()!=="199,209,221,203")
 throw Error("bounds");
```
