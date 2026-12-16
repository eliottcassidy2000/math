# The double-Gewirtz reshuffle has rational rank at least 163

**Conditional.** This uses the two Gewirtz marks on the edge grid of a hypothetical degree-57 Moore graph. It increases the [rational bound of 150](https://github.com/eliottcassidy2000/math/blob/b0067b9b62193999ed71865b276024aa891a9a1a/research/moore57-double-gewirtz-fourteen-eight-veto-rational-rank-150.md), not the positive-characteristic bound or the existence verdict.

## The four-row class is impossible for a nonpersistent strip

Let P be a matching strip on the column labels, occurring in exactly four row stars indexed by S. For each of its 56 positions (a,P(a)), take the transpose strip T_a on the row labels. All T_a agree on S. Normalize by T_0, so the resulting 56 elements lie in the pointwise stabilizer H of S. At any source row i, their number of distinct images is precisely the number of strips of that row's palette meeting P: choosing a position picks its row-side destination, and within a star different destinations identify different strips.

If i is not in S, the [fixed-set cover lemma](https://github.com/eliottcassidy2000/math/blob/ef38c7cd9e3515c7e579eef6b18e3e282c9f36c5/research/moore57-seven-strip-palette-mixing-rank-at-least-72.md) says that P meets at least eight different strips. Thus every H-orbit outside S has size at least eight. Combine this with the [known four-star cap](https://github.com/eliottcassidy2000/math/blob/117130ab31ce57df070922b30ed1c3cfef0ccd21/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-136.md).

The exact four-set census below has only stabilizer orders 1,2,4,8,16. For order at most eight, all 52 remaining sites would have to lie in orbits of size exactly eight; 52 is not divisible by eight. For order 16, every four-set has orbit lengths 1,1,1,1,4,8,8,8,8,16. The orbit of length four is outside S, again impossible. The transpose has the same proof. Consequently **every nonpersistent strip occurs in at most three stars**. The group replay checks the native 56-slot action, not just an abstract order-80,640 group.

In fact the count identifies exactly 630 exceptional four-sets, and each induces a four-cycle in the marked Gewirtz graph. The impossibility comes from the residual four-slot orbit, not just from the cycle count. This is the same distinction as keeping the [named pair register](https://github.com/eliottcassidy2000/math/blob/7bd25ce65e0ec73718c08815d06b0eb051b9cf70/research/moore57-112-star-component-pair-register.md) rather than its scalar totals.

## Reprice the centered Gram matrix

Remove the m≤36 persistent colors and let N=56(55−m) be the dimension of the remaining matrix D₀. Its Gram matrix has trace 56N and has constant eigenvalue 3136. For any strip, a star containing it uses squared overlap 3136; a star missing it uses at most 448 by the fourteen–eight incompatibility. So

    tr((D₀D₀ᵀ)²) ≤ N(3·3136+53·448) = 33152 N.

Cauchy–Schwarz on the remaining eigenvalues gives total reshuffle rank at least

    m + 1 + ceil((56N−3136)² / (33152N−3136²)).

The minimum over 0≤m≤36 is **163**. For m≤34 the bound is at least 170. As m=35 is already excluded, ranks 163–169 would still require 36 persistent colors and overlap 2900. No existence at rank 163 is claimed.

## Exact group and scalar replay

```js
const generators = ["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const n=56, id=Array.from({length:n},(_,i)=>i);
const gens=generators.map(s=>{
  const p=id.slice();
  for(const m of s.matchAll(/\(([\d,]+)\)/g)){
    const c=m[1].split(",").map(x=>+x-1);
    c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
  }
  return p;
});
const all=[], seen=new Set();
function add(p){
  const k=String.fromCharCode(...p);
  if(!seen.has(k)){seen.add(k);all.push(p);}
}
add(id);
for(let i=0;i<all.length;i++) for(const g of gens) add(all[i].map(v=>g[v]));
if(all.length!==80640) throw Error("group size");

const four=new Map();
for(const p of all){
 const F=id.filter(i=>p[i]===i); if(F.length===56)continue;
 for(let a=0;a<F.length;a++)for(let b=a+1;b<F.length;b++)
 for(let c=b+1;c<F.length;c++)for(let d=c+1;d<F.length;d++){
  const k=((F[a]*56+F[b])*56+F[c])*56+F[d];four.set(k,(four.get(k)??1)+1);
 }
}
const hist={};for(const z of four.values())hist[z]=(hist[z]??0)+1;
if(JSON.stringify(hist)!==JSON.stringify({2:95760,4:15120,8:420,16:630}))throw Error(JSON.stringify(hist));

let adj;for(let j=1;j<56;j++){const o=new Set(all.map(p=>56*p[0]+p[j]));if(o.size===560){adj=o;break;}}
const mats={};let geom={};for(const [z,k] of four)if(k===16){
 let v=z;const S=[];for(let a=0;a<4;a++){S.push(v%56);v=Math.floor(v/56);}
 const deg=S.map(i=>S.filter(j=>adj.has(56*i+j)).length).sort();
  const key=deg.join(",");geom[key]=(geom[key]??0)+1;
}
if(JSON.stringify(geom)!==JSON.stringify({"2,2,2,2":630}))throw Error(JSON.stringify(geom));

const heavy=[...four].filter(([z,k])=>k===16).map(([z])=>{const S=[];for(let i=0;i<4;i++){S.unshift(z%56);z=Math.floor(z/56);}return S;});
const orbits={}; for(const S of heavy){const H=all.filter(p=>S.every(i=>p[i]===i));const remaining=new Set(id), sizes=[];while(remaining.size){const i=remaining.values().next().value;const O=new Set(H.map(p=>p[i]));for(const v of O)remaining.delete(v);sizes.push(O.size);}const key=sizes.sort((x,y)=>x-y).join(",");orbits[key]=(orbits[key]??0)+1;} 
if(JSON.stringify(orbits)!==JSON.stringify({"1,1,1,1,4,8,8,8,8,16":630}))throw Error(JSON.stringify(orbits));
let best=Infinity,best34=Infinity;const rows=[];
for(let m=0;m<=36;m++){const N=56*(55-m),t=3136;const b=(56*N-t)**2,d=(3*3136+53*448)*N-t*t;const z=m+1+Math.ceil(b/d);best=Math.min(best,z);if(m<=34)best34=Math.min(best34,z);rows.push(z);}if(best!==163||best34!==170)throw Error(JSON.stringify([best,best34,rows]));
console.log({best,best34,orbits});

```
