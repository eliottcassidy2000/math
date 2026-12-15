# A five-way obstruction on the mixed rail: the first root pentagon at M=16

The [odd root triangle at 11](https://github.com/eliottcassidy2000/math/blob/7abce1be1ca80467f505edc7b271113bf4dd0610/research/fermat-mixed-signed-rail-odd-root-triangle_20261215.md) requires 11² to rule out coincident zero witnesses. The same physical mixed rail admits an **irreducible pentagon** already modulo 11. Use the [affine rail](fermat-mixed-signed-table-rails-affine-crt-cylinders.md) with ε word `+--+--+-`, 4h_(i+1)=3h_i+(ε_i−ε_(i+1))/2, and square test f(h)=1+32h−h². Its integer starting cylinder is h_0≡15941 mod 16384 (the representative finishes at 2128). Since 11 is coprime to 16384, it imposes no restriction on the initial h_0 modulo powers of 11.

For phases 0,1,3,4,7 the five root pairs, respectively, are {3,7}, {0,9}, {3,9}, {0,8}, {7,8}. Thus the root graph is the pentagon 0–9–3–7–8–0. The product is minus a square polynomial, as each leading coefficient is minus a square and each root occurs twice. Away from the vertices the five tests cannot all be squares. At the five vertices a nonincident test is nonsquare (value 6 or 10); there is **no** zero escape. Deleting any one phase yields a common nonzero-square witness. In the given phase order the deletion witnesses are 2,6,5,10,4, respectively, so every proper subset lifts to all powers of 11 by Hensel. This is a failure to glue five local square marks, not a claim that those four-test witnesses satisfy the tests over Q.

The pentagon is literally the same incidence pattern as a Petersen 5-cycle. Its unsigned integer edge-to-vertex incidence has determinant 2 (and a size-4 unit minor); mod 2 the all-edge vector gives the root-product relation, while the odd count of minus leading coefficients is still visible. This does **not** identify the Petersen critical group, the width-45 lattice, or this marked rail with each other. In contrast to the triangle above, no 11-adic lifting calculation is needed to exclude the full pentagon.

### Minimality within the stated search

Exhaust all +/- words starting with + at M=16, with 5–8 signs. Under the requirements “five distinct pentagon edges, no full square residue modulo 11, and a nonzero-square residue after each single deletion,” no shorter word works. At length 8 there is exactly one word, with two equivalent selections: (0,1,3,4,7) and (0,3,4,6,7). Phases 1 and 6 are the same affine chart mod 11 (both 9h_0+3); this is why they are interchangeable here, not an assertion over the integers.

```js
const md=x=>(x%11+11)%11,S=new Set([0,1,3,4,5,9]),out=[];
function comb(L,k,i=0){if(!k)return [[]];let R=[];for(let j=i;j<=L-k;j++)for(const q of comb(L,k-1,j+1))R.push([j,...q]);return R;}
for(let L=5;L<=8;L++)for(let s=0;s<2**(L-1);s++){
 const E=Array.from({length:L},(_,i)=>i&&(s>>(i-1)&1)?-1:1);
 const T=Array.from({length:11},(_,h)=>{
  let R=[];for(let i=0;i<L;i++){R.push(md(1+32*h-h*h));if(i+1<L)h=md(3*(3*h+(E[i]-E[i+1])/2));}return R;
 });
 for(const I of comb(L,5)){
  const pairs=I.map(i=>T.flatMap((v,x)=>v[i]===0?[x]:[]));
  const d=new Map();for(const e of pairs)for(const x of e)d.set(x,(d.get(x)??0)+1);
  if(d.size!==5||[...d.values()].some(x=>x!==2)||new Set(pairs.map(e=>e.join())).size!==5)continue;
  if(T.some(v=>I.every(i=>S.has(v[i]))))continue;
  const w=I.map(j=>T.findIndex(v=>I.every(i=>i===j||(v[i]!==0&&S.has(v[i])))));
  if(w.every(x=>x>=0))out.push([L,E.map(x=>x===1?"+":"-").join(""),I,w]);
 }
}
if(JSON.stringify(out)!=='[[8,"+--+--+-",[0,1,3,4,7],[2,6,5,10,4]],[8,"+--+--+-",[0,3,4,6,7],[2,5,10,6,4]]]')throw Error("census");
```
