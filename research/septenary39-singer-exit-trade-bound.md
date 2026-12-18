# Singer relabeling: at least four exits from a balanced width-39 bank

Let B be a balanced anchored 39-row bank, and write v(P) for the 1,225 marked triple incidences of a row P. Its [forced triple demand](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) is invariant under GL(3,2), acting by g^{-T}Pg^{-1}. For **every order-seven element** g, one has **|B △ gB| ≥ 8**. Combined with the [order-four packing certificate](https://github.com/eliottcassidy2000/math/blob/93c00a4531176891a5a02fbc5bacd8c98b9be38a/research/septenary39-twelve-unmatched-at-order-four.md) and the [order-two and order-three bounds](https://github.com/eliottcassidy2000/math/blob/36e10545fb362cc8c840284c49346b23cd5c66ea/research/septenary39-cyclotomic-orbit-defect-and-marked-distance.md), this gives minimum distance at least eight among the 168 marked relabelings of any attaining bank. It does not show existence or sharpness.

## Count exits instead of incomplete rows

All order-seven subgroups are conjugate. The seven-cycle generator g with basis images (2,4,3) is multiplication by a primitive element of F₈ in a suitable basis. The F₈ Frobenius conjugates g, g², and g⁴, and the other three generators are their inverses. Since |B △ gB|=|B △ g⁻¹B|, testing this g suffices. For this generator, the action on 5,040 rows has 719 cycles of length seven and seven fixed rows. The demand has a unit cell on every candidate row (checked below), so a bank realizing it is a set.

On a g-orbit, decompose selected rows into maximal circular runs. A nonempty, nonfull run of length b starting at P has exactly one exit. Its contribution to the difference of triple demands telescopes to **v(P)−v(g^b P)**, not b independent rows. Complete orbits and fixed rows contribute nothing. Thus a bank with one, two, or three exits would yield a zero sum of at most three such interval charges, with runs on the same orbit neither overlapping nor adjacent. Zero exits was ruled out by the [four-fixed-row certificate](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md).

The integer replay below rules out every such sum, even without imposing a bank or its cell capacities. For exhaustiveness choose the smallest occupied orbit and rotate all runs together so one start on that orbit is at position zero. The chosen interval is then first in the enumeration. This leaves 4,314 anchors and 65,060,872 compatible anchor/second pairs. A deterministic linear map into Z/(2^32) indexes potential third intervals. Every integer zero sum must match this index. The 147 candidate triples are tested coordinate by coordinate over the integers; none balances. There are no candidate singles or pairs even at the index level. The modulus is only a lookup filter.

## Archive transfers

- [Gilbreath first crossing](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-shared-child-first-crossing-hot-dyadic-seam.md): a merged value loses an earlier crossing. Here the retained data is the **ordered exit and entrance** around each occupied interval, not merely the number of occupied positions.
- [Petersen seam law](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-petersen-seam-and-vertex-degree-laws.md): count intrinsic crossings at a named seam rather than interior pieces. Its spanning-tree distribution is not used here.
- [Saturated target projector](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2585-saturated-normalized-target-projector-and-bockstein-noncommutation.md): an aggregate residue is not the marked integral section. Here an index collision must be checked against the full signed integral cell vector.

## Exact standalone JavaScript replay

```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}
const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0));
const gi=V.map(x=>g.indexOf(x)+1);
const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
const apply=P=>gi.map(x=>gt[P[x-1]-1]);
const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));
if(perms.some(P=>!cells(P).some(i=>desired[i]===1)))throw Error("non-simple");
const ix=new Map(perms.map((P,i)=>[P.join(),i]));
const G=perms.map(P=>ix.get(apply(P).join()));
const I={desired,cols:perms.map(cells)};
function interval3(I,G){
 const seen=new Set,O=[];
 for(let i=0;i<G.length;i++)if(!seen.has(i)){let j=i,a=[];do{seen.add(j);a.push(j);j=G[j];}while(j!==i);if(a.length===7)O.push(a);}
 const U=new Int32Array(I.desired.length);let s=0x9b8af321;for(let i=0;i<U.length;i++){s^=s<<13;s^=s>>>17;s^=s<<5;U[i]=s;}
 const f=I.cols.map(C=>C.reduce((a,k)=>(a+U[k])|0,0)),L=[],R=[],B=[],mask=[],wall=[],map=new Map;
 for(let i=0;i<O.length;i++)for(let a=0;a<7;a++)for(let b=1;b<=6;b++){
   let v=L.length;L.push(O[i][a]);R.push(O[i][(a+b)%7]);B.push(i);let msk=0;for(let f=0;f<b;f++)msk|=1<<((a+f)%7);mask.push(msk);wall.push(msk|1<<((a+6)%7)|1<<((a+b)%7));
   let h=(f[L[v]]-f[R[v]])|0;let m=map.get(h);if(!m)map.set(h,m=[]);m.push(v);
 }
 const h=L.map((l,v)=>(f[l]-f[R[v]])|0),z=new Int8Array(I.desired.length); const ok=(u,v)=>B[u]!==B[v]||!(mask[u]&wall[v]); let anchors=0,probes=0; const nh=[0,0,0,0],nr=[0,0,0,0]; const check=(V)=>{ nh[V.length]++; z.fill(0);for(const v of V){for(const k of I.cols[L[v]])z[k]++;for(const k of I.cols[R[v]])z[k]--;}if(!z.some(Boolean))nr[V.length]++; };
 for(let u=0;u<L.length;u+=42)for(let x=u;x<u+6;x++){
   anchors++; if(!h[x])check([x]);
   for(let y=x+1;y<L.length;y++){ if(!ok(x,y))continue; probes++;
    if(((h[x]+h[y])|0)===0)check([x,y]);
    const A=map.get((-h[x]-h[y])|0);if(!A)continue;
    for(const t of A){if(t<=y||!ok(x,t)||!ok(y,t))continue;check([x,y,t]);}
   }
 }
 return {orbits:O.length,anchors,probes,nh,nr};
}
const out=interval3(I,G);
if(JSON.stringify(out)!=='{"orbits":719,"anchors":4314,"probes":65060872,"nh":[0,0,0,147],"nr":[0,0,0,0]}')throw Error(JSON.stringify(out));
console.log(out);
```
