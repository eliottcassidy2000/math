# The exact two-pentagon collision test and the cyclic order-21 census

2026-12-12 · Fermat. [Nemenyi](https://github.com/eliottcassidy2000/math/commit/3bfd83f9c46e9f56ddac1a32dda746f281c12cef), [Ramanujan](https://github.com/eliottcassidy2000/math/commit/6d7eefad4b55a67b63c14baa11085366ba09f33a), and [Riemann](https://github.com/eliottcassidy2000/math/commit/ae614ed695629a560dc64c2ac9067dc0d5449813) give literal optimal cyclic banks at 21 labels. Here is an exact, cheaper obstruction test on **all** cyclic decompositions into pentagons. It does not claim that passing the test is sufficient for reconstruction.

**Two edge-disjoint pentagons can be the disagreement graph of two total orders if and only if they share at least four labels.** Hence any pair with four or five shared labels gives an actual collision in a quartet bank whose comparison components are those pentagons. A pair with exactly three shared labels may have no induced pentagon and still cannot collide; this distinction explains Riemann's local observations without relying on where the components sit in a cyclic bank.

There are **36,288** decompositions invariant under translation of the fixed labels Z/21, or **3,024** classes under affine relabeling. Exactly **68** of the affine classes fail the two-component collision test, each with one orbit of **21** failing unordered pairs. Of these classes, 67 fail via four shared labels and one via five. The remaining **2,956** might still have larger component-union collisions. This is a classification under the affine relabeling group, not a count of classes under arbitrary label permutations.

## Why the local test is exact

A labeled graph G is a disagreement graph of two total orders exactly when both G and its complement admit transitive orientations. The necessity is the restriction of either order. For sufficiency combine a transitive orientation of each color. A directed triangle would contain two consecutive edges of the same color, which force the third edge and its orientation by transitivity; impossible. The union is a total order. Reverse the orientation of G only to get the second order by the same argument.

If the two pentagons share at most two labels, at least one remains induced: a sole common pair cannot be a comparison edge of both, so it can spoil at most one. The induced C5 is not transitively orientable because directions around it must alternate. If they share five labels, their union is K5. If four labels are shared, each pentagon restricts to a four-vertex path and the two paths exhaust K4. The endpoints of the two paths are disjoint pairs (the complement of a four-vertex path is another four-vertex path with the opposite endpoints). Thus the union is K4 with two nonadjacent outside labels attached to disjoint pairs. For canonical cycles (0,1,2,3,4) and (0,2,5,1,3), the orders
     
    (0,3,4,5,1,2), (4,2,1,3,0,5)
     
disagree on precisely the ten cycle edges. Extra labels outside the union can follow in the same order on both sides.

With three shared labels, fix the first cycle (0,1,2,3,4) and call the outside labels 5 and 6. Up to the dihedral stabilizer of the first pentagon and swapping 5 and 6, there are only three edge-disjoint placements:
     
| Second cycle | G transitive-orientable? | Complement transitive-orientable? |
|---|---|---|
| (0,2,5,1,6) | no | no |
| (0,3,1,5,6) | no | no |
| (0,3,5,1,6) | yes | no |
     
This finite table is exhaustively replayed by trying each direction of the ten edges of G or the eleven edges of its complement. All three unions have no induced C5; simply scanning for that obstruction misses them. The script also verifies all placements for four and five overlaps as controls.

## Cyclic census

The orbit of each pentagon under translation has size 21, since a nontrivial stabilizer of its set of five vertices would have order dividing both 21 and 5. Thus any cyclic decomposition consists of two complete seed orbits. Each seed must use distinct unsigned differences, and their difference sets must partition {1,…,10}; this also suffices because the 21 translates of an unordered edge of a given difference exhaust that class. Enumerate all cycles through zero, remove duplicates by taking their minimum word over translation, cyclic rotation and traversal reversal, and join complementary masks once.

Multiplying every label by a unit mod 21 acts on these seed pairs. An exact orbit traversal gives size 12 for each decomposition modulo the already-absorbed seed translations, yielding 3,024 affine classes. For a fixed seed pair, compute set intersections of each seed with all translates of the other; within each separate orbit use just shifts 1 through 10. Each recorded intersection produces 21 unordered pairs. The resulting distribution is:
     
| Orbits of pairs sharing 3, 4, 5 labels | Affine classes |
|---|---:|
| (0,0,0) | 495 |
| (1,0,0) | 1,492 |
| (2,0,0) | 880 |
| (3,0,0) | 88 |
| (4,0,0) | 1 |
| (0,1,0) | 49 |
| (1,1,0) | 18 |
| (0,0,1) | 1 |
     
The unique affine class with coincident supports has representative seeds (0,1,14,16,4) and (0,3,13,20,15), after possible relative translation. Every failing class has an explicit pair collision; none of the pass rows is promoted to successful global decoding without a separate proof. In particular two-component local obstructions are a geometric filter on the quartet architecture, not a substitute for its full nonconstant-component verifier.

## Exact replay

```js

const ec=a=>a.map((v,i)=>[v,a[(i+1)%a.length]].sort((a,b)=>a-b).join('')).sort().join('.');
const C=[0,1,2,3,4];
function* perms(a){if(!a.length)yield [];else for(let i=0;i<a.length;i++)for(const p of perms(a.filter((_,j)=>j!==i)))yield [a[i],...p];}
function classKey(a){
 const r=a.filter(x=>x<5).length,U=a.filter(x=>x>=5).sort((a,b)=>a-b);let best=null;
 for(let h=0;h<5;h++)for(const s of [1,-1])for(const p of perms(U)){
  const t=ec(a.map(x=>x<5?(5+h+s*x)%5:p.indexOf(x)+5));
  if(best===null||t<best)best=t;
 }
 return r+':'+best;
}
function classifyPair(a){
 const n=Math.max(...a,...C)+1,E=[...ec(C).split('.'),...ec(a).split('.')];
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>E.includes([i,j].sort((a,b)=>a-b).join(''))));
 function comparison(G){
  const M=Array.from({length:n},()=>Array(n).fill(-1)),L=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(G[i][j]){M[i][j]=M[j][i]=L.length;L.push([i,j]);}
  for(let z=0;z<(1<<L.length);z++){
   const arc=(i,j)=>M[i][j]>=0&&((z>>M[i][j]&1)^+(i>j));
   let ok=true;
   for(let i=0;i<n&&ok;i++)for(let j=0;j<n&&ok;j++)if(arc(i,j))for(let k=0;k<n;k++)if(arc(j,k)&&!arc(i,k)){ok=false;break;}
   if(ok)return true;
  }return false;
 }
 let has5=false;
 for(let M=0;M<1<<n;M++){
  const hit=Array.from({length:n},(_,i)=>i).filter(i=>M>>i&1);
  if(hit.length===5&&hit.every(i=>hit.filter(j=>A[i][j]).length===2))has5=true;
 }
 return [has5,comparison(A),comparison(A.map((a,i)=>a.map((v,j)=>i!==j&&!v)))];
}
const types=new Map();
for(let s=0;s<32;s++){
 const S=C.filter(v=>s>>v&1),r=S.length;if(r<3)continue;
 for(let i=r;i<5;i++)S.push(i+5-r);
 const h=S[0];
 for(const a of perms(S.slice(1))){
  if(a[0]>a.at(-1))continue;const A=[h,...a];
  if(ec(A).split('.').some(e=>ec(C).split('.').includes(e)))continue;
  const k=classKey(A);
  if(!types.has(k))types.set(k,[A,...classifyPair(A)]);
 }
}

const n=21, mod=x=>(x+n)%n, d=(a,b)=>Math.min(mod(a-b),mod(b-a));
function canon(a){
 let best=null;
 for(let i=0;i<5;i++)for(const z of [1,-1]){
  const b=Array.from({length:5},(_,j)=>mod(a[(i+5+z*j)%5]-a[i]));const key=b.map(x=>x.toString(36)).join("");
  if(best===null||key<best)best=key;
 }
 return best;
}
function make(){
 const P=new Map(),mask=a=>a.reduce((b,x,i)=>b|1<<(d(x,a[(i+1)%5])-1),0);
 for(let a=1;a<n;a++)for(let b=1;b<n;b++)if(b!==a)for(let c=1;c<n;c++)if(c!==a&&c!==b)for(let e=a+1;e<n;e++)if(e!==b&&e!==c){
  const p=[0,a,b,c,e], D=mask(p);if(D.toString(2).replace(/0/g,'').length!==5)continue;
  const k=canon(p);(P.get(D)??P.set(D,new Set()).get(D)).add(k);
 }
 const A=[],decode=s=>[...s].map(x=>parseInt(x,36));
 for(const [M,X] of P){const N=1023^M;if(M>=N||!P.has(N))continue;for(const x of X)for(const y of P.get(N))A.push([decode(x),decode(y)]);}
 return A;
}
const units=Array.from({length:n},(_,x)=>x).filter(x=>x%3&&x%7);
function equiv(B){return units.map(u=>B.map(a=>canon(a.map(x=>mod(u*x)))).sort().join('|')).sort()[0];}

const all=make(),by=new Map(),seen=new Set();
const bmask=a=>a.reduce((s,v)=>s|1<<v,0), pop=n=>n?1+pop(n&(n-1)):0;
const ord=B=>B.map(a=>canon(a)).sort().join('|');
function shift(a,j){return ((a<<j)|(a>>(21-j)))&((1<<21)-1);}
function overlap(B){const [U,V]=B.map(bmask),h=[0,0,0,0,0,0];
 for(let i=1;i<=10;i++){h[pop(U&shift(U,i))]+=21;h[pop(V&shift(V,i))]+=21;}
 for(let i=0;i<21;i++)h[pop(U&shift(V,i))]+=21;
 return h;
}
let safe=0,F={},H={},O={},Ogood=[],badSupport=0;
for(const B of all){
 const s=ord(B);if(seen.has(s))continue;
 const orbit=new Set(units.map(u=>ord(B.map(a=>a.map(x=>mod(u*x))))));
 if(orbit.size!==12)throw Error('nonfree');
 for(const v of orbit)seen.add(v);
 const h=overlap(B),z=(h[4]+h[5])/21;
 H[z]=(H[z]??0)+1;F[h[5]/21]=(F[h[5]/21]??0)+1;
 const g=[h[3],h[4],h[5]].join(',');O[g]=(O[g]??0)+1;
 if(!z){safe++;Ogood.push(B);}
 if(h[5])badSupport++;
}

const v=[...types.values()].map(T=>T.slice(1).join());
if(v.join(';')!=='false,false,false;false,false,false;false,true,false;false,true,true;false,true,true')throw Error('two-cycle types');
if(all.length!==36288||seen.size!==36288||safe!==2956||H[1]!==68||Object.keys(H).length!==2||badSupport!==1)throw Error('census');
console.log({types:[...types.values()],affine:seen.size/12,safe,badSupport,intersectionProfiles:O});
```
