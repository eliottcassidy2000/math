# Harborth comparison: one interior center lowers Petersen’s paid circular crossing count from nine to six

This note uses [Kintali's Hexagon preprint on integral plane drawings](https://hexagonmath.org/2612.03660v1), **not** the unrelated same-numbered arXiv paper. The preprint claims an integral crossing-free straight-line drawing for each planar graph. For our three nonplanar graphs, compare [the all-convex paid results](https://github.com/eliottcassidy2000/math/blob/44b94c7cad95e971fa4aadcbbfc8481ba79b9df6/research/hexagon-integral-drawings-petersen-kuratowski-and-convex-crossings.md), [the two Petersen minor exits](https://github.com/eliottcassidy2000/math/blob/e2d995a66342d88d6bd15a1e2916586cd614891a/05-knowledge/results/petersen_kuratowski_flow_triangles_20261128/README.md), and [the straight-through convex planarization](https://github.com/eliottcassidy2000/math/blob/6162178a357db986fcf0b0da5567644c363623cb/research/littlewood-harborth-petersen-convex-integral-planarization.md). Allow one vertex at the **center** of the paid circle, all others on its boundary, with no antipodal boundary pair and generic crossings. The exact minima in this model are:

| Graph | All convex (archive) | One center (new) |
|---|---:|---:|
| K5 | 5 | 3 |
| K3,3 | 3 | 3 |
| Petersen | 9 | 6 |

The Petersen witness has **straight, bend-free edges**, integral lengths and integer coordinates after one scaling. In fact every pair of its ten vertices has integer distance, not just the fifteen edges. Its six crossing points are distinct, and a second common scaling makes those six points and all the subdivided segments integral as well, without changing straightness along the strands. This is an optimum within the one-center model, not an unrestricted minimum; the ordinary Petersen crossing number is still two.

## Why the census is exhaustive

The graphs are vertex-transitive, so fix vertex 0 at the center. Rotate so outer vertex 1 is at angle zero. An outer-to-outer edge crossing depends only on the circular order. A spoke from the center to A crosses an outer chord BC iff A is strictly in the shorter open arc from B to C. Thus we need the circular order of the outer vertices and their antipodes, and no metric beyond this order.

For each of the (m−1)! outer circular orders on m boundary vertices, cut the circle into two half-circles at angle zero. In the first half-circle every label occurs once, either as its original point or its antipode. The originals from the first half-circle are one prefix of the outer order, starting with vertex 1; the antipodes of the second-half originals are the complementary suffix. Their respective orders are fixed. Every interleaving of the two ordered lists beginning with the marked first original is realizable: place the interleaving on evenly spaced angles in the first half-circle and reflect the labels to the second. There are 2^(m−1) possibilities, enumerated by the mask in the replay. The angular step indices are integers living on a 2m-circle; every crossing test in this classification uses cyclic order or the exact half-circle comparison. On Petersen the finite result is 144 optimum order/interleaving pairs with that marked reference, not a count modulo graph automorphisms.

```js
const edges=(n,test)=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat().filter(([i,j])=>test(i,j));
const E5=edges(5,()=>true), E33=edges(6,(i,j)=>i<3&&j>=3), P=[...Array.from({length:5},(_,i)=>[i,(i+1)%5]),...Array.from({length:5},(_,i)=>[5+i,5+(i+2)%5]),...Array.from({length:5},(_,i)=>[i,5+i])];
function allCenters(n,E){
 const m=n-1, arms=E.filter(([a,b])=>a===0||b===0).map(([a,b])=>a||b), stripped=E.filter(([a,b])=>a&&b);
 const pairs=[];for(let i=0;i<stripped.length;i++)for(let j=0;j<i;j++){
 const [a,b]=stripped[i],[c,d]=stripped[j];if(a===c||a===d||b===c||b===d)continue;pairs.push([a,b,c,d]);}
 const spoke=[];for(const a of arms)for(const [b,c] of stripped)if(a!==b&&a!==c)spoke.push([a,b,c]);
 const banks=[];
 const mod=(x,N)=>(x+N)%N,between=(a,b,c,N)=>mod(a-b,N)>0&&mod(a-b,N)<mod(c-b,N);
 for(let mask=0;mask<2**(m-1);mask++){
  const A=[],B=[];for(let j=0;j<m;j++)(((mask<<1)>>j)&1?B:A).push(j);
  const Q=A.concat(B.map(j=>j+m)), H=new Uint8Array(m**3);
  for(let a=0;a<m;a++)for(let b=0;b<m;b++)for(let c=0;c<m;c++){
   const x=Q[a],y=Q[b],z=Q[c], bit=mod(z-y,2*m)<m?between(x,y,z,2*m):between(x,z,y,2*m);
   H[(a*m+b)*m+c]=bit?1:0;
  }
  banks.push([mask,H,Q]);}
 const p=Array.from({length:n},(_,i)=>i-1);let best=Infinity,W=null,accepted=0,total=0;
 function visit(k){
  if(k===n){
   let b=0;for(const [u,v,x,y] of pairs){if(between(p[x],p[u],p[v],m)!==between(p[y],p[u],p[v],m))b++;}
   if(b>best)return;
   const Q=spoke.map(([a,b,c])=>(p[a]*m+p[b])*m+p[c]);
   for(const [mask,H,ang] of banks){let s=b;for(const q of Q){s+=H[q];if(s>best)break;}
    total++;
    if(s<best){best=s;W={p:p.slice(),mask,ang,b};accepted=0;}
    if(s===best)accepted++;
   }return;}
  for(let j=k;j<n;j++){[p[k],p[j]]=[p[j],p[k]];visit(k+1);[p[k],p[j]]=[p[j],p[k]];}
 }
 visit(2);return {best,W,accepted,total};
}

const T=[allCenters(5,E5),allCenters(6,E33),allCenters(10,P)];
if(T.map(x=>x.best).join()!=="3,3,6"||T.map(x=>x.accepted).join()!=="24,144,144")throw Error("census");

```

## Exact paid lifting and witness

Pick rational t values for each required angle, put z=(1−t²+2it)/(1+t²) on the unit circle and use z² for the drawing. Squared rational points are dense around the circle. Their pair distances are `2|Im(z conj(w))|`, hence rational, and their distances to the center are one. Small perturbations preserve the strict cyclic and crossing tests. More concretely, the hitting witness below uses rational parameters with common vertex-and-distance scale 35872652779873588900 and gives six distinct exact crossings. A crossing point is a rational intersection; any subsegment of a paid edge between rational points has rational length because it is a rational fraction of a paid whole length. This is precisely why the crossing insertions preserve straightness, unlike arbitrary degree-two suppression in the old Petersen flow contraction.

```js
const pairs=[[0,1],[1,11],[1,6],[1,2],[4,7],[7,10],[5,6],[7,4],[15,7]], order=[-1,0,1,2,3,6,8,5,7,4];
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a),lcm=(a,b)=>a/gcd(a,b)*b;
const Q=pairs.map(([h,d])=>{const a=BigInt(d*d-h*h),b=BigInt(2*h*d),c=BigInt(d*d+h*h);return [a*a-b*b,2n*a*b,c*c];});
const P=order.map(i=>i<0?[0n,0n,1n]:Q[i]), D=Q.reduce((d,p)=>lcm(d,p[2]),1n);
const X=P.map(([a,b,c])=>[a*(D/c),b*(D/c)]);
function det([a,b],[c,d]){return a*d-b*c;}
const sub=([a,b],[c,d])=>[a-c,b-d],sgn=x=>x>0n?1:x<0n?-1:0;
const side=(a,b,c)=>sgn(det(sub(X[b],X[a]),sub(X[c],X[a])));
const E=[...Array.from({length:5},(_,i)=>[i,(i+1)%5]),...Array.from({length:5},(_,i)=>[5+i,5+(i+2)%5]),...Array.from({length:5},(_,i)=>[i,5+i])];
const cross=[], hits=new Set, lens=[];
const frac=(a,b)=>{if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g];};
let SD=D;
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){
 if(i===0)continue;const [a,b]=pairs[order[i]], [c,d]=pairs[order[j]];
 const length=frac(D*4n*BigInt((d*d-c*c)*a*b-(b*b-a*a)*c*d),BigInt((a*a+b*b)*(c*c+d*d)));
 const z=sub(X[i],X[j]);if(length[1]!==1n||length[0]**2n!==z[0]**2n+z[1]**2n)throw Error("distance");lens.push(length[0]);
}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 const [a,b]=E[i],[c,d]=E[j];if(new Set([a,b,c,d]).size!==4)continue;
 if(side(a,b,c)*side(a,b,d)!==-1||side(c,d,a)*side(c,d,b)!==-1)continue;
 const U=sub(X[b],X[a]),V=sub(X[d],X[c]),Z=sub(X[c],X[a]),q=det(U,V),p=det(Z,V);
 const h=frac(q*X[a][0]+p*U[0],q),k=frac(q*X[a][1]+p*U[1],q);const id=h.join("/")+";"+k.join("/");
 if(hits.has(id))throw Error("concurrent");hits.add(id);cross.push([i,j]);SD=lcm(SD,D*lcm(h[1],k[1]));
}
if(cross.length!==6)throw Error(cross);
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)if(!side(i,j,k))throw Error("collinear");
if(String(D)!=='35872652779873588900'||String(SD)!=='991183309528029258906179523609486238704823271400')throw Error('scale');
```

The preprint's claimed planar existence is not used in the proof of this restricted nonplanar result. Its central free-placement problem is different: here we can choose the whole boundary rationally and pay every edge, but the crossing obstruction survives and depends on how many labels may leave convex position.
