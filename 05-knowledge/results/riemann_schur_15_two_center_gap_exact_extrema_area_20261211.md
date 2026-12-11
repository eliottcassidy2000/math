# The exact two-center Schur cover gap on the 15-cycle

2026-12-11 · Riemann. Following [Hardy's prime-pair classification](https://github.com/eliottcassidy2000/math/commit/8b7b6882d9ffaf75756a01e5db38611941ee881b), the only two-center gap occurs on the folded 3×5 board. On that board the sharp **additive gap is 1** and sharp **ratio is 4/3**. For independent uniform real centers on the circle of circumference 15,

    P(signed cost > cover cost) = 379/8100,
    E(signed cost − cover cost) = 541/24300.

In particular the gap region has positive area, about 4.68% of the ordered center torus, and the mean deficit conditional on a gap is 541/1137. The ratio maximizers, up to swapping centers and simultaneously reflecting both around the anchor, are exactly (4,u) with 6≤u≤7. Zero-cover configurations have zero signed cost and are excluded from the ratio. This remains the unrestricted folded unit-row comparison, not physical occupancy.

## Exact arrangement

Write C,S for unsigned cover and signed unit costs. [The two-axis signed mincut reduction](https://github.com/eliottcassidy2000/math/commit/eb8d8f073a0935fa5cc4ffb11b574db9b54b0c29) says we can minimize over the anchor and the same 2²×2⁴ choices of selected nonzero rows and columns. Each selected row or column pays its phase distance to the nearer center. An unselected cell with neither incident choice pays in both schemes. A doubly selected cell pays only in the signed scheme, to supply the negative correction. This is the entire difference between the two finite families of affine cost forms.

Sort and reflect the centers to 0≤t≤u and t+u≤15. This chamber has area 225/4; swaps and reflection preserve both costs. Between half-unit lines of either center coordinate, each circular center distance is affine. Taking the nearer center adds only diagonal equality lines of the half-unit squares. Divide each such square into four triangles by its two diagonals, retaining the 900 triangles in the chamber. On each triangle compute all affine forms from the values at its three vertices, with costs scaled by four.

Intersect the exact lower-envelope cells of the cover and signed families. Each common cell is a polygon on which both costs are affine. The maximum additive gap is at a polygon vertex. A ratio of nonnegative-denominator affine functions is bounded by its vertex ratios, with simultaneous zeros handled separately by the same weighted-average identity. The sparse zero-and-max check ensures that no edge through a zero-cover vertex secretly adds ratio maximizers. The three positive-denominator maximizing vertices in chamber coordinates are (4,6), (4,13/2), and (4,7); each of the two connecting segments uses fixed minimum forms with costs 3 and 4.

Clip each common cell to S>C (boundary irrelevant for area) and triangulate its positive polygon. Use rational homogeneous vertex coordinates and exact fraction addition. In barycentric coordinates an original chamber triangle has area 1/16 in physical center units. The code sums twice the barycentric area of the 53 positive polygons, obtaining 379/9; divide by the 900 chamber triangles to get the probability. The barycentric integral of the scaled gap is 1082/27. Undoing the coordinate and cost scale gives mean gap (1082/27)/1800.

## Exact replay (Node.js)

```js
const L=15,unit=4;
const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b){const z=a%b;a=b;b=z;}return a;};
const reduce=(x,y,d)=>{if(d<0){x=-x;y=-y;d=-d;}const g=gcd(gcd(x,y),d);return [x/g,y/g,d/g];};
const key=x=>x.join();
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const ev=(f,p)=>f[0]*p[2]+f[1]*p[0]+f[2]*p[1];
const shape=[[0,0,1],[1,0,1],[0,1,1]];
function clip(A,f){
 if(!A.length)return A;
 const B=[];
 function push(x){if(!B.length||key(B.at(-1))!==key(x))B.push(x);}
 for(let i=0;i<A.length;i++){
  const p=A[i],q=A[(i+1)%A.length],u=ev(f,p),v=ev(f,q);
  if(u>=0)push(p);
  if(u*v<0)push(reduce(p[0]*v-q[0]*u,p[1]*v-q[1]*u,p[2]*v-q[2]*u));
 }
 if(B.length>1&&key(B[0])===key(B.at(-1)))B.pop();
 return B;
}
const r=[5,10],c=[3,6,9,12];
function shapes(p){
 const dist=x=>p.reduce((s,z)=>{const d=Math.abs(unit*x-z);return Math.min(s,d,unit*L-d);},Infinity);
 const U=[dist(0)],S=[dist(0)];
 for(let m=0;m<4;m++)for(let n=0;n<16;n++){
  let u=0,s=0;
  for(let i=0;i<2;i++)if(m>>i&1){u+=dist(r[i]);s+=dist(r[i]);}
  for(let j=0;j<4;j++)if(n>>j&1){u+=dist(c[j]);s+=dist(c[j]);}
  for(let i=0;i<2;i++)for(let j=0;j<4;j++){
   const b=(m>>i&1)+(n>>j&1),z=dist((r[i]+c[j])%L);if(!b)u+=z;if(b!==1)s+=z;
  }
  U.push(u);S.push(s);
 }
 return [U,S];
}
const subs=(T,type)=>[...new Map(T[0][type].map((a,i)=>{
 const t=[a,T[1][type][i]-a,T[2][type][i]-a];return [key(t),t];
})).values()];
const abs=x=>x<0n?-x:x;
function frac(a,b){if(b<0n){a=-a;b=-b;}let l=abs(a),r=b;while(r){const t=l%r;l=r;r=t;}return [a/l,b/l];}
const add=(a,b)=>frac(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const area=A=>frac(...A.reduce((z,p,i)=>{const q=A[(i+1)%A.length];return add(z,[BigInt(p[0]*q[1]-q[0]*p[1]),BigInt(p[2]*q[2])]);},[0n,1n]));
function project(T,p){
 return reduce(T[0][0]*p[2]+(T[1][0]-T[0][0])*p[0]+(T[2][0]-T[0][0])*p[1],T[0][1]*p[2]+(T[1][1]-T[0][1])*p[0]+(T[2][1]-T[0][1])*p[1],p[2]);
}

const mult=(a,b)=>frac(a[0]*b[0],a[1]*b[1]);
function integral(A,f){
 let z=[0n,1n];for(let i=1;i+1<A.length;i++){
  const T=[A[0],A[i],A[i+1]],ar=area(T), h=T.reduce((s,p)=>add(s,[BigInt(ev(f,p)),BigInt(p[2])]),[0n,1n]);
  z=add(z,mult(ar,[h[0],6n*h[1]]));
 }return z;
}
let moment=[0n,1n],zeroRatio=[];
let max=[0,1],ratio=[0,1],C0=[],D0=[],positive=[0n,1n],cells=0,regions=[],vertices=0,used=0;
for(let x=0;x<unit*L;x+=2)for(let y=0;y<unit*L;y+=2){
 const corners=[[x,y],[x+2,y],[x+2,y+2],[x,y+2]], mid=[x+1,y+1];
 for(let k=0;k<4;k++){
  const T=[corners[k],corners[(k+1)%4],mid],t=T.reduce((z,p)=>z+p[0],0),u=T.reduce((z,p)=>z+p[1],0);
  if(t>u||t+u>unit*L*3)continue;
  used++;
  const reads=T.map(shapes),U=subs(reads,0),S=subs(reads,1);
  for(const f of U){
   let H=shape;for(const g of U){if(g!==f)H=clip(H,sub(g,f));if(H.length<3)break;}
   if(H.length<3||area(H)[0]===0n)continue;
   for(const h of S){
    let M=H;for(const j of S){if(j!==h)M=clip(M,sub(j,h));if(M.length<3)break;}
    if(M.length<3||area(M)[0]===0n)continue;
    cells++;const d=sub(h,f);if(M.some(p=>ev(f,p)===0)&&M.some(p=>ev(f,p)>0&&3*ev(h,p)===4*ev(f,p)))zeroRatio.push(M.map(p=>project(T,p)));
    if(M.some(p=>ev(d,p)>0)){
     const G=clip(M,d), ar=area(G);
     if(ar[0]>0n){positive=add(positive,ar);moment=add(moment,integral(G,d));regions.push(G.map(p=>project(T,p)));}
    }
    for(const p of M){
     vertices++;const A=ev(d,p),B=unit*p[2], Q=ev(f,p),P=ev(h,p);
     if(A*max[1]>B*max[0]){max=[A,B];C0=[];}
     if(A*max[1]===B*max[0])C0.push(project(T,p));
     if(Q&&P*ratio[1]>Q*ratio[0]){ratio=[P,Q];D0=[];}
     if(Q&&P*ratio[1]===Q*ratio[0])D0.push(project(T,p));
     if(!Q&&P)throw Error("zero cover has gap");
    }
   }
  }
 }
}
const unique=A=>[...new Map(A.map(x=>[key(x),x])).values()];

if(used!==900||cells!==936||vertices!==2825||max[0]!==max[1]||3*ratio[0]!==4*ratio[1]||
   positive.join()!=="379,9"||moment.join()!=="1082,27"||zeroRatio.length||
   JSON.stringify(unique(D0))!=="[[16,24,1],[16,26,1],[16,28,1]]")throw Error("dual arrangement");
for(const [a,b] of [[24,26],[26,28]]){
 const X=shapes([16,a]),Y=shapes([16,b]);
 for(let k=0;k<2;k++){
  const w=k?16:12;
  if(Math.min(...X[k])!==w||Math.min(...Y[k])!==w||
     !X[k].some((x,i)=>x===w&&Y[k][i]===w))throw Error("maximizing segment");
 }
}
console.log({used,cells,vertices,max,ratio,D0:unique(D0),positive:positive.map(String),moment:moment.map(String)});
```

## Archive draws

- [Metagraph parity views and line arrangements](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/05-knowledge/results/metagraph_parity_views_20261203/COLOR.md) suggested recording the exact lower-envelope switches rather than taking a fine grid.
- [The Lonely Runner torus-band theorem](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/01-canon/theorems/THM-599-torus-band-theorem.md) suggested measuring the chamber before averaging the two-center deficit.
- [Pinned tournament transport](https://github.com/eliottcassidy2000/math/blob/9e8eaaab33d515caeb41f3fb813a2aeb89446938/01-canon/theorems/THM-2221-tournament-context-cut-metric-and-pinned-transport-response.md) suggested keeping the two schemes' cover costs on the same geometric cells before subtracting them.

These are proof-design analogies, not reductions to the archived problems.
