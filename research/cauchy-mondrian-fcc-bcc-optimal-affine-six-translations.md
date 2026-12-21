# The least-distorting FCC–BCC alignment cuts in six lattice translations

[Gauss’s body-diagonal alignment](https://github.com/eliottcassidy2000/math/blob/dc108d241b2c3380d0d0f14bbebe7895d58722ec/research/gauss-mondrian-fcc-bcc-eight-lattice-translations.md) uses condition number 4 and needs eight moves with free placement. A different alignment is **optimal in Euclidean condition number** and also lowers the move count. Its condition number is exactly sqrt(2); after it, the lattice-translation minimum is **six with free placement, nine when centered**. This is a claim about affinely recharted cells and translations in the common lattice, not the undeformed regular solids or arbitrary real translation vectors.

## Global distortion optimum

Use B=2Z³ union ((1,1,1)+2Z³), covolume 4, and F=D₃={integer triples of even sum}, covolume 2. Let T send B onto F, so |det T|=1/2. Write s_min,s_max for its smallest and largest singular values.

* The twelve shortest nonzero FCC vectors have norm sqrt(2). Their inverse images cannot all be among B's eight shortest vectors, which have norm sqrt(3). All other B lengths are at least 2. Thus s_min<=1/sqrt(2).
* If s_max<1, each 2e_i maps to a nonzero FCC vector of length <2. FCC squared lengths are even integers, so each image would have length sqrt(2). The three columns of T would each have length 1/sqrt(2), giving |det T|<=1/(2sqrt(2)) by Hadamard, a contradiction. Thus s_max>=1.

Equality in the ratio is attained by the coordinate Bain alignment
```
T(x,y,z)=((x+y)/2,(x−y)/2,z).
```
Indeed it sends equal-parity integer triples into even-sum integer triples, and the covolumes agree; its singular values are 1,1/sqrt(2),1/sqrt(2). The condition number is independent of any overall equal-volume normalization.

All optimal alignments are equivalent under the cubic symmetries of source and target. At equality the singular values are forced by the determinant, and T^t T=(I+vv^t)/2 for a unit v. The FCC lattice vectors 2Te_i have squared lengths 2+2v_i², necessarily even integers, hence each v_i² is 0 or 1. The long axis is a coordinate axis, its image is a coordinate axis, and the other two images of 2e_i are an orthogonal pair of FCC roots in the perpendicular coordinate plane. These are exactly the signed-coordinate variants of the displayed map. This also shows that the translation minimum below applies to every optimally conditioned rechart.

## Exact six moves on the common lattice

Let U be B's Voronoi truncated octahedron and R be F's Voronoi rhombic dodecahedron, in those lattice units. Put P=T U. As in Gauss's comparison both are fundamental cells of F, so an offset u in F is required exactly when (P+t) intersects R+u in positive volume. No point of positive measure can be reassigned to a different lattice translate of R. The overlap criterion is `u−t in int(P+R)` by central symmetry.

In period coordinates `t=(a+b,a+c,b+c)`, take `(a,b,c)=(1,3,3)/8`, i.e. t=(1/2,1/2,3/4). Exactly these six offsets appear:
```
(0,0,0), (0,0,2), (0,1,1), (1,0,1), (1,1,0), (1,1,2).
```
At the center the offsets are zero and the eight vectors of the forms (±1,0,±1) or (0,±1,±1).

The proof of the lower bound enumerates a finite exact arrangement, not a sampling grid. Take R's four generators (1,±1,±1)/4 and U's six (e_i±e_j)/4 with i<j, in Gauss's symmetric-segment convention, then apply T to the latter. In units scaled by eight the ten generators are integral. Their pairwise cross products give the primitive facet normals v of the zonotope sum, and `h_v=sum_g |v·(8g)|` yields the supports. All positive overlaps satisfy the corresponding strict inequalities. Reduce t to the closed period parallelepiped 0<=a,b,c<=1. Enumerate the overlap boundary planes and the six boundary planes, and solve all independent triples by integer determinants. Each point of the arrangement lies in the relative interior of its minimal face; moving to a vertex of that face cannot turn an absent strict overlap into a positive one. Therefore a global minimum is found among these vertices.

The integer replay gives 88 candidate lattice points, 133 planes and 6,601 vertices. Their counts for 6 through 11 moves are `45,94,2480,2530,1148,304`. In particular a five-move placement is excluded. All signs in the replay are evaluated by integer expressions.

```js
console.log((()=>{
const gs=[];for(let u of [-1,1])for(let v of [-1,1])gs.push([2,2*u,2*v]);
const e=[[1,1,0],[1,-1,0],[0,0,2]];
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let s of [-1,1])gs.push(e[i].map((x,k)=>x+s*e[j][k]));
const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;},cross=([a,b,c],[d,e,f])=>[b*f-c*e,c*d-a*f,a*e-b*d],dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
let N=new Map();for(let i=0;i<gs.length;i++)for(let j=i+1;j<gs.length;j++){
 let p=cross(gs[i],gs[j]),g=p.reduce(gcd,0);if(!g)continue;p=p.map(v=>Math.sign(p.find(v=>v))*v/g);N.set(p.join(','),p);}
let nh=[...N.values()].map(v=>[v,gs.reduce((h,g)=>h+Math.abs(dot(v,g)),0),[v[0]+v[1],v[0]+v[2],v[1]+v[2]]]);
const P=[];const hmax=[0,1,2].map(i=>gs.reduce((a,v)=>a+Math.abs(v[i]),0));
for(let i=Math.ceil(-hmax[0]/8);i<=Math.floor(2+hmax[0]/8);i++)for(let j=Math.ceil(-hmax[1]/8);j<=Math.floor(2+hmax[1]/8);j++)for(let k=Math.ceil(-hmax[2]/8);k<=Math.floor(2+hmax[2]/8);k++)if((i+j+k)%2===0)P.push([i,j,k]);
const H=[...nh].sort(([a],[b])=>a.reduce((s,v)=>s+Math.abs(v),0)-b.reduce((s,v)=>s+Math.abs(v),0));
const pp=P.map(p=>H.map(([v,h,w])=>[8*dot(p,v),h,w]));
const Z=new Map();function plane(w,c){
 let g=[...w,c].reduce(gcd,0);if(!g)return;
 g*=Math.sign(w.find(x=>x));let W=w.map(x=>x/g), t=c/g;Z.set([...W,t].join(','),[W,t]);}
for(const [v,h,w]of nh){let a=w.reduce((s,x)=>s+8*Math.min(0,x),0),b=w.reduce((s,x)=>s+8*Math.max(0,x),0);for(let p of P)for(let sign of [-1,1]){
 const c=8*dot(p,v)+sign*h;if(c>=a&&c<=b)plane(w,c);}}
for(let i=0;i<3;i++)for(let c of [0,8])plane(Array.from({length:3},(_,j)=>+(i===j)),c);
const list=[...Z.values()],X=new Set(),panels={};let first=null, best=1e9;
function hits(x,d){let U=[];for(let i=0;i<pp.length;i++)if(pp[i].every(([c,h,w])=>Math.abs(c*d-dot(w,x))<d*h))U.push(P[i]);return U;}
for(let i=0;i<list.length;i++)for(let j=i+1;j<list.length;j++){
 const [u,a]=list[i],[v,b]=list[j],uv=cross(u,v);if(!uv.some(Boolean))continue;
 for(let k=j+1;k<list.length;k++){
  const [w,c]=list[k];let d=dot(uv,w);if(!d)continue;
  const vw=cross(v,w),wu=cross(w,u);let x=vw.map((z,m)=>a*z+b*wu[m]+c*uv[m]);if(d<0){d=-d;x=x.map(z=>-z);}
  if(x.some(z=>z<0||z>8*d))continue;
  const gg=[...x,d].reduce(gcd,0);d/=gg;x=x.map(z=>z/gg);const key=[...x,d].join(',');if(X.has(key))continue;X.add(key);
  const cover=hits(x,d), n=cover.length;panels[n]=(panels[n]??0)+1;
  if(n<best){best=n;first={x,d,u:cover};}
 }}
 return {points:P.length,planes:list.length,vertices:X.size,panels,best,first,center:hits([0,0,0],1)};

})());
```

The two exact comparisons measure different choices of a solid chart: the body-diagonal alignment preserves the triangular projection identified in Gauss's note; the Bain alignment instead minimizes metric distortion and changes the number of pieces. Neither count concerns the intrinsic curvature closure that turns the pentagonal sphere into the Petersen quotient.
