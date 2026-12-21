# The sharp load budget for the six-move FCC–BCC Bain dissection

[The Bain alignment](https://github.com/eliottcassidy2000/math/blob/5849343273ad070ca3f2cd032cf4fd6dff1a1554/research/cauchy-mondrian-fcc-bcc-optimal-affine-six-translations.md) takes BCC to FCC by `T(x,y,z)=((x+y)/2,(x-y)/2,z)`. It admits six translations in the common lattice. Within **all** placements using just six translations in this chart, the largest mandatory displacement carries at least **11/48 of total volume**, attained at t=(1,1,1). At that placement, the six volume fractions are (13,13,22,22,13,13)/96. Thus no optimal common-lattice six-move placement gives an equal-volume six-piece Mondrian cut, even if each displacement is allowed disconnected pieces. The conclusion extends to the signed-coordinate variants of the Bain map, not to arbitrary affine charts or moves off the lattice.

Let R be the FCC Voronoi cell, U the BCC Voronoi cell, and P=T U. Their common volume is 2. The load at u is V_u(t)=vol((P+t)∩(R+u)). The lattice fundamental-domain condition makes each nonzero load mandatory; it cannot be transferred to another move. The arrangement is the one in the linked proof: 133 planes, 6601 vertices, 45 with six positive loads. Each six-load face has exactly the same bank at every vertex: a support absent on the relative interior stays absent at its boundary, and a drop below six is excluded by the six-move minimum. Those 45 vertices give seven banks in the chosen closed period box.

For six banks, the replay selects two offsets, common to their entire bank, such that at each relevant vertex the sum of the cube roots of their loads is at least 80/50=8/5. The cube root of each load is concave on the support by Brunn–Minkowski: the intersection at the interpolated placement contains the corresponding Minkowski interpolation of the two intersections. Therefore everywhere on these faces one move carries volume at least (4/5)^3=64/125>11/24.

For the seventh bank every relevant vertex has t=(1,1,z) with 1/4≤z≤7/4, so the face belongs to this same line. Two named offsets are (1,1,0) and (1,1,2). For the nearer of these, the displacement difference lies at distance at most one on the vertical line. By central symmetry and concavity of the cube root, the centered overlap is even and nonincreasing with vertical displacement. Its volume at distance one is 11/24; the other four volumes at the midpoint are 13/48. This attains the lower bound. The argument is a weighted counterpart to the [body-diagonal bank](https://github.com/eliottcassidy2000/math/blob/dc108d241b2c3380d0d0f14bbebe7895d58722ec/research/gauss-mondrian-fcc-bcc-eight-lattice-translations.md) and to the [uniform circle's two-state seam](https://github.com/eliottcassidy2000/math/blob/8c005fef2b07cf7bfbaf08c8e18360fa226f5c00/research/erdos-mondrian-finer-uniform-circle-square-hexagon.md): an exact shift count is not an equal-load statement.

Replay (Node.js). The inequalities for R are |x_i±x_j|≤1; those for P pull back |x_i|≤1 and the eight signed sums ≤3/2. Volumes are computed by rational intersections of triples of planes, cyclic face ordering by integer cross products, and signed tetrahedral determinants. All final comparisons are cross-multiplied or integer cubed.
```js

const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),add=(a,b)=>a.map((v,i)=>v+b[i]),scale=(a,m)=>a.map(v=>v*m),sub=(a,b)=>add(a,scale(b,-1)),cr=(a,b)=>a.map((_,i)=>a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]);
const es=[[1,0,0],[0,1,0],[0,0,1]],sg=[-1,1],ss=sg.flatMap(x=>sg.flatMap(y=>sg.map(z=>[x,y,z])));
const R=[];for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)for(let s of sg)for(let t of sg)R.push([add(scale(es[a],s),scale(es[b],t)),8]);
const H=(rows)=>{const ap=v=>rows[0].map((_,i)=>v.reduce((r,x,j)=>r+x*rows[j][i],0));return [...es.flatMap(e=>sg.map(s=>[ap(scale(e,s)),16])),...ss.map(v=>[ap(v),24])]};
const B=H([[2,2,0],[2,-2,0],[0,0,2]]);
function volume(ineq){
 let V=new Map(),s=0,den=[];
 for(let i=0;i<ineq.length;i++)for(let j=i+1;j<ineq.length;j++)for(let k=j+1;k<ineq.length;k++){
 let [a,h]=ineq[i],[b,l]=ineq[j],[c,m]=ineq[k],v=cr(b,c),D=dot(a,v);if(!D)continue;
 let n=add(scale(v,h),add(scale(cr(c,a),l),scale(cr(a,b),m)));if(D<0){n=scale(n,-1);D=-D;}
 if(ineq.some(([a,h])=>dot(a,n)>D*h))continue;
 let p=scale(n,1/D);V.set(p.join(','),[p,n,D]);
 }
 if(V.size<4)return ['0','1'];
 V=[...V.values()];
 let gcd=(a,b)=>b?gcd(b,a%b):a, L=1;for(const [,n,d] of V)for(const x of n){const l=d/gcd(d,Math.abs(x));L=L*l/gcd(L,l);}
 let seen=new Set(),num=0n; 
 for(const [a,h] of ineq){let ids=V.map(([,n,d],i)=>dot(a,n)===d*h?i:-1).filter(i=>i>=0);if(ids.length<3||seen.has(ids.join()))continue;seen.add(ids.join());
 const v=i=>V[i][1].map(x=>x*L/V[i][2]);
 let sum=ids.map(v).reduce(add),e=cr(a,es.find(e=>cr(a,e).some(Boolean))),f=cr(a,e);
 const coord=i=>{let h=sub(scale(v(i),ids.length),sum);return [dot(e,h),dot(f,h)];};
 const half=([x,y])=>+(y<0 || (y===0&&x<0));
 ids.sort((i,j)=>{let u=coord(i),w=coord(j);return half(u)-half(w) || u[1]*w[0]-u[0]*w[1];});
 let z=ids.map(v);
 for(let i=1;i+1<z.length;i++)num+=BigInt(dot(z[0],cr(z[i],z[i+1])));
 }
 if(num<0)num=-num;let d=6n*BigInt(L)**3n*512n;const g=gcd(num,d);return [num/g,d/g];
}

const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const g=[];for(let a of sg)for(let b of sg)g.push([2,2*a,2*b]);
const ee=[[1,1,0],[1,-1,0],[0,0,2]];
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let s of sg)g.push(add(ee[i],scale(ee[j],s)));
const N=new Map();for(let a of g)for(let b of g){let v=cr(a,b),d=v.reduce(gcd,0);if(d){v=scale(v,Math.sign(v.find(Boolean))/d);N.set(v.join(),v);}}
const F=[];for(let i=-2;i<=4;i++)for(let j=-2;j<=4;j++)for(let k=-2;k<=4;k++)if((i+j+k)%2===0)F.push([i,j,k]);
const Hh=[...N.values()].map(v=>[v,g.reduce((s,q)=>s+Math.abs(dot(v,q)),0),[v[0]+v[1],v[0]+v[2],v[1]+v[2]]]);
const planes=new Map();function pp(w,c){let d=[...w,c].reduce(gcd)*Math.sign(w.find(Boolean));let t=[scale(w,1/d),c/d];planes.set(t.flat().join(),t);}
for(let e of es)for(let a of [0,8])pp(e,a);
for(let [v,h,w] of Hh)for(let f of F)for(let s of sg){let c=8*dot(v,f)+s*h;if(c>=w.reduce((s,x)=>s+8*Math.min(0,x),0)&&c<=w.reduce((s,x)=>s+8*Math.max(0,x),0))pp(w,c);}
let pl=[...planes.values()],X=new Set(),W=[];
for(let i=0;i<pl.length;i++)for(let j=i+1;j<pl.length;j++)for(let k=j+1;k<pl.length;k++){
let [a,h]=pl[i],[b,l]=pl[j],[c,m]=pl[k],v=cr(b,c),d=dot(a,v);if(!d)continue;
let n=add(scale(v,h),add(scale(cr(c,a),l),scale(cr(a,b),m)));if(d<0){n=scale(n,-1);d=-d;}if(n.some(x=>x<0||x>8*d))continue;let q=[...n,d].reduce(gcd);n=scale(n,1/q);d/=q;
let key=[...n,d].join();if(X.has(key))continue;X.add(key);
let Z=[n[0]+n[1],n[0]+n[2],n[1]+n[2]], ff=F.filter(f=>Hh.every(([v,h])=>Math.abs(8*d*dot(v,f)-dot(v,Z))<d*h));
if(ff.length===6)W.push([Z,d,ff]);
}

if(pl.length!==133||X.size!==6601||W.length!==45)throw Error("arrangement");
function vols(Z,d,ff){return ff.map(u=>{let [n,q]=volume([...R.map(([a,h])=>[a,h*d+8*d*dot(a,u)]),...B.map(([a,h])=>[a,h*d+dot(a,Z)])]);return [n,q*BigInt(d)**3n];});}
const special="0,1,1;1,0,1;1,1,0;1,1,2;1,2,1;2,1,1";
const byBank=new Map();
for(const[Z,d,ff]of W){let key=ff.map(v=>v.join()).join(";");if(!byBank.has(key))byBank.set(key,[]);byBank.get(key).push([Z,d,ff]);}
if(byBank.size!==7)throw Error("banks");
for(const[key,ls]of byBank){
 if(key===special){if(ls.length!==7||ls.some(([Z,d])=>Z[0]!==8*d||Z[1]!==8*d||Z[2]<2*d||Z[2]>14*d))throw Error("line");continue;}
 // A certificate of min volume >= 64/125 > 1/2 at one of two common offsets.
 let pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
 const A=ls.map(([Z,d,ff])=>vols(Z,d,ff));
 if(!pairs.some(([i,j])=>A.every(v=>{
  const [n,q]=v[i],[m,r]=v[j];
  const floorC=(n,q)=>{let z=0n;while((z+1n)**3n*q<=125000n*n)z++;return z;};
  return floorC(n,q)+floorC(m,r)>=80n;
 })))throw Error("pair");
}
const mid=vols([8,8,8],1,byBank.get(special)[0][2]);
if(mid.some(([n,d],i)=>[2,3].includes(i)?24n*n!==11n*d:48n*n!==13n*d))throw Error("midpoint");

console.log("all balance certificates pass");
```
