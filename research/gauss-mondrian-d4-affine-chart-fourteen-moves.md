# A 24-cell to tesseract affine chart with exactly fourteen lattice shifts

The three-dimensional [FCC–BCC rechart](https://github.com/eliottcassidy2000/math/blob/5849343273ad070ca3f2cd032cf4fd6dff1a1554/research/cauchy-mondrian-fcc-bcc-optimal-affine-six-translations.md) has a four-dimensional counterpart. For this specified rechart, the 24-cell and unit tesseract require **exactly fourteen common-lattice translations**, or fifteen if centered. The best placement is unique modulo the lattice. This is a result about an *affinely deformed* source, not an improvement to the bounds for [the undeformed solids](https://github.com/eliottcassidy2000/math/blob/74f97918d63b8fd20ace4f4f23d99be2a665eb41/research/weil-mondrian-24-cell-skew-lattice-rotated-tesseract-31.md).

Use the 24-cell U with vertices ±e_i and (±1,±1,±1,±1)/2, the Voronoi cell of the even-sum lattice D4. Put T(x)=(x1,x2,x3,(x1+x2+x3+x4)/2). Its image of D4 is Z4, by the displayed integer coordinates and the explicit inverse. Thus P=T(U) and Q=[−1/2,1/2]^4 are both fundamental cells of Z4. At t=(0,0,0,1/2) the bank is the product of {0,±e1,±e2,±e3} with {0,1}, where the first factor is in Z³. Indeed, the first three coordinates of x cannot have two absolute values strictly above 1/2, by the defining inequalities |xi±xj|≤1. For each of the six nonzero horizontal shifts there are two strict witnesses: take the marked coordinate equal to 3/5, and the other three coordinates all +1/4 or all −1/4, reversing all signs for a negative horizontal shift. Their sums have opposite signs. For the zero horizontal shift use small x4 of either sign. These strict witnesses imply positive four-volume.

## Exact certificate of minimality and unique placement

A common-lattice move u is required iff u−t is in the interior of P+Q. This is because both cells are centrally symmetric; each source point except at boundaries has only one allowable destination in Q modulo the lattice. Work in coordinates scaled by two. Candidate planes have integer coefficients; overlap status changes only at one of them. In the closed unit placement box, there are 168 distinct relevant arrangement planes and 27,025 vertices. To get all support normals, take the four-dimensional cross products of three candidate directions, from the differences of doubled P vertices and the coordinate directions of Q. The face supported in direction v is the sum of the exposed faces of P and Q. Its dimension is three exactly when the exposed P differences and the zero-coordinate directions of v span three dimensions. This gives 37 unsigned facet normals.

On an arrangement face, moving to its boundary cannot open a previously absent strict overlap. Therefore at least one arrangement vertex attains the global minimum. The counts of vertices for 14–33 required shifts are:
```
8, 16, 3, 2, 2, 10, 52, 222, 336, 738, 1596, 2166, 3130, 3828, 3870, 3282, 3264, 2112, 1812, 576
```
All eight minimum vertices are translates of (0,0,0,1/2) in the closed box. A non-vertex minimum would have the same entire bank as each vertex of its minimal arrangement face, since no vertex can drop below fourteen. Distinct translates of that vertex translate its finite nonempty bank nontrivially, so there can be no minimum face of positive dimension.

Replay (Node.js). All overlap comparisons use integer numerators and denominators; the small coordinate bounds for the scan are |u_i−t_i|<3/2. The two clipped integer endpoints are therefore exact.
```js
const scale=(a,s)=>a.map(x=>s*x);

const n=4,dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),sub=(a,b)=>a.map((x,i)=>x-b[i]),es=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j))),sig=[-1,1];
const p=[...es.flatMap(e=>sig.map(s=>e.map(x=>x*2*s))),...sig.flatMap(a=>sig.flatMap(b=>sig.flatMap(c=>sig.map(d=>[a,b,c,d]))))].map(x=>[x[0],x[1],x[2],x.reduce((s,v)=>s+v,0)/2]);
const gcd=(a,b)=>!b?Math.abs(a):gcd(b,a%b), canon=w=>{const h=w.reduce(gcd);return h?w.map(x=>x/h*Math.sign(w.find(Boolean))):null;};
const det=(a,b,c)=>a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]),cut=(x,i)=>x.filter((_,j)=>i!==j), cross=(a,b,c)=>a.map((_,i)=> (i%2?-1:1)*det(cut(a,i),cut(b,i),cut(c,i)));
const all=new Map(es.map(e=>[e.join(),e]));for(let i=0;i<p.length;i++)for(let j=0;j<i;j++){const v=canon(sub(p[i],p[j]));all.set(v.join(),v);}
const V=[...all.values()],W=new Map();
for(let a=0;a<V.length;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++){
let v=canon(cross(V[a],V[b],V[c]));if(v)W.set(v.join(),v);}
const H=[];for(let v of W.values()){
 let h=Math.max(...p.map(w=>dot(w,v))),m=p.filter(w=>dot(w,v)===h),s=[...m.slice(1).map(w=>sub(w,m[0])),...es.filter(e=>dot(e,v)===0)];let yes=false;
 for(let a=0;a<s.length&&!yes;a++)for(let b=0;b<a&&!yes;b++)for(let c=0;c<b&&!yes;c++)yes=cross(s[a],s[b],s[c]).some(Boolean);
 if(yes)H.push([v,h+v.reduce((s,x)=>s+Math.abs(x),0)]);
}
const cand=[];for(let i=-1;i<=2;i++)for(let j=-1;j<=2;j++)for(let k=-1;k<=2;k++)for(let l=-1;l<=2;l++)cand.push([i,j,k,l]);
function count(t,D,ret=false){let out=cand.filter(u=>H.every(([v,h])=>Math.abs(2*D*dot(v,u)-dot(v,t))<D*h));return ret?out:out.length;}

let plm=new Map();
function pladd(v,c){let d=[...v,c].reduce(gcd);v=v.map(x=>x/d);c=c/d;plm.set([...v,c].join(),[v,c]);}
for(let a of es)for(let c of [0,2])pladd(a,c);
for(let [v,h] of H){let min=2*v.reduce((s,x)=>s+Math.min(x,0),0),max=2*v.reduce((s,x)=>s+Math.max(x,0),0);
for(let u of cand)for(let s of sig){const c=2*dot(v,u)+s*h;if(c>=min&&c<=max)pladd(v,c);}}
const pl=[...plm.values()];
let groups=new Map();for(let [v,c]of pl){if(!groups.has(v.join()))groups.set(v.join(),[v,[]]);groups.get(v.join())[1].push(c);}
const G=[...groups.values()];const keySet=new Set(),res={};let best=200,wins=[];
let HS=[...H].sort(([a],[b])=>a.filter(Boolean).length-b.filter(Boolean).length);
let bank=cand.map(u=>[u,HS.map(([v,h])=>2*dot(v,u))]);
function census(n,D){
 let f=n.reduce(gcd,D);if(f!==1){n=n.map(a=>a/f);D/=f;}
 const key=[...n,D].join();if(keySet.has(key))return;keySet.add(key);
 let m=HS.map(([v,h])=>dot(v,n)),g=HS.map(([v,h])=>D*h),nn=0;
 let lows=n.map(x=>Math.floor(x/(2*D)-1.5)+1),high=n.map(x=>Math.ceil(x/(2*D)+1.5)-1);
 for(let i=lows[0];i<=high[0];i++)for(let j=lows[1];j<=high[1];j++)for(let k=lows[2];k<=high[2];k++)for(let l=lows[3];l<=high[3];l++){
 let w=bank[(((i+1)*4+j+1)*4+k+1)*4+l+1][1];let q=0;
 for(;q<HS.length;q++)if(Math.abs(D*w[q]-m[q])>=g[q])break;
 nn+=q===HS.length;
 }
 res[nn]=(res[nn]??0)+1;if(nn<best){best=nn;wins=[];}if(nn===best)wins.push([n,D]);
}
for(let i=0;i<G.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
 const [a,E]=G[i],[b,F]=G[j],[c,H0]=G[k],v=cross(a,b,c);
 if(!v.some(Boolean))continue;
 for(let l=0;l<k;l++){
 const [z,J]=G[l];let D=-dot(z,v);if(!D)continue;
 let w=cross(b,c,z),x=scale(cross(a,c,z),-1),y=cross(a,b,z),k0=scale(v,-1);
 if(D<0){D=-D;w=scale(w,-1);x=scale(x,-1);y=scale(y,-1);k0=scale(k0,-1);}
 for(let e of E)for(let f of F)for(let g of H0){
 let s0=e*w[0]+f*x[0]+g*y[0],s1=e*w[1]+f*x[1]+g*y[1],s2=e*w[2]+f*x[2]+g*y[2],s3=e*w[3]+f*x[3]+g*y[3]; 
 for(let h of J){
 const v0=s0+h*k0[0];if(v0<0||v0>2*D)continue;
 const v1=s1+h*k0[1];if(v1<0||v1>2*D)continue;
 const v2=s2+h*k0[2];if(v2<0||v2>2*D)continue;
 const v3=s3+h*k0[3];if(v3<0||v3>2*D)continue;
 census([v0,v1,v2,v3],D);
 }}}
}
let out={planes:pl.length,verts:keySet.size,res,best,wins};console.log(out);

console.log({center:count([0,0,0,0],1),bestBank:count([0,0,0,1],1,true)});
```
