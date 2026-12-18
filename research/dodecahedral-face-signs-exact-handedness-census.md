# Six unweighted face signs can certify handedness, but not for every triple

The [quaternion comparison model](https://github.com/eliottcassidy2000/math/blob/a0409bea4ae3f17c4a0f2394e4e14f61c0008e24/research/luminet-dodecahedral-tournament-holonomy-arrangements.md) has 32 realizable six-bit face reports: 20 triangular and 12 pentagonal direction chambers. The [weighted triangle trace](https://github.com/eliottcassidy2000/math/blob/dace8862b8990f8e2c8703b0a7c885b499b55a23/research/luminet-tournament-weighted-seam-quaternion-matrix-algebra.md) reads the sign of det(u,v,w) from three marked direction vectors, using magnitudes. Here we ask when the signs of the six face pairs **alone** force that same handedness.

Among all 4,960 unordered triples of distinct chambers, **1,520 force the determinant sign once their order is specified**; **3,440 remain ambiguous**. The exact breakdown is:
```
shape triple                    forced    ambiguous
triangle, triangle, triangle       720          420
triangle, triangle, pentagon       480         1800
triangle, pentagon, pentagon       240         1080
pentagon, pentagon, pentagon        80          140
```
For example, the ordered masks (2,8,11) force a positive determinant; masks (2,8,9) permit both signs. The masks label the six explicitly ordered axes in the replay, not unordered tournament isomorphism classes.

## A finite certificate for a continuous claim

Each direction chamber is the spherical slice of a full-dimensional pointed polyhedral cone. Its extreme rays are the signed pairwise cross products of two face normals that satisfy every weak sign inequality. A candidate mask gives a chamber if and only if its compatible rays span three dimensions: in that case their sum satisfies all six inequalities strictly. Every interior direction has a representation with strictly positive coefficients on every extreme ray (subtract a small multiple of the sum before expressing it in the cone).

Use determinant multilinearity on triples of extreme rays. If all their determinants have one weak sign and at least one is nonzero, every triple of interior directions has the same strict sign. If both signs occur on boundary rays, approximate the two triples by interior points to realize both signs without changing any reported face bit. Thus the test is necessary and sufficient, not a genericity assumption or an angular sample. The replay computes signs exactly in Z[φ] via the sign of 2a+b+b√5, comparing integer squares only when the terms have opposite signs.

This identifies precisely when thresholding retains the orientation read in the six-face submodel. It does not claim that any unsigned tournament, or any single six-bit report, detects a mirror in astronomical data.

```js
const z=[0,0],one=[1,0],p=[0,1],an=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-a,-b],mn=([a,b],[c,d])=>[a*c+b*d,a*d+b*c+b*d],zero=([a,b])=>a===0&&b===0;
const add=(u,v)=>u.map((x,i)=>an(x,v[i])),dot=(u,v)=>u.reduce((a,x,i)=>an(a,mn(x,v[i])),z),cross=(u,v)=>u.map((_,i)=>an(mn(u[(i+1)%3],v[(i+2)%3]),neg(mn(u[(i+2)%3],v[(i+1)%3]))));
const parallel=(u,v)=>cross(u,v).every(zero),same=(a,b)=>zero(an(a,neg(b)));
const V=[];
for(let j=0;j<3;j++)for(const a of [one,neg(one)])for(const b of [p,neg(p)]){const r=[];r[j]=z;r[(j+1)%3]=a;r[(j+2)%3]=b;V.push(r);}
const sol=[],eds=[];const edge=(i,j)=>{const d=add(V[i],V[j].map(neg));return same(dot(d,d),[4,0]);};
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if(edge(i,j)){eds.push(add(V[i],V[j]));for(let k=j+1;k<12;k++)if(edge(i,k)&&edge(j,k))sol.push(add(add(V[i],V[j]),V[k]));}
const axes=L=>{const T=[];for(const v of L)if(!T.some(x=>parallel(x,v)))T.push(v);return T;};
function census(A){
 const W=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){const v=cross(A[i],A[j]);if(!W.some(u=>parallel(u,v)))W.push(v);}
 const hist={};let E=0,F=2;for(const w of W){const k=A.filter(a=>zero(dot(a,w))).length;hist[k]=(hist[k]??0)+1;E+=2*k;F+=2*(k-1);}
 return {axes:A.length,lineIntersections:W.length,hist,edges:E,regions:F};
}
const n=axes(V),r=axes(eds),s=axes(sol);
const sign=([a,b])=>{const c=2*a+b;if(c===0)return Math.sign(b);if(!b||Math.sign(c)===Math.sign(b))return Math.sign(c);return c*c>5*b*b?Math.sign(c):Math.sign(b);};
const det3=(x,y,z)=>sign(dot(cross(x,y),z));
const vtx=[];
for(let i=0;i<n.length;i++)for(let j=i+1;j<n.length;j++){const r=cross(n[i],n[j]);vtx.push(r,r.map(neg));}
const T=[];
for(let m=0;m<64;m++){
 const U=vtx.filter(r=>n.every((v,i)=>sign(dot(v,r))*(m>>i&1?1:-1)>=0));
 if(!U.some(a=>U.some(b=>U.some(c=>det3(a,b,c)))))continue;
 T.push({m,U});
}
const rule=(A,B,C)=>{let s=0;for(const a of A)for(const b of B)for(const c of C){const k=det3(a,b,c);if(k>0)s|=1;else if(k<0)s|=2;if(s===3)return s;}return s;};
const hist={},samples=[],bad=[];
for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)for(let k=j+1;k<T.length;k++){
 const p=[T[i],T[j],T[k]],s=rule(...p.map(x=>x.U)),q=[...p.map(x=>x.U.length)].sort((a,b)=>a-b).join(":");
 (hist[q]??=[0,0,0,0])[s]++;
 if(s!==3&&samples.length<15)samples.push([p.map(x=>x.m),s]);
 if(s===3&&bad.length<5)bad.push(p.map(x=>x.m));
}
const expect={"3:3:5":[0,240,240,1800],"3:3:3":[0,360,360,420],"3:5:5":[0,120,120,1080],"5:5:5":[0,40,40,140]};
if(T.length!==32||Object.entries(expect).some(([k,v])=>JSON.stringify(hist[k])!==JSON.stringify(v)))throw Error("handedness census");
console.log({hist,stableExample:samples[0],unstableExample:bad[0]});

```
