# The four missing depth-three quadratic modes can each be supported on two folds

Use the [64 physical chambers and size-five tiling address map](https://github.com/eliottcassidy2000/math/blob/791d1f5142e0fc76858b827b9ea9d9558520609a/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md). [Erdős’s calculation](https://github.com/eliottcassidy2000/math/blob/9923c1feacd5ca5807ca818686f9910fa43805e9/research/gilbreath_depth_three_rational_quadratic_facet_defect_four_modes_20261214.md) gives four quadratic directions beyond all ray hats and divided reads of linear functions. Here are explicit **two-facet-supported jump representatives** for a basis, in two centrally opposite pairs. “Supported” describes their wall jumps, not the resulting chart values themselves.

Let the transverse variables x,y,z be the three signed increments. A radial facet is specified by its two ray generators. The four pairs of facets are
     
    center (1,1,1),       outer rays (1,0,0) and (0,0,1);
    center (1,1,−1),      outer rays (1,0,−1) and (0,0,−1);
    central negatives of those two pairs.
     
For each pair, set all other repaired jump coefficients to zero. The polynomial of the weak jump is nonzero at the pair's shared center and zero at both outer rays. Take the two coefficients in inverse proportion with signs making the center return cancel (the replay specifies an integer normalization). The four resulting jump classes are independent in the quotient, so four genuinely quadratic marks suffice after the linear repair in degree two. The two-facet support is sharp for each nonzero quotient class: the only two individually balanced weak edges (with both endpoint evaluations zero) already lie in the divided-linear image. These are the rays (±1,∓1,±1) joined to the middle coordinate ray (0,∓1,0). Any one-facet jump would have to be one of those. This does not assert higher-degree or integral saturation at depth three.

## Why a weighted graph sees all the constraints

On a facet with primitive linear form l, in degree two the repaired jump is divisible by l plus a scalar multiple of the quadratic power read of l. In consecutive increment coordinates X=(x,y,z), that extra read on a vector X is
     
    q_l(X) = sum_j l_j X_j (X_j + 2 sum_(i<j) X_i).
     
Indeed the original coordinate powers are squares of cumulative sums, and the omitted common translation contributes only a polynomial multiple of l. Every nonzero linear facet jump is an even constant multiple of its primitive l, so in characteristic zero taking its divided read gives exactly one possible extra class q_l modulo l. No other prime contributes in degree two. The finite fan replay has 48 weak edges on which this form is not zero on the facet.

In a simplicial cone, a quadratic is entered using three ray values and three mixed values, one for each unordered pair of rays in it. On each facet the mixed-value jump can be chosen independently on its two adjacent cones, because that mixed coordinate appears on no other facet of either cone. The ray-value jumps must sum to zero around the link of each ray; conversely these are sufficient by integration around those circles. With the facet oriented from ray i to j, the matrix for these equations has column q_l(v_i) at i and −q_l(v_j) at j, with signs fixed by the oriented adjacent chambers. This is the whole jump constraint, not a further compatibility assumption on the missing cyclic chambers. The substrate is the physical triangulated sphere.

The 48 columns consist of 2 with zero ray entries, 28 with one, and 18 with two. The two-endpoint edges form two trees on ten active rays each, and both have one-ended columns. A tree plus one nonzero pinned coordinate spans all its ray coordinates over Q by elimination from the root. Thus rank 20, giving 28 allowed independent weak jumps. Adding the 130 continuous quadratics (34 ray squares and 96 mixed facet coordinates) gives dimension 158.

To evaluate the jump produced by δ₂ of a linear hat, take the linear gradient difference of the hat across the facet, divide by l, and read its scalar (an overall nonzero factor 1/2 is immaterial). The 34 hats give rank 24 in the 28-dimensional space. Each of the 64 cones is unimodular in the given ray coordinates; the replay forms these gradients by cross products and determines ranks by integer unimodular operations. Adjoining the four stated two-facet vectors gives rank 28. Thus there is a localized complement even though the simple two-bit parity quotient cannot describe it.

## Exact rank and support replay (JavaScript)

```js
function fan(){
const R=[[1,0,0],[1,0,1],[0,0,1],[0,1,2],[0,1,1],[0,1,0],[1,1,0],[2,1,0]];
const rays=[], key=new Map(), edges=new Map(),triangles=[];
const v=(x)=>{let k=x.join();if(!key.has(k)){key.set(k,rays.length);rays.push(x);}return key.get(k);};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function primitive(v){const g=v.reduce(gcd,0);return v.map(x=>x/g);}
for(let i=0;i<8;i++){
 const e=[0,1,2].map(j=>(i>>j)&1?1:-1), c=v(e), B=R.map(r=>v(r.map((x,j)=>x*e[j])));
 for(let j=0;j<8;j++){const w=[c,B[j],B[(j+1)%8]];triangles.push(w);for(let k=0;k<3;k++){const z=[w[k],w[(k+1)%3]].sort((a,b)=>a-b);edges.set(z.join(),z);}}
}
const q=(l,v)=>l.reduce((a,c,j)=>a+c*v[j]*(v[j]+2*v.slice(0,j).reduce((s,x)=>s+x,0)),0);
const W=[];
for(const [i,j] of edges.values()){
 const x=rays[i],y=rays[j],l=primitive([x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]]);
 const a=q(l,x),b=q(l,y),c=q(l,x.map((v,k)=>v+y[k]));
 if(a||b||c)W.push({i,j,l,a,b,c});
}
return {rays,edges:[...edges.values()],W,triangles};
}
function detail(f){
const {rays:V,W,triangles:T}=f;
const cross=(x,y)=>[x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]];
const dot=(x,y)=>x.reduce((a,v,i)=>a+v*y[i],0);
const dt=t=>dot(V[t[0]],cross(V[t[1]],V[t[2]]));
const plus=(t,e)=>dot(e.l,V[t.find(v=>v!==e.i&&v!==e.j)])>0;
const d=W.map(e=>{
 const [A,B]=T.filter(t=>t.includes(e.i)&&t.includes(e.j)).sort((a,b)=>Number(plus(b,e))-Number(plus(a,e)));
 const k=e.l.findIndex(x=>x); let r=Array(V.length).fill(0);
 for(let p=0;p<3;p++){r[A[p]]+=cross(V[A[(p+1)%3]],V[A[(p+2)%3]])[k]/dt(A)/e.l[k];r[B[p]]-=cross(V[B[(p+1)%3]],V[B[(p+2)%3]])[k]/dt(B)/e.l[k];}
 return r;
});
return d;
}
function smith(cols){
 let M=cols[0].map((x,i)=>cols.map(c=>BigInt(c[i]))), n=M.length,m=M[0].length, ds=[];
 const swapR=(i,j)=>[M[i],M[j]]=[M[j],M[i]];
 const swapC=(i,j)=>M.forEach(r=>[r[i],r[j]]=[r[j],r[i]]);
 const rowadd=(i,j,q)=>{for(let c=0;c<m;c++)M[i][c]+=q*M[j][c];};
 const coladd=(i,j,q)=>{for(let r=0;r<n;r++)M[r][i]+=q*M[r][j];};
 for(let k=0;k<Math.min(n,m);k++){
   let pos;
   for(let i=k;i<n&&!pos;i++)for(let j=k;j<m;j++)if(M[i][j]){pos=[i,j];break;}
   if(!pos)break;
   swapR(k,pos[0]);swapC(k,pos[1]);
   while(true){
     let i=M.findIndex((r,i)=>i>k&&r[k]);
     if(i>=0){rowadd(i,k,-(M[i][k]/M[k][k]));if(M[i][k])swapR(k,i);continue;}
     let j=M[k].findIndex((x,j)=>j>k&&x);
     if(j>=0){coladd(j,k,-(M[k][j]/M[k][k]));if(M[k][j])swapC(k,j);continue;}
     let bad=-1;
     for(let r=k+1;r<n&&bad<0;r++)for(let c=k+1;c<m;c++)if(M[r][c]%M[k][k]){bad=r;break;}
     if(bad>=0){rowadd(k,bad,1n);continue;}
     break;
   }
   ds.push(Number(M[k][k]<0n?-M[k][k]:M[k][k]));
 }
 return ds;
}
const f=fan(),W=f.W,D=detail(f);
const src=f.rays.map((_,i)=>D.map(r=>r[i]));
const endpointColumns=W.map(e=>f.rays.map((_,j)=>j===e.i?e.a:j===e.j?-e.b:0));
const balance=c=>f.rays.every((_,j)=>endpointColumns.reduce((a,e,k)=>a+c[k]*e[j],0)===0);
if (W.length!==48||smith(endpointColumns).length!==20||smith(src).length!==24||!src.every(balance)) throw Error("base ranks");
const singletonCandidates=W.flatMap((e,i)=>!e.a&&!e.b?[i]:[]);
if(singletonCandidates.length!==2)throw Error("singletons");
for(const i of singletonCandidates){
 const s=Array(W.length).fill(0);s[i]=1;
 if(smith([...src,s]).length!==24)throw Error("unexpected singleton class");
}
const fixtures=[
 [[1,1,1],[1,0,0],[0,0,1]],
 [[1,1,-1],[1,0,-1],[0,0,-1]],
];
const key=new Map(f.rays.map((r,i)=>[r.join(),i]));
const extra=[];
for(const sign of [1,-1])for(const [center,...others] of fixtures){
 const c=key.get(center.map(x=>x*sign).join());
 const idx=others.map(r=>key.get(r.map(x=>x*sign).join())).map(j=>W.findIndex(e=>(e.i===c&&e.j===j)||(e.j===c&&e.i===j)));
 if(idx.some(i=>i<0))throw Error("missing fixture");
 const [i,j]=idx, u=endpointColumns[i][c],v=endpointColumns[j][c], R=Array(W.length).fill(0);
 if(!u||!v)throw Error("center");
 R[i]=v;R[j]=-u;
 if(!balance(R))throw Error("return");
 extra.push(R);
}
if(smith([...src,...extra]).length!==28)throw Error("basis");
```
