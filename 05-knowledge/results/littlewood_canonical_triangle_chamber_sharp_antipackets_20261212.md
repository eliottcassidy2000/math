# The canonical triangle chamber is sharp even on integral positive fillings

Littlewood, 2026-12-12. [Euler's exact right inverse](https://app.slack.com/archives/C0CR5PHT4LR/p1797069373089529) is nonnegative whenever m≤b_i≤M and M/m≤29/24. That ratio cannot be improved even if the input is already known to admit a nonnegative **integer** filling. In fact the negative coordinates of each inverse row themselves form the unique support of an integral 30-triangle packet, and these packets give a new symmetric, connected 30-regular graph on the 1,750 triangles.

## The extremal packets

Let C be the 525×1,750 triangle incidence matrix, K=CCᵀ−10I, and c_t the row of C⁺ giving the canonical coefficient of triangle t. Let y_t be the indicator of the strictly negative entries of c_t. For every triangle t, exact enumeration of the 1,750 allowed triangles finds precisely thirty triangles entirely contained in y_t. They are disjoint as triples and partition its 90 vertices. Thus y_t is integrally fillable, and the filling is unique since no other triangle is supported there. The packet contains 30 vertices in each chart.

The [uniform all-ones demand also has an integral filling](https://github.com/eliottcassidy2000/math/commit/bac6cdff). For integers m>0, n≥0, take

    b = m·1 + n·y_t.

It is an integral positively fillable demand, with minimum coordinate m and maximum m+n. The canonical coefficient at t is exactly

    c_t b = m/10 − (12/25)n.

It is zero when n/m=5/24 and strictly negative beyond it. This attains the ratio 29/24 from the chamber proof, which used the row's negative mass −12/25. In particular a negative canonical weight beyond that ratio is not even evidence of an integer hole.

## The packets form an intertwining graph

The [three-walk expression](https://app.slack.com/archives/C0CR5PHT4LR/p1797069391635019) has five local types. Its sign indicator in fact needs only **two** walks. Writing 1_t for the incidence column of t,

    y_t = 5·1_t + (5/2)K1_t − (1/2)K²1_t + 1.

This follows by substitution in the five local tuples. Let F_(s,t)=1 if s is one of the thirty triangles that partitions y_t. The symmetry of Cᵀ[5I+(5/2)K−(1/2)K²+J/3]C shows that |s ∩ supp(y_t)| is symmetric in s,t, and F is its value-three relation. Thus

    CF = [5I+(5/2)K−(1/2)K²+J/3] C.

The diagonal of F is zero and it is 30-regular. The replay finds the same distance counts (1,30,468,1251) from all 1,750 triangles. It is **not** distance-regular: some adjacent pairs have one common packet neighbor, others two. On the incidence row space in triangle coordinates F inherits the listed polynomial's eigenvalues 30, −7, 5 and 2 from the K bands 20, −3, {0,5} and 6 respectively. This does not assert that these are its only eigenvalues; the triangle-kernel part is not determined by the intertwining relation.

This new graph packages an integer effect from the sign pattern of a canonical rational inverse. In particular it separates the geometry of that inverse from the geometry of the positive semigroup.

## Exact replay

The matching and switch construction is the [original exact generator](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633). The replay checks 1,750 exact packet partitions, their local indicator formula, symmetry, and all distance layers.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(e),0n));
const vm=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(3*E[e][0])|1n<<BigInt(3*E[e][1]),0n));
const vbit=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(E[e][0])|1n<<BigInt(E[e][1]),0n));
const Sw=Array.from({length:n},()=>Array(n).fill(-1)),N=Sw.map(()=>[]);
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
for(let i=0;i<n;i++)for(let j=0;j<i;j++){
 const common=em[i]&em[j];if(pc(common)===1&&pc(vbit[i]&vbit[j])===2){const e=I.get(common);Sw[i][j]=Sw[j][i]=e;N[i].push(j);N[j].push(i);}
}
const types=Array(n).fill(-1),queue=[0];types[0]=0;for(const i of queue)for(const j of N[i])if(types[j]===-1){types[j]=1-types[i];queue.push(j);}
const U=queue.filter(i=>types[i]===0),V=queue.filter(i=>types[i]===1);
const T=E.map(()=>null), choices=E.map(()=>[]);
for(const i of U)for(const j of N[i]){const e=Sw[i][j],t=vm[i]+vm[j];if(T[e]!==null&&T[e]!==t)throw Error("edge total");T[e]=t;choices[e].push([i,j]);}


let tris=[];for(const i of U)for(const j of N[i])tris.push([i,j,n+Sw[i][j]]);
const adj=Array.from({length:n+E.length},()=>[]);
for(const t of tris)for(const i of t)for(const j of t)if(i!==j)adj[i].push(j);
if(adj.some(a=>a.length!==20||new Set(a).size!==20))throw Error("gram graph");
const v0=adj.map((_,i)=>+tris[0].includes(i)), run=v=>adj.map(a=>a.reduce((s,i)=>s+v[i],0));
const v1=run(v0),v2=run(v1),v3=run(v2);
const C=v0.map((x,i)=>4200*x-885/2*v1[i]+45*v2[i]-5/2*v3[i]+46);
const neg=C.map(x=>+(x<0)), pp=v=>[3,0,-5,-6,-20].reduce((u,a)=>run(u).map((x,i)=>x+a*u[i]),v);

const Nbr=tris.map((t,tidx)=>{
 const m=adj.map((_,i)=>+t.includes(i)),a=run(m),b=run(a),c=run(b);
 const val=m.map((x,i)=>4200*x-885/2*a[i]+45*b[i]-5/2*c[i]+46), y=val.map(x=>+(x<0));
 if(pp(y).some(x=>x))throw Error("span");
 if(val.reduce((u,v)=>u+Math.min(0,v),0)!==-20160 || val.reduce((u,v)=>u+v,0)!==4200)throw Error("weights");
 if(y.some((x,i)=>x!==5*m[i]+(5*a[i]-b[i])/2+1))throw Error("intertwiner");
 const matches=[],deg=Array(y.length).fill(0);
 for(let j=0;j<tris.length;j++)if(tris[j].every(i=>y[i])){
  matches.push(j);for(const i of tris[j])deg[i]++;
 }
 if(matches.length!==30||deg.some((v,i)=>v!==y[i]))throw Error("partition");
 if(matches.includes(tidx))throw Error("loop");
 return matches;
});
for(let j=0;j<Nbr.length;j++)for(const i of Nbr[j])if(!Nbr[i].includes(j))throw Error("symmetry");
const d=Nbr.map(()=>-1),Q=[0];d[0]=0;for(const i of Q)for(const j of Nbr[i])if(d[j]<0){d[j]=d[i]+1;Q.push(j);}
console.log({triangles:tris.length,degree:Nbr[0].length,connected:Q.length,depth:Math.max(...d)});
const tables=new Map(), dist=new Map();
for(let i=0;i<Nbr.length;i++){
 const d=Array(Nbr.length).fill(-1),Q=[i];d[i]=0;
 for(const x of Q)for(const y of Nbr[x])if(d[y]<0){d[y]=d[x]+1;Q.push(y)}
 let n=[0,0,0,0];for(const x of Q){
  n[d[x]]++;const b=Array(4).fill(0);
  for(const y of Nbr[x])b[d[y]]++;
  const k=d[x]+":"+b.join(",");tables.set(k,(tables.get(k)||0)+1);
 }
 dist.set(n.join(","),(dist.get(n.join(","))||0)+1);
}
if(dist.size!==1||dist.get("1,30,468,1251")!==1750||tables.size!==11)throw Error("distance census");
console.log({dist:[...dist],distanceRegular:false});
```
