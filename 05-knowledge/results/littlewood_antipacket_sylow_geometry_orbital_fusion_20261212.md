# The antipacket scheme is the outer fusion of a Sylow geometry

Littlewood, 2026-12-12. Combining [Euler's Sylow-3 interpretation of the triangles](https://app.slack.com/archives/C0CR5PHT4LR/p1797069891238659?thread_ts=1797042152.319319&cid=C0CR5PHT4LR) and [Shannon's twelve-color scheme](https://github.com/eliottcassidy2000/math/commit/82d0fc387e64688876c42b38a86c4929542398bb) gives two exact bridges:

1. The inner G=PSU₃(5) stabilizer has **33** suborbits. The chart triality fuses them into exactly the **12** full automorphism orbitals, with each orbital read by the fourth walk count of F.
2. The repair edges with two common repair neighbors are **exactly the pairs of distinct Sylow 3-subgroups having a common subgroup of order three**. They form a 12-regular spanning graph with diameter four. The other 18 repair neighbors have trivial Sylow intersection and lie at distance four in that 12-regular graph.

The nomenclature follows the [ATLAS for U₃(5)](https://brauer.maths.qmul.ac.uk/Atlas/clas/U35/). Its two distinct degree-1750 outer actions make it important to identify the specific stabilizer geometrically rather than by the degree alone.

## Physical generation of the inner stabilizer

Pick a switch triangle as root. Its inner stabilizer fixes its two parity states and its physical edge. There is a small complete enumeration of the physical edge stabilizer. Choose whether its endpoints are switched, then choose a bijection of the rooted neighborhoods respecting the fixed other endpoint, then an image for one distance-two leaf within its prescribed branch. The Moore geometry gives one matching of leaves between any two distinct rooted branches. Thus a seeded assignment propagates by these unique inter-branch neighbors. The replay checks that the distance-two graph is fully reached in every accepted assignment, that every accepted assignment preserves all edges, and that the resulting stabilizer has exactly 1,440 physical permutations. Restricting to the two fixed parity states gives precisely 72 inner permutations, since preserving both states preserves their physical edge. Every candidate rooted permutation has been considered.

In the triangle action, the eight nonidentity order-three elements of this stabilizer form the nonidentity elements of the normal Sylow C₃². For another triangle u, an order-three element in the root Sylow lies in u's Sylow iff it fixes u: u's stabilizer likewise has normal Sylow C₃² with index eight. Therefore the intersection sizes are read by counting fixed points of those eight permutations. The three inner neighbor orbits of the root have sizes 9,9,12; the first two have intersection size one and the last size three. Every nonneighbor other than the root has intersection size one. Independently the twelve neighbors of intersection size three are exactly the neighbors with two common F-neighbors, so that edge relation can be found without names for subgroups.

Each cyclic subgroup of order three in the root Sylow lies in exactly four Sylows. Indeed its four lines are permuted transitively by the inner quaternion quotient (a noncentral order-four action has no projective fixed line), and the twelve shared-Sylow neighbors divide equally among these four lines. Thus the 12-regular graph is the point graph of a four-lines-per-point, four-points-per-line geometry. Its distance layers have sizes (1,12,108,747,882) at every point. In particular each distance-two point has exactly one two-step route: the maximum possible number 12·9=108 is attained since each first neighbor has two common neighbors with the root. This point geometry is much sparser than the antipacket adjacency.

## Fourth-walk colors are genuine outer orbitals

Use the [explicit chart triality permutations](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9). Their specified S₃ has two fixed triangles. Choose one as root, use the inner stabilizer computed above, and adjoin the two outer generators. Since the stabilizer of the root in the inner group has order 72 and triality maps onto the six chart permutations, these generate the full stabilizer of order 432. Every orbit is certified by BFS with these literal permutations. Different rows of the table have distinct fourth-walk counts, which no automorphism can merge. Transitivity of the Sylow action upgrades root suborbits to orbitals.

| F fourth-walk count | Inner suborbit sizes | Fused size | Shared-Sylow graph distance |
| ---: | --- | ---: | ---: |
| 2802 | 1 | 1 | 0 |
| 638 | 12 | 12 | 1 |
| 509 | 36,36,36 | 108 | 2 |
| 312 | 9,9,9 | 27 | 3 |
| 400 | 72,72,72 | 216 | 3 |
| 415 | six of 72 | 432 | 3 |
| 582 | 36,36 | 72 | 3 |
| 381 | 72,72 | 144 | 4 |
| 435 | six of 72 | 432 | 4 |
| 507 | 72,72 | 144 | 4 |
| 617 | 9,9 | 18 | 4 |
| 706 | 72,72 | 144 | 4 |

Thus the known twelve-color algebra is precisely the Schurian orbital algebra of the full group on these triangles. The repair moves are the union of the shared-Sylow orbital 638 and a single outer orbital 617 of far, disjoint Sylows. Their visible adjacency count 30 combines these two quite different transports.

## Exact replay

The graph, antipacket and triality generators are drawn from the cited finite constructions. The new steps are the rooted physical automorphism enumeration, the subgroup intersections, the suborbit fusion, and the separate distance computation.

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

const unpack=s=>s.match(/../g).map(x=>parseInt(x,36));
const [tp,tq,phi]=["7h588i7l7x6n8y8e9d954v5p8n57689l999c92779n5j6v6o7z548d8v8m765b856w8f8o7t9f7d7e7f5o7g6e597c7b4z6c648k7y898l826r9p705072868a7s5t9g6u639a736y7p6m748x78528w567u759e5u6t796p67518u5a8t848s5i6q807o8j695y6f4x937w5x5z669m97836k5k7k5e5d5c554y717r7q5s5q5n5r8z9i60816z6j625l6h8h656s8r8q6i8b6g9h5m965v9o9b5f5g7j6l6b7v7a9j8p6d987i7m7n87885w61945h6x6a53909k8c914w8gajclbocmdba8dja1cpbkbwecbccc9rdle4dwdyd2d0e8agcycedkeadoe1c8d8c5c2blbpcacjc4bndqa7ds9xb8a09uaibrdrbiaadhbvdmbyd7c79qcia9c3d3cqbjar9ycxdic6crancg9vd6chb6e9a5edbgcobtdpe6bhcne3bqd5azab9tducdaydfb4awb9bmbsbdahbbc9b3ekdzbacscualb5cbbx9sa3afasdaejczb2eg9wa4dgbuc1d1c0b1cwdxakckb0eed9bzefeie7acaua6dedcaoam9zcfehebctade0avcva2dvapatdtaxbfaqe5beaed4dnb7dde23v171h121c0m3u4j0n4s1t221u2z4r1k232v1l3t2o112e3y4q2h4l1x3p0a1g1e4p293f0h3w050v080r4c321000180c021f1p440o1w0k3l03473a0d2m491r1m0j0e1y0p3b4e2u2r1q482w4f1z0746363i4b3s3o0x3e3k4i3c1i2q1439282l01150l0i1s4m3n3z0s4t37211v4o453q2t09040g2n2b2j4h424u33300f190w160b4a1n1a0640204d0q4n2k2d312f1b2x3x262p2c3h271341351d34252y3d1j2a0u3g0t2g433j3m4k24380y3r1o2s2i4g0z","000n0b0y042g1e281o191u020c0m181f291p101x2i0x0d0116231q0r1y2e1h0v150l031r0i1z2f1i270w0o170e091t1n242c060f1g0u13202d1l251b080h0q0z1s1a0a2a210j0s111j1w220p1c1m2h14070g1v2b1d1k0t1205260k4i3h46394a4n3p3r2z4c3w324t43473s2r483l2u3v4j3u4s3t3y2m493j3m44423q4d2k4u3b4l313c4k3x2p3f2q2y3735332t3o38454g4e3e2w3d3z2l2x303a2n4p2s3g414h404f2j343n3k4q2o4r4b4m4o362v3ia2a7a3a9a0a8a5a1a4a69z9u9v9y9r9t9s9w9x9qc2brc3c4c1b8c5c0b4dtb1ead0e9dgbucqcyawaicldidydkdbecdqe8dxazdhaacbdaamb5efd2ebcmagbqcjcke7cccxdsduaocvcgbccdaecnbldjaddze3abafacahb6cod3ctbibtdlc6d6aye5e1bneedvczc9bhbebdapbfbgdnaqcudcd7bvd1e4bodpasdmddbsd4atdwcpbpcacebxdod8d9drakbjb0b9cwe0c7b7are6aubke2alcrbybwaxavcid5edbzehanajbmb3egc8cfekcsdfbbchb2baeiejde5e595b5a56575c5d58554z524v4x5351544w504y6a7476716x756j775y9a8l8y6d996s7s7w8t858a8v935x927h688n5p9l9c5n6e788s5k8o9m9j6v7r7q7t7u7p7c8m8w6z9b7k838d6k5g887d5u80918g90975m5j5f5h5i5l7f8r9e7o8e6b6o6w8f9f6u9k946l6m5z6i6y798c5v8z9h7b7x6t8p6p5w7n5r816g7a89957g7z8i8j6c637y879p9i5t696070627e867v8h84658k6q5o6r7m8b6761728q7j8x73827i8u6n665s5q6h64967l6f9d989n9o9g","004v4w010352054y0453500608514z025409074x5f11245w0u702e640l6q197b1t5q7c276e2d2f7d3r8m8c0o5g101z5x3s826f4o871l8q3e3g9j9m4l5v3c4e6d1q920p8x125l2b6h4p9f9a4c901k2v930b5a0e550j585c0c0h565b0a0i570f595d0d0g5e698n3f1f2g786n3q308837661m7w3j6o7129317n8a6k2p2r3m5p68281b7o6j4n9l2z3k8f5t0x1n7p8o0z2i6a2x8p7s3d7a3t7699449g3y347f49465s794u7e3x1o8e0t5n9k406i1j1r7q0y7x2n73266x7j6y1h723n3o6m182w6b6c1a3p633w9b458u2t7t328t5o3v3z7m2y8k1v7u1x206t6v6p6u22216s1y41777h4f9c4g2h8z6z2c3h8h8y6w230s2k8s387z3u7l8i1u8r350w5r8b2s479d2m8v9h4q8g1d4h9e1c811i65843a853b2l83611760135y1514625z160r5i0n5m5k0m5j0k0q5h7i4j983i6l3l1w968w42487r2q74339p7g256r4s2o7y4m9n75368j4d43912j861g6g4k9i7k4t8l1s4r9o7v39674i2u8d0v5u1p804a97951e894b942a"].map(unpack);
const ixhalf=new Map(U.map((v,i)=>[v,i]));
const tb=U.map((v,i)=>U.flatMap((w,j)=>i!==j&&pc(em[v]&em[w])===1?[j]:[]));
const bits2=U.map((_,i)=>1n<<BigInt(i)), bitidx=new Map(bits2.map((b,i)=>[b,i]));
const masks=tb.map(t=>t.reduce((s,i)=>s|bits2[i],0n)), cs=[];
function cw(P,k,anc,s=0n){
 if(k>=10)cs.push([s,anc]);let order=[],color=[],left=P;
 for(let c=1;left;c++){let T=left;while(T){const b=T&-T,j=bitidx.get(b);order.push(j);color.push(c);left^=b;T&=~(b|masks[j]);}}
 for(let i=order.length-1;i>=0;i--){if(k+color[i]<10)return;let j=order[i];cw(P&masks[j],k+1,anc&em[U[j]],s|bits2[j]);P^=bits2[j];}
}
cw((1n<<175n)-1n,0,(1n<<175n)-1n);
const ca=cs.filter(x=>x[1]), cb=cs.filter(x=>!x[1]);
if(ca.length!==175||cb.length!==175)throw Error("charts");
const ch=ca.concat(cb).map(([b])=>U.flatMap((_,i)=>b&bits2[i]?[i]:[]));
const chartIndex=phi.map(x=>x+175).concat(E.map(()=>-1));
for(const [i,j,e] of tris){
 const a=ch[phi[i]].filter(x=>ch[phi[j]].includes(x));
 if(a.length!==1)throw Error("common chartIndex");
 if(chartIndex[e]===-1)chartIndex[e]=a[0];
 if(chartIndex[e]!==a[0])throw Error("chartIndex consistency");
}
if(new Set(chartIndex).size!==525)throw Error("chartIndex map");
const chi=new Map(tris.map((t,i)=>[t.map(x=>chartIndex[x]).sort((a,b)=>a-b).join(","),i]));
const trial=[tp,tq].map(p=>tris.map(t=>chi.get(t.map(x=>p[chartIndex[x]]).sort((a,b)=>a-b).join(","))));
if(trial.some(p=>p.includes(undefined)))throw Error("triality");
const fixed=tris.flatMap((_,i)=>trial.every(p=>p[i]===i)?[i]:[]);
if(fixed.length!==2)throw Error("fixed root");
const rtri=fixed[0], [u0,u1,lab0]=tris[rtri], [root0,root1]=E[lab0-n];
const makeTable=r=>{
 const parents=H[r].slice(), other=Array.from({length:50},(_,i)=>i).filter(i=>i!==r&&!parents.includes(i)),
       branch=other.reduce((c,i)=>(c[i]=parents.findIndex(v=>H[i].includes(v)),c),Array(50).fill(-1));
 const lift=other.reduce((a,i)=>(a[i]=parents.map((_,j)=>j===branch[i]?i:H[i].find(v=>branch[v]===j)),a),[]);
 if(other.length!==42||other.some(i=>lift[i].some(x=>x===undefined)))throw Error("branches");
 return {r,parents,other,branch,lift};
};
const perm=(a,f,out=[])=>{if(!a.length){f(out);return;}for(const i of a)perm(a.filter(x=>x!==i),f,[...out,i]);};
const L=makeTable(root0), seen=new Set(), autos=[];
for(const [a,b] of [[root0,root1],[root1,root0]]){
 const R=makeTable(a),p0=L.parents.indexOf(root1),p1=R.parents.indexOf(b);
 perm(R.parents.map((_,i)=>i).filter(i=>i!==p1),q=>{
  let rp=q.slice();rp.splice(p0,0,p1);
  for(const z of R.other.filter(i=>R.branch[i]===rp[L.branch[L.other[0]]])){
   const m=Array(50).fill(-1),stack=[L.other[0]];m[root0]=a;m[stack[0]]=z;
   for(let i=0;i<L.parents.length;i++)m[L.parents[i]]=R.parents[rp[i]];
   let okay=true;
   for(const v of stack){
    for(let j=0;j<L.parents.length;j++){
     const x=L.lift[v][j],y=R.lift[m[v]][rp[j]];
     if(m[x]<0){m[x]=y;stack.push(x);}else if(m[x]!==y){okay=false;break;}
    }
    if(!okay)break;
   }
   if(!okay)continue;
   if(new Set(m).size!==50||m.includes(-1)||H.some((row,i)=>row.some(j=>!H[m[i]].includes(m[j]))))throw Error("bad mapping");
   if(seen.has(m.join(",")))throw Error("duplicate");seen.add(m.join(","));
   autos.push(m);
  }
 });
}
if(autos.length!==1440)throw Error("edge stabilizer order "+autos.length);
const ee=new Map(E.map(([a,b],i)=>[a*50+b,i])), eeidx=(a,b)=>ee.get(Math.min(a,b)*50+Math.max(a,b));
const mi=new Map(em.map((x,i)=>[x,i])), tm=new Map(tris.map(([a,b,l],i)=>[Math.min(a,b)+":"+Math.max(a,b)+":"+l,i]));
function image(p){
 const le=E.map(([a,b])=>eeidx(p[a],p[b]));
 const f=S.map(l=>mi.get(l.reduce((s,i)=>s|bits[le[i]],0n)));
 if(f[u0]!==u0||f[u1]!==u1)return null;
 return tris.map(([a,b,l])=>tm.get(Math.min(f[a],f[b])+":"+Math.max(f[a],f[b])+":"+(n+le[l-n])));
}
const G=autos.map(image).filter(Boolean);if(G.length!==72)throw Error("triangle stabilizer "+G.length);
const threes=G.filter(p=>p.some((x,i)=>x!==i)&&p.every((x,i)=>p[p[x]]===i));
if(threes.length!==8)throw Error("three group");
const orbit=[];let ix=Array(tris.length).fill(-1);
for(let i=0;i<tris.length;i++)if(ix[i]<0){
 const Q=[...new Set(G.map(p=>p[i]))];for(const j of Q)ix[j]=orbit.length;
 const inter=threes.filter(p=>p[i]===i).length+1;
 orbit.push({size:Q.length,inter,adj:Nbr[rtri].includes(i),rep:i});
}
const multi=new Map();
for(const o of orbit){const k=[o.adj,o.inter,o.size].join(',');multi.set(k,(multi.get(k)||0)+1);}
console.log({stabilizer:G.length,ranks:orbit.length,neighbors:orbit.filter(o=>o.adj),multi:[...multi].sort()});
const mutual=(i,j)=>Nbr[i].filter(k=>Nbr[j].includes(k)).length;
const L12=Nbr.map((row,i)=>row.filter(j=>mutual(i,j)===2));
for(let i=0;i<tris.length;i++){
 const r=threes.filter(p=>p[i]===i).length===2;
 if(r!==L12[rtri].includes(i))throw Error("order three relation "+i);
 if(L12[i].length!==12)throw Error("degree");
}
const dist2=new Map();
for(let i=0;i<tris.length;i++){
 const d=L12.map(()=>-1),v=[i];d[i]=0;for(const j of v)for(const k of L12[j])if(d[k]<0){d[k]=d[j]+1;v.push(k);}
 const num=[];for(const x of d)num[x]=(num[x]||0)+1;
 const a=num.join(",")+"|"+v.length;dist2.set(a,(dist2.get(a)||0)+1);
}
console.log({dist2:[...dist2]});
let rr=Nbr.map((_,i)=>+(i===rtri));for(let k=0;k<4;k++)rr=Nbr.map(row=>row.reduce((s,x)=>s+rr[x],0));
const f=new Map();for(const o of orbit){const k=rr[o.rep];if(!f.has(k))f.set(k,[]);f.get(k).push(o.size);}
console.log([...f].map(([k,v])=>[k,v.sort((a,b)=>a-b)]).sort((a,b)=>a[0]-b[0]));

const gen=G.concat(trial), full=[],done=new Set();
for(let i=0;i<tris.length;i++)if(!done.has(i)){
 const v=[i];done.add(i);
 for(const j of v)for(const p of gen)if(!done.has(p[j])){done.add(p[j]);v.push(p[j]);}
 const k=rr[i];if(v.some(j=>rr[j]!==k))throw Error("bad orbital");
 full.push([k,v.length]);
}
console.log({fixed,full:full.sort((a,b)=>a[0]-b[0])});

const tdist=L12.map(()=>-1),todo=[rtri];tdist[rtri]=0;for(const x of todo)for(const y of L12[x])if(tdist[y]<0){tdist[y]=tdist[x]+1;todo.push(y);}
const ht=new Map();
for(let j=0;j<rr.length;j++){const key=rr[j]+":"+tdist[j];ht.set(key,(ht.get(key)||0)+1);}
console.log([...ht].sort());
```
