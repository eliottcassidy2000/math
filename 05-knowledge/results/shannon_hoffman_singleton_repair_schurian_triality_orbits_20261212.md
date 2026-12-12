# One outer rotation turns the 19 physical pair orbits into the 12 walk colors

The [rank-12 repair association scheme](https://github.com/eliottcassidy2000/math/commit/82d0fc387e64688876c42b38a86c4929542398bb) is **Schurian**: its twelve relations are the ordered-pair orbits of the actual repair graph automorphism group. The physical Hoffman–Singleton automorphisms alone give 19 pair orbits. Appending a single order-three chart rotation merges them into exactly the 12 walk colors. This also checks directly that the alternate half-switch isomorphism transports the **physical retained-edge labels**, not just the uncolored adjacency of the two state charts.

The split data for the five walk colors that decompose under only the physical group are as follows. The identifying entry is the fourth-walk count, already distinct on the twelve relations.

| Fourth-walk count | Full valency | Physical suborbit lengths |
|---|---:|---|
| 312 | 27 | 18, 9 |
| 435 | 432 | 144, 144, 144 |
| 400 | 216 | 144, 72 |
| 415 | 432 | 144, 144, 144 |
| 509 | 108 | 72, 36 |

The other seven colors are already single physical pair orbits. This is a statement about the group action, distinct from commutativity of the adjacency matrices or regularity of the orbit counts.

## Exact transport and check

Use the [verified three-chart triality](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9), in its half-state / physical-clique / alternate-clique coordinates. Its comparison provides an explicit permutation from the physical 350 switch states to the latter two clique charts. To extend that permutation to the other 175 coordinates, map each retained edge label to the common first-chart point of *all ten* images of its switches. The replay checks uniqueness and bijectivity of this assignment, and conjugating the order-three chart cycle now gives a permutation of all 525 physical chart objects. This permutation preserves graph adjacency, checked directly, so it sends physical triangles to physical triangles and preserves their negative-patch graph by equivariance.

Map the [five physical automorphisms](https://github.com/eliottcassidy2000/math/commit/bd049c8038349304d01b8e114a40b352ee1e1162) to triangle permutations as well. Run orbit traversal on ordered pairs under these generators, first without and then with the conjugated chart rotation. Both actions are transitive on the first coordinate, already via physical generators. Thus the members with first coordinate fixed describe the point-stabilizer orbits. The exact outputs are the displayed sizes and the 19-to-12 distinction.

Every automorphism of the repair graph preserves every walk count and hence all twelve colors. Conversely the generated subgroup with the one chart rotation reaches every pair of any one color. Consequently no further group identification or automorphism enumeration is needed to prove the full orbital equality, even though it is consistent with the \(\operatorname{Aut}(\mathrm{PSU}_3(5))\) interpretation.

## Replay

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

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const U=que.filter(i=>par[i]===0),k=U.length,bs=U.map((_,i)=>1n<<BigInt(i)),lookup=new Map(bs.map((b,i)=>[b,i]));
const V=U.map((a,i)=>U.reduce((s,b,j)=>i!==j&&pc(em[a]&em[b])===1?s|bs[j]:s,0n));
let found=0,common=0,max=0,walks=0;const hist={};
const CS=[];
function cliqueWalk(P,Q,anchor,s=0n){
 walks++;
 if(Q>=10){CS.push([s,anchor]);found++;if(anchor)common++;hist[Q]=(hist[Q]??0)+1;if(Q>max)max=Q;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=lookup.get(k);order.push(j);color.push(c);left^=k;B&=~(k|V[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q+color[i]<10)return;let j=order[i];cliqueWalk(P&V[j],Q+1,anchor&em[U[j]],s|bs[j]);P^=bs[j];}
}
cliqueWalk((1n<<BigInt(k))-1n,0,(1n<<BigInt(E.length))-1n);
console.log({found,common,walks,max,hist});

if(k!==175||found!==350||common!==175||max!==10)throw Error("half clique count");
const both=[CS.filter(x=>x[1]),CS.filter(x=>!x[1])];
const cc=both[0].map(([a])=>both[1].map(([b])=>+(pc(a&b)===1)));
const unpack=s=>s.match(/../g).map(x=>parseInt(x,36));
const P=unpack('7h588i7l7x6n8y8e9d954v5p8n57689l999c92779n5j6v6o7z548d8v8m765b856w8f8o7t9f7d7e7f5o7g6e597c7b4z6c648k7y898l826r9p705072868a7s5t9g6u639a736y7p6m748x78528w567u759e5u6t796p67518u5a8t848s5i6q807o8j695y6f4x937w5x5z669m97836k5k7k5e5d5c554y717r7q5s5q5n5r8z9i60816z6j625l6h8h656s8r8q6i8b6g9h5m965v9o9b5f5g7j6l6b7v7a9j8p6d987i7m7n87885w61945h6x6a53909k8c914w8gajclbocmdba8dja1cpbkbwecbccc9rdle4dwdyd2d0e8agcycedkeadoe1c8d8c5c2blbpcacjc4bndqa7ds9xb8a09uaibrdrbiaadhbvdmbyd7c79qcia9c3d3cqbjar9ycxdic6crancg9vd6chb6e9a5edbgcobtdpe6bhcne3bqd5azab9tducdaydfb4awb9bmbsbdahbbc9b3ekdzbacscualb5cbbx9sa3afasdaejczb2eg9wa4dgbuc1d1c0b1cwdxakckb0eed9bzefeie7acaua6dedcaoam9zcfehebctade0avcva2dvapatdtaxbfaqe5beaed4dnb7dde23v171h121c0m3u4j0n4s1t221u2z4r1k232v1l3t2o112e3y4q2h4l1x3p0a1g1e4p293f0h3w050v080r4c321000180c021f1p440o1w0k3l03473a0d2m491r1m0j0e1y0p3b4e2u2r1q482w4f1z0746363i4b3s3o0x3e3k4i3c1i2q1439282l01150l0i1s4m3n3z0s4t37211v4o453q2t09040g2n2b2j4h424u33300f190w160b4a1n1a0640204d0q4n2k2d312f1b2x3x262p2c3h271341351d34252y3d1j2a0u3g0t2g433j3m4k24380y3r1o2s2i4g0z'),Q=unpack('000n0b0y042g1e281o191u020c0m181f291p101x2i0x0d0116231q0r1y2e1h0v150l031r0i1z2f1i270w0o170e091t1n242c060f1g0u13202d1l251b080h0q0z1s1a0a2a210j0s111j1w220p1c1m2h14070g1v2b1d1k0t1205260k4i3h46394a4n3p3r2z4c3w324t43473s2r483l2u3v4j3u4s3t3y2m493j3m44423q4d2k4u3b4l313c4k3x2p3f2q2y3735332t3o38454g4e3e2w3d3z2l2x303a2n4p2s3g414h404f2j343n3k4q2o4r4b4m4o362v3ia2a7a3a9a0a8a5a1a4a69z9u9v9y9r9t9s9w9x9qc2brc3c4c1b8c5c0b4dtb1ead0e9dgbucqcyawaicldidydkdbecdqe8dxazdhaacbdaamb5efd2ebcmagbqcjcke7cccxdsduaocvcgbccdaecnbldjaddze3abafacahb6cod3ctbibtdlc6d6aye5e1bneedvczc9bhbebdapbfbgdnaqcudcd7bvd1e4bodpasdmddbsd4atdwcpbpcacebxdod8d9drakbjb0b9cwe0c7b7are6aubke2alcrbybwaxavcid5edbzehanajbmb3egc8cfekcsdfbbchb2baeiejde5e595b5a56575c5d58554z524v4x5351544w504y6a7476716x756j775y9a8l8y6d996s7s7w8t858a8v935x927h688n5p9l9c5n6e788s5k8o9m9j6v7r7q7t7u7p7c8m8w6z9b7k838d6k5g887d5u80918g90975m5j5f5h5i5l7f8r9e7o8e6b6o6w8f9f6u9k946l6m5z6i6y798c5v8z9h7b7x6t8p6p5w7n5r816g7a89957g7z8i8j6c637y879p9i5t696070627e867v8h84658k6q5o6r7m8b6761728q7j8x73827i8u6n665s5q6h64967l6f9d989n9o9g'),Phi=unpack('004v4w010352054y0453500608514z025409074x5f11245w0u702e640l6q197b1t5q7c276e2d2f7d3r8m8c0o5g101z5x3s826f4o871l8q3e3g9j9m4l5v3c4e6d1q920p8x125l2b6h4p9f9a4c901k2v930b5a0e550j585c0c0h565b0a0i570f595d0d0g5e698n3f1f2g786n3q308837661m7w3j6o7129317n8a6k2p2r3m5p68281b7o6j4n9l2z3k8f5t0x1n7p8o0z2i6a2x8p7s3d7a3t7699449g3y347f49465s794u7e3x1o8e0t5n9k406i1j1r7q0y7x2n73266x7j6y1h723n3o6m182w6b6c1a3p633w9b458u2t7t328t5o3v3z7m2y8k1v7u1x206t6v6p6u22216s1y41777h4f9c4g2h8z6z2c3h8h8y6w230s2k8s387z3u7l8i1u8r350w5r8b2s479d2m8v9h4q8g1d4h9e1c811i65843a853b2l83611760135y1514625z160r5i0n5m5k0m5j0k0q5h7i4j983i6l3l1w968w42487r2q74339p7g256r4s2o7y4m9n75368j4d43912j861g6g4k9i7k4t8l1s4r9o7v39674i2u8d0v5u1p804a97951e894b942a');
const map=Phi.map(s=>s+175), check=Array.from({length:175},()=>new Set()), F=[];
for(let i=0;i<350;i++)if(par[i]===0)for(let j=0;j<350;j++)if(par[j]===1&&pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 const e=I.get(em[i]&em[j]);F.push([i,j,350+e]);
 const u=Math.min(Phi[i],Phi[j]),v=Math.max(Phi[i],Phi[j])-175;
 const cut=both[0][u][0]&both[1][v][0];if(pc(cut)!==1)throw Error("not a triangle");
 check[e].add(lookup.get(cut));
}
console.log(check.map(s=>s.size).reduce((a,b)=>Math.max(a,b),0));if(check.some(s=>s.size!==1))throw Error("does not transport label chart");
map.push(...check.map(s=>[...s][0]));const im=[];map.forEach((v,i)=>im[v]=i);
if(new Set(map).size!==525)throw Error("not bijective");
console.log("extension",map.length);const encoded=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"];
const gs=encoded.map(z=>z.match(/../g).map(t=>parseInt(t,36)));
const eIds=new Map(E.map(([a,b],i)=>[50*a+b,i])),sIds=new Map(em.map((t,i)=>[t,i]));
const fKey=(i,j,e)=>[Math.min(i,j),Math.max(i,j),e].join(":");
const fIds=new Map(F.map(([i,j,e],k)=>[fKey(i,j,e),k]));
const phys=gs.map(g=>{
 const ge=E.map(([a,b])=>eIds.get(50*Math.min(g[a],g[b])+Math.max(g[a],g[b])));
 const gs=S.map(z=>sIds.get(z.reduce((s,e)=>s|bits[ge[e]],0n)));
 return F.map(([i,j,e])=>fIds.get(fKey(gs[i],gs[j],350+ge[e-350])));
});
const adj=Array.from({length:525},()=>new Set());
for(const f of F)for(const i of f)for(const j of f)if(i!==j)adj[i].add(j);
const trial=[P,Q].map(p=>{
 const g=map.map(a=>im[p[a]]);
 for(let u=0;u<525;u++)for(const v of adj[u])if(!adj[g[u]].has(g[v]))throw Error("triality");
 return F.map(([i,j,e])=>{
 const t=[g[i],g[j],g[e]],a=t.find(x=>x>=350),b=t.filter(x=>x<350);
 return fIds.get(fKey(...b,a));
 });
});
const N=F.map(f=>{
 const v=new Int16Array(525),w=new Int16Array(525),x=new Int16Array(525);
 for(const i of f){v[i]=1;for(const j of adj[i])w[j]++;}
 for(let i=0;i<525;i++)if(w[i])for(const j of adj[i])x[j]+=w[i];
 const a=v.map((z,i)=>2+10*z+5*w[i]-x[i]);
 return F.flatMap((g,i)=>g.every(j=>a[j]===2)?[i]:[]);
});
const R=[Int32Array.from(N,(_,i)=>+!i)];for(let t=1;t<=4;t++)R.push(Int32Array.from(N,L=>L.reduce((s,j)=>s+R[t-1][j],0)));
const sig=j=>R.map(r=>r[j]).join(":");
function orbits(perms){
 const m=F.length, seen=new Uint8Array(m*m), fSizes=new Map();
 for(let v=0;v<m;v++)if(!seen[v]){
  const z=sig(v),Q=[v];seen[v]=1;let count=0;
  for(let i=0;i<Q.length;i++){
   const t=Q[i],a=Math.floor(t/m),b=t%m;
   if(a===0){if(sig(b)!==z)throw Error("orbit breaks signature");count++;}
   for(const p of perms){const s=m*p[a]+p[b];if(!seen[s]){seen[s]=1;Q.push(s);}}
  }
  const L=fSizes.get(z)||[];L.push(count);fSizes.set(z,L);
 }
 return [...fSizes];
}

const physical=orbits(phys), rotated=orbits([...phys,trial[0]]);
if(physical.reduce((s,[,v])=>s+v.length,0)!==19||rotated.length!==12||rotated.some(([,v])=>v.length!==1))throw Error("orbit ranks");
console.log({physical,rotated});

```
