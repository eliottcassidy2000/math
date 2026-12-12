# Genuine triality of the three Hoffman–Singleton half-switch charts

Use the three 175-element sorts from [Lagrange's half-switch construction](https://github.com/eliottcassidy2000/math/commit/82b49d080950e5c1865a4bd7627a10fc75e37a8d): half-states A, physical edge cliques B, alternate cliques C. Join A–B and A–C by membership and B–C by a one-site intersection. This is a 525-vertex tripartite graph.

**The charts admit a genuine S₃ action.** There are exact permutations p,q preserving the entire three-part incidence graph, with p cyclically permuting the charts and q fixing A and exchanging B,C. They satisfy p³=q²=1 and qpq=p⁻¹. This is stronger than pairwise isomorphism: the same choices satisfy the composition relations around all three views. The replay also supplies a direct isomorphism of the B–C cut with the original 350-state physical switch, independently of the other finite certificates. Triality therefore identifies all three cuts with that switch. Every edge of the triple chart belongs to one triangle; the 1,750 triangles are a linear three-part relation of valency ten.

For one explicit S₃ action, the triangle orbits of sizes 1,2,3,6 occur 2,19,18,276 times. This is about the specified action, not a full automorphism census.

## Signed holonomy: the two nonconstant bands do different things

The pair incidence matrices have singular values 10,5,3,0 with multiplicities 1,21,125,28. On each chart their two Gram matrices coincide, since both are ten on the diagonal and the half-compatibility adjacency off diagonal (verified directly on A and then transported by p). Hence they split the joint graph into these singular bands. On a nonzero band s the normalized arrows across charts are orthogonal isomorphisms. Their ordered product is the closed transport U around A→B→C→A. In exact unnormalized coordinates the product T counts the ordered three-step returns; it is symmetric and its trace is 1,750, one diagonal contribution per membership triangle. Its restriction to band s is s³U, and U being real orthogonal and symmetric has only signs ±1.

On the constant mode the sign is +1. Let a be the number of plus signs on band 5 and b on band 3; the trace equation is
  1000 +125(2a−21)+27(2b−125)=1750.
Thus 125a+27b=3375. Reducing mod 27 and using 0≤a≤21 gives a=0, b=125. In other words the **entire band 5 reverses under the three-view return, while the entire band 3 comes back unchanged**.

After a gauge choice along two edges of the chart cycle, each one-dimensional positive return is the weighted triangle with eigenvalues (2s,−s,−s); each negative return is the signed triangle with eigenvalues (−2s,s,s). The full tripartite adjacency thus has spectrum
  20¹, (−10)^23, 5^42, 6^125, (−3)^250, 0^84.
This is a concrete coherence test: identical local singular values do not determine the sign of the cyclic gluing.

## Exact certificate

Use the graph and half-clique enumeration at the linked Lagrange replay through the definitions of both and cc. Append the following. The two-character base-36 words encode the permutations in that exact index convention. Validation checks the entire adjacency, the S₃ identities, chart labels, triangle incidences and the needed matrix symmetry; the search that originally found the witnesses is not trusted by the validator.


```js

const unpack=s=>s.match(/../g).map(x=>parseInt(x,36));
const P=unpack('7h588i7l7x6n8y8e9d954v5p8n57689l999c92779n5j6v6o7z548d8v8m765b856w8f8o7t9f7d7e7f5o7g6e597c7b4z6c648k7y898l826r9p705072868a7s5t9g6u639a736y7p6m748x78528w567u759e5u6t796p67518u5a8t848s5i6q807o8j695y6f4x937w5x5z669m97836k5k7k5e5d5c554y717r7q5s5q5n5r8z9i60816z6j625l6h8h656s8r8q6i8b6g9h5m965v9o9b5f5g7j6l6b7v7a9j8p6d987i7m7n87885w61945h6x6a53909k8c914w8gajclbocmdba8dja1cpbkbwecbccc9rdle4dwdyd2d0e8agcycedkeadoe1c8d8c5c2blbpcacjc4bndqa7ds9xb8a09uaibrdrbiaadhbvdmbyd7c79qcia9c3d3cqbjar9ycxdic6crancg9vd6chb6e9a5edbgcobtdpe6bhcne3bqd5azab9tducdaydfb4awb9bmbsbdahbbc9b3ekdzbacscualb5cbbx9sa3afasdaejczb2eg9wa4dgbuc1d1c0b1cwdxakckb0eed9bzefeie7acaua6dedcaoam9zcfehebctade0avcva2dvapatdtaxbfaqe5beaed4dnb7dde23v171h121c0m3u4j0n4s1t221u2z4r1k232v1l3t2o112e3y4q2h4l1x3p0a1g1e4p293f0h3w050v080r4c321000180c021f1p440o1w0k3l03473a0d2m491r1m0j0e1y0p3b4e2u2r1q482w4f1z0746363i4b3s3o0x3e3k4i3c1i2q1439282l01150l0i1s4m3n3z0s4t37211v4o453q2t09040g2n2b2j4h424u33300f190w160b4a1n1a0640204d0q4n2k2d312f1b2x3x262p2c3h271341351d34252y3d1j2a0u3g0t2g433j3m4k24380y3r1o2s2i4g0z'),Q=unpack('000n0b0y042g1e281o191u020c0m181f291p101x2i0x0d0116231q0r1y2e1h0v150l031r0i1z2f1i270w0o170e091t1n242c060f1g0u13202d1l251b080h0q0z1s1a0a2a210j0s111j1w220p1c1m2h14070g1v2b1d1k0t1205260k4i3h46394a4n3p3r2z4c3w324t43473s2r483l2u3v4j3u4s3t3y2m493j3m44423q4d2k4u3b4l313c4k3x2p3f2q2y3735332t3o38454g4e3e2w3d3z2l2x303a2n4p2s3g414h404f2j343n3k4q2o4r4b4m4o362v3ia2a7a3a9a0a8a5a1a4a69z9u9v9y9r9t9s9w9x9qc2brc3c4c1b8c5c0b4dtb1ead0e9dgbucqcyawaicldidydkdbecdqe8dxazdhaacbdaamb5efd2ebcmagbqcjcke7cccxdsduaocvcgbccdaecnbldjaddze3abafacahb6cod3ctbibtdlc6d6aye5e1bneedvczc9bhbebdapbfbgdnaqcudcd7bvd1e4bodpasdmddbsd4atdwcpbpcacebxdod8d9drakbjb0b9cwe0c7b7are6aubke2alcrbybwaxavcid5edbzehanajbmb3egc8cfekcsdfbbchb2baeiejde5e595b5a56575c5d58554z524v4x5351544w504y6a7476716x756j775y9a8l8y6d996s7s7w8t858a8v935x927h688n5p9l9c5n6e788s5k8o9m9j6v7r7q7t7u7p7c8m8w6z9b7k838d6k5g887d5u80918g90975m5j5f5h5i5l7f8r9e7o8e6b6o6w8f9f6u9k946l6m5z6i6y798c5v8z9h7b7x6t8p6p5w7n5r816g7a89957g7z8i8j6c637y879p9i5t696070627e867v8h84658k6q5o6r7m8b6761728q7j8x73827i8u6n665s5q6h64967l6f9d989n9o9g'),Phi=unpack('004v4w010352054y0453500608514z025409074x5f11245w0u702e640l6q197b1t5q7c276e2d2f7d3r8m8c0o5g101z5x3s826f4o871l8q3e3g9j9m4l5v3c4e6d1q920p8x125l2b6h4p9f9a4c901k2v930b5a0e550j585c0c0h565b0a0i570f595d0d0g5e698n3f1f2g786n3q308837661m7w3j6o7129317n8a6k2p2r3m5p68281b7o6j4n9l2z3k8f5t0x1n7p8o0z2i6a2x8p7s3d7a3t7699449g3y347f49465s794u7e3x1o8e0t5n9k406i1j1r7q0y7x2n73266x7j6y1h723n3o6m182w6b6c1a3p633w9b458u2t7t328t5o3v3z7m2y8k1v7u1x206t6v6p6u22216s1y41777h4f9c4g2h8z6z2c3h8h8y6w230s2k8s387z3u7l8i1u8r350w5r8b2s479d2m8v9h4q8g1d4h9e1c811i65843a853b2l83611760135y1514625z160r5i0n5m5k0m5j0k0q5h7i4j983i6l3l1w968w42487r2q74339p7g256r4s2o7y4m9n75368j4d43912j861g6g4k9i7k4t8l1s4r9o7v39674i2u8d0v5u1p804a97951e894b942a');
const U0=em.map((a,i)=>em.flatMap((b,j)=>pc(a&b)===1&&pc(vm[i]&vm[j])===2?[j]:[]));
const C2=[...cc.map(row=>row.flatMap((x,j)=>x?[175+j]:[])),...cc[0].map((_,j)=>cc.flatMap((row,i)=>row[j]?[i]:[]))];
function check(p,G,H){
 if(new Set(p).size!==p.length||p.length!==G.length||p.some(i=>i<0||i>=H.length))throw Error('permutation');
 for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)if(G[i].includes(j)!==H[p[i]].includes(p[j]))throw Error('not an isomorphism');
}
check(Phi,U0,C2);
const Y=Array.from({length:525},()=>[]);
function add(i,j){Y[i].push(j);Y[j].push(i)}
for(let i=0;i<175;i++)for(let j=0;j<175;j++){
 if(both[0][j][0]>>BigInt(i)&1n)add(i,175+j);
 if(both[1][j][0]>>BigInt(i)&1n)add(i,350+j);
 if(cc[i][j])add(175+i,350+j);
}
check(P,Y,Y);check(Q,Y,Y);
const sort=i=>Math.floor(i/175);
for(let i=0;i<525;i++){
 if(P[P[P[i]]]!==i||Q[Q[i]]!==i||Q[P[i]]!==P[P[Q[i]]])throw Error('not S3');
 if(sort(P[i])!==(sort(i)+1)%3||sort(Q[i])!==[0,2,1][sort(i)])throw Error('sorts');
 for(const j of Y[i])if(j<i&&Y[i].filter(z=>Y[j].includes(z)).length!==1)throw Error('triangle');
}
// Ordered return on the first chart, via second and third.
const T=Array.from({length:175},()=>new Uint16Array(175));
for(let i=0;i<175;i++)for(const b of Y[i])if(b<350)
 for(const c of Y[b])if(c>=350)for(const j of Y[c])if(j<175)T[i][j]++;
for(let i=0;i<175;i++)for(let j=0;j<175;j++){
 if(T[i][j]!==T[j][i])throw Error('asymmetric holonomy');
 const G0=Y[i].filter(u=>u>=175&&u<350&&Y[j].includes(u)).length;
 const G1=Y[i].filter(u=>u>=350&&Y[j].includes(u)).length;
 if(G0!==G1)throw Error('incompatible Gram');
}
console.log('isomorphism, S3 and all triangle and holonomy assertions passed');

```
