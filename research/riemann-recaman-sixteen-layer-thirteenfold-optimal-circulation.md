# A different cyclic-only optimum on sixteen layers: exactly C₁₃

[Euclid's fivefold optimum](https://github.com/eliottcassidy2000/math/blob/0dcdf247b61a599945d5c1d3cbda6a48c43d8a6e/research/euclid-recaman-sixteen-layer-fivefold-optimal-circulation.md) prompts a genuinely different symmetry at the same 100-generator optimum. There is a balanced sixteen-layer bank using 120 of 121 ternary projective columns with full layer relabeling group **C₁₃**, not C₅. The board needs only 12 representative columns. “Relabeling” here means a permutation of layers accompanied by one simultaneous linear change of ternary coordinates, with the sign change when an oriented edge reverses. This is not the full automorphism group of the associated degree-decoded tournament.

## Construct the circulation

Take addresses V=F₃²⊕F₂₇. Let θ be the root of X³−X−1; this polynomial has no root in F₃, and θ has norm 1 so has order 13. The generator acts identically on the first two coordinates and multiplies the last component by θ. It rotates vertices 0,…,12, fixing 13,14,15. There are three fixed edges and nine free edge orbits (six internal difference representatives (0,d), d=1,…,6, and three spokes (0,13+i)). In the base-3 integer address convention (first coordinate least significant), take respective representatives
```
internal: 9,10,11,15,16,125
spokes:   13,12,14
fixed triangle (13,14),(13,15),(14,15): 1,3,4.
```
Transport each free edge around the rotation, negate when converting to lexicographic orientation, and keep the fixed triangle as given. The moving addresses cover the nine length-13 orbits once each. Four projective lines are fixed under multiplication by θ; the triangle uses three of them. At each fixed vertex the orbit sum of its spoke equals the projection to F₃², since 13=1 mod 3; the chosen spokes balance the fixed triangle. At vertex 0 the internal difference contributions are v_d−θ^(−d)v_d; their sum plus the three spokes is zero, checked by the replay. Rotation gives the other balances. By the [projective packing criterion](./riemann-recaman-ternary-sixteen-layer-optimal-circulation.md), this attains 105−5=100.

## The symmetry is exactly cyclic

A layer relabeling preserves the number of linearly dependent triples on each incident star. It is 12 on the rotating vertices and 13 on the fixed ones. The labels of edges (13,14), (13,15), (0,13), (0,6), (0,7) form a basis. Enumerate the permutation of the fixed triangle and the distinct images of 0,6,7 in the rotating set; these determine the linear transformation of that basis. Once the image of 0 is specified, recovery of the other layer images is forced by the distinct labels incident at that vertex. The exhaustive short replay below gives precisely the 13 rotations.

The same projective saturation gives a useful absolute obstruction: **no** sixteen-layer optimum can have a relabeling of order 3. Its induced linear map on the address space would have order 3 (a map acting trivially fixes every named edge) and its fixed subspace would have dimension 2,3 or 4 by Jordan block sizes ≤3. The unique missing projective line is fixed, so the number of fixed occupied directions would be 3,12 or 39. On the layers an order-three permutation has 1,4,7,10 or 13 fixed vertices, giving 0,6,21,45 or 78 fixed edges, since an odd-order element cannot swap the endpoints of a fixed edge. The two lists are disjoint. Thus the C₅ and C₁₃ results coexist, but the obvious third-turn analogue cannot occur at this saturation level.

## Exact replay
```js
const data={W:[9,10,11,15,16,125,175,95,66,190,155,171,13,12,14,27,28,29,33,34,152,22,68,192,154,173,31,30,32,81,82,83,87,88,233,58,194,156,172,85,84,86,36,37,38,42,43,188,166,158,174,40,39,41,108,109,110,114,115,53,76,176,112,111,113,117,118,119,123,124,143,220,121,120,122,144,145,146,150,151,206,148,147,149,225,226,227,231,232,229,228,230,180,181,182,186,184,183,185,45,46,47,49,48,50,135,136,139,138,140,198,202,201,203,103,102,104,1,3,4]};

const pw=[1,3,9,27,81];
const add=(a,b)=>pw.reduce((s,k)=>s+(Math.floor(a/k)+Math.floor(b/k))%3*k,0);
const neg=a=>pw.reduce((s,k)=>s+(3-Math.floor(a/k)%3)%3*k,0);
const det3=(a,b,c)=>{const cand=new Set([0,a,neg(a),b,neg(b),add(a,b),add(a,neg(b)),add(neg(a),b),add(neg(a),neg(b))]);return !cand.has(c)};
const M=Array.from({length:16},()=>Array(16).fill(0));let k=0;
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){M[i][j]=data.W[k++];M[j][i]=neg(M[i][j])}
function sig(x){
const ar=M[x].filter(y=>y);let tr=0, sg=0; const hs=[];
for(let a=0;a<15;a++)for(let b=a+1;b<15;b++)for(let c=b+1;c<15;c++){if(!det3(ar[a],ar[b],ar[c]))tr++;if(add(add(ar[a],ar[b]),ar[c])===0)sg++;}
for(let a=1;a<243;a++)if(a<neg(a)){let q=0;for(const b of ar){if(pw.reduce((s,k)=>s+(Math.floor(a/k)%3)*(Math.floor(b/k)%3),0)%3===0)q++;}hs.push(q)}
return [tr,sg,hs.sort((a,b)=>a-b).join(",")].join(":");
}

const checkD=Array(16).fill(0);
for(let i=0;i<16;i++)for(let j=0;j<16;j++) checkD[i]=add(checkD[i],M[i][j]);
if(checkD.some(x=>x)||new Set(data.W.map(x=>Math.min(x,neg(x)))).size!==120||data.W.includes(0)) throw Error("invalid circulation");

const sCod=Array.from({length:16},(_,i)=>sig(i).split(":").slice(0,2).join(":")); 
const basisEdges=[[13,14],[13,15],[0,13],[0,6],[0,7]];
const P=Array.from({length:243},(_,a)=>basisEdges.reduce((r,[i,j],k)=>{let t=Math.floor(a/pw[k])%3;return add(r,t===0?0:t===1?M[i][j]:neg(M[i][j]));},0));
if(new Set(P).size!==243)throw Error("basis issue");
const mulcodes=Array.from({length:243},(_,i)=>Uint8Array.from({length:5},(_,k)=>Math.floor(i/pw[k])%3));
const permuts=[];
for(let f=13;f<16;f++)for(let g=13;g<16;g++)if(g!==f){const h=42-f-g; const cand=[M[f][g],M[f][h]];
if(add(cand[0],cand[1])!==M[g][h])continue;
for(let x=0;x<13;x++)for(let y=0;y<13;y++)if(y!==x)for(let z=0;z<13;z++)if(z!==x&&z!==y){
 const im=[...cand,M[x][f],M[x][y],M[x][z]];
 const L=Array(243);
 for(let k=0;k<243;k++){let r=0;for(let j=0;j<5;j++){const t=mulcodes[k][j];r=add(r,t===0?0:t===1?im[j]:neg(im[j]));}L[P[k]]=r;}
 if(new Set(L).size!==243)continue;
 const s=M[0].map(v=>M[x].indexOf(L[v]));
 if(s.some((v,i)=>v<0||sCod[v]!==sCod[i])||s[13]!==f||s[14]!==g||s[15]!==h)continue;
 if(M.some((row,i)=>row.some((v,j)=>L[v]!==M[s[i]][s[j]])))continue;
 permuts.push(s);
}}
if(permuts.length!==13||permuts.some(s=>s.some((x,i)=>i<13?x!==(i+s[0])%13:x!==i)))throw Error(JSON.stringify(permuts));
console.log({size:permuts.length});

```
