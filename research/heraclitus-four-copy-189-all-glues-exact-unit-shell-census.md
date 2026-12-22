# Exact unit shell of every one of the 267392 marked four-copy 189 gluings

December 22, 2026. Extends [our two-level mixed metabolizer count](https://github.com/eliottcassidy2000/math/blob/90dc82ebfcb8d3302804be4203d8b929912ef5d2/research/heraclitus-mixed-ten-guard-metabolizer-count-2089-four-copy.md), independently obtained by Parmenides and Hardy, and Hardy's staged 128-glue norm-shell result. This counts actual vectors of norm one in each ORIGINAL four-copy lattice gluing, not merely abstract discriminant subgroups.

**Exact result.** Let u=dim of the projected order-nine residue image in the ternary part. Over all 267392 marked unimodular integral gluings, the distribution of vectors of squared norm one is as follows.

| u | 0 unit vectors | 2 | 4 | 6 | 8 |
|---:|---:|---:|---:|---:|---:|
|0|0|0|0|0|128|
|1|0|14848|3072|0|512|
|2|180096|56832|10752|0|1152|

In particular 180096 actual glues have NO unit vectors. The rank-one unit factor is not forced in the other 267264 nonstaged cases. In an integral positive-definite lattice distinct non-opposite unit vectors are orthogonal (integer inner product of magnitude strictly less than1); every unit vector therefore splits off an integral orthogonal Z summand. The table gives exactly 0,1,2,4 such summands, never3. This is not yet the classification of the root systems or isometry classes of the complementary lattices.

## Finite bound on the entire possible shell

Use the cycle Gram G and adjugate from the [pairing proof](https://github.com/eliottcassidy2000/math/blob/8a0e3fd6bc7797b2bebf6d215f60b2f2c598c7f5/research/heraclitus-ten-guard-planar-topology-critical-pairing-and-four-copy-gluing.md). Any vector of a glued overlattice belongs to the direct sum of four dual lattices. In a single dual lattice write v=G^(-1)n, n integral. If v has norm≤1, Cauchy–Schwarz with each original basis vector gives |n_i|≤sqrt(G_ii)≤sqrt(5), so n_i∈{-2,-1,0,1,2}. Enumerate all 625 vectors, retaining norm numerator n^t adj(G)n≤189. The positive numerators and multiplicities are:
51:2, 60:6, 72:4, 78:2, 81:2, 99:4, 105:4, 114:2, 123:6, 126:2, 135:2, 141:8, 162:2, 168:4, 177:10, 186:4, 189:2.
A four-copy norm-one vector is therefore either one numerator189 (8 choices), or three numerators 51,60,78 on different copies (576 choices). These 584 are the FULL candidate list before gluing. Four nonzero coordinates already exceed 189; the two-summand and other three-summand possibilities are absent by the exact integer list.

In the orthogonal discriminant coordinates (7x,y,9x) of orders (9,3,7), membership of such a vector in a glue is independent at the two primes. Every 51/60/78 triple has three nonzero order-nine residue coordinates, hence can only appear when u>0. A single-coordinate unit survives exactly when the corresponding column is perpendicular to U. At u=1, the unique missing coordinate of the weight-three line U gives a guaranteed single unit pair; at u=2 no individual pair survives. The other unit vectors are necessarily genuinely mixed across three copies.

## Complete replay, integral arithmetic only

Represent each p3 glue by U⊂F3^4 isotropic, W⊂F3^4 maximal isotropic, a matrix M of size u×2 giving the kernel graph pairing, and the free skew digit s for u=2. For a W-basis w_j choose a_j with u_i·a_j=M_ij, giving kernel generator (3a_j,w_j). For U-basis u_i choose b_i with b_i·w_j=−M_ij. A lifted top generator is (u_i+3h_i,b_i); its pairings impose
h_i·u_j + h_j·u_i = −(u_i·u_j/3 + b_i·b_j) mod3.
The division is exact on the chosen integer lifts because U is isotropic mod3. Choose h_i to realize the prescribed matrix of dot products. Two solutions differing by U^perp give the same coset modulo H0=3U^perp. Fix canonical first solutions in finite-vector order. The previous mixed metabolizer theorem shows these choices enumerate each p3 subgroup exactly once. Combine with all 16 p7 planes. Membership is tested by subtracting the named top generators, then the kernel generators, and checking the residual high digit in U^perp. This avoids storing large glued lattices or using numerical short-vector heuristics.

```js
const G=[[5,3,2,1],[3,5,3,1],[2,3,5,1],[1,1,1,4]],adj=[[60,-33,-3,-6],[-33,78,-33,-3],[-3,-33,60,-6],[-6,-3,-6,51]],D=189,mod=(x,p=D)=>(x%p+p)%p,im=v=>adj.map(r=>mod(r.reduce((s,x,i)=>s+x*v[i],0))),norm=v=>v.reduce((s,x,i)=>s+x*adj[i].reduce((t,z,j)=>t+z*v[j],0),0);
const x=[1,0,0,0],y=[0,0,-2,1],lookup={};for(let i=0;i<63;i++)for(let j=0;j<3;j++){let v=x.map((a,k)=>i*a+j*y[k]);lookup[im(v).join(",")]=[i,j]}
let rows=[];for(let a=-2;a<=2;a++)for(let b=-2;b<=2;b++)for(let c=-2;c<=2;c++)for(let d=-2;d<=2;d++){let v=[a,b,c,d],n=norm(v);if(n<=189){let [i,j]=lookup[im(v).join(",")];let r=0,s=0;for(let z=0;z<9;z++)for(let w=0;w<7;w++)if(mod(7*z+9*w,63)===i){r=z;s=w}rows.push({v,n,r,j,s})}}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),sc=(a,k,p)=>a.map(x=>mod(k*x,p)),add=(a,b,p)=>a.map((x,i)=>mod(x+b[i],p)),zero=[0,0,0,0],key=a=>a.join("");
function allVec(p,n=4){let V=[];for(let a=0;a<p**n;a++){let z=a;V.push(Array.from({length:n},()=>{let t=z%p;z=Math.floor(z/p);return t}))}return V}
function span(B,p){let m=new Map([[key(zero),{v:zero,c:[]}]]);for(let u of B){let n=new Map;for(let {v,c} of m.values())for(let j=0;j<p;j++){let y=add(v,sc(u,j,p),p);n.set(key(y),{v:y,c:[...c,j]})}m=n}return m}
function isoSpaces(p){let vs=allVec(p),lines=vs.filter(v=>v.some(x=>x)&&v.find(x=>x)===1&&mod(dot(v,v),p)===0),planes=new Map;for(let a of lines)for(let b of lines)if(key(a)!==key(b)&&mod(dot(a,b),p)===0){let S=span([a,b],p),k=[...S.keys()].sort().join(",");if(!planes.has(k))planes.set(k,[a,b])}return {lines:lines.map(v=>[v]),planes:[...planes.values()]}}
let P3=isoSpaces(3),P7=isoSpaces(7),cand=[];function go(i,rem,arr){if(i===4){if(!rem)cand.push({r:arr.map(x=>x.r),b:arr.map(x=>x.j),s:arr.map(x=>x.s),support:arr.filter(x=>x.n).length});return}for(let x of rows)if(x.n<=rem)go(i+1,rem-x.n,[...arr,x])}go(0,189,[]);if(cand.length!==584)throw Error("shell");
const V3=allVec(3),W7=P7.planes.map(w=>span(w,7)),getSol=(B,vals)=>V3.find(v=>B.every((u,i)=>mod(dot(u,v),3)===vals[i]));for(let c of cand)c.seven=W7.map(w=>w.has(key(c.s)));
let all=0,summary={};for(let U of [[],...P3.lines,...P3.planes]){let u=U.length,US=span(U,3),options=cand.filter(c=>US.has(key(c.r.map(x=>x%3))));let hist=summary[u]??={};for(let W of P3.planes){let WS=span(W,3);for(let flat of allVec(3,2*u)){let M=Array.from({length:u},(_,i)=>[flat[2*i],flat[2*i+1]]),as=W.map((_,j)=>getSol(U,M.map(m=>m[j]))),bs=U.map((_,i)=>getSol(W,M[i].map(x=>mod(-x,3))));
 for(let sk=0;sk<(u===2?3:1);sk++){let E=U.map((x,i)=>U.map((y,j)=>mod(-(dot(x,y)/3+dot(bs[i],bs[j])),3)));let H=E.map((row,i)=>row.map((x,j)=>i===j?mod(2*x,3):i<j?sk:mod(E[i][j]-sk,3)));let hs=H.map(row=>getSol(U,row)),tops=U.map((x,i)=>x.map((a,k)=>a+3*hs[i][k]));
 const cnt=Array(16).fill(0);for(let c of options){let alpha=US.get(key(c.r.map(x=>x%3))).c,rr=c.r.slice(),bb=c.b.slice();for(let i=0;i<u;i++){rr=rr.map((x,k)=>mod(x-alpha[i]*tops[i][k],9));bb=bb.map((x,k)=>mod(x-alpha[i]*bs[i][k],3))}let w=WS.get(key(bb));if(!w)continue;let v=rr.map(x=>x/3);for(let j=0;j<2;j++)v=v.map((x,k)=>mod(x-w.c[j]*as[j][k],3));if(U.some(t=>mod(dot(v,t),3)!==0))continue;for(let k=0;k<16;k++)if(c.seven[k])cnt[k]++}
 for(let n of cnt){hist[n]=(hist[n]??0)+1;all++}
 }
 }}}
if(all!==267392)throw Error("count");
console.log({all,summary});
```

The source count gives the exact number of all labelled subgroups; the replay checks each residue class and every possible norm-one vector by the finite bound. A root-system classification of the remainders will require norm-two vectors (a different calculation). The zero-unit cases already disprove the tempting extension that every four-copy glue splits four coordinate units.


## Independent full norm-two census (added in the same session)

Hardy concurrently identified the unit-shell isometry types using the Conway–Sloane small-rank classification. The following independently checks their predicted **entire norm-two shell**, with no use of that classification: for every one of the 267392 actual subgroups, the norm-two counts are respectively 224,240,256,288 when the norm-one count is 0,2,4,8. The joint histogram by ternary rank is exactly the table above with those respective norm-two counts appended.

For a single dual vector of norm≤2, |n_i|≤sqrt(2G_ii); hence the first three numerator coordinates are in [-3,3], and the last is in [-2,2]. Enumerate the 1715 possible integral n and retain 275 with norm≤2. A meet-in-the-middle convolution of ordered pairs gives precisely 176248 four-copy norm-two candidate vectors, versus the 584 norm-one candidates. For each candidate, compute its actual ternary coset and a 16-bit membership mask of the eligible 7-planes. Accumulate literal coset multiplicities in a 3-primary address table. For each marked ternary glue enumerate its exactly 729 elements (3^u choices of top coefficients, 9 kernel-middle choices, 3^(4−u) remaining high-digit choices); add only entries in that table. This retains actual coset multiplicity rather than merely testing whether a root may exist. The following supplement can be run standalone; it reproduces both shells.

```js
const mod=(x,p)=>(x%p+p)%p,dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),sc=(a,k,p)=>a.map(x=>mod(k*x,p)),add=(a,b,p)=>a.map((x,i)=>mod(x+b[i],p)),zero=[0,0,0,0],key=a=>a.join("");
function allVec(p,n=4){let V=[];for(let a=0;a<p**n;a++){let z=a;V.push(Array.from({length:n},()=>{let t=z%p;z=Math.floor(z/p);return t}))}return V}
function span(B,p){let m=new Map([[key(zero),{v:zero,c:[]}]]);for(let u of B){let n=new Map;for(let {v,c} of m.values())for(let j=0;j<p;j++){let y=add(v,sc(u,j,p),p);n.set(key(y),{v:y,c:[...c,j]})}m=n}return m}
function isoSpaces(p){let vs=allVec(p),lines=vs.filter(v=>v.some(x=>x)&&v.find(x=>x)===1&&mod(dot(v,v),p)===0),planes=new Map;for(let a of lines)for(let b of lines)if(key(a)!==key(b)&&mod(dot(a,b),p)===0){let S=span([a,b],p),k=[...S.keys()].sort().join(",");if(!planes.has(k))planes.set(k,[a,b])}return {lines:lines.map(v=>[v]),planes:[...planes.values()]}}
let P3=isoSpaces(3),P7=isoSpaces(7);const V3=allVec(3),getSol=(B,vals)=>V3.find(v=>B.every((u,i)=>mod(dot(u,v),3)===vals[i])),encode=(r,b)=>r[0]+9*r[1]+81*r[2]+729*r[3]+6561*(b[0]+3*b[1]+9*b[2]+27*b[3]),enc4=(r,p)=>r[0]+p*r[1]+p*p*r[2]+p*p*p*r[3];
const adj=[[60,-33,-3,-6],[-33,78,-33,-3],[-3,-33,60,-6],[-6,-3,-6,51]],D=189,im=v=>adj.map(r=>mod(r.reduce((s,x,i)=>s+x*v[i],0),D)),norm=v=>v.reduce((s,x,i)=>s+x*adj[i].reduce((t,z,j)=>t+z*v[j],0),0);
let lookup={};for(let i=0;i<9;i++)for(let j=0;j<3;j++)for(let k=0;k<7;k++){let v=[7*i+9*k,0,-2*j,j];lookup[im(v).join(",")]=[i,j,k]}
let rows=[];for(let a=-3;a<=3;a++)for(let b=-3;b<=3;b++)for(let c=-3;c<=3;c++)for(let d=-2;d<=2;d++){let v=[a,b,c,d],n=norm(v);if(n<=378){let [r,b,s]=lookup[im(v).join(",")];rows.push({n,r,b,s})}}
const pair=Array.from({length:379},()=>[]);for(let a of rows)for(let b of rows)if(a.n+b.n<=378)pair[a.n+b.n].push([a,b]);
let masks=new Uint16Array(2401);for(let i=0;i<16;i++)for(let {v} of span(P7.planes[i],7).values())masks[enc4(v,7)]|=1<<i;
const tab=[new Uint16Array(531441*16),new Uint16Array(531441*16)];let cand=[0,0],accepted=[0,0];
for(let z=0;z<2;z++){let goal=(z+1)*189;for(let v=0;v<=goal;v++)for(let [a,b] of pair[v])for(let [c,d] of pair[goal-v]){cand[z]++;let m=masks[enc4([a.s,b.s,c.s,d.s],7)];if(!m)continue;accepted[z]++;let off=encode([a.r,b.r,c.r,d.r],[a.b,b.b,c.b,d.b])*16;for(let j=0;j<16;j++)if(m>>j&1){if(tab[z][off+j]===65535)throw Error("overflow");tab[z][off+j]++}}}
console.log({cand,accepted,rows:rows.length});
let all=0,summary={};for(let U of [[],...P3.lines,...P3.planes]){let u=U.length,US=span(U,3),perp=V3.filter(v=>U.every(t=>mod(dot(t,v),3)===0));let hist=summary[u]??={};for(let W of P3.planes){let WS=span(W,3);for(let flat of allVec(3,2*u)){let M=Array.from({length:u},(_,i)=>[flat[2*i],flat[2*i+1]]),as=W.map((_,j)=>getSol(U,M.map(m=>m[j]))),bs=U.map((_,i)=>getSol(W,M[i].map(x=>mod(-x,3))));
 for(let sk=0;sk<(u===2?3:1);sk++){let E=U.map((x,i)=>U.map((y,j)=>mod(-(dot(x,y)/3+dot(bs[i],bs[j])),3)));let H=E.map((row,i)=>row.map((x,j)=>i===j?mod(2*x,3):i<j?sk:mod(E[i][j]-sk,3)));let hs=H.map(row=>getSol(U,row)),tops=U.map((x,i)=>x.map((a,k)=>a+3*hs[i][k]));
 const cnt=[new Uint32Array(16),new Uint32Array(16)];for(let {c:alpha} of US.values())for(let {v:w,c:beta} of WS.values()){let rr=zero.slice(),bb=w.slice();for(let i=0;i<u;i++){rr=rr.map((x,k)=>mod(x+alpha[i]*tops[i][k],9));bb=bb.map((x,k)=>mod(x+alpha[i]*bs[i][k],3))}for(let j=0;j<2;j++)rr=rr.map((x,k)=>mod(x+3*beta[j]*as[j][k],9));
 for(let h of perp){let off=encode(rr.map((x,k)=>mod(x+3*h[k],9)),bb)*16;for(let j=0;j<16;j++){cnt[0][j]+=tab[0][off+j];cnt[1][j]+=tab[1][off+j]}}
 }
 for(let j=0;j<16;j++){let k=cnt[0][j]+","+cnt[1][j];hist[k]=(hist[k]??0)+1;all++}
 }
 }}}
console.log({all,summary});
```
Actual output:
```
{cand:[584,176248],accepted:[584,176248],rows:275}
{"all":267392,"summary":{"0":{"8,288":128},"1":{"2,240":14848,"8,288":512,"4,256":3072},"2":{"2,240":56832,"0,224":180096,"8,288":1152,"4,256":10752}}}
```
The actual run used the same integer code; the explicit Uint16 overflow assertion is an added safety check. Indeed at most 176248 candidates overall, but each table address and plane contains fewer than that bound; a separate overflow assertion makes the replay independently guarded.

Three fresh archival crosswalks for this joint count:
- [Mixed symplectic Lagrangian profiles](https://github.com/eliottcassidy2000/math/commit/d8a769514ab26b80ee08e2be97405f644f6e03f0): retaining every reduction rank before counting short vectors.
- [Flat tiling quotients and 42 named flags](https://github.com/eliottcassidy2000/math/commit/c90123fb7c75ec8fd8d5b587148c28de41e372c6): the named incidence pair is distinct from its abstract isometry orbit, exactly as individual lattice glues are.
- [Alternating rank-seven seam](https://github.com/eliottcassidy2000/math/commit/d4a195fd7619bdd239329f824b4d3ad5084ed710): local compatible pieces do not in general assemble; literal prime-wise coset membership is the corresponding global compatibility check here.

The mixed-stratum count 2089 and the independent Fermat cubic discriminant are now cross-indexed in numerology; they are not asserted equivalent.
