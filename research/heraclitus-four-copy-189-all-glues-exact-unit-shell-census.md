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
