# The named Steiner reserve has at most 140 progression triangles

In the [named 31-site reserve](https://github.com/eliottcassidy2000/math/blob/64e034052524c7c60357b85ed38e0f6f44eb5157/research/tournament-31-physical-reserve-translation-only.md), the [146 exclusion](https://github.com/eliottcassidy2000/math/blob/c9a2d03b676d606f837f1cc9b643f129ba8f16a6/research/tournament-31-named-reserve-146-excluded-by-charge-and-four-cycle.md) leaves 143 as the next possible rung. The [scalar inventory test](https://github.com/eliottcassidy2000/math/blob/f9457fee895133a8a215b69f9fb7fae6cd19bb42/research/tournament-31-named-reserve-143-scalar-inventories.md) leaves deficiencies (0,3,4), (1,1,5), and (2,2,3), in cyclic order. Here the first two profiles are excluded, including all rotations. The last profile **(2,2,3)**, with occupancies **(48,48,47)**, is then excluded by the exact physical replay below. The number of progression triangles is 2 modulo 3, so **140 is the new upper bound**. Attainment at 140 remains open.

## A single charge on each minority set

Index the clocks by X,Y,Z with step units 1,3,5 respectively; the mixed types are XXY, YYZ, ZZX. Say B_i is the actual set of singleton-clock edges of triangles of type i (two edges from clock i, singleton from i+1). In a sheet these are distinct. For each such triangle the two majority edges have the same mod-2 boundary as the singleton edge. All edges used by progression blocks of clock i have zero boundary, and the full clock has zero boundary too. Therefore the leftover mixed edges in clock i give `∂B_i+∂B_(i−1)=0`. The three singleton sets have one common named boundary, even though their edges live in different clocks.

Read the five layers of each clock with weights `W=(1,−2,4,−8,16)`. Summing a whole clock gives 11 modulo 33, and every progression contributes zero. The 15 named mixed representatives satisfy the exact transfer rule modulo 33: the sum of the two majority weights is the singleton weight times `a_i`, with `a=(5,20,−10)`. This is verified against every named orbit below, not against an abstract distance inventory that discards the assignment of the singleton. Write M_i=W(B_i), with each edge read in its own clock. Then `a_i M_i+M_(i−1)=11` modulo 33. Reducing modulo 11 and multiplying the three substitutions gives `(1+a_0 a_1 a_2)M_i=0`; the product is 1 modulo 11. Consequently
`M_X = M_Y = M_Z = 0 mod 11`
**separately**, for every Steiner sheet in the named reserve.

This prohibits a singleton set of size 1 or 2 (the weights are the order-five subgroup of F₁₁*, which contains no opposite pair). If a singleton set is empty, all three sets have even degree. For an even-degree subset in a clock, orient each Euler circuit. Every edge step is a signed power of 2 times its clock unit. After division by that unit the signed step sum is 0 modulo 31. Thus its layer multiset has to pass both an unsigned mod-11 weight check and a signed mod-31 closure test.

## Small certificate

At size four or seven the tests are incompatible. Among the 70 length-four exponent multisets 5 pass mod 11; among the 330 length-seven exponent multisets 30 pass mod 11; none of those admits any signs giving closure modulo 31. This tests the exponent multiset rather than enumerating hundreds of thousands of physical cycles. For four, there is also a search-free proof: rotate all exponents cyclically to make the total positive length less than 31 (rotation average is 4·31/5); a signed zero sum of four ordinary powers of two is either two matched pairs or the carry a+a+2a=4a. The corresponding mod-11 weights are 2(W_i+W_j) or 4W_i, never zero.

At 143, (0,3,4) gives mixed-type counts (0,7,5), and (1,1,5) gives (0,4,8). In either case the empty set forces the other sets to be even-degree, and the set of size seven or four yields the contradiction. The remaining profile (2,2,3) gives (3,4,5), with no empty set; the circulation argument alone does not exclude that case. At 146 the same argument yields a short independent proof: with nine mixed triangles the incidence counts and the prohibition of sizes one and two leave only cyclic (0,4,5); its even four-set is impossible.

```js
const T=[[0,1,22],[0,1,24],[0,1,28],[0,2,25],[0,10,18],[0,11,13],[0,11,16],[0,11,17],[0,12,16],[0,12,17],[0,14,16],[0,18,25],[0,19,28],[0,21,28],[0,22,27]];
const mod=(x,p)=>(x%p+p)%p,W=[1,-2,4,-8,16],a=[5,20,-10];
const d=x=>Math.min(mod(x,31),mod(-x,31));
const D=[1,3,5].map(u=>W.map((_,j)=>d(u*2**j)));
for(const [u,v,w] of T){
 const e=[d(u-v),d(u-w),d(v-w)].map(l=>{
  const c=D.findIndex(r=>r.includes(l));return [c,D[c].indexOf(l)];
 });
 const c=[0,1,2].find(i=>e.filter(([j])=>i===j).length===2);
 const ma=e.filter(([j])=>j===c).reduce((s,[j,k])=>s+W[k],0);
 const [b,k]=e.find(([j])=>j!==c);
 if(b!==(c+1)%3 || mod(ma-a[c]*W[k],33))throw Error("wrong transfer");
}
function test(n){
 let sizes=[0,0,0];
 function rec(v){
  if(v.length<n){for(let i=v.at(-1)??0;i<5;i++)rec([...v,i]);return;}
  sizes[0]++;
  if(v.reduce((s,i)=>s+W[i],0)%11)return;sizes[1]++;
  for(let m=0;m<2**n;m++){
   if(v.reduce((s,i,j)=>s+2**i*((m>>>j&1)?1:-1),0)%31===0){sizes[2]++;break;}
  }
 }
 rec([]);return sizes.join();
}
if(test(4)!=="70,5,0"||test(7)!=="330,30,0")throw Error("unexpected closure");
```

## Physical replay of the remaining (48,48,47) case

This complements the independent [port-boundary inventory filters](https://github.com/eliottcassidy2000/math/blob/393d19c38f5df2ba1de458b7e71ff96de87b4300/research/tournament-31-named-143-progression-port-boundary-filter.md) and [pair-displacement test](https://github.com/eliottcassidy2000/math/blob/279c990591864e45d01ecf348f00130e8f86ee56/research/riemann-named-31-reserve-143-pair-displacement-filter.md), which had not checked physical placements. The proof does not take their 225 inventories as inputs.

Let A,B,C be the physical sets of mixed triangles of the three successive types, of sizes 3,4,5. Each contains fixed physical triangles from its named reserve orbit, and its minority edges determine its common boundary. In the middle clock, only A's singleton edges and B's majority edges occur. Enumerate A and B satisfying the separate mod-11 tests, matching their boundary and middle-clock mod-33 charge; then check all 11 resulting middle-clock edges for collisions and apply the odd Mersenne inverse to the complement. The middle clock must have exactly 48 progression triples. The exact inverse follows from `G_(i−1)+(1+T^(2^i))G_i=E_i`, with E the binary pair demand. Expanding backward around the five layers gives `(2I+J)G_4=R`, where R is the alternating sum of the dyadic prefix windows applied to E. Thus `sum(G_4)=sum(R)/33`; the unique rational G_4, and every other layer forced from it, must be binary. There is no selection left within that clock.

For the three assignments of the first clock this leaves 155, 93, 0 pairs (A,B). Translation acts freely on A, since it is a set of three triangles and 31 is prime. Rotate sites by translation so a singleton start of A is zero; of the three such translates take the lexicographically minimum addressed A. The 155, 93, 0 pairs become exactly **5, 3, 0** normalized cases.

For each case enumerate C as a sorted triple plus a sorted pair of its 155 legal choices (all pair indices larger than the triple indices). The lookup key is the xor of physical endpoint bits and the two mod-33 residues. Required residues are `M_C=11−w(A)` and `w(C)=11−M_B`, where w sums majority weights and M sums singleton weights. Thus no choice is lost through the meet-in-the-middle. There are 368 and 222 nominal completions respectively; 104 and 70 are pair-disjoint across all twelve mixed triangles. **None of these 174 surviving placements has a binary inverse in the first clock.** This last check is stronger than the mod-33 and vertex-boundary tests and is why those tests alone do not settle attainment.

The separate physical scan of the saturated seven-minority branch agreed with the signed exponent obstruction above. That branch is not needed in the following replay, which exhausts the case that survives the symbolic certificate.

```js
const namedRepresentatives=[[0,1,22],[0,1,24],[0,1,28],[0,2,25],[0,10,18],[0,11,13],[0,11,16],[0,11,17],[0,12,16],[0,12,17],[0,14,16],[0,18,25],[0,19,28],[0,21,28],[0,22,27]];
function finish143(reps){
const N=31,M=x=>(x%31+31)%31,dist=x=>Math.min(M(x),M(-x)),D=[1,3,5];
const E=[],id=Array.from({length:N},()=>[]),es=Array.from({length:3},()=>[]),edgeBy=Array.from({length:3},()=>[]);
for(let c=0;c<3;c++)for(let i=0;i<5;i++){const d=M(D[c]*2**i);edgeBy[c][i]=[];for(let s=0;s<N;s++){let a=s,b=M(s+d),e=E.length;if(id[a][b]!==undefined)throw Error("edge already addressed");id[a][b]=id[b][a]=e;E.push({a,b,c,i,s});es[c].push(e);edgeBy[c][i][s]=e;}}
const T=reps.flatMap(v=>Array.from({length:N},(_,s)=>v.map(x=>M(x+s))));
const TE=T.map(([a,b,c])=>[id[a][b],id[b][c],id[c][a]]);
const list=E.map((_,i)=>TE.flatMap((e,j)=>e.includes(i)?[j]:[]));if(E.length!==465||T.length!==465||list.some(L=>L.length!==3))throw Error("wrong bank");
function orders(v){if(v.length===5)return[v];return [1,2,3,4].filter(j=>!v.includes(j)).flatMap(j=>orders([...v,j]));}
const L=Array.from({length:3},(_,c)=>orders([0]).flatMap(p=>Array.from({length:N},(_,start)=>{let s=start;const edges=p.map(i=>{const e=edgeBy[c][i][s];s=M(s+D[c]*2**i);return e;});if(s!==start)throw Error("wind");return {edges,p,start};})));
function fill(c,holes){
 const U=Array.from({length:5},()=>new Uint8Array(N));const q=Array.from({length:N},(_,i)=>i).find(i=>M(i*D[c])===1);
 for(const e of holes){const {b,i}=E[e];U[i][M(b*q)]=1;}
 const R=Array.from({length:N},(_,s)=>U.reduce((r,u,i)=>{let count=0;for(let j=0;j<2**i;j++)count+=u[M(s+j)];return r+(-1)**i*(2**i-count);},0));
 const mass=R.reduce((a,b)=>a+b,0)/33;
 let g=R.map(x=>(x-mass)/2);if(g.some(x=>x!==0&&x!==1))return null;
 let out=[];for(let i=4;i>=0;i--){for(let s=0;s<N;s++)if(g[s])out.push([M(D[c]*(s-2**i)),M(D[c]*s),M(D[c]*(s-2*2**i))]);
 g=g.map((x,s)=>1-U[i][s]-x-g[M(s+2**i)]);if(g.some(x=>x!==0&&x!==1))return null;}
 return out;
}


const W=[1,-2,4,-8,16],mod33=x=>(x%33+33)%33;
const maj=TE.map(es=>[0,1,2].find(c=>es.filter(e=>E[e].c===c).length===2));
const bank=Array.from({length:3},(_,c)=>TE.flatMap((ee,id)=>{
 if(maj[id]!==c)return [];
 let e=ee.find(e=>E[e].c!==c);
 let {a,b,i}=E[e];
 return [{id,e,a,b,mask:(1<<a)^(1<<b),m:W[i],w:ee.filter(f=>f!==e).reduce((s,f)=>s+W[E[f].i],0)}];
}));
for(const B of bank)if(B.length!==155||new Set(B.map(o=>o.e)).size!==155)throw Error("bad bank");
const stats=[];let witness=null;
function enumK(B,k,fn){
 const t=[];
 function rec(a,mask,m,w){if(t.length===k){fn(t,mask,mod33(m),mod33(w));return;}
 for(let i=a;i<=B.length-(k-t.length);i++){
  const o=B[i];t.push(o);rec(i+1,mask^o.mask,m+o.m,w+o.w);t.pop();
 }}
 rec(0,0,0,0);
}

const fp=(mask,n)=>(mask*33+n);
for(let x=0;x<3;x++){
 const y=(x+1)%3,z=(x+2)%3; const old=new Map(); let B3=0,B4=0,joint=0,disjoint=0,pass=0;const candidates=[];
 enumK(bank[x],3,(A,mask,m,w)=>{
  if(m%11)return;const e=A.map(o=>o.e);if(new Set(A.flatMap(o=>TE[o.id])).size!==9)return;
  B3++;const k=fp(mask,mod33(11-m));if(!old.has(k))old.set(k,[]);old.get(k).push({A:A.slice(),e,w});
 });
 enumK(bank[y],4,(B,mask,m,w)=>{
  if(m%11)return;B4++;const l=old.get(fp(mask,w));if(!l)return;
  const fixed=B.flatMap(o=>TE[o.id].filter(e=>E[e].c===y));
  if(new Set(fixed).size!==8)return;
  for(const a of l){joint++;
   const h=[...a.e,...fixed];if(new Set(h).size!==11)continue;disjoint++;
   if(fill(y,h)?.length!==48)continue;pass++;
   
   const arr=a.A.map(o=>E[o.e]);
   const repr=s=>arr.map(o=>31*o.i+M(o.s-s)).sort((a,b)=>a-b).map(x=>String(x).padStart(3,"0")).join(",");
   const least=arr.map(o=>repr(o.s)).sort()[0];
   if(repr(0)===least) candidates.push({A:a.A,B:B.slice(),mask});
 
  }
 });
 
 const pairs=new Map(), k5=(mask,m,w)=>(mask*33+m)*33+w;
 enumK(bank[z],2,(D,mask,m,w)=>{
   if(new Set(D.flatMap(o=>TE[o.id])).size!==6)return;
   const k=k5(mask,m,w);if(!pairs.has(k))pairs.set(k,[]);pairs.get(k).push(D.slice());
 });
 for(let i=0;i<bank[z].length;i++)bank[z][i].index=i;
 let match=0, clean=0, binaryX=0, full=0;let seen=[];
 for(const {A,B,mask} of candidates){
   const targetM=mod33(11-A.reduce((s,o)=>s+o.w,0));
   const targetW=mod33(11-B.reduce((s,o)=>s+o.m,0));
   enumK(bank[z],3,(C,ma,m,w)=>{
    const q=pairs.get(k5(mask^ma,mod33(targetM-m),mod33(targetW-w)));if(!q)return;
    for(const D of q){
      if(D[0].index<=C[2].index)continue;
      match++;
      const js=[...A,...B,...C,...D].map(o=>o.id);
      const h=[[],[],[]];for(const j of js)for(const e of TE[j])h[E[e].c].push(e);
      if(h.some(es=>new Set(es).size!==es.length))continue;clean++;
      const P=fill(x,h[x]);if(P?.length!==48)continue;binaryX++;
      const Q=fill(y,h[y]),R=fill(z,h[z]);if(Q?.length!==48||R?.length!==47)continue;
      const mix=js.map(j=>T[j]), S=[...P,...Q,...R,...mix], V=new Set();
      for(const [a,b,c] of S)for(const e of [id[a][b],id[b][c],id[c][a]]){if(V.has(e))throw Error("pair collision");V.add(e);}
      if(S.length!==155||V.size!==465)throw Error("bad sheet");
      full++;witness??={x,mix,S};
    }
   });
 }
 stats.push({B3,B4,joint,disjoint,pass,normalized:candidates.length,match,clean,binaryX,full});

}
return {stats,witness};
}
const r=finish143(namedRepresentatives);
if(r.witness!==null||JSON.stringify(r.stats)!=="[{\"B3\":72075,\"B4\":2234325,\"joint\":275125,\"disjoint\":172546,\"pass\":155,\"normalized\":5,\"match\":368,\"clean\":104,\"binaryX\":0,\"full\":0},{\"B3\":72075,\"B4\":2234325,\"joint\":243505,\"disjoint\":147684,\"pass\":93,\"normalized\":3,\"match\":222,\"clean\":70,\"binaryX\":0,\"full\":0},{\"B3\":72075,\"B4\":2234325,\"joint\":212815,\"disjoint\":124775,\"pass\":0,\"normalized\":0,\"match\":0,\"clean\":0,\"binaryX\":0,\"full\":0}]")throw Error("unexpected 143 replay");
```
