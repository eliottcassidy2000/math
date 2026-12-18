# Long majority clocks: at most seven replacements for one port, ten for a batch

Take a homogeneous progression packing on either of the two 155-cycles in the [named majority-pair decoder](./tournament-31-mixed-majority-cycle-decoder.md). Keep that packing fixed and assume it contains at least 43 progressions. Then no gap outside its occupied pair vertices has 20 vertices. If it has exactly 43 progressions, its 26 holes lie in at least three gaps. The refinements below give maximal gap length at most 16, so the [stable-gap single-port bound](./tournament-31-mixed-cycle-port-dependence-stable-gap-factorization.md) improves to **7** replacements, and any size-preserving batch to **10**. These are upper bounds on local repairs; no claim of sharpness or attainment of the complete named reserve is made.

## Two independent three-dimensional tests on a one-dimensional gap

A homogeneous progression packing on a clock covers triples of physical pair vertices, namely the three pairs of that progression. Its leave therefore has even degree at every underlying Z/31 site (XOR of endpoint indicators is zero). In the layer weights (1,−2,4,−8,16) its total charge is 11 modulo 33. This also follows from the signed inverse: the total of the root recurrence is 341 minus the charge, and must be divisible by 33. When these two necessary tests pass, the signed progression inverse uniquely tests whether the proposed leave really comes from a positive 0–1 packing.

If a packing of 44 or more avoids a length-20 gap, remove enough whole progression blocks to reach 43. The same named gap remains. Thus to exclude gaps of length 20 it suffices to fix 20 consecutive vertices and complete to a 26-hole leave. Translate the start of the gap to one of the first five vertices of the cycle. This is complete because the five layers occur once per turn and the voltage two generates all 31 translates. Choose six more holes, splitting them into increasing triples. Group one triple by its physical endpoint XOR and layer charge; probe the complementary XOR and charge with the other triple. Require that all indices in the first triple precede all indices in the second, so each 26-set appears once.

For clock multiplier 3 there are exactly **22** leaves passing the two cheap tests, all at the fourth phase of the explicit traversal below. None passes the exact signed-to-binary inverse. For multiplier 5 there are **zero** even before that inverse. Thus every gap has at most 19 vertices. If a single port moves in one gap, the exchange is a single alternating path of at most 18 edges, which replaces at most 9 old matched edges.

## Batch bound: at least three gaps

For each long clock enumerate all 26-sets consisting of either one arc or two separated arcs, modulo translation. Fix one of the five starting phases; for the two-arc case choose the first run size 1 through 25 and the first separating gap size 1 through 128. The other separating gap is then positive. This gives **16,005 representations per clock** (possible overcounting of the same set is harmless). There is not one passing both the endpoint-XOR and layer-charge tests, so any 26-hole leave has at least three nonempty gaps. Each gap of v vertices admits at most v−1 changed matching edges, hence the three-gap bound gives at most 23 changed edges. Matching size is preserved, so their actual number is even and at most 22. If the packing is larger than 43, it has at most 23 holes and already at least one progression barrier, with the same upper bound. Thus at most 11 old mixed triangles can be replaced.

## Replay

Take the initialization through `function fill` and the construction of `bank` from [Shannon's named saturated-clock replay](./shannon-named-steiner-137-saturated-clock-excluded.md); the initial state `E, es, edgeBy, TE, bank` is unchanged. The following exact kernel checks both claims. Each edge is its bit-mask on the 31 *physical* sites and one mod-33 layer weight.
```js
function cutoffs(E,es,edgeBy,TE,bank,fill){
 const mod=x=>(x%33+33)%33, W=[1,-2,4,-8,16], out=[];
 const info=e=>[(1<<E[e].a)^(1<<E[e].b),W[E[e].i]];
 for(const c of [1,2]){
 const by=E.map(()=>[]);
 for(const o of bank[c]){const q=TE[o.id].filter(e=>E[e].c===c);by[q[0]].push(q[1]);by[q[1]].push(q[0]);}
 let x=edgeBy[c][0][0],old=-1,C=[];
 do{C.push(x);const y=by[x].find(z=>z!==old);old=x;x=y}while(x!==C[0]);
 const sig=L=>L.map(info).reduce(([A,B],[C,D])=>[A^C,B+D],[0,0]);
 const enc=(b,w)=>33*b+mod(w);
 let triples=0,pass=0,two=0;
 for(let ph=0;ph<5;ph++){
 const I=C.slice(ph,ph+20), J=es[c].filter(e=>!I.includes(e)), D=J.map(info);
 const [B,W0]=sig(I), H=new Map();
 for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++)for(let k=j+1;k<D.length;k++){
   const s=enc(D[i][0]^D[j][0]^D[k][0],D[i][1]+D[j][1]+D[k][1]);
   if(!H.has(s))H.set(s,[]);H.get(s).push([i,j,k]);
 }
 for(let i=3;i<D.length;i++)for(let j=i+1;j<D.length;j++)for(let k=j+1;k<D.length;k++){
   let s=enc(B^D[i][0]^D[j][0]^D[k][0],11-W0-D[i][1]-D[j][1]-D[k][1]);
   for(const v of H.get(s)??[]){if(v[2]>=i)continue;triples++;if(fill(c,[...I,...v.concat(i,j,k).map(z=>J[z])])?.length===43)pass++;}
 }
 const test=L=>{const [m,w]=sig(L);if(!m&&mod(w)===11)two++;};
 test(C.slice(ph,ph+26));
 for(let z=1;z<=25;z++)for(let g=1;g<=128;g++)test(C.slice(ph,ph+z).concat(Array.from({length:26-z},(_,i)=>C[(ph+z+g+i)%155])));
 }
 out.push([c,triples,pass,two]);
 }
 return out;
}
```
The result is `[[1,22,0,0],[2,0,0,0]]`. Clock indices 1 and 2 correspond to physical multipliers 3 and 5. The replay intentionally keeps all orientation phases; averaging the layer counts or physically permuting clocks would not preserve the named test.

## Sharper batch cutoff: ten, using all four-gap shapes

At exactly 43 progressions, the 26 uncovered pair vertices in fact occupy **at least five gaps** on each long clock. For three gaps, enumerate three positive lengths totaling 26 and the two successive positive separating gaps on the oriented cycle, with a positive terminal gap. Anchor the first start by translation to one of five phases. Prefix XORs and charge sums give both tests in constant time. No three-gap leave passes either combined check, on either clock.

For four gaps, decompose the first two runs and the last two runs. Index every first pair of runs by remaining hole count, endpoint XOR and charge; test the complementary last two runs. Enforce that the second run ends strictly before the third starts and that the final gap is nonempty. There are **44** cheap-check survivors over the five anchor phases for multiplier 3, with counts (6,6,15,10,7), and **4** for multiplier 5, with counts (0,2,0,1,1). None satisfies the integral progression inverse. The counts are rooted phase representations. They need not be distinct up to changing which gap is the first.

The [exact local diameter](./tournament-31-fixed-barrier-exact-local-diameter.md) is floor(E/2) if the two states can choose any common incoming port count, where E=holes−gaps. At 43 progressions, E≤26−5=21. At 44 progressions the length-20 exclusion requires at least two gaps for its 23 holes, again E≤21; with at least 45 progressions there are at most 20 holes. Therefore for any of the named packings with at least 43 fixed progressions, a size-preserving repair replaces at most **ten** old mixed triangles.

The following is the core of the four-run replay after the same named initialization. Here `runStart` and `info` are the traversals and actual pair addresses used above:
```js
return [1,2].map(c=>{
const C=runStart(c);let q=[];
for(let ph=0;ph<5;ph++){
 const R=Array.from({length:155},(_,j)=>C[(ph+j)%155]), X=[0],W=[0];
 for(const e of R){let [a,b]=info(e);X.push(X.at(-1)^a);W.push(W.at(-1)+b);}
 const x=(j,k)=>X[j]^X[j+k],w=(j,k)=>W[j+k]-W[j];
 const key=(s,h)=>s*33+mod33(h);
 let n3=0,n4=0,g3=0,g4=0,first=null;
 function test(arcs){const H=arcs.flatMap(([st,l])=>R.slice(st,st+l)),F=fill(c,H);return !!(F&&F.length===43);}
 for(let a=1;a<=24;a++)for(let b=1;b<=25-a;b++){
  const d=26-a-b;
  for(let j=a+1;j+b+1+d<155;j++)for(let k=j+b+1;k+d<155;k++){
   if(x(0,a)^x(j,b)^x(k,d))continue;
   if(mod33(w(0,a)+w(j,b)+w(k,d))!==11)continue;
   n3++;if(test([[0,a],[j,b],[k,d]])){g3++;first??=[[0,a],[j,b],[k,d]];}
  }
 }
 const tab=Array.from({length:27},()=>new Map());
 for(let a=1;a<=23;a++)for(let b=1;b<=24-a;b++){
  const t=26-a-b;
  for(let j=a+1;j+b+t+3<=155;j++){
   const k=key(x(0,a)^x(j,b),w(0,a)+w(j,b));
   const X=tab[t]; if(!X.has(k))X.set(k,[]);X.get(k).push([a,b,j]);
  }
 }
 for(let z=2;z<=24;z++)for(let d=1;d<z;d++){
  const f=z-d;for(let k=4;k+d+1+f<155;k++)
  for(let m=k+d+1;m+f<155;m++){
    const k0=key(x(k,d)^x(m,f),11-w(k,d)-w(m,f));
    for(const [a,b,j] of tab[z].get(k0)??[]){
      if(j+b>=k)continue;n4++;
      if(test([[0,a],[j,b],[k,d],[m,f]])){g4++;first??=[[0,a],[j,b],[k,d],[m,f]];}
    }
  }
 }
 q.push([ph,n3,n4,g3,g4,first]);
}
return [c,q];});}
```

## Single-port refinement: no gap of seventeen

The same physical tests rule out gaps of lengths 19,18,17. Fix the consecutive interval and use the following exact graph search for a completion to 26 holes. While the residual endpoint boundary is nonzero, pick a named odd site with the fewest available incident edges. At least one such edge must occur in any completion. Branch in fixed order on the first included incident edge, leaving earlier choices banned in that subtree. When the residual boundary is zero and holes remain, branch on the first included edge of the complete residual list. A nonempty completion in this case has at least three edges because it is an Eulerian simple graph. Reject whenever the number of odd sites exceeds twice the remaining number of edges. This walks every completion exactly once. At a leaf apply the mod-33 charge and the exact progression inverse.

|Fixed interval|Multiplier 3: XOR and charge pass|Multiplier 5: XOR and charge pass|Binary fills|
|---:|---:|---:|---:|
|19|683|2|0|
|18|10014|1180|0|
|17|116173|12500|0|

Thus the single-port chain has at most 15 edges, and even parity lowers it to at most 14. A gap of length 15 is attainable on multiplier 5: take the named 50-progression packing with leave order (0,1,2,3,4) and initial start zero. Index its blocks in the order output by the exact inverse. Delete the seven blocks numbered (15,31,11,45,27,2,33), zero-indexed. This leaves 43 progressions and contains the interval of length 15 starting at zero-indexed majority-cycle position 152 (wrap allowed). This does not imply there is a feasible incoming-port replacement of length 14 across the other clocks.

Core boundary enumeration (the symbols are exactly those from the replay above; `adj` is the list of available pair indices incident to each site):
```js
function go(mask,q,w){
  nodes++;if(pop(mask)>2*q)return;
  if(!q){if(!mask&&mod33(w)===11){
    ok++;let H=I.concat(sel.map(j=>J[j])),F=fill(c,H);if(F?.length===43){pass++;first??=[H,F];}
   }return;
  }
  let L;
  if(mask){
   let min=Infinity;
   for(let x=mask;x;x&=x-1){let z=31-Math.clz32(x&-x),A=adj[z],n=A.reduce((v,e)=>v+!ban[e],0);if(n<min){min=n;L=A;}}
  }else{
   if(q<3)return;L=J.map((_,i)=>i);
  }
  const T=[];
  for(const j of L)if(!ban[j]){
   ban[j]=1;T.push(j);sel.push(j);go(mask^D[j][0],q-1,w+D[j][1]);sel.pop();
  }
  for(const j of T)ban[j]=0;
 }
```

## Local sharpness and archive draws

For the step-5 packing in the explicit length-15 witness, the eleven other holes are isolated, at majority-cycle indices 23,33,52,88,95,99,104,107,109,111,116. Put incoming ports on all eleven isolated holes and on one endpoint of the 15-vertex gap. Moving that last port to the other endpoint exchanges all seven mixed matching edges, so **seven is the exact worst single-port price when the fixed packing and the common port count may vary**. In this example the common port count is twelve; no physical multi-clock realization is asserted.

The [absolute hard-phase collision floors](https://github.com/eliottcassidy2000/math/commit/4f2f0560b306ad365dfe43f084e6621d6ab3d52d) suggest distinguishing forced from optional coordinates: an AP barrier is both present and specific, unlike an unmarked pool of 129 deletions. The [twin determinant fifth-order correction](https://github.com/eliottcassidy2000/math/commit/8d07d81ccecb25af8ad4a56efc6865c74a12fb5d) has a missing third-order term; here the exact three-gap phase count is also zero but a four-gap phase has cheap-check survivors instead of a universal parity ban. The [odd-prime triangle erasure weights](https://github.com/eliottcassidy2000/math/commit/13515e72bc7261e823658e2153dde54b0267b6c8) emphasize named supports: replacing the physically located holes by arbitrary holes on the cycle restores the spurious bound of 12. These are distinct mechanisms, checked here against the concrete phase and barrier tests.
