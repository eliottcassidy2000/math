# Long majority clocks: at most nine replacements for one port, eleven for a batch

Take a homogeneous progression packing on either of the two 155-cycles in the [named majority-pair decoder](./tournament-31-mixed-majority-cycle-decoder.md). Keep that packing fixed and assume it contains at least 43 progressions. Then no gap outside its occupied pair vertices has 20 vertices. If it has exactly 43 progressions, its 26 holes lie in at least three gaps. Consequently the [stable-gap single-port bound](./tournament-31-mixed-cycle-port-dependence-stable-gap-factorization.md) improves to **9** replacements, and any size-preserving batch to **11**. These are upper bounds on local repairs; no claim of sharpness or attainment of the complete named reserve is made.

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
