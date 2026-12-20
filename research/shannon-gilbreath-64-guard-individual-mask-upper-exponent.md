# The 64-guard wheel improves to 0.959581543 for individual masks

Keep the exact [64-row guarded template](https://github.com/eliottcassidy2000/math/blob/401f8a6a07a52cc83f77cb8ad59c683b60165be2/research/hadamard-gilbreath-two-fold-64-guard-wheel-below-one.md) with period 10496. Its full-union exponent is 0.96008510125926… per hidden bit. Applying the [individual-mask unanchored-tree test](https://github.com/eliottcassidy2000/math/blob/9da15cc1866c678df43040a59a962a60170f3f77/research/cauchy-gilbreath-three-block-individual-mask-wheel.md) yields a certified **sufficient exponent less than 0.959581543** for every mask to be locally admissible separately. This does not claim exact optimality within the template, since the exact upper threshold in classes with winding cycles has not been audited.

For a normalized phase u and length c, the limiting graph has P=10496 vertices. The four anchor starts of row (g,m,d,s) at offset v are v,v+g,v+g+m,v+g+m+2s. The optional edge starts at v+g+m+s−d with length 2d. Each type occupies c consecutive unit cells following its normalized start. Treat equal edges as distinct physical switches. An anchorless tree component cannot cover its vertices with one selected endpoint per edge: it has exactly one fewer edge than vertices.

For 17 unit representatives u<P/2, an anchorless tree survives at c=k−1, where G was the full-union cutoff and k is the improved lower threshold:
```
u      G    k
1      55   60
559   119  129
703   110  118
961   178  185
1513  144  147
1657  125  139
2239  128  129
3073  115  122
3091  124  139
3379  158  159
3637  143  152
3695  152  155
4339  116  128
4413  154  156
4697  145  158
4965  131  133
5033  160  169
```
Reflection gives the same obstruction in the other 17 classes. No upper certificate is required to save these primes. The failing tree at integer unit length k−1 persists at actual length below kp/P−O(1). Indeed take all vertices in its common translated fractional slice near the end of a unit cell. With limiting length k−C/p choose fractional parts above 1−C/p; the memberships are those at length k−1. Since the template is fixed, the actual starts and raw shifts differ by bounded corrections in residue-cell units. For C sufficiently large the slice contains a finite segment avoiding every endpoint error, including the bounded terminal anchors. Lift the tree along its actual raw edge lengths (unique path from its root); it retains all missing incidences and has no anchor. The absence of a limiting cycle is essential. This is the same finite-tree lower argument as in the cited three-block certificate.

Consequently it suffices to multiply primes p in these 34 classes only up to Pn/k+O(1), in place of Pn/G+O(1). Keep all original cutoffs in other classes. The fixed-modulus prime number theorem saves
```
(2*10496)/(64*5120) * sum_{listed u}(1/G - 1/k)
= 0.000503558885195...
```
per hidden bit. Rounding each summand down on a 10^(-15) grid gives exact total integer numerator 503558885188 on that scale. Combined with the original rigorous upper bound, the result is less than 0.959581543.

## Reproduce the finite certificate

Use the literal `rows` array from the pinned 64-row source. The following JavaScript checks only the 17 witnesses, not all unit representatives. Each connected component tracks the number of physical edges, vertices, and presence of anchors. It does not incorrectly merge parallel switches.
```js
let P=0,A=[],E=[],U=[];
for(const [g,m,d,s] of rows){
 A.push(P,P+g,P+g+m,P+g+m+2*s);
 E.push([P+g+m+s-d,2*d]);
 U.push(P,P+g,P+g+m,P+g+m+s-d,P+g+m+s+d,P+g+m+2*s);
 P+=g+2*m+2*s;
}
if(P!==10496)throw Error("period");
const mod=x=>(x%P+P)%P;
function bad(u,c){
 let par=new Int32Array(P),size=new Int32Array(P),ec=new Int32Array(P),an=new Uint8Array(P);
 for(let i=0;i<P;i++){par[i]=i;size[i]=1}
 function find(x){while(par[x]!==x){par[x]=par[par[x]];x=par[x]}return x}
 for(const a of A){let x=mod(u*a);for(let j=0;j<c;j++)an[(x+j)%P]=1}
 for(const [a,d] of E){
   const x=mod(u*a),v=mod(u*d);
   for(let j=0;j<c;j++){
     let i=(x+j)%P,k=(i+v)%P,b=find(i),h=find(k);
     if(b!==h){if(size[b]<size[h])[b,h]=[h,b];par[h]=b;size[b]+=size[h];ec[b]+=ec[h];an[b]|=an[h]}
     ec[b]++;
   }
 }
 return Array.from({length:P},(_,i)=>i).some(i=>par[i]===i&&!an[i]&&ec[i]===size[i]-1);
}
const T=[[1,55,60],[559,119,129],[703,110,118],[961,178,185],[1513,144,147],[1657,125,139],[2239,128,129],[3073,115,122],[3091,124,139],[3379,158,159],[3637,143,152],[3695,152,155],[4339,116,128],[4413,154,156],[4697,145,158],[4965,131,133],[5033,160,169]];
let lo=0n,Q=10n**15n;
for(const [u,g,k] of T){
 const x=U.map(z=>mod(u*z)).sort((a,b)=>a-b);
 const G=Math.max(P+x[0]-x.at(-1),...x.slice(1).map((v,i)=>v-x[i]));
 if(G!==g||!bad(u,k-1)||!bad(P-u,k-1))throw Error(u);
 lo+=2n*10496n*BigInt(k-g)*Q/(64n*5120n*BigInt(g*k));
}
if(lo!==503558885188n)throw Error("saving");
```

The actual consecutive-prime realization of these independently admissible masks still needs Dickson and a compositeness CRT for the omitted sites. Neither the old nor the new exponent solves Gilbreath's conjecture.

Archive cues: [Mondrian weighted axis graphs](https://github.com/eliottcassidy2000/math/blob/dfa49f77c3e69a16edfc40ae1e6fd8d86a2c4b06/research/mondrian-fixed-piece-periodicity-and-axis-flow.md) suggest retaining edge multiplicities when counting feasible coordinates; [the affine Toda marked clocks](https://github.com/eliottcassidy2000/math/blob/4ae998b6dcaafe081d56cbaf3bd011bbd7890e0b/research/toda-affine-vertex-marked-clocks-at-every-modulus.md) separate named transport from scalar return; [the Collatz two-rung fibers](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) suggest marking each of the exceptional local phases instead of averaging their number first.
