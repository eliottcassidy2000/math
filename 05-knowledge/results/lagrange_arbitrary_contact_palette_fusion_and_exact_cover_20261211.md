# Palette fusion without linearity, and exact-cover transport without balance

**PROVED** for distinct normalized linear factors in marked binary contact bags. **FINITE-EXACT** replay at the end. This strengthens [Hardy's linear-contact palette theorem](hardy_linear_contact_palettes_fusion_and_code_distance_20261211.md): no linearity or character orthogonality is required for the balanced statement. The new obstruction lives in containment and capacity between actual contact signatures.

## Model

Take a finite nonempty contact support X⊂{0,1}^p with a marked anchor, normalized to 0 by flipping coordinate labels. Each coordinate varies on X. Coordinate i has two blocks B_(i,0), B_(i,1) of individually distinct normalized linear factors. Introduce one variable per contact; the factor in B_(i,b) contains exactly those variables with x_i=b, with nonzero coefficients. All factors are distinct globally. The bag at contact x comprises the union of its p selected blocks. Assume the bags have the same size N, including the anchor. A valid gluing colors these factors with N row colors, each bag rainbow, modulo a global relabeling. This is equivalent to a row product decomposition in which each row uses exactly one factor carrying each variable, since the known product recovers the factors by unique factorization.

Write T_i={x∈X:x_i=1}. If a color originates in anchor block B_(i,0), it can appear in switched blocks B_(j,1) only with T_j⊆T_i: outside T_i its anchor factor is already active. More exactly, the switched blocks carrying that color must form a partition of T_i into the marked sets T_j. Each T_j is nonempty. So that color occurs in at most one factor in any one switched block, and its possible switched markings are exactly those partitions. This uses all contacts, not only pairwise adjacency.

## Balanced sizes: equality of signatures is the entire fusion law

Suppose |B_(i,0)|=|B_(i,1)|=k_i for each i, not necessarily the same k_i. Group coordinates by equality of the normalized signatures T_i and let K_T=Σ_(i:T_i=T)k_i. Then the complete gluing fiber is the direct product of registers S_(K_T), and its size is

    ∏_T K_T!.

Proof: choose an inclusion-maximal signature T among those not yet processed. Its switched blocks can be filled only by colors originating from signatures containing T. Colors from previously processed supersets cannot be used again: each was already placed on a block with its entire own signature, saturating that color's required partition. Thus only the K_T anchor colors of this group are available. Each can occupy at most one of the K_T switched places, since all blocks of that signature are selected at the same contacts. The complete capacity forces a bijection. Every bijection works, uses the whole signature for each participating color, and never interacts with a smaller group. Descend by inclusion. This proves the count even if the T_i have arbitrary union, overlap or linear dependence relations.

For example X={000,110,101} has T_1=T_2 disjoint-union T_3. Nonetheless with two factors in each block it has only the three independent binary registers, not extra split-color states. Equal signatures really do fuse. Before normalizing the anchor, “equal signatures” means equal or complementary coordinate columns. If one adds a contact that splits a previously fused group into pieces of sizes K_1,…,K_h, its factorial contribution drops by exactly the multinomial factor K!/(∏K_j!), with K=ΣK_j. This uses the same anchor and retains the marked factors; it is a statement about the fiber, not about tournament isomorphism.

Under generic weights a raw quadratic sum coefficient at x,y reads precisely the relative permutations in groups for which the two contacts choose different blocks. The reason is exactly the product-of-weights test in the linear case: same-group factors on the same block cannot supply a quadratic to themselves, and distinct possible matchings have distinct formal products of incidence weights. The code construction therefore extends to whatever physical difference words the arbitrary support actually supplies, but not to missing words. With p distinct groups of size two there is even a uniform positive integer construction: for group i=0,…,p−1 give the two 0-factors coefficients 1 and 1+2^(floor(i/2)), and the two 1-factors coefficients 1 and 1+2^(ceil(i/2)), at all their incidences. Either quadratic matching changes the contribution by magnitude 2^i. Every report then exactly separates the matchings it sees, by binary uniqueness, with largest weight 1+2^(ceil((p−1)/2)). When some contact pair changes every group, the p dot-product pieces all lie in an integer interval of length at most p(W−1)^2 between their extrema, forcing p(W−1)^2≥2^p−1 for a global cap W. This is a scale lower bound, not an exact optimal cap formula.

## Unbalanced sizes: take an exact-cover coefficient

Allow a_i=|B_(i,0)| and b_i=|B_(i,1)| to differ. Define the marked exact-cover polynomial

    P_i(z) = Σ_(J : {T_j:j∈J} partitions T_i) ∏_(j∈J) z_j,

where equal signatures at distinct indices remain separately available as one-block alternatives. Then the exact fiber size is

    (∏_j b_j!) · [∏_j z_j^(b_j)] ∏_i P_i(z)^(a_i).

Normalize the colors of the anchor factors, so the colors at each anchor block are labeled. For each of its colors independently select one exact cover of T_i; this is the asserted product of polynomials. The displayed coefficient forces the switched blocks to receive exactly their capacities. Assigning the chosen distinct colors to the individually marked factor slots then gives the factorial multiplier. Conversely every valid gluing produces that unique data. This is a finite count, with zero meaning impossible, not an efficient general exact-cover algorithm.

* Genuine splitting: on X={000,110,101} take a=(2,1,1) and b=(1,2,2). Exactly one of the two colors of anchor block 1 must be reused on both smaller switched signatures; the other fills switched block 1. There are 2·2!·2!=8 gluings, not independent registers on the three signatures.
* Equal total bag size is not sufficient: take four non-anchor contacts with signatures T_1={1,2}, T_2={3,4}, T_3={1,3}, T_4={2,4}. Use a=(1,1,2,2), b=(2,2,1,1). Every bag has size six, since each non-anchor contact belongs to one signature from each of the two pairs. All four signatures are distinct and of the same size, so every exact cover uses only its own coordinate. The switched capacities cannot be paid and the fiber is empty.

Thus columns of contacts are genuine support data. In the balanced situation conservation forbids downward splits even when an exact-cover identity exists; after imbalance those very identities become the lawful transport moves. An open extension is to nonbinary contacts: one color may then need several disjoint switched blocks even within a single coordinate, so the descending-capacity proof does not automatically give a factorial law.

## Replay

Raw rainbow backtracking is compared with the exact-cover coefficient on all 115 anchored varying contact supports through three coordinates, and all constant-total block sizes 1 or 2. This checks 894 balanced and 68 unbalanced cases, 6,527 normalized colorings in total, and the two explicit hostile cases separately.

```js
const fac=n=>n<2?1:n*fac(n-1);
function raw(X,a,b){
 const p=a.length,N=a.reduce((s,n)=>s+n,0),all=(1<<N)-1;
 let off=0;const zero=a.map(n=>{let y=((1<<n)-1)<<off;off+=n;return y;});
 const used=X.map(x=>zero.reduce((u,z,j)=>x>>j&1?u:u|z,0));
 const to=[];
 for(let j=0;j<p;j++)for(let k=0;k<b[j];k++)to.push(X.map((x,i)=>x>>j&1?i:-1).filter(i=>i>=0));
 function r(i){if(i===to.length)return used.every(u=>u===all)?1:0;
  let f=all;for(const x of to[i])f&=~used[x];let total=0;
  while(f){const c=f&-f;f^=c;for(const x of to[i])used[x]^=c;total+=r(i+1);for(const x of to[i])used[x]^=c;}
  return total;
 }
 return r(0);
}
function exact(X,a,b){
 const p=a.length,J=Array.from({length:p},(_,j)=>X.reduce((s,x,k)=>s+((x>>j&1)<<k),0));
 const terms=J.map(S=>{
  let C=[];
  for(let m=1;m<1<<p;m++){let v=0,k=[];for(let j=0;j<p;j++)if(m>>j&1){if(v&J[j]){v=-1;break;}v|=J[j];k.push(j);}if(v===S)C.push(k);}
  return C;
 });
 const order=a.flatMap((v,i)=>Array(v).fill(i));let N=0,L=[...b];
 function f(i){if(i===order.length){if(L.every(n=>!n))N++;return;}
  for(const k of terms[order[i]])if(k.every(j=>L[j]>0)){for(const j of k)L[j]--;f(i+1);for(const j of k)L[j]++;}
 }
 f(0);let cap=b.reduce((z,v)=>z*fac(v),1);return {N:N*cap,J};
}
let boards=0,balanced=0,unbalanced=0,rainbows=0;
for(let p=1;p<=3;p++)for(let m=1;m<(1<<((1<<p)-1));m++){
 const X=[0];for(let x=1;x<1<<p;x++)if(m>>(x-1)&1)X.push(x);
 if(X.reduce((u,x)=>u|x,0)!==(1<<p)-1)continue;boards++;
 for(let c=0;c<1<<p;c++)for(let d=0;d<1<<p;d++){
  const a=Array.from({length:p},(_,j)=>1+(c>>j&1)),b=Array.from({length:p},(_,j)=>1+(d>>j&1));
  if(X.some(x=>a.reduce((s,n,j)=>s+((x>>j&1)?b[j]-n:0),0)))continue;
  const n=raw(X,a,b),{N,J}=exact(X,a,b);if(n!==N)throw Error("exact cover");
  if(c===d){const g={};J.forEach((z,j)=>g[z]=(g[z]??0)+a[j]);if(n!==Object.values(g).reduce((s,k)=>s*fac(k),1))throw Error("fusion");balanced++;}
  else unbalanced++;
  rainbows+=n;
 }
}
if(raw([0,3,5],[2,1,1],[1,2,2])!==8)throw Error("split fixture");
if(raw([0,5,9,6,10],[1,1,2,2],[2,2,1,1])!==0)throw Error("empty fixture");
console.log({boards,balanced,unbalanced,rainbows});
```
