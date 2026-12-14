# Triangle-parity kernels split on tensor products

This gives an exact scope test for [Hadamard's triangle-parity repair](https://github.com/eliottcassidy2000/math/blob/12b2cc3a3382c18ffa9f16a59c7a36c24e12c9ca/research/erdos600_same_order_gain_triangle_parity_cut_20261214.md). On connected triangular graphs, **taking the tensor product cannot create an even triangle mark that depends jointly on the factors**. In particular the Brouwer–Haemers powers have no nonzero even marks whatsoever, whereas the very similar vertical-direction-deleted powers have even marks from each coordinate. This does not rule out approximate parity marks or settle unrestricted Erdős #600.

## Exact splitting theorem

For a graph G, let K(G) be the binary vertex labelings whose sum on every triangle is zero. Let G,H be connected, with at least one edge each, and suppose every edge belongs to a triangle. Denote their categorical product by G×H, with edges precisely when both coordinate adjacencies hold. Then
```
K(G×H) = { g(x)+h(y) : g ∈ K(G), h ∈ K(H) },
dim K(G×H)=dim K(G)+dim K(H).
```

For any edge x₁x₂ and any edge y₁y₂ choose triangle completions x₃,y₃. Two triangles in the product pair these coordinates by the identity and by swapping y₁,y₂. Subtracting their equations cancels x₃ paired with y₃ and gives the zero rectangle identity on these four corners. By summing over paths in both connected factor graphs the rectangle identity holds for **all** choices of row and column vertices. Anchoring one row and column now gives f(x,y)=g(x)+h(y).

A triangle in each factor lifts to a triangle, so the triangle sums of g and h must each be constant, with the same value t. Adding t to both labels leaves f unchanged and toggles each triangle sum by t (three is odd). Thus g and h can be chosen in the respective kernels. They are then unique, since a nonzero constant has odd triangle sum. Conversely, each product triangle projects to actual triangles in both factors, so adding kernel words is legal. The product is connected: each factor has an odd closed walk available from each vertex by walking to a triangle and back, and walks can also be lengthened by two, so any two factor paths can be synchronized. Consequently the splitting iterates.

For independent uniform coordinates, if factor words have relative weights a_i, the total relative weight is
```
(1 − ∏_i (1−2a_i))/2.
```
Hence in a homogeneous power of exponent at least two, the best strictly sub-half mark, if present, has weight fraction (1−max(P,N²))/2. Here P is the largest positive imbalance among nonzero base words (or zero if none) and N is the largest absolute value of a negative imbalance (or zero if none). This uses either one positive word or two copies of the largest negative imbalance; adding factors cannot enlarge a positive product. Both candidates are exact, not concentration estimates.

## Affine polar and doily consequences

On an affine ternary line graph with unique pages, triangles are precisely the lines in the selected projective directions d. Work over the scalar extension F₄ with a primitive cube root ω. On a character ω^(a·x), a line sum multiplies by 1+ω^(a·d)+ω^(2a·d), equal to one if a·d=0 and to zero otherwise. The character matrix is invertible by finite orthogonality (the group order is odd in characteristic two), and rank does not change on extending scalars. Therefore the binary dimension counts the dual vectors whose hyperplanes avoid **every** selected direction.

For the [polar direction switch](https://github.com/eliottcassidy2000/math/blob/e70951dee7b11976763dab3077d51ead9d511875/research/ramanujan_erdos600_norm_lift_brouwer_haemers_polar_direction_switch_20261214.md), write the full directions as (0,0,0,1) and (1,x,y,x²+y²). A character with nonzero last coefficient hits zero on some nonvertical direction: complete the square and use that x²+y² takes all three field values. A character with zero last coefficient vanishes on the vertical direction. So the full polar graph has K=0 and **every tensor power has K=0**. This is an independent limitation of the [paid-deletion host](https://github.com/eliottcassidy2000/math/blob/f8c09505914f4c7a3e55dd514d3fcb5abea21086/research/erdos600_brouwer_haemers_tensor_deletion_barrier_20261214.md), beyond its failure of insertion-only repairs.

Delete just the vertical direction. A zero last coefficient with a nonzero x or y coefficient still hits zero, so the only avoiding characters are ±the first-coordinate character. The dimension is exactly two, all three nonzero words have relative weight 2/3 (take two out of the three first-coordinate slices), and the k-fold tensor product has dimension 2k. For k≥2 its smallest nonzero sub-half mark has weight 4/9, from XOR of two such factors. It gives asymptotic gain 2e/25 by the parity formula. This is a different product from synchronizing the tripartite part across all coordinates: the theorem here uses the ordinary categorical graph product.

For the doily KG(6,2), labels can be written f(ij)=a_i+a_j+c with c=Σa_i. Indeed comparison of two matchings on four endpoints (hold the other pair fixed) gives the pair-swap rectangle relation; taking endpoint 6 as an anchor makes f(ij)+f(i6)+f(j6) constant for i,j≠6. Then one triangle equation gives c=Σa_i, and simultaneous complementing every a_i is the only redundancy. Its base weight counts at 0,6,8,10 are respectively 1,10,15,6. Hence every doily tensor power has minimum nonzero weight fraction 2/5 (P=1/5>N²=1/9). Since the asymptotic gain coefficient x(1−2x)/(2(1−x)²) decreases for x≥1/3, no exact mark improves on the known e/9 coefficient in this specific uniform-clone expectation calculation. It is not an upper bound on optimized deterministic cloning or on cap-two repairs.

## Independent replay

```javascript

const mod=x=>(x%3+3)%3;
const V=Array.from({length:81},(_,w)=>Array.from({length:4},(_,i)=>Math.floor(w/3**i)%3));
const ind=x=>x.reduce((s,y,i)=>s+mod(y)*3**i,0);
const dot=(x,y)=>mod(x.reduce((s,z,i)=>s+z*y[i],0));
const D=V.filter(x=>x.some(Boolean)&&mod(x[1]**2+x[2]**2-x[0]*x[3])===0);
function binaryRank(rows){
 let basis=new Map();
 for(let row of rows)for(let j=0;row;j++,row>>=1n)if(row&1n){
   if(basis.has(j))row^=basis.get(j);else{basis.set(j,row);break;}
 }
 return basis.size;
}
function polar(dirs){
 const R=[];
 for(const d of dirs)for(const x of V){
   const line=[0,1,2].map(j=>ind(x.map((z,i)=>z+j*d[i])));
   R.push(line.reduce((w,z)=>w|(1n<<BigInt(z)),0n));
 }
 return [81-binaryRank(R),V.filter(a=>dirs.every(d=>dot(a,d)!==0)).map(ind)];
}
const B=polar(D), L=polar(D.filter(x=>x[0]!==0));
if(D.length!==20||String(B)!=="0,"||String(L)!=="2,1,2")throw Error(JSON.stringify({B,L}));
const U=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)U.push((1<<i)|(1<<j));
let triangles=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)for(let k=j+1;k<15;k++)if((U[i]|U[j]|U[k])===63)triangles.push((1<<i)|(1<<j)|(1<<k));
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
let hist=Object.create(null);
for(let f=0;f<2**15;f++)if(triangles.every(t=>pop(t&f)%2===0))hist[pop(f)]=(hist[pop(f)]??0)+1;
if(JSON.stringify(hist)!=='{"0":1,"6":10,"8":15,"10":6}')throw Error(JSON.stringify(hist));
console.log({B,L,hist});
```

The replay checks the binary rank and the dual avoiding characters independently at order 81, and all 32,768 binary doily labels directly. The tensor theorem is analytic.

## Journal transfers

- [Hyperplane avoidance voltage atlas](https://github.com/eliottcassidy2000/math/blob/8340527a4303d61486f21c38ed545186b6bdec95/05-knowledge/results/lovasz_binary_voltage_hyperplane_extreme_and_matroid_oracle_20261210.md): an avoidance read can retain information that raw coverage loses; here it selects *all* surviving characters, not a random oracle estimate.
- [November ternary mirror path pre-registration](https://github.com/eliottcassidy2000/math/blob/d89a19995b8ac1afbac07aabcd307c7beb3e6d0c/05-knowledge/results/ternary_metagraph_20261109/PREREGISTRATION-2.md): compare paired presentations before testing a parity statistic; in the present proof the swap cancels the same third corner, an exact cancellation rather than a transfer of the archived conjectural predictions.
- [September Collatz character mirror](https://github.com/eliottcassidy2000/math/blob/9289353766d94a48a36e6d7e27090e77b5e9b11c/04-computation/experiments/collatz_three_mirrors_character_spectrum_20260929.py): diagonalize the relevant read, then distinguish zero modes from modes that are only small. In the polar line-sum operator the multiplier vanishes exactly and is never an analytic approximation.

The [marked legality card](https://github.com/eliottcassidy2000/abstract-structures/blob/992fdb914e4195541b24d1f10acb4745113b8660/concepts/joint-switch-legality/README.md) motivates retaining the partner permutation: reading only the diagonal triangle would miss precisely the rectangle relations that force splitting. Next: quantify approximately even words on the zero-kernel polar powers, and look for genuinely nonproduct high-density mechanisms in unrestricted extremizers.
