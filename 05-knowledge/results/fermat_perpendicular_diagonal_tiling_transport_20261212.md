# Two tournament tilings, perpendicular diagonals, and a registered product calculus

**Status:** exact finite dictionary for marked Hamilton-spine tilings. Unmarked tournament classes, matrix algebra over a field, and semilinear shtuka data are not identified.

## 1. Why the two sizes are n+1 and n+2

Order matrix ports 1,…,n. In a tournament on n+1 vertices fix the directed Hamilton spine 1→2→…→n+1. Its other arcs are precisely the chords (i,j+1) with 1≤i<j≤n. Record each chord as one bit using the same orientation convention. One such tiling is exactly the strict upper triangle. An independent one, read through transpose, is the strict lower triangle. Thus a binary n-square with its main diagonal removed is exactly an ordered pair of these marked tilings. This agrees with [the strict triangular multiplication chart](https://github.com/eliottcassidy2000/math/commit/4ccf6bedd07d8657238a94e1825db3be44105cca); neither tiling is a whole unmarked isomorphism class.

For inclusive upper-triangle data use a spine on n+2 vertices and send (i,j), i≤j, to the chord (i,j+2). Read the inclusive lower triangle through transpose. The two tilings have exactly n common measurements, the chords (i,i+2) standing for the diagonal. A matrix is a pair of inclusive tilings **agreeing** on those n bits, not two independent inclusive tilings. This is an exact gluing over the common bit register. Forgetting the register leaves 2^n lifts of every fixed strict pair.

This has a different meaning from the two-bank tournament chart or a literal two-tip amalgamation. The same array can appear in those models, but a single edge flip in one does not identify the corresponding unmarked metagraph vertices.

## 2. Geometry and multiplication: contract only the named middle ports

Treat a matrix as weighted arrows between two ordered copies of the port set. Placing these matrices on a sequence of banks turns a product entry into the sum of weights of directed paths following those banks. Identification of the two copies of the middle port, not simply their cardinality, is what performs multiplication. Over F₂ the answer is a binary path parity; over the integers it is a path count (not usually another binary tiling). This is the same literal three-index geometry as the [OpenAI multiplication tensor](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex). No rank claim is needed for the dictionary.

Let J reverse the port order, r(i)=n+1−i. Multiplying a matrix by J on the right reflects its columns, turning the perpendicular diagonal i+j=n+1 into the reflexive diagonal in the new output frame. The same two chart constructions thus work in the reflected frame. The **transport rule** distinguishes a change of coordinates from a new operation:
```
(AJ)(JB) = AB,                    (AJ)B = AJB.
```
So reflecting both adjoining frames preserves the product. Reflecting only one inserts J at the seam. Strict anti-triangular matrices close under X⋆Y=XJY, not generally under ordinary multiplication. In fact X↦XJ identifies ⋆ with the usual upper-triangular product, and J is the unit on the inclusive anti-triangular algebra. In width three, E₂₁ and E₁₂ are strict anti-triangular but their ordinary product E₂₂ sits on the perpendicular diagonal. This explicitly separates crossing the seam from changing the coordinates on it.

For a fixed matrix, the two strict *pairs* of tilings, one in each frame, recover every entry for even n: an entry omitted by one pair is included in the other. For odd n≥3 exactly the common central entry is missing, and it can affect an off-diagonal output already in one product: multiply on the right by E_(c,k) for c the center and k≠c. So the last bit is a true missing boundary datum, not an unobservable loop.

## 3. Topology of the two diagonals and its integral meaning

Regard each diagonal as a perfect matching between row ports and column ports. The union of two such matchings (count a common edge twice if keeping colors) is a union of alternating cycles. Contract the ordinary matching: the remaining edges give the relative permutation. For perpendicular versus reflexive this is reversal, with r=floor(n/2) four-cycles before contraction and one common center edge exactly for odd n. For arbitrary matching frames σ and τ this gives the cycles of σ⁻¹τ. Thus the superposition graph measures relative holonomy, not a new variable per drawn crossing. The cyclic return formulas of the [marked tensor dictionary](fermat_tournament_tensor_cyclic_seam_valuations_20261212.md) apply once those cycles really are taken as the return.

Write a_i for columns of A and b_i for rows of B. Each four-cycle yields precisely one elementary contrast:
```
AB−AJB = sum_{i<r(i)} (a_i−a_{r(i)})(b_i−b_{r(i)}).
```
This follows by comparing the two matchings on that pair; the product on the right is an outer product. One global reversal reads the sum of these contrasts. If the mirror pairs can be switched independently, the whole family is an affine cube **at the level of universal bilinear maps**. It needs and admits exactly r+1 linear alignment reads: no switch and each single switch. The r differences are independent in the permutation-matrix space by their disjoint supports; specializing A=B=I shows no universal linear relation, and choosing invertible zero-diagonal permutation charts gives the same lower bound even with frozen diagonal zero when n≥2. For particular A and B the images may collapse; this is not a claim of a cube in the unmarked metagraph.

When 2 is invertible the two global reads recover the symmetric and alternating middle channels by the projectors (I+J)/2 and (I−J)/2. Over integers these channels generate an index-2^r sublattice, with cokernel (Z/2)^r: each pair has basis (1,1),(1,−1) and determinant −2. Equivalently one dyadic bit per mirror pair is a gluing condition if separately storing the two channels. Modulo 2, I−J has rank r, squares to zero, and ker(I−J)/im(I−J) is zero for even n and one-dimensional for odd n, represented by the central port. The lost centre in the two strict scans and the central class in this mod-two seam complex therefore count the same fixed point, for distinct reasons. They do not imply that characteristic two splits into symmetric and alternating pieces.

## 4. Arbitrary diagonals: synchronized versus independent cycling

For any relative permutation P with cycle lengths ℓ_i, suppose allowed seam changes are only the synchronized powers P^k. Then the fewest aligned products needed to linearly synthesize every A P^k B **universally** is
```
D = deg lcm_i(t^ℓ_i−1) = sum_{d | some ℓ_i} φ(d),
```
over the integers and over every field. Take the first D successive powers. A cycle block is the companion representation of t^ℓ−1, so its minimal polynomial is exactly this polynomial in every characteristic; the direct sum takes the lcm. In characteristic p, group by prime-to-p cyclotomic order d. If p^a d is the largest p-height in the divisor set for that d, then every lower height occurs and the reductions of the integer factors contribute total multiplicity 1+φ(p)+…+φ(p^a)=p^a to each primitive dth root. This is exactly the lcm of the reduced cycle polynomials. Thus no extra prime-specific linear alignment read is needed. The integer polynomial gives the recurrence, and the powers are independent even mod every prime, so their integral span is primitive. Specializing A=B=I establishes the universal lower bound. The count is a linear span dimension, not the number of distinct seam states.

If instead cycles can be rotated **independently**, the exact linear budget for the family is 1+Σ_i(ℓ_i−1). For each cycle use its shift differences from zero shift; these have disjoint blocks for distinct cycles and independent entries in one row within a block. Add the shared all-zero-shift product. Two three-cycles, for instance, cost three synchronized reads versus five independent-rotation reads. This shows what extra control a second diagonal can give: not more matrix cells by itself, but an explicit group of admissible registrations and a way to measure its cost.

For the absolute-shtuka direction, a useful finite invariant must distinguish diagonal adjacency, choice of relative matching, and the coefficient trace under actual semilinearity. Our cycle lattice is primitive before contraction, but multiplying by an integral chart can introduce a nonprimitive image; and fixed Frobenius orbit counts can become relative traces as in the [ramified continuation test](fermat_semilinear_tensor_trace_different_state_20261212.md). These are local consistency tests, not a global construction or a proof of a complexity exponent.

## 5. A graph calculus, and the first obstruction to making the frames global

There is a common model for the operations on nonnegative integer matrices: a finite set of weighted arrows from a named row bank to a named column bank, with the entry being the cardinality of its fiber. Binary matrices have at most one arrow in each fiber. Using actual finite sets before taking cardinalities makes the registration explicit.

| Matrix operation | Geometric/graph operation |
|---|---|
| addition | disjoint union of arrows over the same outer ports |
| transpose | reverse the two projections |
| entrywise product | pair two arrows with both outer endpoints equal |
| matrix product | pair two arrows whose named middle endpoint agrees |
| Kronecker product | Cartesian product with the two sets of ports kept independent |
| trace | join the equal outer endpoints before counting |
| reflected trace | join via r instead; tr(AJ) is the sum of the anti-diagonal entries |

This is the graph calculus of finite correspondences: composition is a fiber product over the seam. Triple products are canonically associative because both orders count the same triples of arrows. The zero/one chart is not closed under integer composition, and discarding the diagonal breaks this fiber-product interpretation if later paths can use the lost returns. Over a field one instead takes the same sums and products as weights.

For a whole diagram of chart overlaps, put a matching permutation on each oriented edge, with inverse on the reversed edge. A change of port frames acts at the two endpoints; the product along a closed walk is changed by conjugation at the basepoint. Trivialize along any spanning tree. A single global register then exists **exactly when** every fundamental loop has identity holonomy. Even separate closed-loop characteristic polynomials do not suffice to determine the entire diagram: on three ports, the two-loop data ((12),(12)) and ((12),(23)) have the same characteristic polynomials on the individual loops. Their composite transports are respectively identity and a three-cycle. This is a finite reason to compare common products and not just separate return spectra. The relative diagonal is the first nontrivial loop of this kind; a shtuka comparison would still need actual arithmetic transition maps and coherence under refinement.

## Exact replay

The following checks 1,920 marked chart round trips, 480 matrix product/contrast comparisons, and 1,084 modular power-register ranks over four primes and all cycle partitions through size twelve. These finite tests corroborate but are not needed for the proofs.

```js
const rng=(m)=>((seed=Math.imul(seed,1664525)+1013904223|0)>>>0)%m;let seed=111;
const arr=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const mat=(n,f)=>arr(n,i=>arr(n,j=>f(i,j)));
const mul=(A,B)=>A.map(a=>B[0].map((_,i)=>a.reduce((s,x,j)=>s+x*B[j][i],0)));
const add=(A,B,c=1)=>A.map((a,i)=>a.map((x,j)=>x+c*B[i][j]));
const eq=(A,B)=>JSON.stringify(A)===JSON.stringify(B);
let charts=0,products=0;
for(let n=1;n<=16;n++){
 function encode(closed,A){
  let T=new Map();
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i<j||(closed&&i===j)){
   const k=i+","+(j+1+Number(closed));
   if(T.has(k))throw Error("injectivity");
   T.set(k,A[i][j]);
  }
  return T;
 }
 const J=mat(n,(i,j)=>Number(i+j===n-1));
 for(let t=0;t<30;t++){
  const A=mat(n,()=>rng(2)),B=mat(n,()=>rng(2));
  for(const H of [A,mul(A,J)])for(const closed of [false,true]){
   const T=encode(closed,H), U=encode(closed,mat(n,(i,j)=>H[j][i]));
   if(T.size+U.size!==n*(n-1)+2*n*Number(closed))throw Error("charts");
   let i,j;for(i=0;i<n;i++)for(j=0;j<n;j++)if((i!==j||closed)&&(i<=j?T.get(i+","+(j+1+Number(closed))):U.get(j+","+(i+1+Number(closed))))!==H[i][j])throw Error("chart");
   charts++;
  }
  const C=mul(A,B),D=mul(mul(A,J),B);
  let sum=mat(n,()=>0);
  for(let p=0;p<Math.floor(n/2);p++){
   let q=n-1-p;
   sum=add(sum,mat(n,(i,j)=>(A[i][p]-A[i][q])*(B[p][j]-B[q][j])));
  }
  if(!eq(add(C,D,-1),sum)||!eq(mul(mul(A,J),mul(J,B)),C))throw Error("phase");
  products++;
 }
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const phi=n=>arr(n,i=>gcd(i+1,n)===1?1:0).reduce((a,b)=>a+b,0);
function *parts(n,a=1){if(!n)yield [];for(let i=a;i<=n;i++)for(const P of parts(n-i,i))yield [i,...P];}
const mod=(x,p)=>(x%p+p)%p;
function rank(V,p){
 let j=0;
 for(let k=0;k<V[0].length;k++){
  const t=V.findIndex((r,i)=>i>=j&&r[k]!==0);
  if(t<0)continue;
  [V[j],V[t]]=[V[t],V[j]];
  let u=1;while(V[j][k]*u%p!==1)u++;
  for(let i=j+1;i<V.length;i++)if(V[i][k]){
   const h=V[i][k]*u;for(let a=k;a<V[i].length;a++)V[i][a]=mod(V[i][a]-h*V[j][a],p);
  }
  j++;
 }
 return j;
}
let dims=0;
for(let n=1;n<=12;n++)for(const P of parts(n)){
 const ds=new Set(P.flatMap(l=>arr(l,k=>k+1).filter(k=>l%k===0)));
 const expected=[...ds].reduce((a,b)=>a+phi(b),0), O=P.reduce(lcm,1);
 const V=arr(O,t=>P.flatMap(l=>arr(l,i=>Number(i===t%l))));
 for(const p of [2,3,5,7]){
  if(rank(V.map(x=>x.slice()),p)!==expected||rank(V.slice(0,expected).map(x=>x.slice()),p)!==expected)throw Error("power");
  dims++;
 }
}
console.log({charts,products,dims});
```
