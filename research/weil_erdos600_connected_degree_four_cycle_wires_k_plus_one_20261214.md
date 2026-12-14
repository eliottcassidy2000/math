# Put one score register in the balance wire: k+1 dyadic sizes at degree four

**Theorem.** A parsimonious multicolored k-Clique reduction uses at most k+1 distinct physical sizes on a connected outerplanar cap-one base of maximum degree four, with even-cycle eligible components. All sizes are powers of two. This saves one size from the [degree-four cycle-wire construction](https://github.com/eliottcassidy2000/math/blob/a7fd313a5456b652d5939b9e43e592ea9d55ae8e/research/erdos600_exact_score_degree_four_cycle_wires_alphabet_k_plus_two_20261214.md); unlike the [star saving](https://github.com/eliottcassidy2000/math/blob/7e3a58fd0a425702e21d6c5194eb8faf9a0462f1/research/weil_erdos600_exact_score_dyadic_alphabet_compressed_clique_20261214.md), it cannot use extra frozen triangles at a degree-four wire vertex. It uses the balance equation as a second observable. This is compact exact-score hardness, not an extremal Erdős #600 result.

## Put one equation into cycle length

Use the prior binary clique registers: local vertex selection, edge incidence and endpoint variance, packed per color. They give d=k rows a_{ij}≥0 with targets T_i in signs x_j∈{−1,+1}; the signed sum Q is known in every valid solution. More generally d can be ceil(k/g) for any fixed grouping g when d≥2, with the explicit leaf/vertex count exponent changed accordingly. Index rows 0 through d−1. Double row 0 (both coefficients and target) so its entries are even. Take an even L exceeding Σ_j a_{0j}+|T₀| and every Σ_i a_{ij}, and at least four.

Construct an even eligible cycle of length L+a_{0j} for each variable j. For row i≥1 there are a_{ij} vertices of size B^(i+1) along this cycle. All remaining cycle vertices have the **existing** filler size B; this count is nonnegative. All cycle edges get one private fixed page of size one. Thus the first row is absent from the high-order multiplicity registers. It is stored in the length:
```
ordinary balance = L Σ_j x_j + Σ_j a_{0j}x_j
```
once the cycle signs are uniform. This exploits the distinction in the [marked computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) between a physical update and the observable used to read it.

## Two pinned ballast cycles, using no new size

Choose W>2Σ_j a_{1j}+2|T₁|. Add two even cycles of lengths ℓ₊,ℓ₋, each at least 2W+4, with length difference ℓ₊−ℓ₋=−LQ−T₀. This even difference is always realizable by adding enough common length. In the first auxiliary cycle put W vertices of size B², and in the second put 2W such vertices; fill the rest with size B. These are marks in the existing first high row, not new sizes.

Join the decorated cycles in a chain using one size-one connector triangle on unused private pages per join, as in the earlier cycle-wire construction. Degrees are at most four and the graph is outerplanar: each page is used by at most one connector and the connectors glue separate pieces at single vertices. Only original page incidences meet movable sites, so the score formula is unchanged. All old base edges have one page, and unit moves keep the compact lift legal at the next cap.

## Read the score first, then the two balance digits

For any balanced ternary move the linear unit-page contribution is zero: the eligible graph is 2-regular. If E is the total eligible edge count, take B to be a sufficiently large power of two, in particular B>2E. Prescribe low score digit E. Every product of eligible endpoint signs must then equal +1, because their sum is in [−E,E]. Hence all cycles have uniform ± signs.

Let C_i be the signed number of sites at size B^(i+1), i=0,…,d−1, with C₀ for the filler size B. Set Y₁=T₁−W and Y_i=T_i for i>1. Prescribe total score
```
E + 2 Σ_{i≥1} (B^(i+1)−B)Y_i.
```
After subtracting E and dividing by two, no-carry decoding (enlarge B to exceed E and all signed target discrepancies) forces C_i=Y_i for i≥1 and C₀=−Σ_{i≥1}Y_i. Row 1 reads Σ_j a_{1j}x_j + W z₊+2W z₋. The W term is separated from all ordinary discrepancies by its size. To get the marked value −W requires z₊=+1, z₋=−1, so the ordinary first high row is exactly T₁. The other high rows are already exact.

Now balance, after subtracting the two pinned lengths, is
```
L(Σ_j x_j−Q) + (Σ_j a_{0j}x_j−T₀)=0.
```
The second parenthesis has magnitude strictly below L. Both parentheses must vanish, recovering the missing row without another size. Conversely a clique fixes all ordinary signs, the two ballast signs, balance and the target score. There is one lift move per clique.

The sizes are 1,B,…,B^d, so there are d+1. All lengths and marks are polynomial in the explicit source size with exponent depending only on the chosen fixed grouping. The argument does not pack all rows into an exponentially expanded cycle while claiming a fixed polynomial exponent.

## Algebraic replay

On 119 synthetic three-row systems this checks every ordinary ± assignment and every ballast sign pair against the full balanced physical score after the low-digit cycle lock.
```javascript
for(let n=1;n<=7;n++)for(let a=0;a<17;a++){
 const A=Array.from({length:n},(_,j)=>[2*((a+3*j)%5),(a+7*j)%11,(a*a+5*j)%13]);
 const pick=j=>(a>>j&1)?1:-1;
 const Q=A.reduce((s,_,j)=>s+pick(j),0);
 const T=[0,1,2].map(i=>A.reduce((s,r,j)=>s+r[i]*pick(j),0));
 const U=A.reduce((s,r)=>s+r[1],0), W=2*U+1;
 const L=2*(4+Math.abs(T[0])+A.flat().reduce((a,b)=>a+b,0));
 const len=A.map(r=>L+r[0]);
 const diff=-L*Q-T[0], lp=4*W+Math.abs(diff)+Math.max(0,diff)+4, lm=lp-diff;
 const E=len.reduce((s,x)=>s+x,0)+lp+lm;
 let B=2n;while(B<=BigInt(100*(1+E)))B*=2n;
 const target=BigInt(E)+2n*(BigInt(T[1]-W)*(B**2n-B)+BigInt(T[2])*(B**3n-B));
 for(let b=0;b<2**n;b++)for(const z1 of [-1,1])for(const z2 of [-1,1]){
  const Z=[0,z1*W+z2*2*W,0], X=[];
  let bal=z1*lp+z2*lm;
  for(let j=0;j<n;j++){
   const x=b>>j&1?1:-1; X.push(x);
   bal+=x*len[j]; Z[1]+=x*A[j][1]; Z[2]+=x*A[j][2];
  }
  Z[0]=bal-Z[1]-Z[2];
  const score=BigInt(E)+2n*(BigInt(Z[0])*B+BigInt(Z[1])*B**2n+BigInt(Z[2])*B**3n);
  const expected=z1===1&&z2===-1&&X.reduce((a,b)=>a+b,0)===Q&&T.every((t,i)=>A.reduce((s,r,j)=>s+r[i]*X[j],0)===t);
  if((bal===0&&score===target)!==expected)throw [n,a,b,z1,z2];
 }
}
```
