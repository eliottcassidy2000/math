# Erdős #25: natural density with overlapping reciprocal-summable prime links

Consider one forbidden class per selected modulus m, active from any finite Tₘ≥m. Fix a finite core of primes. Let F be the family of nonempty outside-prime supports of the selected moduli. Suppose the support sizes are bounded by k and that the **weighted links** satisfy
```
L = sup over nonempty I of  Σ_(S∈F: S⊇I) ∏_(p∈S minus I) 1/(p−1)  < ∞.
```
All outside exponents may grow. If core powers divide one fixed integer, the survivor set has natural density, equal to its profinite Haar mass. Unbounded core powers are allowed under the [same null-tail condition as for disjoint packets](https://github.com/eliottcassidy2000/math/blob/62593754d2021b18dffa8249b5a9350ded9c32ca/research/erdos25_natural_density_disjoint_prime_packets.md#unbounded-core-powers-with-polynomial-root-marks), in particular when every row is labeled by a root of one of finitely many fixed nonzero polynomials. No restriction on individual residues is needed with bounded core powers.

For supports of size ≤2, it suffices that the outside-prime graph satisfy **supₚ Σ_(q∼p) 1/(q−1)<∞**. Degrees may be unbounded or infinite and cycles are allowed. The result does not require disjoint prime packets, finite arboricity, or bounded exponents. It does not settle unrestricted #25.

## The covariance bound, with no independence assumption on intersecting supports

Suppose the core parts divide B. Freeze the stratum n≡c mod B. A compatible row becomes one class modulo its outside part u, in the integer variable (n−c)/B. Each u has at most τ(B) row occurrences. A pure-core hit makes this whole stratum eventually forbidden, so treat it separately. For any finite other-row set let Z count Haar hits and W=E Z=Σ_rows 1/u.

If two outside supports are disjoint their covariance is zero by CRT. For an overlapping pair of compatible classes the joint mass is exactly
```
1/lcm(u,v) = (uv)^(-1/2) ∏_p p^(-|e_p−f_p|/2).
```
For incompatible classes it vanishes. Let x_u be the number of occurrences of u divided by √u. Then Σ x_u²≤τ(B)W. Fix a possible exact intersection I≠∅. In the product kernel, every coordinate outside I on one side contributes just p^(−e_p/2); it is *not* a joint Markov term. Put
```
Y_I(e_I) = Σ_(u: supp(u)⊇I and fixed e_I) x_u ∏_(p∈supp(u) minus I) p^(-e_p/2).
```
By Cauchy–Schwarz, summing squares of the outside weights over all positive exponents gives exactly the link bound, since Σ_(j≥1)p^(−j)=1/(p−1). Thus
```
||Y_I||² ≤ L Σ_(u: supp(u)⊇I) x_u².
```
On the common coordinates the remaining kernel is the product Toeplitz kernel K_I(e,f)=∏_(p∈I)p^(−|e_p−f_p|/2). Its ℓ² operator norm is at most its convolution ℓ¹ mass, bounded by K_k=((1+1/√2)/(1−1/√2))^k. The actual pairs with exact intersection I have total joint mass at most ⟨Y_I,K_IY_I⟩, because the latter adds only nonnegative terms. Summing over I charges any one x_u² at most 2^k−1 times. This proves
```
Var Z ≤ K_k L (2^k−1) τ(B) W.
```
This pays for arbitrary overlap cycles directly, rather than treating a conditional CRT product as independent when it is not. It is the ℓ² version of the [local packet kernel](https://github.com/eliottcassidy2000/math/blob/62593754d2021b18dffa8249b5a9350ded9c32ca/research/erdos25_natural_density_disjoint_prime_packets.md#one-packet-a-second-moment-uniform-in-all-exponents), with the two copies of the outside factor supplied by Cauchy–Schwarz. The [shared-face atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/457a05e52320fe1773de53e64b7095b9f52f11c1/abstract-concepts/erdos25-full-body-activation-private-tags.md) similarly keeps the common address before conditioning.

## Density and delayed tails

If W for finite prefixes grows without bound, Chebyshev gives Haar probability of no prefix hit at most const/W. A fixed finite prefix differs from its periodic version only finitely, so the full survivor has natural density zero in that stratum. Otherwise Σ_rows 1/u converges. For any tail, a row active through X has u≤m≤X and removes at most X/(Bu)+1 integers from the stratum. Hence the union of tail hits through X has total normalized cost at most (1+1/B)Σ_tail 1/u. Approximation by finite periodic prefixes gives the Haar value as natural density. Average over core strata. For unbounded core powers, truncate at depth j: discarded polynomial-root hits lie in a finite union of periodic p-adic root neighborhoods of measure tending to zero, so truncated densities squeeze the answer.

## A genuinely overlapping arithmetic example

Use all supporting pairs p<q<p² of outside primes, even with all mixed exponents and arbitrary labels. For each p its neighbors lie between √p and p². Mertens' prime-reciprocal estimate gives a uniform bound on their sum of 1/(q−1). The support graph has cliques of unbounded size (take all primes in [X,2X]) and a single infinite connected tail (consecutive large primes are linked by Bertrand's bound). It is not a finite union of forests and cannot be assigned to disjoint packets obeying the earlier kernel condition after discarding a finite core. Yet the row reciprocal sum already diverges for the squarefree pairs: for large p, Σ_(p<q<p²)1/q tends to log 2. Thus convergence of row weights alone does not explain the resulting density zero on compatible strata.

## Finite replay

A triangle of outside primes with mixed exponents and repeated core factors is checked against a full-period covariance count in sixteen strata.

```js
const primes=[3,5,7],B=2,P=22050;
const us=[3,9,5,25,7,49,15,63,245,35,175,21,45,525,441];
const gcd=(a,b)=>b?gcd(b,a%b):a, norm=(a,n)=>(a%n+n)%n;
const C=((1+1/Math.sqrt(3))/(1-1/Math.sqrt(3)))**2;
let checked=0;
for(let seed=0;seed<8;seed++)for(let c=0;c<B;c++){
 const rows=[];
 for(const u of us)for(const d of [1,2]){
  const m=d*u, r=(m*m+seed*31+u)%m;
  if(norm(c-r,d)!==0)continue;
  let h=0;while(norm(c+B*h-r,u))h++;
  rows.push([u,h]);
 }
 let E=0,E2=0, outside=P/B;
 for(let n=0;n<outside;n++){
  const z=rows.reduce((w,[u,h])=>w+Number(norm(n-h,u)===0),0);
  E+=z;E2+=z*z;
 }
 const W=rows.reduce((w,[u])=>w+1/u,0);
 let J=0;for(const [u,h] of rows)for(const [v,k] of rows){
  const g=gcd(u,v);if(norm(h-k,g)===0)J+=g/(u*v);
 }
 if(Math.abs(E/outside-W)>1e-10||Math.abs(E2/outside-J)>1e-10)throw Error("CRT variance");
 if(J-W**2>2*C*3*2*W+1e-10)throw Error("operator bound");
 checked++;
}
if(checked!==16)throw Error("cases");
```
