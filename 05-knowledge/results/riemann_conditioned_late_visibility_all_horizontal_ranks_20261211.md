# The late-digit visibility scale in every horizontal rank

The [rank-two visibility theorem](hadamard_conditioned_polarized_short_configuration_tv_20261211.md) extends to every horizontal rank r≥2. For fixed p the transition scale is p^(−a/r), rather than p^(−a/2) in all ranks. Both sides can be bounded without a detailed real shape law. We also count how often several Smith directions survive to a deep digit.

Let S be Haar symmetric over Z_p, Γ=S^(-1)Z_p^r∩Z[1/p]^r and Γ_a=Γ∩p^(−a)Z^r. Write E_a for Γ≠Γ_a, and V_t for the event that a vector in Γ outside the old grid has norm at most t. The total variation between the two laws of the entire marked vector set at radius t is exactly P(V_t): truncation is intersection with the old grid, and observing an outside-grid vector witnesses every disagreement.

Uniformly in p and a, with Z=t^r p^(a+1), the conditional probabilities satisfy
```
P(V_t | E_a) ≪_r Z (1 + log^+(1/Z)),
P(not V_t | E_a) ≪_r t^(−r) p^(−a).
```
For t≥√r/2 there is exact equality between the total variation and P(E_a), since one can center every coset modulo Z^r. For fixed p, below and above t on the scale p^(−a/r) the conditional visibility tends to zero and one, respectively. These statements concern the whole marked configuration, not the shortest length alone.

## Small-radius side: use only the determinant-tail budget

The [Schur-complement tail bound](riemann_critical_haar_symmetric_exact_truncation_and_det_tail_20261211.md) gives P(sum of Smith exponents ≥N)≤2p^(−N). Also P(E_a)≥c_r p^(−a−1) uniformly in p: require a fixed leading (r−1)-block to be invertible mod p (the symmetric nonsingular probability is bounded below in fixed rank), then use the independent uniform last scalar Schur complement. Consequently the conditional excess of the sum above a+1 has tail ≪_r p^(−B) at excess B≥0.

Now condition on a Smith profile (k_1,…,k_r), and write K=Σk_i and M=max k_i. Haar congruence invariance makes Γ uniform on lattices of that profile. At an exact denominator p^c (a<c≤M), membership of a given primitive numerator has probability at most
```
p^(Σ_i min(k_i,c)) / [(1−p^(−r)) p^(rc)] .
```
Indeed the numerator is uniform among primitive vectors mod p^c, and the numerator's potential membership elements lie among the p^(Σ min(k_i,c)) elements killed by p^c in Γ/Z^r. There are O_r(t^r p^(rc)) possible numerator vectors in the ball, including none if tp^c<1. As c increases to M, Σ min(k_i,c) increases by at least one at each step. Summing the geometric bound gives P(V_t | profile)≤min(1,C_r t^r p^K). Average against the geometric conditional determinant excess. Summing below and above B≈log_p(1/Z) yields the first displayed bound. No planar nonoverlap is needed for this upper bound.

## Large-radius side: translate one outside coset

Conditional on E_a, Γ_a/Z^r contains an order-p^a cyclic subgroup. Choose one uniformly within Γ_a; GL_r(Z_p) invariance makes its generator, up to units, a uniform primitive vector mod p^a. Write N_a for the Euclidean dual of Γ_a. A given nonzero integer vector z of p-content v belongs to N_a with probability at most (1−p^(−r))⁻¹ p^(v−a): it must annihilate this generator (for v≥a the bound is trivial). Among vectors of norm at most R, summing p^v is O_r(R^r), by summing over divisibility p^j and using Σ_j p^(−(r−1)j)<∞. Thus P(λ_1(N_a)≤R | E_a)≪_r R^r p^(−a).

The [Euclidean covering-radius transference bound](https://link.springer.com/content/pdf/10.1007/BF02574039.pdf) gives ρ(Γ_a)≪_r 1/λ_1(N_a). When this covering radius is at most t, a representative of any new coset can be brought within t by subtracting an old lattice vector, without putting it in the old grid. This proves the second bound.

## Several late directions are much rarer

For each 1≤j≤r, the probability at least j Smith exponents are ≥N is comparable, with rank-only constants, to p^(−N j(j+1)/2). For the lower bound take a fixed nonsingular leading (r−j)-block mod p and require every entry of its symmetric j-by-j Schur complement to vanish mod p^N. For the upper bound the nullity chain from the [tail recurrence](riemann_critical_haar_symmetric_exact_truncation_and_det_tail_20261211.md) must stay ≥j for N steps. Starting at j it stays there with probability p^(−j(j+1)/2) per step. At size h>j its self term is p^(−h(h+1)/2), and every transition to k≥j has probability O_r(p^(−k(k+1)/2)), by the finite-field nullity count. Induction in h and N, normalizing each step by p^(j(j+1)/2), gives a bounded geometric recurrence. In particular the conditional chance of two late directions given any late direction is O_r(p^(−2(a+1))). The proof of the visibility scale does not require discarding these rare profiles.

## Finite replay

Count the minimum norm of a primitive numerator directly at the first omitted depth in four finite cases. This is the first omitted layer, not a replay of the infinite crossover.

```js
console.log((function(){
function visible(p,r,a){
 const q=p**(a+1),I=[],V=[];
 for(let i=0;i<r;i++)for(let j=i;j<r;j++)I.push([i,j]);
 for(let k=0;k<q**r;k++){
  let x=k,w=[];
  for(let j=0;j<r;j++){const y=x%q;x=(x-y)/q;w.push(y>q/2?y-q:y);}
  if(w.some(y=>y%p))V.push([w.reduce((s,y)=>s+y*y,0),w]);
 }
 V.sort((a,b)=>a[0]-b[0]);
 const M=Array.from({length:r},()=>Array(r).fill(0)),counts={};
 for(let k=0;k<q**I.length;k++){
  let x=k;for(const [i,j] of I){M[i][j]=M[j][i]=x%q;x=(x-x%q)/q;}
  const first=V.find(([,v])=>M.every(row=>row.reduce((s,z,j)=>s+z*v[j],0)%q===0));
  if(first)counts[first[0]]=(counts[first[0]]??0)+1;
 }
 const total=q**I.length,late=Object.values(counts).reduce((s,x)=>s+x,0);
 if(Object.keys(counts).some(x=>4*+x>r*q*q))throw Error("radius");
 if(r===2&&late*p**(a+1)!==total)throw Error("exact late tail");
 return {p,r,a,total,late,counts};
}
return [visible(2,2,1),visible(2,3,1),visible(3,2,1),visible(2,2,2)];
})());
```
