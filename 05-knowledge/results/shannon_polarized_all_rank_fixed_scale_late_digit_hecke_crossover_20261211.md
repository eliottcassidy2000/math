# Flagged Hecke crossover and the small-radius logarithm in every horizontal rank

The [rank-two marked Hecke crossover](shannon_polarized_rank_two_fixed_scale_late_digit_hecke_crossover_20261211.md) extends to arbitrary fixed horizontal rank r≥2. In higher rank, retaining just the successive minima is not necessary for the formula: the exact local test uses the Smith form of the span of the real short vectors. This resolves a fixed-scale question for the [critical horizontal chart](https://github.com/eliottcassidy2000/math/commit/c68aeabd8d4c29c4aa32fc62303d1ec1abf3d19f), not global arithmetic transport.

Let S be Haar symmetric over Z_p in rank r. Put Γ=S⁻¹ Z_p^r ∩ Z[1/p]^r, Γ_a=Γ∩p^(−a)Z^r. Condition on a late digit Γ≠Γ_a, and ask if there is a vector outside Γ_a in the Euclidean ball of radius s p^(−a/r).

## The lower profile freezes under a tilted nullity chain

At each p-adic digit, the active size d changes to the nullity k of a uniform symmetric d-by-d matrix mod p. Denote this transition by P_d(k). The block Schur complement leaves an independent Haar symmetric matrix on the kernel after division by p: choose a nonsingular complementary block lifting the residual form, then translate the unrestricted lower block by its Schur correction. This argument also works in characteristic two. Start at r and let T be the first number of digit readings after which the active rank is one, taking T=∞ if it first goes to zero. If T<∞, let j=(j₁,…,j_(r−1)) be the lower Smith exponents already completed by then. Set

    C_r = E[p^T ; T<∞],
    ν_r(j) = E[p^T ; T<∞, lower profile j] / C_r.

Conditional on surviving a+1 digits, a fixed history hitting 1 at T has its probability multiplied by p^(−(a+1−T)). The histories still at size ≥2 after a+1 digits have probability O_r((a+1)^r p^(−3a)): there are at most r strict decreases and a holding probability ≤p⁻³ in all states ≥2. Thus the total survival is C_r p^(−a−1)(1+o(1)), the lower profile converges to ν_r, and the sole late exponent b=a+1+B has independent overshoot with P(B=k)=(1−p⁻¹)p^(-k). Convergence of the finite-profile mixture follows directly from these probabilities and the finite moment C_r.

The local law is completely explicit. The P_d(k) are obtainable by selecting the kernel k-plane and counting nonsingular symmetric forms on its quotient. Put C₀=F₀=0 and C₁=F₁=1. If F_d=E[p^(T+Σj_i); T<∞], the recurrences are

    C_d = p Σ_(k=1..d) P_d(k) C_k,
    F_d = Σ_(k=1..d) p^k P_d(k) F_k.

The second factor reflects the reading spent and the k−1 lower exponents advanced. The self terms are strictly below 1 for d≥2. Also E_(ν_r)[p^(Σj_i)(1+Σj_i)]<∞: on a holding step at size d≥2 the combined tilt has factor p^d p^(−d(d+1)/2)<1. A polynomial factor in total length is therefore harmless.

## A fixed cyclic flag over the real shape

For fixed j,B and large a, let m=B+1 and D be the determinant-one normalization of diag(p^(-b),p^(-j₁),…,p^(-j_(r−1))). Conditional on the profile, the marked pair after scaling is uniform on the finite family

    (Z^r Dγ, S₀ Dγ),    γ∈SL_r(Z),    S₀=p^m Z × Z^(r−1).

Indeed congruence invariance makes all lattices of the profile equally likely, and the older sublattice is the intersection with the old grid. Reduction from SL_r(Z) is onto at the finite level, and it acts transitively since the diagonal coordinate profile has stabilizers of every unit determinant. Let H be the stabilizer of S₀ in SL_r(Z), projectively. The marked orbit H D SL_r(Z) injects into the unmarked one: whenever DγD⁻¹ is integral, its entries below the first entry in column 1 are divisible by p^m because b−j_i≥m. The unmarked orbit size grows at least p^(b−j₁), by varying the first-to-second elementary shear. The marked set is a union of at most [SL_r(Z):H] H-double-coset orbits, each of growing degree. Apply [Eskin–Oh equidistribution](https://gauss.math.yale.edu/~ho2/doc/erghecke.pdf) to H in PGL_r(R)^+, using the rational projective class of D. It gives Haar on the **flagged** real lattice space: a Haar unimodular lattice Λ and a conditionally uniform cyclic index-p^m sublattice Λ₀. Thus the finite profile is not averaged away.

For a fixed Λ and radius R, let M_R be the integer span inside Λ of its vectors of length at most R. Take its Smith list σ₁,…,σ_r in Λ, padding with zero entries, and put e_i=min(m,v_p(σ_i)), using e_i=m for zero. A uniform Λ₀ is the kernel of a uniform surjection Λ→Z/p^m. In Smith coordinates, the number of covectors annihilating M_R is p^(Σe_i); among them the non-surjective covectors number p^(Σe_i−#{i:e_i=m}). Therefore the conditional probability of no new short vector is exactly

    A_(p,m)(Λ,R) =
       [p^(Σe_i)−p^(Σe_i−#{i:e_i=m})] / [p^(mr)−p^((m−1)r)].

No saturation of M_R is assumed. It matters whether short vectors generate a primitive sublattice, not just how many independent short vectors there are.

The full fixed-s crossover is consequently

    V_(p,r)(s) = Σ_j ν_r(j) Σ_(B≥0) (1−p⁻¹)p^(−B)
       · [1−E_Haar A_(p,B+1)(Λ, s·p^((Σj_i+B+1)/r))].

There is no joint independence assumption between the real short vectors. Norm-threshold boundaries have Haar measure zero. The finite-profile limits and the geometric/tilted tails justify summation. At r=2 this recovers the two-successive-minima formula, as a reduced pair is a basis.

## Small-radius constant

For r≥3 let κ_r=vol(B_r)/(2ζ(r)). The expected number of primitive directions modulo sign below R in a Haar lattice is κ_r R^r by Siegel's mean formula. A fixed primitive direction is in the cyclic mark with probability p^(−m)(1−p^(−(r−1)))/(1−p^(−r)). Two different primitive directions are real-linearly independent. The independent-pair term in [Rogers' mean value formula](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5823-11511_2006_Article_BF02392493.pdf) bounds their second factorial moment by O_r(R^(2r)). Thus the one-direction approximation for the visibility probability has uniform error O_r(R^(2r)), including after marking.

For a fixed lower profile put x=s^r p^(Σj_i). The linear term contributes the same amount at each overshoot with xp^(B+1)≤1. The corrections from marking, second moments, and the larger overshoots total O_(p,r)(x). Average over ν_r and use its finite weighted first moment in Σj_i. We obtain

    V_(p,r)(s) =
       κ_r (p−1) (F_r/C_r) s^r log_p(s^(−r)) + O_(p,r)(s^r).

At r=2 the same formula follows from the area bound instead of the Rogers pair estimate, giving F₂/C₂=1+p⁻¹. At p=2, F₃/C₃=31/20 and F₄/C₄=93/56. The arithmetic log coefficient therefore varies with rank even though the overshoot remains geometric.

## Finite replay

290 exact surjective-covector counts and full symmetric-matrix nullity censuses at p=2,3 and r=2,3,4. The Hecke convergence is proved separately.

```js
function check(ok){if(!ok)throw Error("flagged all-rank formula");}
let covectorChecks=0;
for(const p of [2,3])for(let r=2;r<=4;r++)for(let m=1;m<=2;m++){
 const q=p**m;
 for(let v=0;v<(m+1)**r;v++){
  let x=v;const e=Array.from({length:r},()=>{const y=x%(m+1);x=Math.floor(x/(m+1));return y;});
  const s=e.reduce((a,b)=>a+b,0),z=e.filter(i=>i===m).length;
  let count=0;
  for(let t=0;t<q**r;t++){
   let a=t,prim=false,zero=true;
   for(let i=0;i<r;i++){
    const y=a%q;a=Math.floor(a/q);prim||=y%p!==0;zero&&=y%p**(m-e[i])===0;
   }
   if(prim&&zero)count++;
  }
  check(count===p**s-p**(s-z));covectorChecks++;
 }
}
function test(p,r){
 const mod=x=>(x%p+p)%p;
 const sig=n=>Array.from({length:Math.ceil(n/2)},(_,i)=>1-p**(-2*i-1)).reduce((s,x)=>s*x,1);
 const gbin=(n,k)=>Array.from({length:k},(_,i)=>(p**(n-i)-1)/(p**(k-i)-1)).reduce((s,x)=>s*x,1);
 const D=d=>d*(d+1)/2;
 const P=(d,k)=>gbin(d,k)*sig(d-k)*p**(D(d-k)-D(d));
 const actual=Array(r+1).fill(0),M=p**D(r);
 for(let u=0;u<M;u++){
  let x=u,A=Array.from({length:r},()=>Array(r).fill(0));
  for(let i=0;i<r;i++)for(let j=i;j<r;j++){A[i][j]=A[j][i]=x%p;x=Math.floor(x/p);}
  let d=0;
  for(let j=0;j<r;j++){
   const i=A.findIndex((a,k)=>k>=d&&a[j]);if(i<0)continue;
   [A[i],A[d]]=[A[d],A[i]];
   for(let k=d+1;k<r;k++){const z=A[k][j],w=A[d][j];for(let l=j;l<r;l++)A[k][l]=mod(w*A[k][l]-z*A[d][l]);}
   d++;
  }
  actual[r-d]++;
 }
 check(actual.every((x,k)=>Math.abs(x-M*P(r,k))<1e-6));
 const C=[0,1],F=[0,1];
 for(let d=2;d<=r;d++){
  C[d]=C.reduce((s,x,k)=>s+(k?p*P(d,k)*x:0),0)/(1-p*P(d,d));
  F[d]=F.reduce((s,x,k)=>s+(k?p**k*P(d,k)*x:0),0)/(1-p**d*P(d,d));
 }
 return {p,r,C:C[r],tiltedMoment:F[r]/C[r],actual};
}
console.log({covectorChecks,profiles:[[2,2],[2,3],[2,4],[3,2],[3,3],[3,4]].map(x=>test(...x))});
```
