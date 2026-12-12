# Erdős #1192: bounded digit carries and the exact two-parabola cover

**PROVED.** For each fixed r, the integer question about a basis of order r with linear square energy is equivalent to finding full finite covers U in (Z/bZ)^r with E_r(U)=O_r(b^r) at every sufficiently large prime base b. The sufficient direction needs only geometric scales with a sufficiently small fixed ratio. No carry logarithm is lost. In the r=2 affine-parabola model, two curves with independent quadratic directions always cover exactly (5p²+4p−1)/8 of the p² sites. Parallel opposite curves miss only p−1 sites, which a single translated partner fills. These results do not produce general covers for r≥3.

[Conjectures.io #1192](https://conjectures.io/problems/erdos1192-erdos-1192) pins the integer, all-r statement. Ordered versus unordered representation energies differ by at most (r!)², which is harmless for fixed r. The existing [moment-curve bottleneck](conjectures_io_moment_curve_sidon_bottlenecks_20261129/README.md) rules out a bounded vertical-translate repair in the same orientation; the following exact r=2 classification uses distinct affine directions or opposite quadratic coefficients. The order-two integer existence result itself is classical (Ruzsa, *A just basis*, 1990).

## 1. Digit carry equivalence at fixed order

For a set U in an abelian group, write E_r(U)=Σ_z (1_U^{*r}(z))², with ordered summands. In any of our groups, E_r(U)^(1/(2r)) is a Fourier L^(2r) norm. Consequently finitely many translates, or a union of several blocks, can be combined with the triangle inequality for this root-energy norm. For an overlapping union use domination by the sum of indicators in physical space before applying the norm to the sum.

**Finite to integer.** Put N=b^r and digit-lift U via ℓ(w)=Σ_(j=0)^(r−1) w_j b^j using representatives 0,…,b−1. Call the lifted set D. For r summands with field output w the unreduced sum in each digit is w_j+bq_j with q_j∈{0,…,r−1}. Their integer sum is ℓ(w)+H(q) where H(q)=Σ_j q_j b^(j+1). For any single integer output there are at most r^r possible field outputs, and for any field output at most r^r integer outputs. More formally, a table of tuple counts m(w,s) satisfies

    E_r(D) ≤ r^r Σ_(w,s) m(w,s)² ≤ r^r E_r(U).

For b≥r all H(q)≤rN. Make a block consisting of D+N and the translates D+N+rN−H(q) for all q. It lies in [N,(r+2)N), has integer energy O_r(N), and its r-fold sumset contains [2rN,(2r+1)N): choose a field representation, then apply its computed correction to one summand. Every other summand uses D+N. The carry repair is exact.

Now choose bases b_j increasing geometrically with 1+ε ≤ b_(j+1)/b_j < (1+1/(2r))^(1/r). For example when covers exist for all sufficiently large primes, the prime number theorem gives primes with ratios in any such fixed band. The covered integer intervals overlap or touch. Let A be the union of the blocks. For sums ≤X only blocks with b_j^r≤X matter. Their root energies sum to O_r(X^(1/(2r))) by the geometric lower ratio, so the full energy up to X is O_r(X). This does not assume low cross-energy between blocks.

**Integer to finite.** Given such an integer basis, use all its elements up to 2N, for N large enough that [N,2N−1] is covered. The total (not windowed) energy of that truncation is O_r(N), since its outputs are at most 2rN. Take residues mod N and retain one representative from each residue; let V be their r-digit vectors. For a fixed output in (Z/bZ)^r, every integer sum of representatives is one of O_r(1) exact totals: the at most r^r elementary digit excess tuples specify the sum of their canonical residues, and the removed multiples of N range from 0 to at most 2r. The same tuple-table bound gives E_r(V)=O_r(N). Coverage survives projecting the inputs since those omitted multiples are irrelevant mod N. For a desired residue with digits w, start with an integer representation of N+ℓ(w). The field sum of its digit vectors is w−(0,c_0,…,c_(r−2)), where c_j is the actual carry to the next digit and lies between 0 and r−1. Adjoin to V every translate by (0,c_0,…,c_(r−2)), so one summand can correct it. This gives full finite coverage with E_r=O_r(N) for every sufficiently large base, including all primes. Neither direction uses a homomorphism between digit vectors and cyclic residues.

The proof generalizes the [September retained-remainder principle](arithmetic_seams_20260921_operations.md): forgetting the carry is not harmless, but for a fixed number of digits and summands a bounded list restores it. [Pilatte, §5](https://arxiv.org/html/2303.09659#S5) uses auxiliary digits whose triple sums absorb fixed carries in a different, growing-digit Sidon-basis construction; that probability argument is not needed here and does not supply the all-r square-energy covers. [S68](../../00-navigation/S68.md) similarly separates actual block composition from a scalar quotient; the shared mechanism here is retaining the small interface, not a tournament coloring theorem.

## 2. Exact finite fiber census for two affine parabolas

Let p be odd. Each affine parabola is u↦a₀+a₁u+a₂u² with a₁,a₂ linearly independent. When their quadratic directions are independent, choose them as the two axes and translate u,v to remove the linear term in the first curve's quadratic coordinate and the second curve's quadratic coordinate. The map is then (u²+Bv,v²+Cu), with B,C nonzero by nondegeneracy of the curves. For output (x,y), v is uniquely determined by u and the fiber is the set of distinct roots of

    t⁴−2xt²+Kt+x²−B²y,    K=B²C≠0.

Every depressed monic quartic of this form with fixed linear coefficient K occurs once. Any distinct roots u,w must have u+w≠0; conversely each ordered pair of distinct roots with u+w≠0 fixes x,y uniquely by subtracting the equations. Thus Σ binom(f,2)=(p−1)²/2, where f is the fiber size.

For a completely split quartic, write the four roots as u,v,w,−u−v−w. The linear coefficient is (u+v)(u+w)(v+w). These three sums form invertible coordinates, so exactly (p−1)² ordered root lists (with repetition allowed) produce the coefficient K. There is no double-double or quadruple type, since two opposite double roots or four equal roots have K=0. A repeated root t leads to list t,t,−t+d,−t−d with 2td²=K and d≠0. There are (p−1)/2 unordered repeated multisets, indexed by {d,−d}; κ of them have a triple root, where κ is the number of solutions to 8t³=K. Thus with H_j denoting number of target sites with j distinct preimages:

    H₄ = ((p−1)(p−7)+8κ)/24,
    H₃ = (p−1)/2−κ,
    H₂ = (p−1)²/2 − 3H₃ − 6H₄.

Indeed a simple split contributes 24 ordered root lists, a double split contributes 12, and a triple split contributes 4. For H₃, any three distinct roots force the fourth by the zero-sum condition. Using Σ f=p² now gives

    |image| = p² − (p−1)²/2 + H₃ + 3H₄ = (5p²+4p−1)/8.

Thus the generic obstruction is a positive-density hole set, but this bound is **not uniform across all directions**. If the directions are parallel, take the first output coordinate to be u+v by reparametrizing the curves. The second is A u²+D v² plus linear and constant terms with A,D≠0. For each x, substitute v=x−u. If A+D≠0, there are exactly (p+1)/2 outputs per x. If A+D=0, the polynomial is linear with nonzero slope except at one x, where it is constant. The image then has p²−p+1 sites, so each of the three coverage counts above is exact.

## 3. A bounded phase change fills the degenerate holes

Take A={(u,u²)}, B={(v,−v²)}. The mixed image misses only the nonzero points on x=0. A+B and A+(B+(1,0)) miss different lines, so their union is all sites. Thus two opposite orientations and one translated copy give a finite full cover. If p≡3 mod 4, the two curves alone suffice: on x=0 their homogeneous sums give 2u² and −2v² and together fill the two quadratic classes and zero. Each component is Sidon by the sum/product criterion, so its E₂ is at most 2p²; the triangle inequality in §1 bounds the union's E₂ by O(p²).

This resolves the exact finite *quadratic-model* classification and demonstrates the effect of a bounded union. It complements the [perfect mixed tiling obstruction](littlewood_erdos1192_perfect_prime_tiling_obstructions_20261212.md): full coverage by r factors of size p is different from coverage by r sums of a bounded union. The true missing step at r≥3 is to find finite covers with critical energy, not to assume global digit carries make every such finite cover unusable.

## Replay

The script gives 148 exact nonzero-linear-coefficient quartic sweeps, full finite and lifted integer order-two coverage at ten small primes, and 2,000 arithmetic carry checks. The equivalence for fixed r and the exact histogram are proved above; the replay is not an all-r search.

```js
const mod=(x,p)=>(x%p+p)%p,add=(a,b,p)=>a.map((x,i)=>mod(x+b[i],p));
let spectra=0,covers=0,carries=0;
for(const p of [3,5,7,11,13,17,19,23,29,31]){
 for(let K=1;K<p;K++){
  const M=new Uint16Array(p*p);
  for(let u=0;u<p;u++)for(let v=0;v<p;v++)M[mod(u*u+v,p)+p*mod(v*v+K*u,p)]++;
  const H=[0,0,0,0,0];for(const n of M)H[n]++;
  let k=0;for(let x=0;x<p;x++)if(mod(8*x**3,p)===K)k++;
  const q4=((p-1)*(p-7)+8*k)/24,q3=(p-1)/2-k,q2=(p-1)**2/2-3*q3-6*q4;
  if(H[4]!==q4||H[3]!==q3||H[2]!==q2||p*p-H[0]!== (5*p*p+4*p-1)/8)throw Error("quartic histogram");
  spectra++;
 }
 const A=Array.from({length:p},(_,u)=>[u,mod(u*u,p)]),B=A.map(([u,v])=>[u,mod(-v,p)]);
 const U=p%4===3?[...A,...B]:[...A,...B,...B.map(([u,v])=>[mod(u+1,p),v])];
 const idx=([x,y])=>x+p*y,S=new Set();
 for(const u of U)for(const v of U)S.add(idx(add(u,v,p)));
 if(S.size!==p*p)throw Error("coverage");
 const D=U.map(idx),N=p*p,DD=D.flatMap(x=>[x+N,x+2*N-p,x+2*N,x+3*N-p,x+3*N]),T=new Set();
 for(const a of DD)for(const b of DD)T.add(a+b);
 for(let x=4*N;x<5*N;x++)if(!T.has(x))throw Error("integer coverage");
 covers++;
}
for(const [p,r,trials] of [[3,3,500],[4,3,500],[5,4,500],[7,5,500]]){
 let state=1;const rand=()=>{state=(1664525*state+1013904223)>>>0;return state%p;};
 for(let it=0;it<trials;it++){
  const sums=Array(r).fill(0);for(let k=0;k<r;k++)for(let j=0;j<r;j++)sums[j]+=rand();
  const N=p**r,raw=sums.reduce((u,s,j)=>u+s*p**j,0),v=raw%N;
  let c=0,b=0,H=0;
  for(let j=0;j<r;j++){
   const d=mod(sums[j]+c,p);b+=d*p**j;c=(sums[j]+c-d)/p;
   if(c>=r)throw Error("carry range");
   H+=Math.floor(sums[j]/p)*p**(j+1);
  }
  if(b!==v||raw-H<0||r*N-H<0)throw Error("digits");
  carries++;
 }
}
console.log({spectra,covers,carries});
```
