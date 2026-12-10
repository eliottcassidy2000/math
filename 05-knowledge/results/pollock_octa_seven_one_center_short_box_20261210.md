# Seven octahedral slots in a 5/8 box at every modulus

Put O(x)=(2x³+x)/3. For every ε>0 and M≥2 there is a **single** center a, chosen before the target, such that every residue mod M is a sum of seven positive octahedral numbers, six in three symmetric pairs about a. All seven indices can be kept O_ε(M^(5/8+ε)); for prime powers O(M^(5/8)) is enough with an absolute constant. More generally, for 1/2≤α≤5/8 the center and radii can be O_ε(M^(α+ε)) with singleton index O_ε(M^(5/2−3α+ε)).

This is modular. It is separate from [Brady's integer theorem](https://doi.org/10.1112/jlms/jdv061) above exp(10^7) and does not close the finite integer gap. It also differs from the new [greedy branching barrier](cauchy_pollock_greedy_remainder_law_and_branch_barrier_20261210.md), which studies actual targets using a particular archimedean algorithm.

The identity O(a−u)+O(a+u)=2O(a)+4a u² reduces the problem to

    b(u₁²+u₂²+u₃²)+O(c)=t,     b=4a,   t=N−6O(a).

The new feature versus the [tetrahedral 2/3 argument](pollock_one_center_all_moduli_critical_translation_20261210.md) is that the odd count of quadratic variables leaves one quadratic character in the multiplier sum. It can be removed by a two-chart square substitution without losing the exponent.

## 1. Three-variable Gaussian factor and two torus charts

At p≥5 take a unit center. Insert an additive multiplier s for the surface equation and evaluate the three quadratic Gauss sums. At a nonzero physical frequency (A₁,A₂,A₃,C) the s=0 term vanishes. Up to a phase of modulus one the remaining sum is

    √p Σ_(s≠0,c) χ(s) e_p(s[O(c)−t] + Cc − K/s),
    K=(A₁²+A₂²+A₃²)/(4b),

where χ is the quadratic character. For a nonsquare ν, the function χ-weighted sum on s≠0 is half the difference of the unweighted sums after substitutions s=y² and s=νy², y≠0. This is valid also for K=0.

If O(c)−t has a repeated root, it is unique and rational over F_p (it cannot have a triple root because O''(c)=4c and O'(0)≠0). Translate that root to zero. The translated cubic P(x)=O(x+r)−t then has form (2/3)x²(x+3r) with r≠0. In the noncritical case take P(x)=O(x)−t without translation. In both cases P has no multiple nonzero root. Removing x=0 costs at most p−1 in each y-chart, and translation contributes at most a constant phase.

On the torus each chart phase is

    λ y²P(x)+Cx−K/(λ y²)       (λ=1 or ν).

The Newton polygon (adjoining the origin) lies in the triangle with vertices (−2,0),(2,0),(2,3), of normalized area 12. The vertical outer face is y²P(x) up to nonzero constant and is nondegenerate since P has no multiple nonzero root. For K≠0 the upper sloping face is the binomial with exponent pair (−2,0),(2,3), with nonzero x-derivative on the torus. For K=0 and C≠0 the upper sloping face joins (0,1) to (2,3), and its y-derivative is nonzero on the torus. For K=C=0 there is no upper sloping face away from the origin. The other edges contain the origin; every vertex face is a monomial with some exponent nonzero mod p. The polygon is two-dimensional since P has at least two nonzero terms. Thus [Denef–Loeser, Theorem 1.3](https://webusers.imj-prg.fr/~francois.loeser/inv91.pdf#page=2) gives O(p) on each torus, with absolute constant. Restoring the slice and the initial factor √p gives **O(p^(3/2))** for the surface coefficient, uniformly in the target and including the isotropic-frequency case K=0.

## 2. Higher conductor: three-dimensional stationary phase

For p≥17 retain only c with O'(c)≠0 and

    D(c)=O'(c)²+2(t−O(c))O''(c)≠0.

At most six c residues are removed, since D has degree four (leading coefficient −4/3). Each slice has O(p²) points by the elementary three-square count mod p: for a given third coordinate, the binary sum of squares has p+O(1) solutions unless its right side is zero, in which case it has O(p), and the right side is nonzero for at least p−2 choices. Thus the retained base set R has ≫p³ points. Removing these slices changes a complete coefficient by O(p²) if taken trivially, too big at conductor p. There is a partial repair: when (A₁,A₂,A₃)≠0 mod p, each c-slice has Fourier coefficient O(p) in the radius variables. One multiplier and three Gauss sums give √p times a Salié sum S(h,k)=Σ_(s≠0)χ(s)e_p(hs+k/s). For k≠0 this equals τχ(k) Σ_(v²=4hk)e_p(v), with τ the quadratic Gauss sum; verify it by inverse Fourier transform in h and completing the square in v, using τ²=χ(−1)p. For k=0 it is an ordinary quadratic Gauss sum or zero. Thus |S(h,k)|≤2√p, so the deletion costs only O(p) at such frequencies. When all three radius frequencies vanish, the trivial deletion gives only O(p²); after normalization, the bound is O(p⁻¹) instead of O(p^(−3/2)). The global argument charges precisely that exceptional slice, without applying the uniform O(p^(−3/2)) claim to it.

For conductor p^n with n≥2, use the retained charts with c=f(u₁,u₂,u₃), weight all base points equally, and give all their parameter lifts equal weight. When C is a unit, the three-dimensional phase Hessian is invertible by the rank-one determinant formula: its extra scalar factor is D/O'². When C vanishes mod p, a primitive phase has no stationary point (some radius coefficient is a unit). When C is a unit, stationary base points force u_i=A_i O'(c)/(2bC), hence

    (ΣA_i²) O'(c)²+4bC²(O(c)−t)=0.

This is a nonzero polynomial of degree at most four (if ΣA_i²=0 its cubic term survives). Thus there are at most four stationary base points, each lifting uniquely by the invertible Hessian. For even n=2k, split the last k digits in all three variables; each surviving class contributes at most p^(3k). For odd n=2k+1≥3, after the same stationary restriction, the three-variable nondegenerate quadratic Gauss sum in the middle digits contributes p^(3/2) on top of p^(3k). Dividing by the number |R|p^(3(n−1))≍p^(3n) gives O(p^(−3n/2)), uniformly at all conductors n≥2. This is the higher-dimensional version of the [tetrahedral Hensel chart proof](pollock_five_short_box_all_moduli_two_thirds_20261210.md#1-good-primes-at-every-depth).

## 3. Fixed small primes and the exceptional Fourier slice

For p=2, O itself is a bijective isometry on Z₂: its difference quotient (2(x²+xy+y²)+1)/3 is odd. Solve c=f(u) in the surface for any u∈Z₂³. The gradient divided by 8 is an isometry in the sup norm: ∇f=−8a u/O'(f); the denominator is a unit and its change is divisible by 2(f(u)−f(v)), whereas f is 4-Lipschitz in the sense f(u)−f(v)∈4·2^k Z₂ when u≡v mod 2^k. The leading coordinate difference remains a unit after dividing. The elementary last-digit splitting leaves at most 2^9 stationary classes at the half depth (or none if C is nonunit and a radius frequency is a unit). Dropping the bounded odd-middle-digit loss gives O(2^(−3n/2)).

For p=3 use c=3W, giving O(3W)=18W³+W, a bijective isometry whose derivative changes by a multiple of 3(W−W'). The graph gradient is an isometry by the same calculation (a chosen coprime to 6M); the slope 3 in c can lower the joint conductor by at most one. For p=5,7,11,13 prescribe c=0 mod p and choose u₀ with b|u₀|²=t mod p. Put u=u₀+pU,c=pW and divide by p. Now O(pW)/p=(2p²W³+W)/3 is a bijective isometry with derivative change divisible by p²(W−W'), and the divided graph gradient differences, after dividing by p, give an isometry exactly as in the [peeled-prime tetrahedral chart](pollock_five_short_box_all_moduli_two_thirds_20261210.md#2-bad-primes-spend-just-one-digit-not-the-whole-prime-power). These fixed small primes yield O(p^(−3n/2)) with absolute factors, also absorbing the lost physical digit. All measures are supported on the actual equation.

For p≥17 at exceptional n=1 singleton-only frequencies the contribution is O(p^(−1)), an extra p^(1/2) compared with the generic bound. Let d divide the joint gcd of all four frequencies and e be a squarefree product of primes where this exception occurs. At each such p^a||M, the radius frequencies are divisible by p^a, and the singleton frequency by p^(a−1) with exact conductor p. We may dominate the global coefficient by a sum over d,e of weights d^(3/2) e^(1/2) C₀^ω(M)/M^(3/2), with constraints
     
    d | all frequencies,    de | each radius frequency,    de | M.

To justify this upper bound, select d equal to the full joint gcd and e equal to the product of the actual exceptional primes in the CRT estimate; summing the positive bounds over all other sublattices can only enlarge it. In particular no test treating the four coordinates independently is used to define the exception.

## 4. The exceptional weight still sums on unequal boxes

Let triangular cutoff lengths be L for each radius and H≥L for the singleton, all at most M/2. As before the Fourier mass at zero is the length, and on nonzero multiples of f the mass is U_S(f)≪min(M/f, M²/(S f²)). For fixed d,e the four transform masses have nonzero parts U_L(de), U_L(de), U_L(de), U_H(d). Expand after deleting the common zero. Terms with at least one nonzero radius frequency have a factor e^(−1) from that radius even with the weaker U≤M/f, so after weighting e^(1/2) their total e-factor is at most e^(−1/2). For summing d, the terms with two or more nonzero frequencies cost at most d^(−1/2) after division by M⁴, using U≤M/f, all zero lengths ≤M, and d^(3/2). For a term with just one nonzero radius use the sharper U_L(de); the three zero lengths multiply to L²H≤LM², so after division by M⁴ the d-factor is again at most d^(−1/2) and the e-factor at most e^(−1/2).

The sole remaining term has only singleton frequency nonzero. We can bound it **without the extra e-sum** by directly handling the product over primes at such a frequency: it is ≤C₀^ω(M) gcd(C,M)/M, using the O(p⁻¹) exceptional bound and the stronger generic bound (valid at all other conductors). On the singleton line, Fourier inversion sees the three zero radius masses L³. Summing by divisor with the sharp U_H(d) gives a contribution

    ≪ C₁^ω(M) L³/(H M³),

since Σ_(d|M) 1/d≤2^ω(M). Relative to the main term L³H/M⁴ this is O(C₁^ω(M) M/H²), vanishing once H≫C₂^ω(M)√M. This includes all stated box lengths. For the other terms both divisor sums (d and squarefree e) cost at most an absolute constant to the power ω(M), since Σ_(f|M)f^(−1/2)≤∏_(p|M)(1−p^(−1/2))^(−1). Their normalized total error is O(C₃^ω(M) M^(−3/2)).

Therefore L³H≥C₄^(1+ω(M)) M^(5/2) with a sufficiently large absolute C₄ ensures positivity. This condition with H≥L also implies H≥C₄^((1+ω(M))/4) M^(5/8), sufficient for the singleton-line estimate upon increasing C₄. Shifts of the singleton window do not change any absolute Fourier mass. Take an equal box of length C^(1+ω(M))M^(5/8), or unequal lengths with exponents α and 5/2−3α as stated, using a singleton window of order M at α=1/2. As usual ω(M)=o(log M); bounded small M or the end of a width range can use a complete residue window. Choose a≥L+1 coprime to 6M by an interval sieve of length O(4^ω(6M)), uniformly before seeing t. Select the singleton window positive. The symmetric-pair identity proves the claims.

## Prime replay and archive controls

The replay checks the exact critical translations and samples complete surface Fourier coefficients at critical and ordinary targets, including singleton-only frequencies. It does not establish the asymptotic bounds.

~~~js
const mod=(x,p)=>(x%p+p)%p;
let count=0;
for(const p of [5,7,11,13,17,19,23,31,41]){
  const inv3=Array.from({length:p},(_,i)=>i).find(i=>3*i%p===1);
  const O=x=>mod((2*x*x*x+x)*inv3,p);
  const cs=Array.from({length:p},(_,i)=>i);
  const roots=cs.filter(r=>mod(6*r*r+1,p)===0);
  for(const r of roots)for(const x of cs)
    if(mod(O(r+x)-O(r)-2*inv3*x*x*(x+3*r),p))throw Error("translated cubic");
  const ts=[...new Set([0,1,...roots.map(O)])];
  for(const t of ts){
    const bins=Array.from({length:p},()=>[]);
    for(const c of cs)bins[O(c)].push(c);
    const fs=[[1,0,0,0],[0,0,0,1],[1,1,1,1],[1,2,3,1],[0,1,0,2]];
    const part=fs.map(()=>[0,0]);
    for(const x of cs)for(const y of cs)for(const z of cs)
    for(const c of bins[mod(t-4*(x*x+y*y+z*z),p)]){
      fs.forEach(([A,B,C,D],i)=>{
        const alpha=2*Math.PI*mod(A*x+B*y+C*z+D*c,p)/p;
        part[i][0]+=Math.cos(alpha);part[i][1]+=Math.sin(alpha);
      });
    }
    for(const v of part){if(Math.hypot(...v)>13*p**1.5+1e-8)throw Error("complete coefficient");count++;}
  }
}
console.log(count, "sample Fourier coefficients checked");
~~~

- [Steiner tournament calibration](https://github.com/eliottcassidy2000/math/commit/22b937bb4f0492e66021b4c1ae7b35362ecf780d) separates an effective restricted construction from unrestricted optimality. The symmetric-pair family here is a witness restriction only.
- [Sparse Riesz factorization](https://github.com/eliottcassidy2000/math/commit/da70b892d0a5606149fc0019e0462938d262ca09) prompted expanding the joint frequency weights by actual nonzero axes before summing sublattices.
- [October Fano and lattice census](https://github.com/eliottcassidy2000/math/commit/f804c3e24dcb03116aa9d657312f14d21d4e61f4) distinguishes the exact finite observation from the next scale's structural assertion. Here a prime-level chart deletion really changes one Fourier slice, which the higher-depth calculation alone cannot repair.
