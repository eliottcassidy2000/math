# Five short tetrahedral slots cover every odd squarefree modulus

For each ε>0 and odd squarefree M, a bounded palette of equal-pair centers a=O_ε(M^(2/3+ε)) suffices for all targets modulo M, and all five centered indices can be kept positive with size O_ε(M^(2/3+ε)). More precisely all indices can be made at least two, so all five tetrahedral values are positive. The palette's cardinality depends only on ε. This extends the [prime five-slot 2/3 box](pollock_prime_short_box_five_two_thirds_cauchy_20261210.md) to squarefree composites, and improves the exponent of the [four short slots and bounded singleton palette](pollock_short_fixed_centers_squarefree_20261210.md) by releasing the singleton as a box variable.

The result is entirely modular. It supplies neither pointwise five-term representations of given integers nor uniformity for nonsquarefree moduli.

## The good-prime three-variable surface

Let T(c)=(c³−c)/6. Use the prime result's surface

    a(u²+v²)+T(c)=t.

At a prime p≥5, call the surface good if a is a unit and T(c)−t has no multiple root over the algebraic closure. The [complete sums from the prime note](pollock_prime_short_box_five_two_thirds_cauchy_20261210.md), proved using the [Newton-polytope bound of Denef–Loeser](https://webusers.imj-prg.fr/~francois.loeser/inv91.pdf#page=2), give a zero-frequency count p²+O(p), with the more precise lower bound p²−4p, and every other frequency is O(p). Their constants are absolute.

For squarefree m where all primes are good, CRT therefore gives the Fourier bound

    |F_m(A,B,C)| ≪ C_0^ω(m) m · gcd(A,B,C,m),

for an absolute C_0. The zero-frequency count is ≫_δ m^(2−δ), since the product of the normalized prime counts is at least ∏_(p|m)(1−4/p) and this is ≫_δ m^(−δ) (treat finitely many small p separately). These estimates are unchanged by separate affine substitutions with unit slopes in the three coordinates: translate contributes a phase and unit rescaling permutes each local frequency, preserving which triple is zero.

## The composite error is still of order m^(1+o(1))

Use a triangular weight W of length L<m/2 in each of the three coordinates. The Fourier mass at zero is L; its mass U_d on nonzero multiples of d|m satisfies

    U_d ≪ min(m/d, m²/(L d²)).

This is the same geometric-sum estimate as in the [short circle box](pollock_short_fixed_centers_squarefree_20261210.md). On the sublattice d dividing all three frequencies, the absolute weight excluding the all-zero triple is at most (L+U_d)³−L³. Bound the gcd in the Fourier estimate by the sum of its divisors. For d≤m/L, the normalized contribution is bounded by

    d · O((m/d)³) / m³ = O(d^(−2)).

For d>m/L, use U_d=O(L) and the sharper inverse-square bound to get

    d · O(L² U_d) / m³ = O((L/m)/d).

Sum these over divisors; the first sum is bounded, and the second is O((L/m) log(2m)). Thus for L≍m^(2/3+δ), 0<δ<1/3, the weighted error is O(C_0^ω(m)m), despite the extra large coefficients at partially zero CRT frequencies. A real-space translation of the short c-window affects no absolute weights. The main term is ≫_η L³/m^(1+η); choose a sufficiently small η in terms of δ so this beats the error for large m, using C_0^ω(m)≪_η m^η. This proves a point in the box for every all-good m. Bounded m, including m=1, can be handled by increasing the allowed window to a fixed size: local solutions exist since for any c the conic equation u²+v²=s has solutions over any odd prime, including s=0. The same result for boxes holds after separate affine substitutions of unit slope.

## Spend a small divisor on bad primes rather than finding an everywhere-good center

Fix the k distinct multipliers 2^j, j=0,...,k−1, and choose a large power-of-two scale A, to be set below. The centers a_j=A2^j are units at every odd prime. For all p≥5 outside a finite bank (the primes dividing any 2^i−2^j), the centers a_j are distinct mod p. Given the target N, set t_j=N−4T(a_j) mod p. Since T' has at most two roots, and the equation 4T(a_j)=N minus either of their critical values is cubic in a_j, **at most six** centers are bad at a fixed p outside the bank. This remains true if one or both critical values are not rational over F_p: they then cannot contribute a rational t_j.

Let d_j be the product of all bad primes of M for center j, treating 3 and every prime in the fixed bank as bad for every center if they divide M. Since M is squarefree, ∏_(j=0)^(k−1) d_j≪_k M^6, by counting p-adic exponents in that product. Thus some center has d≪_k M^(6/k). It is not necessary that any center be good at all primes simultaneously.

At each p|d with p≥5 choose a local solution crudely by taking one c and solving the conic (possible for any right side). If 3|d, impose u=v=0 mod 3 and choose c mod 9 so T(c) has the desired residue mod 3; for example T(1),T(2),T(5) take residues 0,1,2 mod 3. Work with step D=3d if 3|d and D=d otherwise. The CRT gives representatives u₀,v₀,c₀ of the prescribed values, each bounded by D, and the substitutions

    u=u₀+D U,  v=v₀+D V,  c=c₀+D W

retain the local equations at all primes dividing d. At primes of m=M/d the step D is a unit, and the selected surface is good. Apply the box theorem after these substitutions, taking U,V in symmetric windows and W in a translated positive window (enlarge the bounded-m case as needed). This gives positive c≥2 and

    |u|,|v|,c ≪_(δ,k) d·m^(2/3+δ)
               ≪_(δ,k) M^(2/3+δ+(6/k)(1/3−δ)).

Choose δ sufficiently small and k sufficiently large so the exponent is less than 2/3+ε. Now **choose A before N** as the least power of two exceeding a uniform bound on these radii by two. All a_j±u and a_j±v are then at least two, and every chosen index is O_ε(M^(2/3+ε)). There is no circular dependence in reserving A: the box bound is uniform in all unit a_j, in all good t_j, and in the marked affine substitutions. The size of the palette and the exceptional finite prime bank depend on ε, not M. Taking absolute values of radii if desired only swaps within a pair.

The mechanism is a CRT cost allocation: each prime may spoil six candidate centers, but cannot charge an unbounded fraction of the palette. The Fourier calculation is independent and uses the actual shared divisor of the three frequencies, not independent all-prime guesses.

## Finite check and three archive cues

The following replay checks the exception-degree allocation for full target tables over several small squarefree moduli. It tests the finite prime budget, not the Fourier estimate.

~~~js
const k=9,A=64,T=x=>(x**3-x)/6;
for(const ps of [[3,5,7,11],[5,13,17,19],[19,23,29]]){
  const M=ps.reduce((z,p)=>z*p,1);
  const config=ps.map(p=>{
    const mod=x=>(x%p+p)%p;
    const baseline=Array.from({length:k},(_,j)=>mod(4*T(A*2**j)));
    const exceptional=p===3||new Set(Array.from({length:k},(_,j)=>mod(2**j))).size<k;
    const bad=new Set();
    if(!exceptional)for(let c=0;c<p;c++)if(mod(3*c*c-1)===0)bad.add(mod(T(c)));
    return {p,mod,baseline,exceptional,bad};
  });
  for(let N=0;N<M;N++){
    for(const {p,mod,baseline,exceptional,bad} of config){
      const cost=baseline.filter(v=>exceptional||bad.has(mod(N-v))).length;
      if(!exceptional&&cost>6)throw Error([M,N,p,cost]);
    }
  }
}
~~~

- The [odd Lucas CRT charts](weighted_crt_clocks_20261028/CRT.md) retain truly different local factors instead of counting all phases as ordinary; here the p=3 centered tetrahedral slot reads mod 9, so its mark is preserved by the larger step 3d.
- The [composite-only parity readout](grh_overnight_balance_20261209/COMPOSITE-PARITY-SIGN.md) keeps the weight after imposing a support restriction. Here removing the all-zero Fourier term before bounding a divisor sublattice is essential to retain the correct total weight.
- The [normal cubic two-place boundary](../../01-canon/theorems/THM-3906-degree-six-common-zero-normal-cubic-two-place-boundary.md) distinguishes isolated root conditions from global geometry. Here the degree-three bound only charges the critical target collisions; the separate Fourier estimate is what gives a point in the box.
