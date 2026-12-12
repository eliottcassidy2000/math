# The composite heat moment lattice is tested one prime-power projection at a time

Fix an odd reduced conductor d>1 with a free common growing filter. Put U_d=(Z/d)^×/{±1}. A finite signed multiplicity c(u), supported on positive odd integers u coprime to d, has original block sizes du and signed weighted phase vector
```
w(s) = Σ_(u mod ±d = s) u c(u).
```
Require ordinary moments 0 through R of the block sizes to vanish, where R≥1. The phase coordinates are in the physical-multiplier convention (before the final common inversion and rotation). Under this convention the following gluing result is exact, for a given integer target w.

**Projection theorem.** Suppose Σw=0. For each exact prime power p^e dividing d, let π_p be the **sum along fibers** from signed d-phases to signed p^e-phases. The target w admits a physical integral lift if and only if, for every such p, π_p w belongs to the weighted p^e-phase image of signed p-adic coefficients with matching moments 0,…,R. The p-adic image uses nodes in Z_p^× and weights u, with class rows indexed by signed residues modulo p^e. In particular, if d is squarefree, [the exact prime-conductor character criterion](https://github.com/eliottcassidy2000/math/blob/a526394e96f229ff6ad87d93e9d0c41fdc611471/05-knowledge/results/exact_physical_heat_moment_character_lift_20261212.md) applies to each projected vector when w is constant on signed doubling orbits. There is no extra congruence coupling two different primes. This does not assert that fixed-filter or least-mass lifts factor.

## Proof

Write x=(u−1)/2. Take the integral column consisting of the binomial moments binom(x,j) for 0≤j≤R and the weighted class rows u·e_[u]. The span of all positive admissible columns is a finite-rank sublattice of a finite-dimensional free Z-module. More concretely, on each admissible residue progression x mod d all column entries are polynomials of degree ≤R in the progression index, and Newton finite differences express every column in terms of the first R+1 columns from that progression. Thus an integer target (0,w) lies in the span iff it lies in every local span over Z_ℓ, by Smith form. Zero binomial moments are equivalent to zero ordinary moments over Q and over every Q_ℓ.

- If ℓ does not divide d, the binomial evaluation matrix on the first R+1 nodes of a progression with step d has determinant d^{R(R+1)/2}; divide the ordinary Vandermonde determinant by the product of factorials. It is invertible over Z_ℓ, also at ℓ=2. In any chosen fine phase, prescribe the binomial vector (w(s),0,…,0) on a progression assigned to that phase. Its weighted output is w(s) because u=1+2x. Summing these binomial vectors gives zero by the total-weight hypothesis.
- If ℓ=p divides d, positive odd integer nodes with any fixed fine residue modulo d are dense in the corresponding oriented p^e-residue class of Z_p^×, by CRT. Closedness of the finite local column module means that a virtual point u∈Z_p^× can be assigned **any** fine signed label above its signed p^e-class: look at an oriented representative at p first and prescribe the other prime-power residues accordingly. Conversely any such virtual column projects to the local p^e column with the same moment entries. This proves necessity and lets a coarse p-adic lift be placed in arbitrary fine labels. To correct the fine output without disturbing a moment or coarse weight, place +1/u and −1/u at the same virtual u in two fine labels over its coarse class. This changes the fine vector by e_s−e_t. Such differences span the whole kernel of π_p over Z_p, including at primes dividing an orbit size. The corrections prove sufficiency.

Finally split the integer coefficients into their positive and negative parts. Both realizations use the common filter lcm of the supported u's (realize the growing species on both sides); every u is prime to d and the chosen block du indeed reduces to d. If w is constant on signed doubling orbits, inversion and common rotation preserve this property, and the [exact no-hold alias criterion](https://github.com/eliottcassidy2000/math/commit/85062ebc581845a72a429ed65feac0c1db2ac945) applies.

## A fixed phase imbalance at every finite depth

In the signed doubling-invariant zero-sum space, all phase differences invisible to every prime-power projection form a lattice of rank
```
h(d) − 1 − Σ_(p^e || d) (h(p^e) − 1),
h(k)= |U_k| / ord_(U_k)(2).
```
Over Q the independent coarse zero-sum functions have independent lifts: pull one back through its projection and divide by its fiber size. At any other prime-power projection the sum is zero because the two projections are jointly uniform (CRT, then pass from oriented classes to signed classes). These lifts are still invariant under doubling. This proves the rank over Q, hence over Z. Every fixed integer vector in this kernel has a physical lift for every finite R **without rescaling the phase imbalance**. Filters and multiplicities may change with R.

For d=17·41, multiplication by 2 has oriented orders 8 and 20, with half-order powers −1. The two half-order congruences j≡4 mod 8 and j≡10 mod 20 are incompatible. Hence the signed doubling order at d is 40, the signed phase count is 320, and h(d)=8. Both single-prime orbit counts are 2, so the projection kernel has rank 5. This gives five independent fixed imbalance directions, not just the known product of two quadratic characters. The following exact computation checks the orbit counts:
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const canon=(n,d)=>Math.min(n%d,d-n%d);
for(const d of [17,41,17*41]){
 const pool=new Set(Array.from({length:(d-1)/2},(_,i)=>i+1).filter(i=>gcd(i,d)===1));
 const sizes=[];
 while(pool.size){let a=pool.values().next().value,z=a,L=0;
   do{if(!pool.delete(z))throw Error("orbit"); ++L; z=canon(2*z,d)}while(z!==a);
   sizes.push(L);
 }
 console.log(d,sizes);
}
```

This is a local-to-global theorem for integer moment columns in a fixed finite phase model. It is not arithmetic descent for an absolute shtuka or an effective filter bound.

## Exact squarefree index: orbit size can pay for a local digit

An independent [prime-marginal gluing proof](https://github.com/eliottcassidy2000/math/blob/fdea02808e3a6a4c8cf377879413758dec48cada/05-knowledge/results/squarefree_heat_moment_alias_exact_prime_marginal_gluing_20261212.md) reaches the same existence test. For squarefree d one can further compute the index in the *unprojected* integer doubling-invariant alias lattice. Write L_k=ord_(U_k)(2). Let E_(p,a)(R) be the exponent in the prime-conductor physical character criterion. The index is

    ∏_(p|d) p^[Σ_a max(0, E_(p,a)(R) − v_p(L_d/L_p))].

Indeed, an orbit indicator pushes forward to exactly L_d/L_p times its projected orbit indicator. Every coarse orbit has a preimage orbit, and differences of orbit indicators generate the integral zero-sum lattice (all orbit sizes are equal at each conductor). Thus the image on invariant zero-sum vectors is exactly (L_d/L_p) times the coarse lattice; the map divided by this scalar is onto even over Z_p. Fourier on coarse orbits uses a unit denominator and gives one p-adic coordinate for each nontrivial allowed character a, so the factor already supplied by the scalar lowers the remaining exponent by its valuation, clipped at zero. The local indices multiply over the distinct rational primes. This calculation does not require joint surjectivity of all marginal maps over Z.

For d=17·131071, the second prime is 2^17−1 (trial division through 362 certifies primality), and 2 has oriented and signed order 17 there. Since −1 is never a power of 2 there, the signed order at d is lcm(8,17)=136. Consequently L_d/L_17=34 pre-pays one factor of 17. The standalone conductor-17 first jump at R=9 imposes no condition on any fine invariant zero-sum vector; the squarefree lattice remains unrestricted through R=24 and first has index 17 at R=25. The other prime does not intervene since its smallest allowed character is a=34, first tested at R=35. This is a genuine difference between the standalone cost of a prescribed coarse vector and the cost of a coarse vector that actually arises from a fine orbit.

### One companion prime can absorb any prescribed finite panel

Fix p and R. Choose s≥1 at least the largest E_(p,a)(R) (zero if there are no nonconstant characters), with 2p^s≥R. Take any prime q dividing
```
1 + 2^(p^(s−1)) + 2^(2p^(s−1)) + … + 2^((p−1)p^(s−1)).
```
The sum is odd and congruent to 1 mod p: 2^(p^(s−1))≡2 mod p. If q divided 2^(p^(s−1))−1, all p terms would be 1 mod q, contradicting q≠p. Therefore 2 has order exactly p^s mod q. This odd order is also its signed order, and no power of 2 is −1 there. Thus v_p(L_(pq)/L_p)=s. At q the smallest possible nonconstant character index is 2p^s, so no q-condition appears through R. Both factors in the squarefree index formula are now 1. Hence **every integral invariant zero-sum vector at conductor pq lifts through the specified panel**. If p already has any nonconstant doubling-invariant phase direction, so does pq by projection, and this conclusion is nonvacuous. The statement changes conductor as the panel grows and places no useful bound on the size of q or of the physical lift.
