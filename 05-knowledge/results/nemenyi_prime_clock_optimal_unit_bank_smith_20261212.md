# Minimum Smith precision for prime-clock packets, with a sharp dyadic rank-one penalty

[Euler’s moving chart](https://github.com/eliottcassidy2000/abstract-structures/commit/85520a0b7f35db0446fbe93c94f199e715d49dbc) recovers m marked coefficients from integer clock times. The largest Smith exponent of the Vandermonde matrix at an unmarked prime ℓ is the extra precision cost. Here we optimize the entire list over unit tags, and isolate a loss at 2 that cannot be repaired by a single multiplicative generator.

Let n=m−1. Over arbitrary distinct ℓ-adic unit tags, the componentwise minimum Smith exponents, in increasing order j=0,…,n, are

    d_ℓ(j) = Σ_(k≥1) floor(j / φ(ℓ^k)).

For odd ℓ a bank of consecutive powers of a primitive root attains them. For ℓ=2 use arbitrary odd tags, for example 1,3,…,2m−1, giving d₂(j)=j+v₂(j!). If the dyadic tags must lie in a single multiplicative cyclic coset (exponents need not be consecutive), the minimum becomes

    d₂^cyc(j) = j + v₂(j!) + floor(j/2).

Thus the unavoidable extra *worst-case* cost of a rank-one multiplicative bank at 2 is floor((m−1)/2) digits. A prime clock generator g≡3 mod 8 and consecutive powers attain this bound. For example at m=16, the unrestricted cost is 26 digits and the rank-one cost is 33.

## Proof: bounded-degree monic residue tests

Take auxiliary units a_0,a_1,… that cycle in order through all unit classes modulo ℓ^k, for every k, with period c_k=φ(ℓ^k). For odd ℓ consecutive powers of a root primitive modulo ℓ² work at all depths (binomial expansion lifts the order); at 2 take a_i=2i+1. For any unit u, the monic polynomial f_j(X)=∏_(i<j)(X−a_i) satisfies

    v_ℓ(f_j(u)) = Σ_(k≥1) #{i<j : u≡a_i mod ℓ^k} ≥ Σ_(k≥1) floor(j/c_k).

This valuation identity includes the case f_j(u)=0. Substituting f_j for the monomials is an invertible unit-triangular row operation. The image lattice of the resulting evaluation matrix lies in diag(ℓ^{d_ℓ(j)}) Z_ℓ^m. Its cokernel therefore surjects onto the latter diagonal lattice’s cokernel, so each Smith exponent is at least the matching d_ℓ(j). For clarity, modulo successive powers the dimensions of ℓ^{k−1}C/ℓ^k C count invariant factors at least k, so this surjection implies precisely the ordered componentwise bound. For the bank a_0,…,a_n, f_j vanishes at a_i for i<j and has valuation exactly d_ℓ(j) at a_j because each class containing a_j has occurred floor(j/c_k) times. After row division the triangular evaluation matrix is invertible, proving equality at all j.

For a dyadic cyclic coset u₀⟨g⟩, use auxiliary a_i=u₀g^i and c_k=ord_(2^k)(g). The same residue counting proof applies. If g is torsion, distinct tags permit at most two points and the lower bound still follows by using the polynomials for j=0,1. Otherwise c₁=1, c₂≤2 and c_k≤2^{k−2} for k≥3, since every odd square is 1 mod 8 and squaring thereafter raises the guaranteed depth by one. If g≡3 mod 8, all these bounds are equalities: v₂(g²−1)=3 and each successive squaring adds one. Hence the restricted minimum is the sum of the floors with these maximal periods. Compared to all units, one extra term floor(j/2) survives.

## Simultaneous local design and limitations

The odd-prime minima and the optimal dyadic cyclic penalty can all be attained with one common prime generator at any prescribed finite collection of probe primes: choose a primitive class modulo ℓ² at each odd prime, and 3 mod 8 at 2, then use CRT and [Dirichlet’s theorem](https://people.cs.rutgers.edu/~sg1108/math/Dirichlet.pdf) to choose the generator outside the probes. For arbitrary ranks the unrestricted minima can also be attained simultaneously by *prime* tags: for each i prescribe the ith optimal local residue to a depth beyond all pair collision depths at that probe, and use CRT and Dirichlet to choose different primes for the tags. Finite comparison depths remain unchanged. These are design theorems for free tags or a one-generator bank. They do not say a prescribed tournament arc-monomial support admits these tags after multiplicative relations among paths are imposed, do not bound the sizes of the achieving primes, and do not glue arithmetic Frobenius correspondences. No transcendence conjecture is needed.
