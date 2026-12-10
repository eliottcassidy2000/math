# The full Schur-multiplier budget is attainable for every finite abelian base type over Q

For every finite abelian group G there are infinitely many Galois K/Q of group G that admit a Galois E/Q with central relative group Gal(E/K) isomorphic to the entire Schur multiplier H₂(G,Z)=∧²G, and with E∩Q^ab=K. One can choose the rational primes ramifying in K outside any prescribed finite set. This makes the upper bound in [Euler's non-split packet argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796919201400449) sharp for every finite abelian base type, including higher 2-power exponents. It does not assert sharpness for every *given* K, or produce a universal Hilbert 12 scheme. Moreover E/K can be chosen unramified at all finite primes, and at real places as well when G has odd order.

## Choose mutually split cyclic factors

Write G as a direct sum of cyclic groups of orders n_i>1. Choose distinct primes ℓ_i≡1 mod 2n_i, and take K_i to be the unique degree-n_i subfield of Q(ζ_{ℓ_i}). Inductively choose ℓ_j to split in the compositum of the old K_i and the splitting fields of X^(n_j)−ℓ_i and Q(ζ_{2n_j}). Chebotarev gives infinitely many choices, and finitely many forbidden primes can be omitted. Then ℓ_j splits in each K_i for i<j; ℓ_i is an n_j-th power mod ℓ_j, so ℓ_i splits in K_j. Each K_i is real, unramified away from ℓ_i, and totally ramified at ℓ_i, so the inertia restrictions in the compositum show that all coordinate characters χ_i are independent and K has precisely the prescribed base group.

## A rational local-to-global fact at every exponent

For any integer d≥1, a class in H²(Q,Z/d) whose restrictions are zero at all completions is zero. Indeed, by [Poitou–Tate duality](https://gaetan.chenevier.perso.math.cnrs.fr/coursIHP/chenevier_lecture4.pdf#page=6) the kernel is dual to the everywhere locally trivial subgroup of H¹(Q,μ_d). Reduce to d=p^a by CRT. Via Kummer an everywhere locally trivial class is a rational number locally a d-th power. Over L=Q(μ_d) it is a global d-th power: otherwise its nontrivial Kummer extension of L would fail to split at some finite prime by Chebotarev. Thus its class is inflated from H¹(Gal(L/Q),μ_d). At p, the cyclotomic extension L/Q has full decomposition group (it is totally ramified there), and the local inflation map is injective. Since the class is zero at p, the inflated class was already zero. This proves the global injectivity used below; the condition at p is essential to the argument.

For each i<j reduce χ_i,χ_j modulo d_ij=gcd(n_i,n_j). Their cup product in H²(Q,Z/d_ij) vanishes locally at ℓ_i and ℓ_j because the other factor splits there; it vanishes at real places because the factors are real. At all other finite places the characters are unramified, so the cup factors through the procyclic unramified Galois group, whose H² with these finite trivial coefficients is zero. Hence the cup product vanishes globally by the preceding fact.

## Realization and exact disjointness

Let M=⊕_{i<j} Z/d_ij. On G×M define a central-extension group Γ by adding the base coordinates and adding the central ones with extra term (a_i a'_j mod d_ij)_{i<j}. This is the upper-triangular bilinear cocycle; its pullback to the absolute Galois group of Q along the χ_i has the vanishing cup classes just proved. Choose a continuous 1-cochain trivializing it; equivalently the joint coordinate map lifts to Γ, giving a Galois extension once surjectivity is checked. The lift surjects onto G by construction. Pick lifts in its image of the coordinate generators of G; the commutator of the i-th and j-th lifts is exactly the corresponding central generator. Thus the image contains M and is all of Γ. In the same calculation [Γ,Γ]=M. It follows that the maximal abelian subextension of E/Q is exactly K and therefore E∩Q^ab=K. As K is already abelian, KQ^ab=Q^ab.

By the group-homology Künneth formula (or H₂ of a finite abelian group), M is ∧²G. For any central relative group N with no cyclotomic overlap, the five-term sequence forces a surjection H₂(G,Z)→N; our lift realizes all of this budget. Every quotient of the central group is attained simultaneously by taking the corresponding fixed field; each remains cyclotomic-disjoint. For G=(Z/m)^r the optimum is m^(r(r−1)/2) in relative degree, with one marked central coordinate per unordered pair of generators.

## Simultaneous removal of all relative finite ramification

Fix the global lift. At each finite prime v we can specify a desired local lift with no relative inertia. At a marked prime ℓ_i, the entire local base image is along coordinate i, since the other factors split. The bilinear cocycle is zero on that coordinate and its zero-central lift is a homomorphism. At any other v the local base map is unramified: take a preimage of its Frobenius in Γ and lift the map from the procyclic unramified Galois group by sending its topological generator to that preimage. Either choice adds no relative inertia.

The difference between the actual and desired lift on the decomposition group is an ordinary continuous character to M, because the kernel is central. Its restriction to inertia can be globally canceled without disturbing any other finite inertia: by local class field theory the restriction is a character of Z_v^× and factors mod v^b for some b. The corresponding global character through Q(ζ_{v^b}) matches that inertia character, since this cyclotomic field is totally ramified at v, and is unramified at every other finite prime. Sign conventions can be fixed by choosing the inverse when needed. There are only finitely many nonzero corrections because the original lift defines a finite number field. Twist by their sum. The result is still a lift and still surjects by the same marked commutators. It induces the desired inertia at every finite place, so E/K is everywhere unramified at finite primes. If |G| is odd, the whole group Γ has odd order, complex conjugation is trivial and both fields are totally real. For even |G| this finite twist argument does not prescribe the infinite-place signs.

This extends the finite-unramified statement to all cyclic factors and exponents. For the elementary 2-case, compare [Gauss's explicit Rédei construction](https://github.com/eliottcassidy2000/math/commit/88e1eaf23efe70510dc6db63c0781809015ad197), which also controls the real places in that construction.

## Four concrete configurations

For rank 3 and uniform m, splitting choices verified by exact modular powering:
- m=2: ℓ=(5,29,109); relative degree 8.
- m=3: ℓ=(7,181,673); relative degree 27.
- m=4: ℓ=(17,353,9601); relative degree 64.
- m=8: ℓ=(17,4657,11969); relative degree 512.

Each prime is 1 mod 2m; for every pair u,v in a row, u^((v−1)/m)=1 mod v and symmetrically. These identify base fields; no defining polynomial for the lifted E is claimed. A group presentation is explicit and the arithmetic realization is by the cohomological lift above.
