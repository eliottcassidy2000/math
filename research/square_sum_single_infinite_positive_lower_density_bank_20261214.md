# A single infinite square-sum bank beats the periodic density at every large cutoff

**Proved.** Fix a positive center C with nonsquare D=2C, and let B be any infinite periodic independent set of admissible roots for port labels t²−C. If its density is β, there is a single infinite independent port bank A with
```
|A ∩ [1,M]| ≥ (1+β)M/2 − O_{C,B}(M sqrt(log log M / log M))
```
for all sufficiently large M. At center 23 this gives lower density at least 9573/10780. Moreover an infinite induced subdivided star can retain this lower density of port roots, if leaf heights are not required to stay within the port cutoff. This is not an optimality claim for height: [a separate bounded-window construction](https://github.com/eliottcassidy2000/math/blob/795c4c93d90d9c87eae80660b960af36eafadbab/research/square_sum_center23_beats_every_periodic_bank_20261214.md) attains a higher finite-cutoff density. The new point is compatibility of all cutoffs.

The [finite-window large-prime test](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md) uses p>3M to prohibit all contacts. Here let K(t)=4+√(log(t+16) log log(t+16)). Take G to be the roots outside B with t²>D and a prime p>tK(t) dividing F(t)=t²−D. For such t, every partner s has 3s>tK(t): if s≤t there is no edge by the old window test, and if s>t the same test with M=s gives the claimed bound. In particular G is independent: in any alleged pair the larger marked root cannot see the smaller one.

In each fixed progression modulo q, count t≤M for which p>MK(M), a sufficient condition to be marked. The Chebyshev mass proof for the finite-window test works with prime cutoff X=MK(M). The progression main term for small primes is (M/q)log X+O_{C,q}(M); weighted CRT counting errors are O(log M·π(X))=O(MK(M)). The total mass is (2M/q)log M+O(M), so dividing the large-prime mass by 2log M gives at least M/(2q)−O_{C,q}(MK(M)/log M) marked roots in each omitted class. This step spends a slowly growing margin at essentially the original rate.

## The price of removing future neighbors

Take A=G ∪ (B ∖ N(G)), using the full infinite neighborhood. Any edge from t∈G to s≤M starts at t≤T=O(M/K(M)): the inequality 3M>tK(t) implies this for t≥√M by slow variation of K, and t<√M is already below that bound.

Here is a uniform first-moment bound for the whole off-diagonal rectangle, with no periodicity assumption:
```
# edges represented by t≤T, s≤M and t²>D = O_C(T(1+log(M/T))).
```
In a dyadic band U<t≤2U, the divisor d=z−s of F(t) satisfies cU²/M≤d≤2U for an absolute c>0 once U is large enough in terms of C. Given t and d, at most one s is recovered. Let ρ(d) count roots of F mod d. We have Σ_{d≤X}ρ(d)=O_C(X), the standard quadratic root-count mean. For example, its Dirichlet series is ζ(s)L(s,χ_D)/ζ(2s) times fixed bad-prime factors: at split good primes the local factor is (1+x)/(1−x), and at inert primes it is 1. The bad-prime corrections converge absolutely at 1 by the bounded prime-power root count, as do the coefficients of 1/ζ(2s). The coefficients of ζ(s)L(s,χ_D) have summatory function O_C(X) by Dirichlet hyperbola and bounded character sums. This proves the required mean. The number of (t,d) in the band is therefore at most
```
Σ_{max(1,cU²/M)≤d≤2U} (U/d+1) ρ(d) ≪_C U(1+log(M/U)).
```
Use partial summation and sum geometrically over the bands; the finitely many tiny t have finitely many partners. Thus the entire deletion from B through M is O_C(M log K(M)/K(M)), matching the claimed error scale. Both loss terms are o(M). No cutoffs or blocks are chosen after defining A.

## An infinite leaf lift with small port losses

A fixed prime P and a fixed nonzero h₀ mod P can be chosen so that D, D+h₀² and D+2h₀² are all nonsquares mod P. Indeed take a sufficiently large prime with χ_P(D)=−1 (Dirichlet in a fixed quadratic-character progression). Among h₀ mod P the two tests χ_P(D+h₀²)=χ_P(D+2h₀²)=−1 hold on P/4+O(√P) residues by expanding the two indicator factors, discarding their zero values, and applying the quadratic character sum bound to the two separable quadratics and their squarefree product. Discard h₀=0. All such choices are fixed before choosing leaves.

Read A in increasing order, skipping any future port declared forbidden by an earlier leaf. At a surviving root t, choose h≥1 with p=2t+h prime. Require h≡0 mod P if P∤t, and h≡h₀ mod P otherwise. Either case makes p a unit mod P, so Dirichlet lets h be as large as required. In addition choose the h values increasing by at least a factor of two and large enough that 3h/4 exceeds all ports processed so far. Use leaf L=C+hp. Center and leaf labels lie in the residue types C and C+h₀². The three nonsquare tests exclude every unwanted center–leaf and leaf–leaf adjacency and exclude equality with a port, since a port equaling one of these labels would give a square congruent to D or D+h₀². Heights can be taken strictly increasing, so all leaves are distinct.

If a port of root w contacts L, factor hp=(z−w)(z+w). The smaller factor g=z−w is positive and less than p, so it divides h. If g=h, then w=t. Otherwise g≤h/2, and w=(hp/g−g)/2≥p−h/4≥3h/4. Mark these at most τ(h) false contacts forbidden. They cannot affect the past. Through M only h≤4M/3 can contribute a forbidden port, and geometric growth and the elementary divisor bound give O_ε(M^ε log M) deletions for each fixed ε>0. Thus the infinite star retains the lower port-root density. The argument does not place its leaves below M², and in particular does not assert that induced stars at all heights are nested with the same finite height coefficient.

## Hostile prefix check

With M=1600 and the displayed K, for centers 3,5,23,287 and before thinning by a periodic palette, the flagged root counts are 862,836,746,688. The numbers of edges to all other roots at most 1600 are 36,42,32,24; the partner counts are 35,40,29,22. No marked pair is an edge. In particular, the stronger K(t) mark does **not** imply isolation at every later cutoff. The exact enumeration is to sieve the largest prime divisor through M², then for every flagged t test each s≠t through M against the square set. Every encountered partner satisfies s>t and 3s>tK(t).
