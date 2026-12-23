# Universal critical projection window for growing heterogeneous alphabet banks

The [fixed-excess projection theorem](https://github.com/eliottcassidy2000/math/commit/10908be8d9656665e149839f76ba34b38c731a29) suggested sqrt(m) as the first scale where repeated slots must be kept. They can be priced exactly at this scale, for ANY heterogeneous appended bank, not just all bits or one large alphabet.

Let P_m be uniform on sharp full-active binary families with m words. Append named alphabets q_i>=2, now depending on m, with total excess r=sum_i r_i, r_i=q_i−1. Let Q_m be the projection of the uniform extended family. If r/sqrt(m)→c∈[0,∞), then

 log(dQ_m/dP_m) => N(−c²(e−2)/2, c²(e−2)),
 ||Q_m−P_m||_TV → 2 Φ(c sqrt(e−2)/2)−1,

where Φ is the standard normal CDF. For c=0 the right side is zero. The entire result is independent of how the growing excess is distributed among alphabets. Shape effects from repeated slots survive in the *unnormalized* count but cancel from the normalized fluctuation. This is only the critical window; nothing here asserts a supercritical limit.

## 1. Reweight labeled excess units by the exact local collision factor

On the old binary carrier put D_v=deg(v), u_v=2^D_v, S=sum u_v and p_v=u_v/S. Give each of the r excess units a temporary distinct name, with r_i of color i. Independently place them into old vertices with probabilities p_v. Let a_{iv} be the resulting color counts, j_v=sum_i a_{iv}. The simultaneous lift formula is exactly
 L = (prod_i q_i) (S/2)^r E_alloc[prod_v κ(a_v,D_v)],
 κ(a,D) = 2^j W(a) prod_i a_i! · (j+1)^D / 2^(jD).
Indeed iid allocations of units to vertices have multiplicity prod_i r_i! /prod_{i,v}a_{iv}!, and the factor converts each probability to the local unweighted lift weight. For j=0,1 the factor is 1. For a single repeated pair (j=2),
 κ_same(D)=(4/3)(3/4)^D,
 κ_different(D)=4(3/4)^D.
These are the two possible old-slot corrections. They are not interchangeable at finite m.

For every j>=2 and D>=1, the local closed census gives
 W(a) prod_i a_i! <= (j+1)^(j−2),
 hence κ(a,D)<= (j+1)^(j−1) <= e^j j!.
The first inequality follows by dropping inactive coordinates and using (j+1−a_i)^(a_i−1)<=(j+1)^(a_i−1) on all active ones. The second uses ((j+1)/2^j)^D <= (j+1)/2^j. The final elementary bound follows from j! >= (j/e)^j and (1+1/j)^(j−1)/j <=1 for j>=2. This bound is important: high collision multiplicities cannot be discarded just because their probabilities are small.

## 2. Conditional collision limit on typical old carriers

The old tree is uniform Cayley under a random vertex labeling, so its D_v=1+X_v have multinomial occupancy X. For each fixed b>=1,
 (1/m)sum b^D_v → b e^(b−1) in probability.
This follows from the exact one- and two-coordinate Pruefer moment formulas (variance O(1/m)). In particular S/m→2e,
 m sum p_v² → e,
 m sum p_v² κ_same(D_v) → 1,
 m sum p_v² κ_different(D_v) → 3.
The latter two follow directly from sum 3^D_v/m→3e², sum 4^D_v/m→4e³. Also r³ sum p_v³=o_P(1), and r max p_v=o_P(1): the empirical eighth moment of u has bounded expectation, so max u≤m^ε with high probability for any fixed ε>0 by choosing a sufficiently high fixed moment. For each fixed D=d, the empirical fraction converges to the distribution 1+Pois(1) by the one/two-vertex multinomial limit. Tails of the p_v²-weighted degree distribution are uniformly small in probability by any higher fixed moment.

Write M_s=sum_i binom(r_i,2) and M_d=binom(r,2)−M_s. We claim
 log E_alloc prod_v κ = (1−e)M_s/m+(3−e)M_d/m+o_P(1).
Here are details of the rare-collision argument, conditional on any deterministic old-array sequence with the typical limits above. Pass to a subsequence so M_s/m and M_d/m converge (bounded). For each of the two pair-color types and for any finite collection of named degree values, count collided unordered pairs of units landing at a vertex of that degree. Joint factorial moments converge to those of independent Poisson random variables with means M_type sum_{v:D_v=d}p_v². Indeed for any fixed k the disjoint k pairs contribute their exact independent probabilities (unit choices independent); selecting pairs with a shared unit costs o(1). More explicitly a connected component of overlapping pair events on j>=3 units forces those j units to the same vertex; the sum over choices is bounded by C_k r^j sum p_v^j, which tends to zero by r³ sum p_v³→0 and r p_max→0. The number of disjoint-pair selections with any prescribed finite list of types differs from the unconstrained product of type counts by O_k(r^(2k−1)), so the factorial-moment limit holds even if one type has vanishing limit. Standard factorial moment convergence gives the finite marked Poisson limit; it can also be obtained from the same inclusion-exclusion expansion and its bounded exponential-moment tails below. With high probability no triple occurs, since its expected number is at most binom(r,3) sum p³. Omitting all marks above a cutoff changes the collision count with probability at most binom(r,2) sum_{v:D_v>cutoff}p² and hence has vanishing effect as the cutoff grows.

To pass expectations of the product, on allocations with only singles and pairs its p-th power (fixed p>1) is at most 3^(p N_pair), since κ<=3 for D>=1. Expand over disjoint matchings of collided pairs; the expectation on this no-triple event is at most
 sum_{k>=0} [3^p r² sum p_v²/2]^k/k!,
uniformly bounded. Thus these products are uniformly integrable. We must separately bound the contribution from at least one triple to the original expectation (not just its probability). Partition the labeled units into their collision clusters. For a cluster of j>=2 units, ignoring restrictions that other clusters occupy separate vertices bounds its summed weighted probability by H_j=e^j j! sum p_v^j. Singletons have total weight 1. Summing over set partitions and dropping the disjointness constraint on choices gives upper bound exp(sum_{j>=2} binom(r,j) H_j), and the part with at least one cluster of size>=3 is bounded by
 exp(sum_{j>=2} binom(r,j)H_j) sum_{j>=3} binom(r,j)H_j.
The j=2 term is O(1); the j>=3 sum is <= e³ r³ sum p_v³/(1−e r p_max)=o(1). These are deterministic bounds on the typical subsequence. Therefore no higher collision cluster contributes to the limit.

The independent Poisson product expectation is exp(sum_{type,d} λ_(type,d)(κ_type(d)−1)). The tail of this sum is bounded by the p²-weighted degree tail because the pair κ are bounded. Substitution of the marked moment limits gives the claimed logarithm. Every subsequence has a further subsequence of the two type counts with convergent scaled values, so this asymptotic holds in probability without assuming any limit of the alphabet-profile shape.

Equivalently
 log E_alloc prod κ = [(3−e)r²−2sum_i r_i²]/(2m)+o_P(1),
since r/m→0. This is the finite-pair mixed seam that survives at the critical scale.

## 3. It cancels exactly from the likelihood ratio

The exact sharp family census gives the mean lift count
 E_P L=(prod_i q_i) m^r (1+r/m)^(m+k−3) prod_i(1+(r−r_i)/m)^(r_i−1),
where k is the number of new coordinates (0<=k<=r). Uniform Taylor expansion for r=O(sqrt(m)) gives
 log E_P L = log(prod q_i)+r log(em)+(r²/2−sum_i r_i²)/m+o(1).
Indeed the summed cubic/higher error and the second-order terms from the factors of exponent O(r) are O(r³/m² + r/m)=o(1).

By the exact fixed-carrier CLT,
 sqrt(m)(S/(2em)−1) => N(0,e−2).
Therefore r log(S/(2em)) => N(0,c²(e−2)), as r=O(sqrt m) and S/(2em)−1=O_P(1/sqrt m).
Now subtract the exact log mean from the log allocation formula. The profile-dependent sum_i r_i² cancels:
 log(L/E_P L) = r log(S/(2em)) − (e−2)r²/(2m)+o_P(1).
This proves the stated lognormal likelihood law. Its limit has expectation exactly1 and every finite likelihood ratio also has expectation1; nonnegative distribution convergence with matching first moments implies uniform integrability. Hence TV converges to one half the expected absolute difference of this lognormal variable from1. Completing the square in the Gaussian integral yields 2Φ(c sqrt(e−2)/2)−1.

At c=1 the limit is a positive constant rather than the vanishing fixed-bank variation. The hidden shape corrections were (1−e)c²/2 for one large alphabet and (3−e)c²/2 for all binary additions. They differ by c² before mean normalization, yet give exactly the same final tilt. This is a concrete cancellation of two different local defects, not an analogy based on a shared scale.

## Archive crosswalk

- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): temporarily name all repeated units and retain same/different color pair collisions. The two pair costs are precisely the mixed seam that must be carried into the mean.
- [Coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/coherence-vs-cost): deleting coordinates commutes at the object level; at the stochastic level the genuine overlap price cancels only after comparing exact census means.
- [Sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging): the triple-or-higher exception bound controls the weighted expectation, not just rarity, using a convergent cluster majorant.
- Shannon's [typical versus extremal marked-path theorem](https://github.com/eliottcassidy2000/math/commit/611aa3b9744db3636630939571a14c228d18dcef) motivates the distinction; the critical tilt here is a different exact statistic of the same canonical random tree.

This is an exact asymptotic theorem for the uniform sharp binary-carrier model. It neither assumes prime independence nor solves an unrestricted number-theoretic conjecture.
