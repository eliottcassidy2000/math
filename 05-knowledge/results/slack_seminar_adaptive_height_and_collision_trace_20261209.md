# Seminar handoff: deep coordinates and marked collision traces

December 9, 2026. Continues [the adaptive determinant atlas](adaptive_determinant_arithmetic_atlas_20261209.md), [the half-trace overlap](half_trace_pythagorean_petersen_gluing_20261209.md), and [the seminar's gauge and secant notes](slack_seminar_gauge_height_secant_20261209.md). These calculations concern bounded observations and finite fibers, not a proof of abc or the Jacobian conjecture.

## A fixed packet with growing height and controlled repeated-prime depth

Fix even M. For coprime positive u,v of opposite parity, take A=v²−u², B=2uv, C=v²+u² and x=A²/C². If u≡1 and v≡2 modulo M, the primitive marked tuple (A²,B²,C²) is congruent to (9,16,25) modulo M. Both x and 1−x are rational squares.

The one-parameter family u=1+Mt, v=2u+M is primitive because gcd(u,v)=gcd(u,M)=1. It approaches x=9/25 in the real view while its reduced denominator C² tends to infinity. Within this family take u=p^k with p coprime to 2M and k a multiple of the order mod M. Then log(ABC/rad(ABC))≥log u−O(1): B alone contains the pure p^k contribution. This is an explicit sparse exception to the seminar's average bound.

For a stronger exception allow the approach to be two-parameter. Fix distinct odd p,q coprime to M, choose f,g with p^f=q^g=1 mod M, and take u=p^(fk), v=2q^(gℓ). Irrationality of f log p/(g log q), and approximation by integers, give arbitrarily large k,ℓ with v/u→2. The very same finite congruences, square classes and real limit hold. Now B=4p^(fk)q^(gℓ), so rad(B)=2pq. Therefore log(ABC/rad(ABC))≥2 log u−O(1), asymptotically at least half of log(C²). This puts a fixed prime bank on the even leg rather than on the hypotenuse and does not claim any saving on the moving support of A or C.

## Marked secants and the trace of actual collisions

For a shear H(x,y)=(x+f(y),y), the exact two-endpoint transport is the upper unitriangular matrix with upper entry the polynomial divided difference of f at the two endpoint y-values. Its vertical analogue is lower unitriangular. In a composition the second secant is evaluated at the two intermediate endpoints. Their product has determinant one and takes the original difference to the final difference. This is not the unmarked averaged derivative.

For a rational point over F_q of a finite étale fiber with d geometric points, use the diagonal projector e from the equality-pair scheme (or equivalently projection onto the basis of diagonal pairs). Write t_r for the number of fixed fiber points under the r-th power of Frobenius. On the vector space with basis the ordered geometric pairs, the trace of (1−e) times Frobenius to the r-th power is t_r(t_r−1). It vanishes for every 1≤r≤d iff d≤1: a nontrivial Frobenius cycle of length ℓ fixes at least ℓ points after ℓ steps, and the identity fixes all d. This is a finite detection theorem at a chosen finite étale fiber, not a global good-reduction assertion.

For a composition through a finite intermediate fiber, partition the fixed input points by their fixed intermediate images and call those counts t_{r,j}. The first-stage collision trace is sum_j t_{r,j}(t_{r,j}−1); the second-stage trace is sum_{i≠j} t_{r,i}t_{r,j}. Their sum is t_r(t_r−1). Each summand is a count, so cancellations between stages are impossible once the idempotent marks are retained.


## Prime density and the sharp two-equal-fiber extension bound

Take a nonempty Galois-stable set S of ordered marked pairs in a fixed good fiber, and let r be its number of Galois orbits. Burnside gives mean r for the corresponding fixed-pair trace under the finite Galois image. Chebotarev transports that mean to unramified primes. Since each prime contributes at most |S|, the density of primes seeing the mark is at least r/|S|. Equality iff every permutation with a fixed point acts identically on S, i.e. the faithful image on S acts freely. For the full distinct ordered pair set of a degree-d fiber, equality at 1/[d(d−1)] is exactly sharp 2-transitivity. This strengthens the single-stabilizer bound when there is more than one relevant orbit.

For two distinct rational intermediate points with equal geometric fiber size m, the first extension degree showing a pair across the intermediate fibers is the minimum lcm of a cycle length from each fiber. Over arbitrary permutations, its maximum is m for m≤2, m(m−1)/2 for odd m≥3, m(m/2−1) for m divisible by 4, and m(m/2−2) for m≡2 mod 4 with m≥6. An attaining pair is one m-cycle and the two near-half lengths coprime to m, specifically (m±1)/2 for odd m, m/2±1 for m divisible by four, and m/2±2 for m≡2 mod 4. For the upper bound if both split, the minimum cycle lengths give an lcm at most floor(m/2)². This bound suffices except m=6, where lengths in {1,2,3} have lcm at most six. If one fiber is an m-cycle and the other splits, look at the smallest part of the other. It is ≤floor(m/2). For even m a part m/2 only gives lcm m, and when m≡2 mod 4 the other exceptional part m/2−1 is even, so its lcm is at most m(m/2−1)/2 ≤ m(m/2−2). Two full m-cycles simply give m. Finite partition enumeration cross-checked the formula for m≤22. This is a permutation bound, not a realization statement about integral Keller maps.


## Fixed-target folded collisions for monomial covers

Let N=ab with characteristic coprime to N, Q a field size, and ζ a root of unity of N-th power one with ζ^a≠1 and ζ^Q=ζ^(-1). Swapped ordered pairs at target t∈F_Q* with ratio ζ are x,ζx, where x^(Q−1)=ζ and x^N=t. Set g=gcd(N,Q−1). By Bézout these equations have g simultaneous solutions iff ζ^(N/g)=t^((Q−1)/g), and zero otherwise. Indeed the compatibility equation is necessary by raising powers, and a Bézout combination constructs a shared value of x^g when it holds, after which there are g choices. Summation over ζ and division by two gives the unordered swap trace. For odd N, every allowed ζ has order coprime to g, since it divides Q+1, so target 1 sees every admissible swap ratio. For a=3,b=2,Q=7, the only admissible swap ratio is −1. Here g=6 and the equation is t=−1, where there are three unordered later-stage conjugate pairs and no rational endpoints. Target 1 does not see any swaps. Thus the exact fixed-target observable adds a multiplicative compatibility equation even after all reversal-orbit data are known.


## Tournament-marked prime transversals

Use the seminar's prime-ℓ monomial tower in a good characteristic where q has full order  (ℓ−1)ℓ^k modulo ℓ^(k+1). A full transversal with distinct middle images first descends unordered at ℓ^k. At degree ℓ^k t its multiplier has order d=(ℓ−1)/gcd(ℓ−1,t) and cycle type one fixed point plus (ℓ−1)/d cycles of length d (target 1 realizes it). No invariant tournament exists when d is even, since a power of the multiplier would be a nontrivial involution and could not preserve the edge joining a swapped pair. If d is odd no nontrivial power fixes an unordered pair: it fixes at most one vertex and cannot swap two. Thus its pair orbits have length d, and the exact number of invariant tournaments on the named transversal is 2^(ℓ(ℓ−1)/(2d)), choosing one arrow per pair orbit.

The minimum possible tournament-marked extension degree is therefore ℓ^k·2^v₂(ℓ−1). A circulant witness chooses winning differences from one orbit in each opposite pair of orbits of the odd-order subgroup of F_ℓ*. For a specified tournament the answer is ℓ^k(ℓ−1)/d_max, where d_max is its largest divisor of ℓ−1 realized by an automorphism having the multiplier cycle type. In particular, at a Fermat prime the tournament-marked depth always equals the full-label depth, despite the smaller unordered depth. This is a condition on the indicated monomial tower and marking, not a proof that any further Fermat entry is composite.


## Converse-folded named orientations and regularity

For a fixed multiplier of even order d≡2 mod 4, opposite pairs {x,−x} have orbits of length d/2 and all other unordered pairs have orbit length d. On opposite pairs the two endpoints swap after d/2 odd steps; on all other pairs the order returns unchanged after d even steps. Therefore both kinds allow one free arrow per orbit, giving 2^((ℓ²−1)/(2d)) named tournaments that the multiplier sends to their converses. If d is divisible by four the short orbit obstructs reversal. This count is for all named edge assignments, not only circulants.

For a fixed reversing involution with one fixed point and c pairs, the regularity coefficient from the seminar has factors (z_i+2+z_i^(-1)) for fixed-point and partner arcs, and (z_i+z_i^(-1)+z_j+z_j^(-1)) for each pair-to-pair contact. First choose which variable each contact contributes to; these choices are a labeled tournament on c sites. Let k_i be the resulting counts. The local constant term is [z^0](z+z^(-1))^(k_i)(z+2+z^(-1))=2 binom(k_i,floor(k_i/2)), for both parities. Hence the regular count is 2^c times the sum over labeled tournaments of the product of these central binomial coefficients without the factors 2. This permits score-sequence grouping and preserves the actual noncirculant marks.


## Asymptotic frequency of regular marks for the reversing involution

Let c→∞ and choose uniformly from the 2^(c²+c) tournaments reversed by the fixed involution. The probability of regularity is (πc)^(-c/2) exp(O(c^(3/4))). In the score sum let T now be uniform on labeled c-vertex tournaments, let k_i be its scores, and put b(k)=2^(-k)binom(k,floor(k/2)). Since sum k_i=binom(c,2), the probability is exactly 2^(-c) E[∏ b(k_i)].

With probability tending to 1 all scores lie within c^(3/4) of (c−1)/2, by binomial tails and a union bound. Uniform Stirling estimates there give b(k_i)=(2/sqrt(πc))(1+O(c^(-1/4))), yielding the lower bound. For the upper bound call a score low when it falls below this window. For a specified set S of s low scores, the total score in S is binom(s,2) plus a binomial variable with s(c−s) trials. Its deficit from the mean is at least s c^(3/4), so Hoeffding bounds the probability by exp(−Ω(s sqrt(c))); the case s=c is impossible. For all non-low vertices, b(k_i)≤(2/sqrt(πc))(1+O(c^(-1/4))) by monotonicity of b and Stirling. Each low vertex can improve this bound by at most a factor O(sqrt(c)). Summing over subsets leaves a factor at most (1+O(sqrt(c))exp(−Ω(sqrt(c))))^c=1+o(1). The low score tail therefore does not change the exponential constant.


## From the limiting density to an ordinary isomorphism count

The seminar's sharper prefactor for the regular proportion is (e^(-1/4)+o(1))(πc)^(-c/2). Its argument yields more than convergence of the mean: after multiplication by (πc)^(c/2), the weight W=∏_i 2^(-k_i-1) binom(k_i,floor(k_i/2)) converges in L¹ to e^(-1/4) and stays bounded in L². Specifically the quadratic score term has a bounded Gaussian-integral exponential moment for every fixed exponent, and the global bound with log c in the exponent is polynomial in c in every fixed moment, dominated by the exponentially small atypical-score probability. Since the density of the allocation tournament under the uniform regular-mark measure is W/E W, its law tends to the uniform tournament law in total variation.

A centralizer stabilizer projects faithfully into the automorphisms of the allocation tournament. The chosen representative of a pair may change, but this only changes sign, not which pair receives the contact. In the kernel, any nontrivial flip within a pair would change one of its arrows to the reversing involution's fixed vertex. Thus the kernel is trivial.

For a uniform allocation tournament let Z be its number of nonidentity automorphisms. An odd-order permutation of support s leaves no unordered pair touching the support fixed, so reduces the number of free orientations by at least half of s(c−s)+s(s−1)/2, hence by at least s(c−1)/4. Even-order permutations cannot act. In E Z² group pairs of permutations by their maximum support size s; there are at most (2c^s)² such pairs, and each joint event has probability at most 2^(-s(c−1)/4). Hence E Z²→0 exponentially. Cauchy–Schwarz transfers this to mean stabilizer size 1+o(1) under the regular-mark law, using its bounded L² density. The seminar's fusion lemma identifies centralizer orbits with ordinary self-converse isomorphism classes. Dividing the named count by 2^c c! by orbit averaging therefore gives

    number of regular self-converse tournament classes of order 2c+1
      ~ e^(-1/4) 2^(c²) / (c! (πc)^(c/2)).

This is for ordinary regular self-converse tournaments, not for a specified affine chart or Frobenius depth.


## Smallest-support symmetry through the fixed vertex

For a specified reversal pair, require the fixed vertex and that pair to carry a 3-cycle automorphism fixing everything else. Among uniform reversing marks this condition costs 2^(-2c+1): between the triple and each of the c−1 external pairs, three free bits must agree, and half the allowed internal marks are cyclic. Each vertex in the triple has one internal win and one external win per outside pair, so it is automatically balanced.

Among the external pairs, replace the usual single fixed vertex by a block of weight three. The local root-and-partner factor changes from z+2+z^(-1) to z²+z+z^(-1)+z^(-2). At a fixed score-allocation count k, the constant-term ratio of the new local factor to the old is k/(k+2) if k is even and 1 if k is odd. For the induced allocation tournament on u=c−1 pairs, almost all scores are u/2+O(u^(3/4)) and half are even up to o(u); the score parity vector is uniform on its fixed-XOR hyperplane. The product of the ratios tends to e^(-2) in probability, and the same holds for its mean under the regular allocation measure since it is bounded by one and that allocation law tends to uniform in total variation. Combining with P_(c−1)/P_c ~ sqrt(πc)e^(1/2) shows that the specified symmetry under regularity has probability asymptotic to 2^(-2c+1) sqrt(πc)e^(-3/2). No dominance over other automorphism types is claimed.
