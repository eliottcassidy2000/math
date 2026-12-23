# Typical positivity-generator order is THREE, despite the worst-case FIVE extremum

## Main theorem

Use the [classified order-r extreme rays](https://github.com/eliottcassidy2000/math/commit/e3bc7a74a7ef83e4972a136ea640501dc3f3d332) of signed binary-tree marginal positivity, r>=3. Uniformly choose a labeled Cayley tree T_N with N vertices (equivalently the unlabeled-carrier distribution of uniform sharp binary tuple families, after their coordinate colors and endpoint names are forgotten). Write D=diam(T_N) for its ordinary edge diameter, R_r(T_N) for the largest primitive extreme-ray total, and H_r(T_N) for the largest integer Hilbert-basis total.

Let p_r=P(Poisson(1)>=r-1). Then, uniformly over all integers 3<=r<=N,

    log R_r(T_N) / D = p_r log(r-1) + o_P(1),
    log H_r(T_N) / D = p_r log(r-1) + o_P(1).

Consequently with probability tending to one, order **r=3 uniquely** maximizes both primitive and Hilbert-basis total over all marginal orders. This is the opposite of the worst-case over N-word carriers, which uniquely favors r=5 eventually. The geometric exponent is now proportional to typical diameter, not to the total vertex count:

    log max_r H_r(T_N) / D -> (1-2/e) log 2.

This is an exact asymptotic theorem for an explicitly uniform tree carrier; no assertion is made about prime-derived carriers or about a Fermat/Pollock theorem.

## 1. Deterministic weighted-diameter formula

Mark a vertex if its physical degree is at least r+1. Let W_r(T) be the maximum number of marked vertices on any simple path, allowing a singleton path. The extreme-ray classification gives exactly

    R_r(T)=1 if W_r=0,
    R_r(T)=r(r-1)^(W_r-1) otherwise.

To see the upper bound, each genuine nonroot division requires at least r children in addition to its entering edge, so both it and the root splitter must be marked. Along any root-to-descendant path at most W_r-1 genuine nonroot splits occur. Conversely take a maximizing path with marked endpoints (truncate unmarked ends). Use its first vertex as the root, select r+1 children there including the continuation, and at each marked nonroot vertex on the path split into r children including the continuation if there is one. All unused subbranches STOP, and intervening unmarked vertices PASS. At the final marked vertex split into r children, which stop. These choices are possible because the path is simple and each marked vertex has the requisite degree; distinct offpath branches cannot intersect in a tree. The exponent is exactly W_r-1. The singleton marked path gives one root split, and the all-unmarked case has only point atoms.

This formula computes the primitive maximum in O(N) time for each r via the maximum vertex-weighted path, without enumerating rays. For the Hilbert basis, conic Carathéodory in N cut-register dimensions writes an indecomposable integer record as a nonnegative combination of <=N primitive extreme rays. If any coefficient >=1 subtract that integral ray; either the record is that primitive ray, or it decomposes. Thus R_r<=H_r<=N R_r. This uniform sandwich costs only log N in the log statistic.

## 2. Random tree path law, with simultaneous degree control

Fix an ordered simple path of k vertices, 2<=k<N. Conditional on the edges of that path being contained in the uniform Cayley tree, contract the path to one vertex of weight k, all other vertices having weight one. Weighted Prüfer enumeration shows that its contracted degree is

    M=1+Bin(N-k-1,k/N).

Conditional on M, its M attachment endpoints are independent uniform choices among the k ORIGINAL path vertices. Indeed each tree after contraction has k^M possible attachments, and every attachment produces a unique uncontracted tree containing the path. In the weighted Prüfer tree the contracted degree is one plus its occurrences in the independent weighted Prüfer word. Thus the extra degrees of the path vertices are an exact multinomial occupancy bank, plus their existing path degrees 1 at endpoints and 2 in the interior.

Put epsilon=(log N)^(-2). For C(log N)^5<=k<=N^(2/3), uniformly over fixed path and r, Chernoff gives

    P(|M/k-1|>epsilon) <= C1 exp(-c1 epsilon^2 k)

for all sufficiently large N, adjusting constants to absorb the O(k/N+1/k) bias. Conditional on the good M, each interior vertex has probability P(Bin(M,1/k)>=r-1)=p_r+O(epsilon), uniformly even in r (binomial-Poisson total variation is at most M/k^2 and the Poisson means differ by O(epsilon)). Changing one attachment endpoint changes the number of marked internal vertices by at most two. McDiarmid on the M independent endpoints gives tail <=C2 exp(-c2 epsilon^2 k) for an O(epsilon k) deviation. Endpoints change the count by at most two. Hence

    #marked on path = p_r (k-1)+O(epsilon k+1)

except with probability C3 exp(-c3 epsilon^2 k), conditional on the fixed path appearing.

This actually holds on ALL realized paths in the length range and for ALL r with probability 1-o(1). For each fixed k the sum over ordered distinct path labels of the probability that the path occurs is the expected actual number of such paths, at most N(N-1) (each ordered endpoint pair determines at most one). Multiply the conditional tail by this sum; union over at most N choices of k and N choices of r. The logarithmic cutoff C(log N)^5 with sufficiently large constant makes the error tend to zero. This avoids incorrectly counting N^k candidate paths as independent events.

## 3. Diameter controls the remaining ranges

The probability a given labeled k-vertex path is included is k/N^(k-1), by the same weighted Cayley count. Hence the expected number of ordered paths of k vertices is

    (N)_k k/N^(k-1) <= N k exp(-k(k-1)/(2N)).

At k=floor(N^(2/3)) this tends to zero. Any longer path contains such a subpath, so D<N^(2/3) with high probability. Conversely the distance L between two fixed labels satisfies

    P(L=l)=(N-2)_(l-1) (l+1)/N^l <= (l+1)/N.

Consequently P(D<N^(2/5))<=P(L<N^(2/5))=O(N^(-1/5)). Thus D dominates every polylogarithm with high probability. For long paths the simultaneous occupancy estimate applies, and a diameter path yields W_r>=p_r D-O(epsilon D+1); any maximal weighted path is either long and bounded by p_r D+O(epsilon D+1), or shorter than C(log N)^5. It follows simultaneously for all r that

    |W_r-p_r D| <= O(epsilon D+(log N)^5).

Multiply by log(r-1)<=log N and account for the root prefactor log r / D. The error tends to zero in probability. The Hilbert-basis logarithmic sandwich is negligible since log N/D tends to zero.

Finally p_(r+1)<=p_r/r, by shifting the Poisson factorial tail, and log(r)/(r log(r-1))<1 for r>=3. Hence p_r log(r-1) strictly decreases with r, with a fixed positive gap between r=3 and r=4. Uniform convergence yields the asserted unique typical optimizer. At r=1, integer cut coordinates in [0,M] split into M cube-vertex profiles of total one; r=2 has the peer's total-one/two curvature decomposition. Neither competes with the typical r3 growth. The proof does not require a continuum random tree theorem.

## 4. Exact expected primitive-ray count and annealed exponential rate (separate observable)

The same classification gives a distinct count law. A nonatom ray is a connected active subtree whose allowable degrees are 1,2,>=r+1, with a distinguished branching root. In a uniform N-vertex Cayley tree, a specified k-vertex subtree appears with probability k/N^(k-1). Define

    phi_r(z)=1+z+sum_{j>=r} z^j/j!,
    psi_r(z)=sum_{j>=r+1} z^j/j!.

By Prüfer counts, the exact average number of nonatom primitive rays is

    sum_{k=r+2}^N binom(N,k) k/N^(k-1)
          * k (k-2)! [z^(k-2)] phi_r(z)^(k-1) psi_r'(z).

The factor k chooses the unique branching root, which requires degree-1>=r; nonroot degrees are 1,2 or >=r+1. Add N point atoms.

Equivalently let T(z)=z exp(T(z)) be the ordinary rooted Cayley EGF and U=T(z) phi_r(U). Off-active branches at each vertex are ordinary rooted trees, independent and unordered; active nonroot descendants are STOP, PASS or SPLIT (>=r children). A nonatom root takes at least r+1 active children. The EGF of trees with a marked ray is therefore T(z)+T(z) psi_r(U(z)). Its coefficients count actual tree/ray pairs and must match the Prüfer formula.

For fixed r the positive solution tau phi_r'(tau)=phi_r(tau) is unique (the left-minus-right function has derivative tau phi''>0). Put x=tau/phi_r(tau), z_*=x exp(-x). Here 0<x<1, so the ordinary tree EGF is analytic at z_*<1/e. Inversion at the nondegenerate critical point gives U= tau-sqrt[2 phi_r(tau)/(phi''_r(tau)(1-x))] sqrt(1-z/z_*)+O(1-z/z_*). The aperiodic nonnegative implicit tree series has no other dominant singularity (its allowed degrees include 0 and 1; the implicit characteristic equality at a nonpositive-real boundary point would require equality of phases, forcing the positive real boundary). Standard square-root coefficient transfer and Stirling then give

    E[#rays] ~ C_r N gamma_r^N,
    gamma_r=1/(e z_*),
    C_r=x psi_r'(tau) sqrt[phi_r(tau)/(phi''_r(tau)(1-x))].

Numerical bases gamma_3=1.26447614, gamma_4=1.17222500, gamma_5=1.12020662, gamma_6=1.08831678. This expected count is not the typical largest primitive mass: it tracks a different statistic, with an exponential number of choices even while the maximum log mass scales by diameter.

## 5. Independent implementation check (illustrative)

Sample independent Prüfer words using a seeded xorshift RNG, construct the trees, and compute W_r via the two largest downward weighted arms at every vertex. At N=100, among 300 trees the maximizing primitive orders were r3:288, r4:11, r5:1; at N=1000 all 300 favored r3; at N=10000 all 100 favored r3. At N=10000 mean log R3/D was 0.181707 against limit (1-2/e)log2=0.18316..., and mean log R5/D was 0.038180. These samples are only illustrative; the simultaneous conditional path concentration is the proof.

## Archive crosswalk

- [Active-tree unit residual forces a repeated low level](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/active-tree-unit-residual-forces-low-level-repeat.md): the physically permitted closing row restricts dyadic magnitudes. Here marking high physical degree rather than abstract depth gives the exact weighted diameter and a different typical exponent.
- [Aggregate crown gcd/lcm Hilbert multiplicity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/aggregate-crown-gcd-lcm-hilbert-multiplicity.md): distinguishes collision scale, torsion and Hilbert growth. Here the annealed ray count, max primitive mass and Hilbert-basis max are three separate observables, the last two asymptotically equivalent only logarithmically.
- [Catalan tree popcount exact degree barrier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-tree-popcount-exact-degree-barrier.md): an entire modular palette forces large physical degree rather than just binary address length. Our random-tree spine law provides a sharp statistical restriction on how often a degree threshold can occur along any physical path.

Thus the user-suggested 3->5 distinction has a precise extremal-versus-typical form in this named tree model. This does not identify prime/gap or actual tournament behavior with a random Cayley carrier.
