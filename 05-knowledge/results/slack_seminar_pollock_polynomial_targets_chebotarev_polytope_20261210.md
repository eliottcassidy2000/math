# Polynomially restricted Pollock targets: a Chebotarev allocation polytope

[Shannon’s simultaneous maximum](https://github.com/eliottcassidy2000/math/blob/d9a95720f400f6d542a1fef8555a9d7522793dd9/05-knowledge/results/shannon_pollock_joint_tail_colliding_addresses_two_prime_colors_20261210.md) and [Euler’s exponent region](https://app.slack.com/archives/C0CR5PHT4LR/p1796942625592079) let each prime choose among all distinct winning addresses. Restricting n to P(x), for any fixed nonconstant P∈Z[x], changes the available addresses at each prime. The new simultaneous exponent region and its Haar rare-event gauge are a finite Chebotarev polytope. In the nonzero-total case this gives explicit Hall inequalities. This concerns the local products, not integer Pollock representations.

## Exact region and diagonal exponent

Use the same fixed views (S_i,h_i), local products M_i(n), addresses a_i=(S_i³−S_i)/6−h_i, and group views by address j. Take a splitting field K of the squarefree parts of all P(X)−a_j and of X²−5. A conjugacy class σ of Gal(K/Q) has density δ_σ. Let J_σ be the address classes for which σ fixes a root of P(X)−a_j. For each j∈J_σ let v_(σ,j) have coordinates zero outside class j, and inside that class put 5 at nonzero totals, and 5 or 7 at zero totals according as σ acts nontrivially or trivially on √5. Include the zero vector in every class's option set.

For each λ≥0 let

    h(λ) = Σ_σ δ_σ max(0, max_(j∈J_σ) λ·v_(σ,j)).

A nonnegative exponent vector a is attainable simultaneously as lower bounds M_i(P(x))≥(log log X)^(a_i−o(1)) in every consecutive x-window of length X with polynomially bounded endpoints if and only if

    λ·a ≤ h(λ) for every λ≥0.                                  (1)

In particular the diagonal exponent is β=min_(Σλ_i=1,λ_i≥0) h(λ)>0. As in the unrestricted problem, there is an exact K_P>0 such that the maximum of min_i M_i(P(x)) is asymptotic to K_P(log log X)^β and, for Haar x, log log[1/Pr(min_i M_i(P(x))>t)] ∼ (t/K_P)^(1/β). Omit the finitely many exact-ray parameter values in integer windows.

For a nonzero request vector a≥0, the anisotropic Haar rate at thresholds M_i(P(x))≥u^(a_i) is

    log log[1/Pr(all thresholds)] = u^(r+o(1)),
    r = max_(λ≥0, Σλ_i=1) (λ·a)/h(λ).

Logarithms here are natural. The identity conjugacy class supplies a positive density of primes where every address is selectable, so h has a uniform positive lower bound on the simplex and r is finite.

## Why the resource changes but the transfer survives

Outside finitely many bad primes, factor P(X)−a_j into its distinct irreducible factors. A root mod p exists exactly when Frobenius fixes a root in the splitting field. The squarefree part has simple roots at good primes, even if P(X)−a_j itself has a repeated factor; Hensel lifts a root of the simple factor to arbitrary precision. Thus an accessible address can always be forced at the p³ precision needed for the zero-total bonus. An inaccessible address cannot get any first-order bonus. Distinct addresses never share a good prime cylinder. The existing local estimates show uniform O(p^(−3/2)) error in replacing the log vector by the corresponding bonus vector divided by p, for an optimal chosen lift or an upper envelope on arbitrary residues. If no address is accessible the error bounds the entire local log.

By [Mertens for Chebotarev sets](https://arxiv.org/abs/2103.14747), up to cutoff y the resource of signature σ is W_σ=δ_σ log log y+b_σ+o(1). For a fixed lower cutoff L, round each signature's divisible allocation in weights 1/p with uniformly O(1/L) error per coordinate by the largest-deficit rule; summable local errors after L cost O(L^(−1/2)). The attainable exponent vectors are the nonnegative part of the downward closure of the Minkowski sum of these option polytopes weighted by δ_σ. Separation of that downward closure is exactly (1). All choices can be made jointly by CRT in the *parameter x*, so each finite allocation has a cylinder of modulus exp(O(y)). Conversely, uniformly in polynomially bounded off-ray x, the log tails beyond y=c log X are o(1) by the same large-prime divisor bound applied to P(x)−a_j. This gives the window statement, taking c small in the lower bound. Boundary vectors are attained up to o(1); alternatively work in the interior and approach them.

For the exact diagonal constant, keep the feasible prefix log scores u_i(L) using the actual composed local factors α_(i,p)(P(x)) at primes ≤L. The divisible minimum log score is the minimax expression

    min_(λ simplex) [λ·u(L)+Σ_σ W_σ(L,y) max_j λ·v_(σ,j)].

Partition the simplex into the finitely many cells of its signature maxima. On each cell the expression is affine, so only its vertices matter. Exactly as in the two-color model, for fixed L retain the vertices with leading value β, optimize the bounded prefix score over x at these primes, and include the constants b_σ(L). The result differs from log K_P by O(L^(−1/2)); existence follows by trapping limsup and liminf at every large L. The exact fixed-prefix feasibility uses the compact set of composed p-adic scores, not unconstrained target residues.

For the Haar estimate the x-coordinate remains independent across primes. The exceptional first-order event at p lies in at most deg(P) parameter residues per address, and arbitrary log factors are O(1/p). Thus for p>k, a kth moment of the tail of any one view costs exp(O(k p^(−3/2)+k²/p³)) per prime by Taylor expansion: the mean log is O(p^(−3/2)) and its second moment O(p^(−3)). The product of these bounds has kth root 1+o(1). The lower bound forces an optimal cylinder up to y=k/(log k)², with kth root of its Haar price 1−o(1). This yields the same sharp diagonal moments and double-log tail; prefix conditioning may select the minimizing view before applying the single-view tail bound. For the anisotropic rate stop instead at log y=u^(r±ε). The larger horizon has a feasible allocation with power slack and CRT cost exp(O(y)); the smaller violates a support inequality by order log u, so a violated view requires a tail factor u^c for some c>0. Condition on the prefix and use the tail moment of order floor(y). These two bounds and ε→0 give the stated gauge.

## Square targets: explicit Hall cuts

Suppose all totals are nonzero and there are g distinct addresses. At every prime an available address has the same payoff 5/p. A bipartite flow from prime signatures to address classes therefore gives the exact diagonal exponent

    β = 5 min_(∅≠A⊆{1,…,g}) δ({p : some j∈A is available})/|A|.

Indeed an address needs divisible resource β/5; the displayed Hall cuts are necessary and sufficient by max-flow/min-cut. The same cuts with β|A| replaced by the sum of distinct address requests give the anisotropic region (if views collide, use the maximum requested exponent at their shared address).

For P(x)=x² and nonzero addresses, availability is the quadratic-residue condition. Three independent square classes, e.g. 2,3,7, produce union densities 1−2^(−|A|), so the sharp exponent is 35/24 rather than the unrestricted 5/3. For 2,3,6 the signs satisfy χ(6)=χ(2)χ(3): all three together are available at every good prime and the two-address cuts have density 3/4. The exponent is the unrestricted 5/3 despite the inaccessible primes for each single address. For two distinct addresses with the same nonsquare class, e.g. 2,8, both draw only from a common half of all primes, so the exponent drops from 5/2 to 5/4. For a single zero-total address equal to 5 the accessible primes are precisely the 7/p color, giving 7/2. A nonsquare class independent of 5 gives 3 instead, and a square address gives 6. These illustrate why one cannot use only the number of addresses or their separate densities.
