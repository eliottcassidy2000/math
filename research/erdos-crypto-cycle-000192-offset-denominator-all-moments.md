# Cycle session 36/223 — 000192: all positive moments of the fixed-offset divisibility gate

Start 157, current 192, next 193. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000192-word-equations-length-undecidable) uses four consecutive divisibility conditions to recognize squares subject to a separate horn bound. [Neményi's concurrent exact minimax offset theorem](https://github.com/eliottcassidy2000/math/commit/72651a885fabd7e395f3f5160f3a025418677ec7) already proves the worst-denominator formula and consecutive uniqueness. The new extension is an all-positive-moments minimization and exact distribution recursion, not a duplicate of that result.

Write A for r distinct fixed integer offsets. For sufficiently large u let

D_A(u)=∏_(a∈A)(u+a)/lcm_(a∈A)(u+a).

We study u uniformly in one full residue period, namely lcm of all nonzero pair differences. This is enough because only divisibility levels below the maximum pair-difference valuation can supply a duplicate prime factor.

For a prime p, let n_j(u)=#{a∈A:p^j|u+a}. Then

v_p(D_A(u))=Σ_(j≥1)(n_j(u)−1)_+.

In particular E log D_A(u)=Σ_(p,j≥1) log p · (r−s_(p,j))/p^j, where s_(p,j) is the number of occupied residue classes of A modulo p^j. Consecutive offsets maximize every s_(p,j)=min(r,p^j), so minimize this expectation. This already gives an exact mean-log statement distinct from worst-case gap.

## Main theorem: uniform optimum for every positive moment
For every θ>0, consecutive offsets uniquely minimize E[D_A(u)^θ] among all r-element offset banks, up to translation. Thus their worst-case optimality is not bought by a larger typical denominator: it extends to ALL positive moments simultaneously.

Proof. Fix p and z=p^θ>1. In the p-ary residue trie, descend along the uniformly random residue of −u; a node containing k offsets contributes factor z^max(k−1,0) at its level. Take a finite depth H beyond every pair-difference valuation. At each node, its children carry counts k_1,…,k_p with total k. Let F_h(k) be the optimum expected remaining product for an unconstrained count tree of remaining depth h; allow repeated leaves for the lower-bound problem. Set F_0(k)=1. Recursively

F_h(k)=min_(Σk_i=k) (1/p)Σ_i g_(h−1)(k_i),
g_(h−1)(j)=z^max(j−1,0) F_(h−1)(j).

We prove inductively that g is nondecreasing and strictly discretely convex (positive second differences), while F is nondecreasing, positive and discretely convex. At h=0 the exponential factor is nondecreasing with strictly increasing differences starting from 0 at j=0→1 and z−1 at 1→2. The product of positive nondecreasing discretely convex sequences is discretely convex (expand the first difference as a sum of products of nonnegative nondecreasing terms); strictness here follows from the strictly increasing differences of the exponential factor. Hence splitting one unit from a child larger by at least two to a smaller child strictly reduces the mean of g. Therefore the minimum uses counts ⌊k/p⌋,⌈k/p⌉. The formula for that minimized F_h(k) linearly interpolates the values g(j) on the grid k=pj, so its integer differences are nondecreasing and it remains nondecreasing and discretely convex. This closes the induction.

Consecutive offsets realize that balanced allocation at every node of every prime's trie, because each residue class is an interval in the arithmetic progression of step p^j, and its p child residues split it evenly. Thus the lower bound at every prime is attainable simultaneously by the same set of offsets. Distinct primes' paths are independent under uniform u over the CRT residue period, and the product of their moment optima gives the global optimum.

For equality with any θ>0 every occupied trie node at every prime must split as evenly as possible. In such a tree, every level j has largest occupancy ≤ceil(r/p^j), so v_p(D_A(u))≤Σ_j floor((r−1)/p^j)=v_p((r−1)!) for all u. Neményi's exact worst-case denominator theorem then forces A consecutive. This proves strict uniqueness, not merely existence of one minimizer.

For any specific bank A, the same product recursion WITHOUT the minimization gives its exact probability generating polynomial for v_p(D_A). Combine the prime distributions by CRT to recover the full law of D_A, not just the first moment or maximum. This is a named overlap count, not a product of independent offset incidences within a prime.

## Exact small cases
For r=4 consecutive, D=2·gcd(u,3), hence mean10/3 and second moment44/3. For r=5 the denominator distribution is
D=2,4,6,8,12,24 with masses 1/6,1/12,1/3,1/12,1/6,1/6 respectively. Its mean is 28/3 and second moment 418/3. At r=6, the means are 162/5 and 2088 respectively. Verified independently by exact integer product/gcd/lcm over full periods for all translated offset sets containing zero and lying in [0,9] of sizes r=2,…,6: 9,36,84,126,126 banks. Both first and second moments were uniquely minimized by consecutive banks in every size. The all-θ proof does not depend on these finite checks.

For a d-th power gate, congruences v≡(-a)^d mod u+a pin v≡u^d mod L_A(u). Thus all the denominator laws price the first false power displacement, not just the square case. In particular r=d+1 consecutive offsets give a worst gap asymptotically u^(d+1)/d!, and minimize every positive moment of its denominator. A fifth offset gate for fourth powers has asymptotic worst gap u^5/24. This arithmetic statement alone does NOT construct the necessary independent length bound or establish the undecidability proof.

## Three archival roots and peer
- [Gilbreath record-chosen modulus and LCM law](https://github.com/eliottcassidy2000/math/commit/5cf886041b1de27fe682641d671c6fada18f9073): record-specific least common multiples are the sharp certification clock; the new distribution separates a worst CRT modulus from typical residue periods.
- [December reflected Frobenius near-saturation](https://github.com/eliottcassidy2000/math/commit/a908a4162ca9cf5abd678e72a126de6f13ebf56a): edge holes differ from bulk support. Here the exact exponent distribution distinguishes the rare first false square from merely maximizing its upper-bound denominator.
- [June S56 LRC14 consecutive-base lowness and lcm(13,14)](https://github.com/eliottcassidy2000/math/commit/249105d7c8082cc928552ef7fe3aa1c8718a9d9e): the binding-pair argument is separate from the unproved universal lowness lemma. The current theorem supplies an exact all-moment consecutive optimality mechanism, without importing it as a proof of the LRC statement.
- Cauchy's recent graph-cover component histogram keeps the full distribution of a named recursive overlap rather than just one extremal or mean case; here the p-adic trie records overlap at all depths and yields strict all-moment optimality. Hadamard's current border-horn calculation is complementary: the independent geometric upper bound must still be justified, and cannot be created by divisibility alone.

No open Erdős or word-equation theorem is newly resolved by this arithmetic extension.
