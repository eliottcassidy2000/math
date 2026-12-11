# Uniformly periodic address schedules in the bare Rule 30 tower cannot grow superlinearly

This concerns the bare **one-vertex-per-row** Rule 30 tournament: i→j for i<j iff B_(j−1)(i)=1. Session 153's [twin-tower and recognizable-series packet](session153_gadgets_20261103/connections/automata.md) motivates imposing a finite recurrent carrier. Here the geometry constrains such a carrier when it is used as an address map, rather than as a Hamilton path count. Compare the [arbitrary periodic affine corridor](euclid_rule30_periodic_affine_gap_barrier_20261211.md).

Suppose an induced embedding f:N→N has **uniformly periodic residues on a tail**: there is one N₀ such that for every k some positive period T_k satisfies f(j+T_k)≡f(j) mod 2^k for all j≥N₀. The periods may depend on k and need not themselves be powers of two. Then f(j)=O(j). No monotonicity of f is assumed. The uniformity of N₀ is essential to this argument; mere eventual periodicity separately at each precision is not the hypothesis.

## Proof: the far rim is a growth inequality

For fixed i, both functions of j in

    B_(j−1)(i) = B_(f(j)−1)(f(i))

are periodic on j≥N₀. The left trace has a pure dyadic period, and the right trace has one as a function of its time, so is unchanged when shifting j by the corresponding T_k. For large j the equality is ordinary arc preservation: j>i and f(j)>f(i), the latter because f is injective. Equality of periodic sequences on a tail extends it to every j≥N₀, for each fixed i separately; now choose i depending on j.

At physical t=j−1, the bits at addresses 2t and 2t−1 are both one for t≥1. The second follows from the width-two left recurrence, which enters 11 immediately and stays there. A physical target row at time f(t+1)−1 has no occupied addresses past 2 f(t+1)−2. Hence, for all sufficiently large t,

    f(2t), f(2t−1) ≤ 2 f(t+1)−2.

Taking u(m)=f(m+2)−2 gives u(m)≤2u(ceil(m/2)). Iterate halving to a fixed finite base interval to obtain u(m)=O(m). The minimum is already bounded below because f is nonnegative.

## Consequences for polynomial and recurrent models

1. **Eventual quasipolynomials reduce to a common affine slope.** Suppose f(qn+r)=P_r(n) on the tail with finitely many rational polynomials. A common denominator shows pure periodicity modulo 2^k on each residue class with a common onset: shifting n by that denominator times 2^k preserves the value modulo 2^k. The linear bound forces every P_r to be affine. Write P_r(n)=a_r n+b_r. The two rim inequalities imply a_(2r−2 mod q)≤a_r and a_(2r−3 mod q)≤a_r. Composing the two residue maps k times gives a full interval of 2^k residues modulo q, so their directed graph is strongly connected. Thus all a_r are equal. Integrality and injectivity make the common slope per progression an integer p≥q. If p=q the map has bounded displacement and is the identity by the [earlier bounded-displacement theorem](euclid_rule30_bare_bounded_displacement_embedding_20261211.md). The conclusion with common p does not assert that the given modulus is a reduced denominator.

2. **A fixed invertible integer recurrence also reduces to that form.** If the tail follows a homogeneous monic integer recurrence with odd constant coefficient, its finite state update is invertible modulo every 2^k. The uniform-onset hypothesis holds, so the sequence grows at most linearly. In its minimal rational recurrence, all characteristic roots have modulus at most one; unit-modulus Jordan terms have degree at most one. To see this from the exponential-polynomial solution, divide by the largest modulus and polynomial power: a nonzero sum of distinct unit complex exponentials cannot tend to zero, by its positive Cesàro mean square. The minimal characteristic polynomial divides the integer characteristic polynomial and is monic integral. Hence every active root has all conjugates of modulus at most one; each nonzero root is a root of unity by Kronecker's theorem (the monic polynomials having the conjugates' kth powers as roots have bounded integer coefficients, yielding only finitely many possible powers). The sequence is therefore eventually quasipolynomial, and item 1 applies. This covers Fibonacci-type address schedules, without asserting the same for arbitrary noninvertible weighted automata.

3. **A periodic shadow already constrains the physical schedule.** If f(j)−g(j)→0 2-adically and the integer sequence g has the uniform periodic tail above, replace f(j) by g(j) on the time side when comparing any fixed i. This changes nothing for sufficiently large j, since the trace at f(i) has finite dyadic period. If g is eventually positive, the conclusion is f(2t),f(2t−1)≤2g(t+1)−2. In particular an arbitrarily large real perturbation that vanishes dyadically cannot be added to a linear positive shadow. If g is eventually constant (including a negative virtual time), the right trace is constant for each i while the source trace at address 1 alternates, so even a constant shadow is impossible. For the S153 sample count 1+2^(k+1), it is this constant-shadow obstruction, not pure periodicity on a uniform tail, that applies.

This gives a structural reduction from growing arithmetic carriers to the previously studied affine problem. It does not prove full rigidity or exclude every periodic affine slope.
