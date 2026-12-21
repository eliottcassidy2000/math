# The scalar clock approaches the full permutation cycle law

Let J be a fixed symplectic form on F_q^(2m), q odd. Choose a uniform alternating Z and put T=J⁻¹Z. The characteristic polynomial of this self-adjoint operator is a square. In its square root, count each degree-d irreducible factor as a part of size d, with multiplicity. The resulting partition of m tends, for every fixed m as q grows, to the cycle-type law of a uniform permutation. For part counts a_d the probability is

    ∏_d 1/(d^a_d a_d!) + O_m(1/q).

This strengthens the [scalar avoidance/derangement limit](https://github.com/eliottcassidy2000/math/blob/c2d36cf6f155c0d6910fce19dc70e0803f2a6984/research/projective-four-gluing-all-order-scalar-clock.md) to the full distribution of primary sizes.

Distinct primary blocks are orthogonal and nondegenerate by Fitting decomposition. On a degree-d primary, the semisimple part generates K=F_(q^d) and is a self-adjoint polynomial in T (a sufficiently high q-power, divisible in its exponent index by d, kills the nilpotent part and fixes the semisimple part). The symplectic form is the trace of a K-valued symplectic form: define B by Tr(cB(u,v))=J(cu,v) for all c∈K. The perfect trace pairing and self-adjointness give K-bilinearity, and J(cu,u)=0 since it equals J(u,cu)=−J(cu,u). Nondegeneracy is inherited. Thus every primary has even dimension over K, proving the square statement.

Restrict first to the regular case in which each K-space has dimension two. Its nilpotent part must vanish: every self-adjoint map on a two-dimensional symplectic space is scalar. For any prescribed set of distinct irreducibles there is one symplectic orbit, since each two-dimensional K-alternating space is standard, and the product centralizer is ∏ Sp₂(q^d). Let N_d(q)=(1/d)Σ_(e|d) μ(e)q^(d/e) be the number of monic degree-d irreducibles. The exact regular mass for type (a_d) (count divided by |Sp(2m,q)|) is

    ∏_d binom(N_d(q),a_d) / [q^d(q^(2d)−1)]^a_d.

The total mass is q^(−2m)/∏_(i=1..m)(1−q^(−2i)), by counting alternating matrices and dividing by the order of Sp. Dividing gives the displayed permutation law with error O_m(1/q) using N_d(q)=q^d/d+O_d(q^(d/2)) for d≥2 and N_1=q. There are finitely many types at fixed m, and the limiting permutation weights sum to one. Thus all repeated-primary cases together have probability O_m(1/q) and do not change the limit.

Even after conditioning on all q scalar comparisons succeeding, the limit is the cycle-type law of a permutation conditioned to have no fixed point (m≥2). This is a finite comparison model, not an identification with an arithmetic surface or graph-completion theorem.
