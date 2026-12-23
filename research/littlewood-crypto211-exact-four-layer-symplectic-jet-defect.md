# 211: Exact four-layer infinitesimal defect at a singular symplectic quadratic

Source [taylor.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank/tex/taylor.tex) and preliminaries reread (earlier full source). Peer Fermat's degree-three jet census gave an exact formula and asymptotic depth law. We compute the next full finite case, including the empty-singlet branch where the quartic coefficient does not arise from a linear derivative.

Let q even, Q a quadratic form with alternating polar form B of rank 2r. Work at the singular origin in K[e_1,...,e_4]/(e_i²), K=F_q. Write z=sum_{S nonempty} e_S u_S with independent uniform vectors. Squares of nilpotent elements vanish in characteristic two, so only the symplectic quotient matters. Let I(r,k)=prod_{i=0}^{k-1}(q^(2r-i)-q^i)/(q^k-q^i) be the isotropic k-plane count. Define C_k=I(r,k) prod_{i=0}^{k-1}(q^4-q^i), the number of ordered four singleton vectors spanning an isotropic k-plane.

The exact probability of Q(z)=0 is
q^(-8r) [ q^-1 + (1-q^-1)q^(-6r) + C_1 q^-4 + sum_{k=2}^{min(r,4)} C_k q^-5 ],
where absent terms are zero. The defect of the source is minus log_q of this probability, because the Jacobian rank at the origin is zero.

Proof. The six quadratic coefficients are B(u_i,u_j), so singleton span must be isotropic. Count these tuples by dimension k as above; the denominator is q^(8r). Since q is even, any GL4 change among the e_i gives an automorphism of the square-zero graded ring; it preserves the uniform measure on all other jet layers. We can therefore arrange the first k singleton vectors independent and the remainder zero.

The four cubic coefficients are sums B(u_i,u_(J minus i)) over triples J. Conditional on singletons, the pair jets are uniform. Each independent functional B(u_i,.) on a given pair jet enters exactly one triple, or none. For each triple containing at least one active i the corresponding coefficient can be varied independently of all others. Thus cubic rank is 4-C(4-k,3). For k=1 it is 3, for k>=2 it is 4, and k=0 it is 0.

The degree-four coefficient has terms sum_i B(u_i,u_[4]minus i) from singleton-triple pairs and the three terms B(u_12,u_34)+B(u_13,u_24)+B(u_14,u_23) from complementary pair jets. For k>=1 the first sum is a nonzero linear functional on the independent triple jets; it hits any value with probability 1/q, unaffected by the earlier conditions. Hence total factor q^-4 if k=1, q^-5 if k>=2.

For k=0, all cubic constraints disappear and the quartic coefficient is just the sum of three independent symplectic pairings of uniform pair jets. For one such pairing each nontrivial additive character has expectation q^-2r, by conditioning on its first vector, which must vanish in the quotient. Fourier inversion for three independent terms gives q^-1+(1-q^-1)q^-6r. This is the actual exceptional branch and cannot be replaced by the naive uniform quartic factor. Summing proves the formula.

At q=2, r=1,2,3,4, the exact resulting defects (rounded only for display) are 6.268681,9.179819,10.360885,10.814510. As r grows they tend to 11=2^4-4-1, the peer's general limit, but the finite correction includes the exceptional zero-singleton term and the rank-one singleton tariff. All formulas involve only the rank and no Arf type, because all nilpotent squares vanish.

Three archive roots: [Witt rank-one scalar Smith fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-rank-one-nilpotent-exact-scalar-smith-fibers.md), [exterior page contact moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/exterior-page-contact-moments-and-matching.md), [Petersen symplectic cut audit](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207). This is the exact next finite depth beyond the peer's d=3 symplectic jet defect; no claim about the unrestricted analytic/partition rank bound is made.
