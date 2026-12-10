# Erdős #25: charge shallow conflicts to the larger modulus

**Status: PROVED restricted endpoint nullity and an infinite hostile example.**
The unrestricted [endpoint question](https://erdosproblems.ai/wiki/research/erdos_25/unresolved_estimates#private-witness-reduction-for-endpoints)
and [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remain OPEN.

Let the distinct moduli m_i increase, with r_i≥m_i and
r_j not congruent to r_i mod m_i for i<j. On a comparable pair m_i|m_j,
call p a conflict prime if r_i and r_j disagree modulo the entire
p-primary part of m_i.

**Theorem.** Fix a finite prime set S, possibly empty. Suppose that for
every comparable pair m_i|m_j, each conflict prime p outside S
satisfies p²|m_j. The endpoint weight up to X is

    Σ_{r_i≤X} 1/r_i ≪_S log X / (log log X)^(1/4).

In particular first-digit conflicts can occur on a nonsummable prime
set, even when the smaller modulus is itself squarefree. No control
at all is imposed on incomparable pairs. Unlike a chart based on
the first shared digits, this argument determines the core using
the *larger* exponent on a divisibility edge.

## Proof

Factor m=dq, including in d the full p-primary part at p∈S and the
full p-primary part at every other p whose exponent is at least 2.
Chart by (d,r mod d). Suppose q_i|q_j in one chart. Then m_i|m_j,
so every conflict prime belongs to d_j by the hypothesis and the
definition of d. But d_j=d_i, and the residue chart gives agreement
at every one of its prime powers. Thus there is no conflict. This
contradicts privacy, so the q's form a primitive set in every chart.

For d≤D, apply the [finite Behrend bound](https://www.renyi.hu/~p_erdos/1967-10.pdf)
to the primitive q's up to X. Since 1/r≤1/(dq) and there are at most
d residue charts at d, the total weight divided by log X is
O(A(D)/sqrt(log log X)), where A(D) counts admissible cores ≤D.
For d>D, distinctness of complete m gives normalized weight
O(Σ_{d>D, admissible} 1/d).

There are O(sqrt(D)) squarefull numbers ≤D: write each uniquely as
a²b³ with b squarefree, and sum sqrt(D)/b^(3/2). Including the
S-smooth factor multiplies this bound by at most the finite product
∏_{p∈S}(1−p^(-1/2))^(-1). Thus A(D)≪_S sqrt(D) and partial
summation gives the reciprocal tail O_S(1/sqrt(D)). Balance them
with D=sqrt(log log X). More generally, replace p² by p^{t_p}
and put a prime power in d only when its exponent meets t_p.
If Σ_{p:t_p<∞} p^(−t_p)<∞, the admissible reciprocal core series
converges, so letting X and then D tend to infinity gives nullity.

## Hostile test: a nonsummable shallow palette, invisible modulo any prescribed C

For every positive integer C, construct a prime set P of positive
relative density among primes and an infinite family, globally private
and with m≤r<2m, whose comparable pairs have unique shallow conflicts
on every p∈P. All endpoints agree modulo C.

Choose a prime ℓ≡3 mod 4 not dividing C, put A=C²ℓ, and choose a
reduced residue b modulo ℓ that is a quadratic nonresidue. Let B
be the primes p>Q satisfying p≡1 mod C, p≡b mod ℓ, with Q>A+ℓ.
Quadratic reciprocity gives (−A/p)=(p/ℓ)=−1 on B. Define P to be
the primes p in B that are not congruent to A modulo q² for any q in B.

To see the density claim, first impose only q≤Y. The Chinese remainder
theorem and the [fixed-modulus prime number theorem](https://www.cambridge.org/core/journals/compositio-mathematica/article/pretentious-multiplicative-functions-and-the-prime-number-theorem-for-arithmetic-progressions/9DBD8AD24A1E42CF6AC685EEE18628FF)
give relative density φ(Cℓ)^(-1)∏_{q∈B,q≤Y}(1−1/φ(q²)). For
Y<q≤X^(1/4), the [Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)
bounds the union of the forbidden progressions among primes ≤X by
O(X/(Y log X)). For q>X^(1/4), only q≤sqrt(X) can occur because
p>A; the bound by all integers is O(X^(3/4)+sqrt(X)) after summing
X/q²+1. Thus the density is the limit of those finite products and
is positive. In particular Σ_{p∈P}1/p diverges.

For each p∈P install the two (modulus, endpoint) pairs

    (p,p),  (p²,p²+A).

Each prime cylinder contains only its own endpoint from the prime
row; it contains no square-row endpoint since −A is a nonresidue
at that prime. Each square cylinder contains only its own endpoint
from the square row since q²|p² implies q=p, and contains no prime
endpoint by the exclusion in P. All endpoints are 1 mod C. The
only comparable pairs are p|p², with disagreement already modulo p
since p>A. So neither a summable shallow-prime support nor one
arbitrarily fine fixed observation modulus is forced by privacy.
Nevertheless the square endpoint row has *finite reciprocal mass*,
and the prime row has logarithmic density zero. This is not a
counterexample to endpoint nullity or #25.

The quotient retains the oriented information "this prime was
deep enough in the later modulus" while discarding label data at
shallow exponents. The remaining difficult edges have first-digit
disagreement at primes that occur to exponent exactly 1 in both
moduli. The hostile example shows why counting all shallow primes
equally also charges edges already handled by the squarefull core.
