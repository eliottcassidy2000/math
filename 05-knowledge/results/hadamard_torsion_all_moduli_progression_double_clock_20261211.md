# Exact progression coverage for every odd torsion modulus

Extend [the Fermat torsion descent](https://github.com/eliottcassidy2000/math/commit/4ee74cf62c57ea92b92f6dbe42d814881eead293). Let G be a finite abelian group of odd order and A an odd-order automorphism. Form Q=(G−0)/<A>. Negation N acts freely, and doubling D commutes with N. A descended skew tournament is a sign function s on Q with s(Nx)=−s(x). It detects the marked progression direction x exactly when s(Dx) differs from s(x).

**Complete orbit dictionary.** The D cycles come in two kinds, and the following table gives the number of failing positions per component at an optimum. Each position weighs the size of its A-orbit, which is constant on a component because D and N commute with A.

| D component | Condition | Minimum missed positions | Number of optimal signings |
|---|---|---:|---:|
| A pair of length-l cycles exchanged by N | l even | 0 | 2 |
| A pair of length-l cycles exchanged by N | l odd | 2 | 2l |
| One length-2h cycle on which N is halfway translation | h odd | 0 | 2 |
| One length-2h cycle on which N is halfway translation | h even | 2 | 2h |

Alternation determines the proof. On a paired cycle, an odd length forces one failure to close; on a self-negative cycle, alternating across a half gives the required opposite sign iff its length is odd. Every forced single failure can be placed arbitrarily in the prescribed half or representative cycle. There are two choices of a starting sign. Multiplying the local counts gives the total number of simultaneous optimizers and summing their weighted missed positions gives the exact global coverage.

**Sharp obstruction to a jointly complete pair.** Two optimum charts can together detect every direction except a D-fixed orbit. Pick disjoint failure positions in each odd paired cycle of length at least three or each even half of length at least two. In a fixed orbit, s(Dx)=s(x) is forced for every chart. Hence a pair suffices on all of G precisely when there is no nonzero v such that A^i v=2v for some i. This is equivalent to all A^i−2I being injective on G, a finite test. In the absence of fixed orbits, one chart suffices exactly when the two forced-failure rows of the table do not occur. With fixed orbits, no number of descended charts can detect those progressions in this model.

**Examples separate the three mechanisms.** On the additive group F_7 with A=1, doubling has two three-cycles exchanged by negation. Each optimal chart detects four of the six directions, but two charts suffice. With A(v)=2v, the descent is allowed (order three), yet the two cycles become two fixed orbits and no progressions survive the test. On F_5 with A=1, the doubling clock instead has one self-negative cycle with half length two, retaining two directions per optimum chart and requiring two charts. On E[5] with the nonsplit Frobenius of order three in the 18-point example, that odd order cannot cancel any power in a 2-power doubling clock; the self-negative mechanism is unchanged. Thus the extra general obstruction comes precisely from merging a genuine arithmetic dilation into Frobenius equivalence, not from failure of orientation descent itself.

For torsion over a finite field, after first passing to a base degree making A odd-order, a further extension of degree equal to its order restores A=1 and eliminates every forced fixed orbit, since doubling has no nonzero fixed point before quotient. This does not make each chart globally alternating if its undescended doubling clock has odd paired length or even negative half.


## The minimal extension can be read prime by prime

For G=(Z/n)^r, a nonzero solution to (A^(ei)−2)v=0 yields one in its p-torsion for some p|n by taking a nonzero primary component and multiplying by a suitable p-power. Conversely such a p-torsion solution is already in G. Thus it suffices to inspect eigenvalues of A on E[p] (or the corresponding p-torsion), even when the original modulus contains p-powers. Let l be the multiplicative order of an eigenvalue in its splitting field and t=ord_p(2). There exists an i with that eigenvalue to the power ei equal to 2 iff t divides l/gcd(l,e): the finite field's multiplicative group is cyclic, with a unique subgroup of each order. The eigenvalue 2 is in the base field, so its kernel is nonzero over F_p. This argument needs no stable eigenline for A over that field and no diagonalizability.

Consequently the exact permissible extension degrees e are those divisible by the two-part of ord(A), and satisfying the following test for every p|n and every eigenvalue order l with t|l:

    there exists a prime ell|t with v_ell(e) >= v_ell(l)−v_ell(t)+1.

This finite collection of disjunctions gives an exact minimum extension degree: choose one prime breaker in each constraint, take the least common multiple of the required powers and the compulsory two-part, and minimize over the choices. If t is even the constraint is automatic after making A odd. So only primes where 2 has odd multiplicative order create new descent restrictions. For example a scalar 2 on F_7 already has odd order but requires base degree divisible by three to restore a jointly complete progression read; the orientation itself needed no extension.
