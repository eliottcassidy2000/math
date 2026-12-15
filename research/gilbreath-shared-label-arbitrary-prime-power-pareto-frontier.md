# Arbitrarily many Pareto-optimal powers of one prime in a shared-label Newton observer

The [two-power counterexample](https://github.com/eliottcassidy2000/math/blob/f7dda56f7f695bccf1f6e48f15145e393a19a01f/research/gilbreath-verdict-newton-shared-label-smith-modulus.md) has no constant-size extension bound. For every prime p and A≥1 there is a synthetic shared-label verdict problem whose global (modulus, rank) Pareto frontier has exactly A points, one at each of p,p²,…,p^A. All labels are mandatory, as in the positive-copy model; rank is total copies. The chart can have strictly positive jump entries at every label and cut.

## Local block with one cheap exponent

Put P=p^A. For e in {0,…,A−1}, make a block with A distinct marked labels. Its linear form L_e has a coefficient c_j for every j in {0,…,A−1} except e: choose the positive residue of p^j−p^e modulo P. The last coefficient is the least positive integer that makes the sum of all A coefficients p^e modulo P. Thus the all-one multiplicities read p^e modulo P. One extra copy of c_j changes that read to p^j modulo P.

The two successive verdict boundaries of this block have rows L_e and (p−1)L_e and targets u and −u. In a successful report u≠0 and pu=0. At modulus p^a with a≤A, the baseline in this block can work only when a=e+1, as it must then have valuation a−1. At the common choice u=p^(a−1), all other blocks need and can use exactly one extra copy. This remains an exact price even if the optimizer may choose any nonzero u killed by p.

## The complete frontier

Use e+1 blocks of type e, giving B=A(A+1)/2 blocks and AB baseline copies. Assign separate labels to the different blocks; their boundary pairs return the observed verdict value to its initial value after every block. At p^a with 1≤a≤A the exact rank is
```
AB + B − a.
```
The ranks strictly decrease along the A candidate powers. For a>A an allowed u reduces to zero modulo P, so each block must have at least one extra copy; that rank is dominated. Any composite modulus supporting this observer projects to its p-primary factor with the same rank, since u has order p. Thus no other modulus contributes a global frontier point. If strictly positive jump entries are wanted, replace each off-block zero of the first row by P and keep the second row (p−1) times the first. This changes nothing modulo P or below; for larger p-powers the same reduction modulo P supplies the lower bound by block. The construction therefore does not depend on ignoring labels at unrelated boundaries.

For p=3 and A=4, the exact points are (3,49),(9,48),(27,47),(81,46). Both overall verdict values occur, and the initial and final values agree. These are designed jump matrices, not observed prime charts. In [marked-lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) terms, the p-primary feasibility obstruction is constant, but the positive budget can keep improving at as many successive exponents as desired.
