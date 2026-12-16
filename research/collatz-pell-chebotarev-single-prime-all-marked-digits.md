# One prime can read the branch and arbitrarily many named Pell digits, unconditionally

This removes the ceiling, not the meaning of a raw read. The [explicit low-ceiling decoders](https://github.com/eliottcassidy2000/math/blob/666745e7c8f534f3a1b1513a1cfb8fe063489be7/research/collatz-pell-37643-branch-digit-five-adaptive-one-lie.md) and [least-prime four-digit reader](https://github.com/eliottcassidy2000/math/blob/6949f1758fa9063543bee6d1e71dae93ce4e390a/research/collatz-pell-four-live-digits-sharp-prime-and-branch.md) optimize actual moduli. In contrast, for **any finite list of distinct target primes q_i≥11**, there is a positive-density set of primes at which a single unshifted raw seed residue recovers the signed branch and all e mod q_i. Set Q=Π q_i. One explicit Chebotarev set has density **1/(392Q)**. This needs neither abc, a sign bit, a prime-power report, nor extra anchor reads. No useful small-prime bound is claimed.

## Force the quarter-order and forbid reflection

Use K=Q(√6), U=5+2√6, α=6+√6, and R=conjugate(α)/α=(7−2√6)/5. The sharp pair's normalized signed Pell orbit is X+Y√6=αU^e. The raw seed B is an affine function of X² whose coefficient is a unit at all but a fixed finite set of primes.

Take primes p satisfying all of:
`
 p ≡ 5 mod 24,  p ≡ 1 mod 7Q;
 U is a seventh power and R is not, in the split residue field at p;
 U is not a q_i-th power there, for each i.
`
These conditions do not depend on the choice of the split place of K because conjugation inverts U,R. At p≡5 mod 24, Frobenius changes both √2 and √3 to their negatives but fixes √6. In particular √U=√2+√3 changes sign: U is a nonsquare in F_p. Since v₂(p−1)=2, its order o in the split norm-one group has v₂(o)=2. Each q_i divides o as well, since U is not a q_i-th power and q_i divides p−1.

If two raw seed residues are equal, X² and then Y² agree in F_p. Their Pell points differ by an overall sign, conjugation, or both. The conjugation choices would require one of R,−R to lie in <U>; both are excluded, since −1 is a seventh power and U is a seventh power while R is not. The only remaining ambiguity is the half-period sign. It changes e by o/2, which is even and divisible by every q_i. In fact the raw residue determines e modulo o/2; in particular it reads the branch and all named target digits once their coarse cells are fixed. This reasoning also excludes zeros of individual Pell coordinates in this orbit: at such a point conjugation would coincide with a sign.

## The required Frobenius conditions coexist

Let F=Q(ζ_(24·7·Q)), so K⊂F. Prescribe the automorphism of F acting by 5 on ζ_24 and trivially on ζ_(7Q). Over F adjoin seventh roots of U,R and q_i-th roots of U. All these cyclic Kummer factors are independent.

For a prime l in this list, U is not an l-th power in F. First, U is a primitive positive norm-one unit in K: for a positive unit greater than one, writing a+b√6 gives b>0, b=1 is impossible, and b=2 gives the least possibility U. If U were an l-th power in K(ζ_l), norm to K and Bezout with [K(ζ_l):K] prime to l would make it an l-th power in K. Hence adjoining an l-th root over K(ζ_l) has degree l. Its positive real root therefore generates a degree-l extension of K, which is not normal: the other roots are nonreal. It cannot be in the abelian extension F/K. This proves the Kummer nontriviality even when some q_i divides another q_j−1.

Also the two classes U,R are independent in F×/(F×)^7. At the primes over 5 in K, R has valuations ±1 (the initial point α has norm 30 and vanishes at exactly one split prime over 5). F is unramified at 5, since all q_i≥11; U is a unit. A relation between the seventh-power classes thus forces the R exponent to vanish mod 7, then the U exponent also vanishes by the preceding argument. The resulting 7² factor and the distinct degree-q_i factors have coprime degrees, so their Galois groups form a product over F.

The full compositum is Galois over Q: base automorphisms send U,R to themselves or their inverses and permute the roots of unity. In the fiber over the specified automorphism of F we can independently make the action on U^(1/7) trivial, the action on R^(1/7) nontrivial, and each action on U^(1/q_i) nontrivial. Indeed the chosen base automorphism fixes U,R and all the relevant roots of unity; its lifts are adjusted by the independent Kummer factors. These conditions are conjugacy-invariant under the full group, with the labels of each nonzero root action possibly changed but not its nonzeroness.

By [the Chebotarev density theorem](https://live.ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec28.pdf#page=6), the indicated rational prime set has density equal to the proportion of those elements. There are 6·Π(q_i−1) qualifying lifts and the full order is φ(24·7·Q)·49Q=8·6·Π(q_i−1)·49Q, giving 1/(392Q). For unramified primes in this set reduction identifies the relevant root actions with the power-residue conditions above. This does not estimate the least admissible prime.

## Example and fault-budget consequence

For Q=37643 one explicit prime in this particular set is **131750501**. Its U-order is 3764300, and modular powers give U^((p−1)/7)=1, R^((p−1)/7)=(86204244,19109327), U^((p−1)/37643)=(98104261,102341341). The pairs are coefficients in the basis (1,√6); a trivial check of primality by trial division is enough at this scale. This example is not claimed to improve any low-ceiling optimum.

Without a prime ceiling, choose any 2t+s+1 distinct such primes. Each raw reply independently decodes the entire desired tuple, so majority after s erasures corrects t arbitrary wrong whole replies. That budget is optimal when at least two target tuples are possible, even with adaptive queries: erase the first s replies, and among the next at most 2t replies alternate between two candidate states whenever their responses differ. The resulting transcript can be explained by either using at most t lies. Thus the larger fixed-ceiling budgets are constraints on **which** primes are available, not on the amount of target information in one raw residue.

All statements are about the fixed, already realized square-join Pell family. Reading the address does not change it or substitute a different seed, and this is not a proof of global Collatz descent.
