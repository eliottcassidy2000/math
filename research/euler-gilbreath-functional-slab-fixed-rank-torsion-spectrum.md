# Exact torsion spectrum at fixed rank loss, without odd cycles

The [functional slab Smith law](https://github.com/eliottcassidy2000/math/blob/f66c981a8948288ba4b3d018e1e0fe088173f6b9/research/gauss-gilbreath-crown-functional-slab-smith-law.md) determines torsion from a named functional graph. The inverse question has a simple answer: which cyclic orders can actually occur at a specified rank deficit?

Let m≥3, odd K≥3, D=mK(K+1)/2−K², and require exactly E≥1 even cycles and no odd cycle. Put s=m−2E≥0 and A=D−E. The rank is mK−E. Its full torsion-order spectrum is the union of the following two lists:

* Large orders: A−j for every 0≤j≤max(0,s−1).
* Small orders: the integers 1≤d≤s for which some 0≤j≤max(0,s−d−1) satisfies A≡j (mod d).

All cokernel torsion groups here are cyclic. In particular the only obstruction to realizing a prescribed small order d is a short consecutive interval failing to hit the residue of A. At d=s the test is just divisibility of A by s. The no-odd-cycle hypothesis matters whenever enough spare colors are available to host an odd cycle.

## Proof: use each spare color exactly once

Choose each even-basin root to make its signed part imbalance α_i nonnegative. If that basin has size n_i=2+e_i, then e_i≥α_i and e_i−α_i is even. If b colors lie in unedited sink basins, b+Σe_i=s. Write L for the number of vertices at odd distance from their sink. Then L=0 for b=0 and L≤b−1 otherwise. The functional law gives order

    gcd(A−j, α_1,...,α_E),   j=L+Σ(e_i−α_i)/2.

When all imbalances vanish, the order is A−j. If b>0, then j≤s−1, and if b=0, then j=s/2, also ≤s−1 whenever s≥2. Conversely take E bare transpositions and put j of the s unused vertices as incoming leaves at one unedited sink, leaving others isolated. This realizes every permitted j, including s=0.

With a nonzero imbalance, let d be the torsion order. Then some α_i≥d, so d≤s and Σ(e_i−α_i)+b≤s−d. If b>0 this implies j≤s−d−1; with b=0 it implies j≤(s−d)/2, hence the same bound unless s−d=0, when j=0. If s−d=1 and b=0, parity still gives j=0. Divisibility of A−j by d follows from the gcd.

Conversely prescribe an eligible d,j. Start with E transpositions, attach d incoming leaves to the same cycle vertex of one transposition (so its absolute imbalance is d), and distribute j other leaves to an unedited sink, leaving all additional vertices isolated. This fits exactly the stated bounds, including s=d when no sink is needed. The gcd becomes gcd(A−j,d)=d. Thus every eligible order is attained.

For m=4,K=9,E=1, one gets 97,98 from the large list and 1,2 from the small list, recovering the observed spectrum. At m=6,K=9,E=2 the orders are 186,187 and 1: the two spare colors can create imbalance 2, but 187 is odd and no additional sink leaf is available to shift it. This classifies a finite integer relation model, not prime gaps.
