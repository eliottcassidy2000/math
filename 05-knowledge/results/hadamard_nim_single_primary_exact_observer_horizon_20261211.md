# Exact observer–horizon tradeoff for a single primary clock

December 11, 2026. This applies to freely chosen linear reads, not necessarily vertex reads.

Let T be an endomorphism of an n-dimensional vector space V over F_q, with minimal polynomial a power of one monic irreducible f of degree d. Write b=dim_Fq ker f(T)/d, the number of f-primary cyclic Jordan blocks. With t consecutive readings of the same m linear outputs, exact reconstruction is possible if and only if

    m ≥ b  and  mt ≥ n.

In particular this gives the entire tradeoff over the original finite field, including F₂. No extension field or generic-value assumption is needed.

## Proof

Each of the mt readings contributes at most one linear constraint, proving the volume bound. On S=ker f(T), each output and all its translates by T span at most d forms. Since dim S=db, necessity of m≥b follows.

View S as an F_{q^d}-space via T. With the finite-field trace pairing, any F_q-output C restricted to S is uniquely of the form Tr ∘ J, componentwise, for an F_{q^d}-linear J:S→F_{q^d}^m. Choose C uniformly conditioned on J injective; this is possible because m≥b. Outside S the readings remain uniform.

For a nonzero v, its cyclic submodule has annihilator f^k and dimension dk. If dk≤t, the first t vectors span this submodule. They cannot all vanish under C: the submodule contains a simple line in S on which J is nonzero, and the trace pairing is nondegenerate. Otherwise the first t vectors span a t-dimensional U and U∩S lies in the one simple F_{q^d}-line in the cyclic submodule. Let r=dim_Fq(U∩S). If r=0, the chance all readings vanish is q^(-mt). If r>0, the nonzero image of a fixed generator of that line under random injective J is uniform among nonzero elements of F_{q^d}^m. Annihilating the r independent trace tests on that line has probability (q^(m(d−r))−1)/(q^(md)−1) ≤ q^(-mr). Independent extension off S adds factor q^(-m(t−r)), so the same bound holds in all cases.

Now test projective F_q-lines, not vectors. Fewer than q^n such lines exist, so their total failure probability is strictly less than q^n q^(-mt)≤1. This proves existence, and gives a Las Vegas sampler with rank verification. For q≥3 its one-shot success probability conditioned on injectivity exceeds 1−1/(q−1). The key is to protect the socle first and test Krylov slices only afterward.

## Application to the two-tap Heisenberg clock

For p odd and one block of dimension p³, use the seminar's Jordan classification (scalar eigenvalue does not change observability):
* Good reversible ratio: b=p(p−1).
* Bad reversible ratio: b=p(p−1)+2.
* Singular ratio −1 and one tap: b=p².

The exact number of unrestricted linear reads at *each* horizon t is max(b, ceil(p³/t)). In particular, good and bad reversible taps have the same minimum through p ticks, the bad tap costs one extra read at p+1 ticks, and it costs two extra reads from p+2 onward. For p=7 the reversible pairs are (49,49) at 7 ticks, (43,44) at 8 ticks, and (42,44) from 9 onward. Copies on multiple cosets multiply both n and b before taking the ceiling.

The nilpotent replay constructs successful binary observer matrices in 3,054 Jordan-partition/horizon cases through dimension 14, using exactly the stated budget.

The single-primary hypothesis is used where a cyclic witness meets the socle in at most one simple line. If several distinct irreducibles act, that intersection can couple their lines, so the same conditional probability estimate does not follow.
