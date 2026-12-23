# Two-shore linear gluing: exact selective erasure and split budgets

Source [000099](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000099-xor-backdoored-oracles-secure/README.md) motivates the abstract distinction between common parity constraints and named erasures. Here we study vector spaces only, without constructing a simulator or applied security technique.

Let U,V≤F_q^n be two spaces of linear forms on named coordinates, C=U∩V. Writing W_E for the forms of W vanishing on all erased coordinates E, the surviving common space after separate erasures is
    U_(E_A)∩V_(E_B)=C_(E_A∪E_B).
Equivalently, the natural consistency test for two affine banks whose underlying vector arguments sum to a given target consists exactly of their common forms: necessity follows by evaluating a common form, and sufficiency by extending prescribed functionals on U and V consistently to U+V and then to the full dual space.

Suppose we want to preserve subspaces P≤U and Q≤V individually, and retain exactly a target R≤C as common forms. A-coordinate erasures may be chosen only at indices A where all of P and R vanish. B-coordinate erasures may be chosen only at B where all of Q and R vanish. Let M be the coordinate-functional matroid on (C/R)^* restricted to A∪B: at such an index evaluation on C descends to C/R. Let d=dim C−dim R. Then correct erasure is possible iff rank(A∪B)=d. If possible the **minimum combined erasure count is exactly d**. Proof: the survivor quotient is the joint kernel of the chosen coordinate functionals. To kill it choose a basis of d allowable functionals; fewer cannot span. This also identifies an obstruction to preserving an arbitrary R: if there is a direction outside R vanishing on all allowed coordinates, that direction cannot be separated by any named erasure.

## Two budgets, exact all-order theorem
With separate coordinate budgets a,b, feasibility is equivalent to four inequalities:
   rank(A∪B)=d,
   a+b≥d,
   rank(A)≥d−b,
   rank(B)≥d−a.
Indeed any spanning chosen set must obey these. For sufficiency use a matroid with two separately labeled parallel copies of a coordinate whenever it lies in both banks. The maximum possible number of A-colored elements in a basis is rank(A), by extending an A-basis; the minimum is d−rank(B). The graph of bases linked by single exchanges is connected (standard basis exchange: add a target element, remove an element not in target from its fundamental circuit); the A-color count changes by at most one at each step. Every integer in that interval is attained, and the three budget inequalities guarantee an integer in [d−b,a] also lies in that interval. Such a basis never uses both parallel copies and gives a valid physical erasure. If rank union<d, no budget repairs the obstruction. For arbitrary nonnegative per-coordinate costs, taking a minimum-weight basis of the parallel-copy matroid gives exact minimum weighted cost without shore cardinality caps.

Uniform random erasure of each available physical coordinate with probability p yields probability of exact retention R equal to Σ_{S spanning} p^|S|(1−p)^(N−|S|), the spanning reliability polynomial of the descended matroid (N=|A∪B|). Thus the same quotient gives both exact deterministic budgets and a finite random law but rank alone cannot determine the latter.

Example: C=F₂³ with distinct coordinate evaluators e1,e2,e3,e1+e2,e2+e3 (realize by taking C as the row space of their 3×5 matrix). Let R=0 and allowed shores A={e1,e1+e2}, B={e3,e2+e3}. Then both individual ranks two and collective rank three; split 1+2 or 2+1 works, neither 3+0 nor 0+3. If retain R=span(e2 as a vector of latent parameters), the allowable evaluations must omit e1+e2 and e2+e3; the remaining e1,e3 suffice, giving exact 1+1. This is a concrete 3→5 witness family in which preservation changes the quotient rather than just adding a charge.

## Archive roots
- [clock-seam-slit-versus-split-erasure.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clock-seam-slit-versus-split-erasure.md)
- [complete-layered-endpoints-common-omission-compression.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complete-layered-endpoints-common-omission-compression.md)
- [common-prime-height-blocker-and-weighted-neighbor-cuts.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-prime-height-blocker-and-weighted-neighbor-cuts.md)
The clock slit/split erasure card distinguishes three notions of survival on one carrier. The layered-endpoint common omission compression replaces a Cartesian product with named shared origin. The common prime height blocker weights a shared deletion menu. Here these principles become an exact basis-selection rule with two independent budgets. Peer connection: the Moore pentagon erasure frame bounds how much can be removed before rank declines, whereas this dual theorem chooses an erased basis precisely to remove unwanted common rank while preserving the requested subspace. The finite linear criterion is not a global arithmetic gluing construction.
