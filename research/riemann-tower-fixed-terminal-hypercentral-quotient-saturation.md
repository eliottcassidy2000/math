# Fixed-terminal reverse rays eventually saturate a centerless quotient

This extends the [perfect-complete fixed-quotient splitting](https://github.com/eliottcassidy2000/math/blob/8a6dd0584902e0340e9e14935a1485c7adf4159d/research/euclid-aut-reverse-rays-fixed-perfect-complete-central-quotient.md) and the [fixed-terminal subgroup fence](https://github.com/eliottcassidy2000/abstract-structures/blob/91317216839f7cd8f1d5ff7d8646275bb7f1e846/abstract-concepts/automorphism-tower-fixed-terminal-prime-and-centerless-core-fence.md). Write Z∞ for the upper hypercenter (the last term of the finite upper central series), and Q(G)=G/Z∞(G).

## The natural subquotient and its size bound

The canonical inner map controls the centerless quotient through a subquotient. Here is the proof independent of any terminal. Write I=Inn(G) and A=Aut(G). For any subgroup I≤A, Z_j(A)∩I ⊆ Z_j(I) by induction on j. Thus the preimage in G of Z∞(A)∩I lies in the preimage of Z∞(I), which is Z∞(G) since I≅G/Z(G). In the other direction, a lift of Z∞(I) into Z∞(A) is **not** automatic; when it fails, the canonical inner map need not descend to an actual map on Q(G).

The unconditional statement is the **canonical subquotient**: let K=I∩Z∞(A). Then I/K naturally embeds in Q(A); its quotient by its own hypercenter is Q(G). In particular |Q(G)| divides |Q(A)|. The last assertion follows because K⊆Z∞(I), so the image of Z∞(I) is the hypercenter of I/K: its quotient is already centerless, and its upper central layers descend to central layers. In a fixed terminal tower the possibly larger subgroup I/K still sits in Q(A), which bounds its order as well.

Thus on an infinite reverse ray above one finite centerless terminal, the positive integers |Q(G)| are bounded divisors of the terminal order, nonincreasing along the reverse direction. After finitely many strict drops they are constant. At every transition in this saturated tail the two inequalities |Q(G)|≤|I/K|≤|Q(A)| are equalities. Consequently K=Z∞(I) and A=I·Z∞(A), and the embeddings of the centerless quotients really are defined and are isomorphisms there.

## Saturated split when the old hypercenter is just the center

If in a saturated transition Z∞(G)=Z(G), then I is centerless and K=1. As I and Z∞(A) are normal, their commutator lies in their trivial intersection. Therefore
```
Aut(G) = (G/Z(G)) × Z∞(Aut(G)).
```
The second factor is finite nilpotent: a finite upper central series for it is inherited from the ambient center series. In this direct product it is the exact hypercentral factor. The criterion requires *neither perfection nor completeness* of G/Z(G). In particular, whenever two adjacent centerless ordinary central quotients have the same order, this split follows at once. For distinct directly indecomposable nonabelian rungs in a saturated nontrivial-core reverse ray, the nontrivial hypercentral factor cannot be fed by a predecessor whose hypercenter already equals its center. A successful coupled tail therefore needs genuinely higher central layers at every sufficiently far predecessor (unless its saturated quotient is trivial).

This is not a no-go theorem for all fixed-terminal reverse rays: a long hypercenter can interact with the inner image even while the centerless quotient is frozen. It does isolate a concrete new invariant for constructing one.
