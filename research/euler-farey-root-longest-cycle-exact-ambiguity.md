# Losing the root creates exactly as many ambiguous phases as connected ones

In the [rooted Farey cycle law](paley-farey-phase-grid-rooted-full-cycle-type-law.md), a uniform phase has a marked root cycle. Suppose the observer forgets the mark and tries to identify it as the *unique longest* cycle. At every grid size m, the number of phases where the rule fails is exactly Φ(m), the number of connected phases. Each equality concerns phases counted with multiplicity. This is a count of success of a specified rule, not a claim that no other rule can recover the root when it is shorter.

Proof. In birth family II the marked cycle has length m−r+1+L and every other cycle has length L, so it is always strictly longest. In family I its length is m−r+1, and there are g=r/L other cycles of length L. Put r=gL. The rule fails if and only if
```
gL ≤ m < (g+1)L.
```
For every L=1,…,m there is exactly one such g, namely floor(m/L). The cycle law gives multiplicity φ(L). In fact this gives a bijection to the connected entries: keep the primitive rotation residue in Z/L from this family-I birth and use that same residue at the family-II birth r'=L, g'=1. Both retain the same grid size m; a family-II entry is connected precisely at g'=1.

A tie happens exactly when m+1=(g+1)L, so L divides m+1 and L≤m. Summing φ(L) gives **m+1−φ(m+1)**, by the divisor identity. Thus the actual split is:
```
strictly longer non-root cycle: Φ(m) − (m+1−φ(m+1))
tie with a non-root cycle:      m+1−φ(m+1).
```
As m→∞, ties have vanishing probability, strict failure has limiting probability 3/π², and the unique-longest rule succeeds with probability 1−3/π². This is a marked versus unmarked finite permutation comparison, not a claim about general tournaments.
