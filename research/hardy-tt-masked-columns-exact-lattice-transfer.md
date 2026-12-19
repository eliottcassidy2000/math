# Truth-table rigidity leaves exact marked sublattices

[The TT rigidity development](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md) uses masked independent columns and generic meets to recover named information. Combining those two steps gives a direct strengthening of [Lagrange's forward-orbit mask](https://github.com/eliottcassidy2000/abstract-structures/blob/0ff620775cd002bc95b15ab50192305a0b4532b5/abstract-concepts/tt-rigidity-and-six-prime-clock-fibers.md): for a fixed base real R there exists one array G such that **all selectors truth-table computable from R are embedded simultaneously as an exact distributive lattice of truth-table degrees**.

Write D(A)=[R⊕M(G,A)] where M retains precisely the columns named by A, leaving zeros elsewhere. For these selectors A,B we have
```
D(A) ≤ D(B)    iff A⊆B,
D(A∪B) = D(A) ∨ D(B),
D(A∩B) = D(A) ∧ D(B).
```
Here the meet is the genuine greatest lower bound among all truth-table degrees, not merely within the displayed family.

## Proof

**Order.** For fixed i and a total truth-table functional, forbid all arrays for which that functional, from R joined with any mask omitting i, computes G_i. As in the source, the bad set is closed by compactness of the selector space and nowhere dense: in any array cylinder choose an i-column not computable from R and let every other column have all-zero unspecified bits. Every mask omitting i is then computable from R (its only variable data are finitely many fixed positions). Countably many restrictions suffice for all i and programs. If D(A)≤D(B) and i∈A, the extraction of G_i gives i∈B. The forward inclusion reduction simply masks further, computing membership from the included R. The selector assumption supplies the total finite-query procedure needed to do this even on a different oracle.

**Important use bound.** The distinction between truth-table and merely Turing computable selectors matters: masking and any finite combination of these selector tests are total truth-table procedures. Equivalently, for any given countable selector family one may include its entire incidence table as a base R; each individual selector is then computable by one direct query to R. No transformation has to run an arbitrary R-oracle computation on other oracles.

**Join.** Given both masked copies, choose the A-oracle column when its index is in A, otherwise the B-oracle column when in B, and otherwise zero. Conversely extract the two masks from the union and R. This supplies both reductions.

**Meet.** Fix A,B and two total functionals Φ,Ψ, and consider the closed equality set Φ(R⊕M(G,A))=Ψ(R⊕M(G,B)). Outside its boundary, any equality persists through an open array cylinder. Within that cylinder, zero all unspecified bits in the columns of A minus B, leaving all B columns and the prescribed finite bits unchanged. The changed A mask is truth-table computable from R and the old A∩B mask (hardwire the finitely many exceptions). The common output has not changed because the B mask is unchanged. Thus every common lower bound reduces to D(A∩B); the opposite inequalities are immediate. The selectors and pairs of functionals are countable, so all these open dense conditions and the order conditions hold simultaneously.

## Consequences and limits

Every countable distributive lattice admits a representation by subsets of N preserving finite binary joins and meets: choose a separating prime filter for every ordered noninclusion, and record membership. Encode the resulting incidence table into R, then apply the theorem. For an arbitrary countable poset, use principal lower sets instead, asserting only order, not joins or meets. Thus a globally rigid quotient can contain a marked copy of any countable order, including orders with symmetries of their own and strict descending chains. Such internal symmetries need not extend to the whole degree order.

For functional graphs, the forward-mask order still collapses all strongly connected phases. Adding the lattice operations does not rescue them, since equal masks have identical meets and joins with everything. A prospective Collatz–tower reduction has to add its positive-height and inner-map marks before taking this quotient. Compare the [same-parity, different-basin countermodel](https://github.com/eliottcassidy2000/math/blob/d42dabea43d6d95d1ee9f0114948e9fe10fa9180/research/hardy-tt-rigidity-collatz-transfer-and-marked-descent.md).
