# TT rigidity does not descend to a finite marked comparison bank

In the linked [TT rigidity argument](https://github.com/bjoernkjoshanssen/tt-auto/blob/968b04527849fc6e2e3b055f53733b6c06ae7fdb/TT_RIGIDITY.md), the generic meet perturbation is reusable. It gives a precise obstruction to applying ambient rigidity to a finite tower model: the ambient order is reported rigid, yet it contains genuine finite meet-and-join banks with the entire permutation group acting. A local tower permutation needs an additional *extension theorem* to constrain it by global rigidity.

## A generic Boolean bank with genuine ambient meets

Let G=(G_i) be a sequence of Cantor reals, one per named atom. For finite A⊂N let d_A be the truth-table degree of their finite join (d_empty=0). There is a comeager set of G for which, simultaneously for all finite A,B,

    d_A join d_B = d_(A ∪ B),
    d_A meet d_B = d_(A ∩ B),
    d_A ≤ d_B iff A ⊂ B (allowing equality).

The join identity is simple extraction and interleaving. For the meet, fix A,B and two total truth-table functionals F,H. The set where F(join G_A)=H(join G_B) is closed in the product array by continuity. Avoid its boundary. Do this simultaneously for the countably many finite pairs and functionals. If equality holds at a remaining array, it therefore holds in a cylinder around that array. In that cylinder, keep the whole B side unchanged and replace all columns in A minus B by fixed computable reals matching the finitely many cylinder bits. The common output is unchanged on the B side; at the replacement it is a truth-table output of just the common columns plus fixed computable inputs. Every common lower bound is obtained by such a pair of reductions, proving the ambient meet assertion. Finally require every single G_i to be noncomputable, another comeager condition. If A is not contained in B and i lies in A minus B, d_A≤d_B would force d_{i}≤d_B and hence d_{i}=d_empty by the meet assertion. Contradiction.

Restrict to n named atoms. Their 2^n joins are therefore an actual meet-and-join sublattice, not just a diagram matching some joins. Its order automorphism group is S_n. Likewise, keeping just the atoms and the pair joins for the edges of a named simple graph recovers its incidence poset, with exactly the graph's automorphism group. This statement does not claim the finite bank is an interval or definable without parameters.

## Exact cost of marking all the labels

Fix m designated joins pointwise. Their atom-membership words have m bits. Two atoms with the same word can still be exchanged; conversely distinct words force every atom fixed, hence every join fixed. Thus the least m is ceil(log_2 n). In particular three or four atoms require two designated joins; five through eight require three. The marker bits are external information absent from the unmarked finite bank.

By the linked source's global rigidity theorem, no nonidentity bank permutation extends to an automorphism of the whole degree order. This holds despite genuine ambient meets and joins. It separates this local permutation problem from [finite automorphism-type cycles](https://github.com/eliottcassidy2000/math/blob/dba15a45dc45fea169709c107fa4a13ae70e5571/research/finite-automorphism-loop-common-surviving-core-collatz-obstruction.md): an encoding would need to extend the full tower return to the ambient order, not just realize the finite diagram. It also needs a separate no-escape argument to say anything about Collatz. The result here borrows the source proof's perturbation, not a claim to have independently run the Lean checker.
