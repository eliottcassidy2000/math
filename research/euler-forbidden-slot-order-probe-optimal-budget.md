# The slow hidden order modes need k−1 named slot probes

The [ordered forbidden-slot spectrum](https://github.com/eliottcassidy2000/math/blob/291812c7ddcf25f9830620bd7d8b4fac46fdc550/research/hadamard-forbidden-star-weighted-young-spectrum.md) identifies the first slow order-dependent modes at weight w<1. Here is an exact observation budget for those modes. There are k≥2 recorded slots, m>k names, and r=m−k unused names. Choose a named set J of slots and observe their occupants along with the entire unordered set of recorded names. The visible dimension in the slow eigenspace is precisely
```
(m−1) min(|J|, k−1).
```
In particular k−1 named slots are necessary and sufficient to retain the entire slow eigenspace; one named slot sees only a fraction 1/(k−1). With no slot marks, all these modes disappear. Below w=1, the unmarked quotient gap is m but every nonempty marked set already sees rate r+kw. At w=1 the same dimension statement holds on the slow order subspace, alongside the unordered modes that tie it.

## Tensor proof

Write u=(u_name) with Σu=0 and a=(a_slot) with Σa=0. The functions
```
f_ua(i_1,…,i_k) = Σ_j a_j u_(i_j)
```
span the (m−1)(k−1)-dimensional order eigenspace of rate r+kw. Directly, summing the replacement differences yields r f because the term involving the sum over unused names is multiplied by Σa=0. Summing over slot swaps yields k f by the complete-graph Laplacian on slot weights. These are all slow eigenfunctions when w<1: equality in the replacement bound in the linked Young spectrum forces μ=(k−1,1), λ=(m−1,1), whose multiplicity is (m−1)(k−1). Equivalently the function map from the tensor product is injective: swapping any two recorded names at two slots would otherwise force their two row coefficients to differ by a constant over names, hence be equal by their zero sums, and the total zero sum across slots then forces every coefficient to vanish.

Functions of the chosen report are exactly those invariant under permutations of the unobserved slots. The orthogonal projection onto report functions is averaging over these permutations; it commutes with the walk. On the slot contrast space this projection replaces the coefficients at all unobserved slots by their common average, leaving the observed ones unchanged. If at least one slot remains unobserved the invariant subspace has dimension |J|; if all are marked it has dimension k−1. Tensor with the unchanged name contrast space to get the formula. The observation budget is for the full slow eigenspace, not reconstruction of the whole permutation from arbitrary unrelated queries. It illustrates why a quotient can get the right gap while losing its multiplicity. No prime adjacency is asserted.