# A nonuniform Hamiltonian reader needs at most two selected outgoing contacts

Extend [Euler's endpoint-balance test](https://app.slack.com/archives/C0CR5PHT4LR/p1797031946528499) and [Hadamard's physical readers](https://github.com/eliottcassidy2000/math/commit/e85da193241581c648146b07ec92f7307d93f9cb). For an outer triangle and its converse on three children with the same ordered path-cover profile, **every single-apex reading is determined by the readings with two outgoing apex arcs to distinct children**. In particular if any nonuniform single apex distinguishes the seam, one beating exactly two vertices in distinct children does. The underlying exact criterion is a skew pairing of start/end cover profiles; endpoint balance is sufficient but is not needed to state the full test.

## Exact quadratic signature for any tournament

Let x_v=1 mean a new apex beats v. Let S(v),E(v) count Hamiltonian paths starting or ending at v in the old tournament. Let Q(u,v) count ordered spanning covers by two nonempty paths whose first ends at u and second begins at v. Then

    H_apex(x) = H(T) + Σ_v x_v[S(v)−E(v)+Σ_(u≠v)Q(u,v)]
                       − Σ_(u<v) x_u x_v[Q(u,v)+Q(v,u)].

Indeed a path has the apex first, last, or interior. The three weights are respectively x_v, 1−x_v, and (1−x_u)x_v. This proves the formula on every Boolean input without treating it as a generic interpolation. Hence equality of H(T), the linear row sums, and the symmetrized Q entries is necessary and sufficient for all one-apex tests to agree. Equivalently only the Boolean inputs of weight at most two are needed.

## Specialization to the three-child seam

For the reversed triangle the difference polynomial has constant term zero by run reversal. Its one-coordinate tests vanish: keep the sole marked child at its slot and swap the other two slots in the skeleton word. Local multiplicities in the unmarked children are exchanged without changing their product because the unmarked ordered-cover profiles match; the marked child is untouched. The same argument handles any apex allowed to beat selected vertices only within one child, even two marks. Thus the only coefficients that can differ are the quadratic terms across distinct children, giving the stated two-contact sufficiency.

Here is an exact factored version of a cross coefficient, for u in child A and v in child B. For j runs let E_A(j,u) and S_A(j,u) count ordered covers in A with u at the end or start of one **specified** run. Arbitrarily permuting ordered slots shows the counts do not depend on which run is specified. Define K_+^(A,B)(j_A,j_B,j_C) as the number of pairs of nonempty legal skeleton words, with those combined run counts, whose first word ends in A and second begins in B. Adjacent slots within each word are different child labels and follow the original skeleton. Let P_C(j_C) be the unmarked ordered cover count of the remaining child. Then the difference of the symmetrized Q coefficient is

    Σ_(j_A,j_B,j_C) [K_+^(A,B)−K_+^(B,A)] P_C(j_C)
       · [E_A(j_A,u)S_B(j_B,v)−S_A(j_A,u)E_B(j_B,v)].

To prove it, reverse run order in both skeleton words and swap the words. The marked end in the first word becomes a marked start in the second, and vice versa, keeping the same run counts. The local product formula gives exactly the displayed difference. Thus the reader sees only the part of the endpoint skew pairing that survives these antisymmetric skeleton coefficients. In particular equality of marked starts and ends kills it, while equality of scores or unmarked path-cover counts alone need not. This is a physical reading theorem, not an assertion about all Hamiltonian counts or the Chan–Pak conjecture.
