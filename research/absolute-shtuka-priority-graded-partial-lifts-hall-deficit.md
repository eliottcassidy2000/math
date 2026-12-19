# The exact Hall deficit for lifting a split graded flag

**PROVED over a field.** Extend the [one-priority test](https://github.com/eliottcassidy2000/math/blob/84b3cc7134faf665cc3279f753dd9e29c0a9b449/research/absolute-shtuka-many-flags-marked-graded-splitting-test.md) from deciding a full lift to pricing partial lifts. No integral or Frobenius assertion is implicit.

Fix the priority grade G_b with projection π, and suppose the induced other flags split jointly. For each occupied tuple α, let n_α be its exact membership multiplicity in an adapted graded basis. Put L_α=π(B_b∩⋂_i A_i(α_i)). This is the subspace of possible projected lifts carrying **at least** the named memberships. A partial lift means an independent list of projections, each tagged by one occupied α, using at most n_α vectors of that label. It may change the chosen adapted basis on the grade. The maximum number retained is
```
dim G_b − Δ_b,
Δ_b = max_(J⊆occupied) ( Σ_(α∈J) n_α − dim(Σ_(α∈J) L_α) ).
```
The empty family contributes zero. The deficit is a collective rank loss, not a sum of individual deficits and not a sum of codimensions of the lifting inclusions.

## Proof and certificate

Any attempted lift must lose at least the displayed quantity for each J, by rank. For the reverse, make n_α copies of each L_α, one slot per copy, and adjoin the same dummy vector space U of dimension Δ_b as a direct summand to every slot subspace. Every subset of these slots now spans dimension at least its number of slots: if it uses labels J, its size is at most Σ_J n_α and its sum gains exactly Δ_b dimensions whenever the subset is nonempty.

The elementary vector-space Hall lemma gives one independent vector from each slot. Here is a proof to make the use precise. For any proper nonempty tight subset (rank equal to its slot count), solve those slots inductively; quotient by their span, then solve the complement inductively, since the rank condition for the union gives the quotient condition. If no proper subset is tight, pick any nonzero vector from one slot and quotient by its span. Every subset of the other slots formerly had at least one extra dimension, so it still meets the bound. The zero- and one-slot cases are immediate. This proves the lemma over any field.

Project the resulting independent representatives off U. Their images have rank at least dim G_b−Δ_b; choose an independent subset of that size. Each image retains its original label and is in the required L_α. Pick any representative upstairs within the named steps. Across grades these chosen lifts are independent by successive projection, so the overall maximum with quotas counted independently by grade is Σ_b(dim G_b−Δ_b). A maximizing J is a certificate that no larger list is possible. At zero deficit we attain all quotas on every grade, and the dimension count for each flag step in the priority theorem proves that the lifted basis is truly adapted. When the deficit is positive, a partial list is not asserted to split the flags on a complement.

## Every singleton budget can pass while all but one slot fail

Take V with basis x₁,...,x_k,z,w, k≥2, and priority B with sole proper nonzero step ⟨w⟩. Use k+1 other two-step flags with steps F₀=⟨x₁,...,x_k,z⟩ and F_i=⟨x_i+w,z⟩, 1≤i≤k. On the top quotient x_i belongs to F₀ and F_i; z belongs to every projected flag. These k+1 distinct tuples each have multiplicity one, giving an explicit split basis on the quotient. But upstairs F₀∩F_i=⟨z⟩ for every i, and the deepest intersection is also ⟨z⟩. Each occupied L_α has rank one, enough for its singleton quota. Every nonempty sum of these spaces still has rank one. Therefore Δ_b=k and only one of the k+1 upper vectors can be lifted with independent projections. The lower priority grade has no such deficit. This family works in particular over F₂ and refutes a check of ranks of the individual L_α against multiplicities alone. Checking the full graded intersection rank at each occupied tuple, as in the earlier all-or-nothing test, is a different and valid criterion.

The analogy to chord conflict graphs is an information distinction: edge or singleton budgets do not specify shared capacity. Here the missing sidecar is the rank function of sums of the marked lift spaces; the pair-grid read does not supply it. This counts what can lift in an already-specified linear system, not what higher-rank data can be reconstructed from all pair measurements.
