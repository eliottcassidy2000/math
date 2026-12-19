# Complete multipartite hubs: exact connected-subset budget

For the [all-width many-apex formula](https://github.com/eliottcassidy2000/math/blob/85d92302b6e6abc8845c196626bcefc0c12c71b8/research/graphic-charge-many-apex-all-widths-connected-subset-invariant.md), let H be a complete multipartite graph on s hubs, at least two parts, and largest part of size b. Then its binary connected-subset charge degree is κ₁(H)=s−b+1, and κ₀(H)=∞ because H itself is connected. Hence a v-site cycle joined to H has exact binary bond-charge degree
```
min(ceil(log₂ v)+s, v+s−b).
```

Proof: every subset meeting at least two parts is connected. The spans of the charges in the individual parts must form a direct sum: a linear dependence among nonzero vectors from the distinct part spans can be expressed by choosing one nonempty subset in each of those parts, giving a forbidden connected zero sum. In addition, at most one part can have dependent charges, since otherwise the union of two nonempty zero subsets from distinct parts is again connected. Each vertex charge is nonzero. Thus every part except possibly one contributes its full size to rank, and even the exceptional part contributes at least one, giving s−b+1. To attain it, give every vertex of the chosen largest part the same nonzero vector, and give every other vertex its own separate basis vector. A connected mixed subset must contain at least one of those separate basis vectors, so cannot cancel; singleton subsets also pass. This argument reads connected-subset charges, not the different balanced bond test on H alone.

For two complete-bipartite hub shores, this reduces to the smaller-shore width plus one, independent of the other shore. For a complete hub graph it reduces to s, so the small-rim alternatives never beat the large-rim formula. These are exact finite graph tests, not arithmetic descent.
