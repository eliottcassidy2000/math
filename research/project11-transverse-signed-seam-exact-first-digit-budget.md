# Exact first-digit savings from signed transverse seams

The [four-read pointwise obstruction](https://github.com/eliottcassidy2000/math/blob/cbfbf41a54dc56f843d4a2e6667a3d0833f052ca/research/project11-transversal-first-departure-needs-two-scalar-banks.md) asks what happens if two named endpoints may be measured together. The answer depends on a physical distinction: crossing two distinct parameter residues with a *cancelling sign* saves a read, while summing the same scalar on a same-phase pair does not.

Work over the residue field with transverse space V of dimension d. Variations at marked parameter t are b+t u, with an unknown anchor b and departure u. Keep all pointwise scalar reads at two distinct parameter residues. Supplement them with permitted two-endpoint reads on a named seam e=(i,j), allowing signed differences of covectors in a subspace W_e⊂V*. Put
```
W = span of (t_j−t_i) ell with e allowed and ell in W_e,
s = dim W.
```
Then the exact first-digit cost to distinguish u=0 from arbitrary nonzero u is **2d−s**, even adaptively on this chart. More generally the same result holds for any permitted family of mixed derivative rows (a,c) satisfying c−t a∈W for some scalar t for each row, provided the family includes an anchor-free read for every element of a basis of W. Covectors are supplied in the same marked transverse comparison frame; this does not assert the original Lean source chooses these seams.

For the upper bound first read s independent directions via signed differences. Extend their departure covectors to a basis of V*. Read each added covector at the two original marked points and subtract. The difference is multiplied by a nonzero residue difference of parameters, a known unit, so this gives all d departure coordinates in 2d−s reads.

For the lower bound fix the transcript at a genuine input and write A,C for the respective anchor and departure row blocks of the chosen reads. Correctness requires rank[A|C]−rank A=d: otherwise a false first-order line with u≠0 gives the same replies. If rank A<d−s, its kernel intersects W^⊥ nontrivially. Indeed the anchor covector span plus W then has dimension <d. For u in that kernel and b=0, every departure read also vanishes: c(u)=t a(u) because c−t a∈W. Thus rank A≥d−s. The depth bound follows because rank[A|C]≤number of reads. The same argument works for adaptive or nonlinear integral regular observers obeying the derivative constraint on the genuine transcript: arbitrary (b,u) lift in the supplied chart, and a matching transcript forces the same query choices.

In particular:
- Two endpoints **only within one phase** never help: even if the two differentials are independent, their joint row is (a,t a).
- Two endpoints with the **same covector and fixed plus sign** in odd residue characteristic have row (2ℓ,(t_i+t_j)ℓ), so are just one pointwise read at the midpoint residue. They save nothing in this model. In characteristic two plus is the cancelling sign instead.
- With one genuinely transverse seam carrying one covector there are three reads when d=2; a seam carrying both covectors lowers that to two. A signed seam with coincident phase residues contributes zero at the first digit. At later precision its loss is the valuation of the parameter difference, not a new axis.

Connections: the [rooted tournament interface](https://github.com/eliottcassidy2000/math/blob/6ddaed50044066ddac53ccf481bea8479342a257/session195/rooted-interfaces/PROOF.md) distinguishes available physical seams from arbitrary endpoint combinations; [pair-of-pants reversals](https://github.com/eliottcassidy2000/math/commit/812ba29cd0171c527da6653d0a38236765a830ca) keep the sign that changes on traversing a seam; [the same-27-link routing](https://github.com/eliottcassidy2000/math/blob/c9c8e90d4163081bbba662cbfcd72da45a4bfb80/research/project11-pencil-nested-erasure-all-named-links.md) illustrates why changing the available pairs is a different protocol. This is the signed analogue of keeping the anchor and displacement as two different registers until a physical seam cancels the former.
