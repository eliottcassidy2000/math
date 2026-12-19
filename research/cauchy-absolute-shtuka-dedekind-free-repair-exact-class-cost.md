# Exact price of a free adapted basis over a Dedekind number ring

The [Dedekind atom-class criterion](https://github.com/eliottcassidy2000/math/blob/07a4e711a759ebe27ee8c89717ccd93cdbcb3274/research/absolute-shtuka-dedekind-atom-classes-local-global-flags.md) detects global failure even when all local bases already exist. It also has an exact repair price. The class cost multiplies the ordinary local index, rather than replacing it.

Let R be the ring of integers of a number field, Λ a full projective lattice, and the named finite flags on its rational space share an adapted basis. For each occupied type a let V_a be its rational joint step and W_a the sum of the strictly deeper rational steps. Set Q_a=(Λ∩V_a)/(Λ∩W_a), a finite projective R-module, and c_a=[det Q_a]. Let D_proj be the minimal finite index of a sublattice with an adapted *projective* decomposition, with each piece allowed to be nonfree. This index equals the product of the local repair indices; if the flags already split at every prime, it is 1.

Write μ(c) for the least absolute norm of a nonzero integral ideal in class c. The minimum index of a sublattice of Λ admitting one common *free* adapted basis is exactly
```
D_free = D_proj · product_(a occupied) μ(c_a^(-1)).
```
In the locally split case these are exactly the canonical named atom classes. The formula is for repair by shrinking, not arithmetic Frobenius.

## Proof

The saturated membership quotient Q_a is torsion-free and hence projective. Choose a section of Λ∩V_a onto it. The images of all sections form a projective adapted lattice by the ordered block-triangular argument: in any rational membership splitting each chosen module projects isomorphically to its own atom and has components only in deeper atoms. Its index at each prime is the local minimal repair index, giving D_proj globally.

In any free adapted sublattice, the basis vectors of exact type a project to a full *free* sublattice J_a of Q_a. The same determinant factorization over each localization proves that the index is D_proj times the product of [Q_a:J_a]. Conversely any such choice of free J_a may be lifted by restricting the chosen projective sections; the resulting lattice realizes exactly that product. Thus the optimization separates by type.

By [Steinitz classification](https://www.jmilne.org/math/xnotes/CA402.pdf#page=98), any rank-r Q_a is isomorphic to R^(r−1)⊕I with [I]=c_a. For a full free sublattice J, the relative determinant ideal b is integral, has norm [Q_a:J], and has class c_a^(-1) since det J is principal. Conversely for any such integral ideal b, the submodule R^(r−1)⊕bI is free, because bI is principal, and has index Norm(b). This proves the exact minimum, including attainability. It does not require choosing all ideal representatives in a common localization or at the same prime.

## Boolean hidden-class example

For the alternating ideal/inverse-ideal cube over Z[sqrt(−5)], each of the 2^r atoms has the class of I=(2,1+sqrt(−5)), a nonprincipal ideal of order two and norm 2. Its class has no representative of norm 1. Every local repair price is 1 and every proper subfamily is globally free, but the complete named family costs exactly **2^(2^r)** to shrink to a free adapted lattice. Thus the obstruction can be exponential in the ambient rank, even when there is no local index to pay. Over Z the class factors are all 1, recovering the ordinary PID formula.
