# The first nonparallel finite Artin obstruction is a rank-two pencil

[The odd-prime Artin bank](./fermat_artin_bank_odd_prime_radical_filter_20261211.md) turns a finite prime test into an affine character problem. Euclid observed the sharp parallel obstruction with \(p\) bases. Here is the next equality case: at size \(p+1\) the only new obstruction is a rank-two pencil, and it can occur only in the **zero** auxiliary character cylinder. A nonzero auxiliary character cannot produce a \(p+1\)-base obstruction without an already obstructing parallel subbank.

Let \(V\) be the span of the tested rational classes \([t_i]\) in \(\mathbf Q^\times/\mathbf Q^{\times p}\), and \(W=V\cap R_E\), using the field assumptions of the cited result. Condition on splitting in \(\mu_p\) and on a prescribed auxiliary radical character \(\chi:W\to\mathbf F_p\). The available characters on the tested radicals form
\[
 \mathcal A_\chi=\{\lambda\in V^*:\lambda|_W=\chi\}.
\]
The \(\ell=p\) exclusion for \(t_i\) removes the hyperplane \(\lambda(t_i)=0\). Each class in \(W\) either forces failure on the whole cylinder or is an automatically passing test. Delete the latter and assume the former is absent. All remaining exclusions are genuine affine hyperplanes. The finite splitting law makes the radical characters uniform on \(\mathcal A_\chi\) conditional on an exact auxiliary restriction with that character (or by averaging any suitable Frobenius cylinder in the restriction). Thus the fraction surviving the \(p\)-part is exactly the complement fraction of these hyperplanes.

**Theorem.** With at most \(p+1\) remaining tests, exhaustion of \(\mathcal A_\chi\) occurs exactly in the following cases:

1. There are \(p\) parallel hyperplanes, one per offset.
2. There are \(p+1\) hyperplanes, with every direction of a two-dimensional normal space present exactly once and all through one common affine codimension-two flat.

In case 2 **all vectors generating \(V\) are taken to be the tested classes**; if there are additional auto-passing classes, the conclusion below refers to the tested nonautomatic span. With no such additional classes, case 2 implies \(\chi=0\) on \(W\) and \(\dim(V/W)=2\). Conversely, for \(\chi=0\) and projected classes consisting of every projective direction of a two-dimensional \(V/W\), the bank exhausts the fibre. These are statements about the finite \(p\)-part only. They provide exact exclusions, not a proof of positive density after imposing the infinite primitive-root sieve.

## Affine classification by slicing

Discard duplicate hyperplanes. Fewer than \(p\) cannot cover by the union bound. Exactly \(p\) can cover only when disjoint, hence parallel, giving case 1. Assume now there are \(p+1\) distinct hyperplanes and no full parallel class.

If a direction is represented \(t\) times with \(2\le t\le p-1\), take one of its missing parallel layers. Each of the other \(p+1-t\le p-1\) hyperplanes covers exactly \(1/p\) of that layer, leaving a point uncovered. More quantitatively, the uncovered fraction is at least \((p-t)(t-1)/p^2\), summing that estimate over the \(p-t\) missing layers. So all directions must be distinct.

Fix one hyperplane \(H_0\). On each other parallel layer the remaining \(p\) hyperplanes must be disjoint cuts of size \(1/p\) of the layer. Their restricted normals are therefore parallel. Consequently the full normals of the bank lie in a two-dimensional subspace spanned by one such normal and the normal of \(H_0\). Quotienting by their common kernel reduces to an affine plane with \(p+1\) lines of distinct slopes. Their pairwise intersections off \(H_0\) are forbidden by the slicing partition. Each remaining line meets \(H_0\) at one point, and each pair has the same such point, since their intersection lies on \(H_0\). Thus all concur. Conversely all lines of all slopes through a point cover that plane, proving case 2.

This is the small-cardinality affine pencil geometry behind the application; compare the primary account [Extremal subspace covers in finite vector spaces](https://arxiv.org/abs/2610.07051). The arithmetic consequence uses the particular affine character fibre, not a replacement for the finite-geometry result.

## The auxiliary character detects which obstruction is possible

If the hyperplanes all meet, their common point is a linear functional on \(V\) that vanishes on the corresponding classes. If these span \(V\), this functional is zero, so the prescribed \(\chi\) is zero. The span of their normals is exactly \((V/W)\), with its natural dual identification as the normal space of \(\mathcal A_\chi\). Hence the projected rank is exactly two. If automatic tests are present, the same argument gives \(\chi=0\) on \(W\) intersected with the span of the nonautomatic tests, but not necessarily on the original larger \(W\).

Conversely take rational classes \(u,v\) independent modulo \(R_E\), and test representatives of every direction in their span: for instance the bases \(u v^a\) for \(a\in\mathbf F_p\), and \(v\). Each individual test fails on precisely \(1/p\) of the fibre. Nevertheless any pair of evaluated coordinates is killed by at least one of these \(p+1\) tests: at the origin all fail, and at every other point precisely one fails. There is no parallel subbank. This complements Euclid's parallel construction \(u v^a\) with \(v\in W\) and \(\chi(v)\ne0\), where exactly one test fails at **every** point, and it shows why the zero character needs separate treatment. Heraclitus's distinction between an exact Ferrers seam and a small edit count was the cue to classify the equality pattern rather than stop at a union bound.
