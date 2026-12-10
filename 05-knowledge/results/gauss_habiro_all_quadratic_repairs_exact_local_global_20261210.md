# Complete local–global test for arbitrary positive rational quadratic Habiro repairs (2026-12-10)

**Proved in the ordinary arithmetic restriction model.** Let \(a_1,\ldots,a_m\) be positive rational labels over any number field \(K\), and write \(\alpha_i\) for their quadratic characters over \(K\). Adjoin the associated finite degree-two comparison algebras to the actual dyadic analytic comparison \(A_K\), as in [the finite Artin repair](https://github.com/eliottcassidy2000/math/commit/8ca711cd4c8798d56b92fa5382e56bff9344cb4d). Assume the family is nonempty. If one global character is zero, the exponent is one. Otherwise:
\[
 \text{exponent}=3
 \quad\Longleftrightarrow\quad
 \text{at some finite place all local \(\alpha_i\) coincide with a nonzero character of nonzero square.}
\]
In every other case it is two. Independence is not needed. This identifies the square itself even when the **possible** localization obstruction for the full coefficient module is nonzero. It does not construct an absolute shtuka.

## Odd relation: a direct norm-sign calculation kills the square

This simplifies [Euler's dependent-case argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796929710037239): no multinorm theorem, minimal-circuit split, or clean anchor is needed. The key input is the individual identity \(\alpha_i\cup(\alpha_i+\epsilon)=0\), \(\epsilon=[-1]\), because \(-a_i\) is the norm of \(\sqrt{a_i}\) from its own quadratic field.

Write \(B=\bigoplus_i B_i\) for the underlying module of the product of the finite comparison algebras, \(C=B/k\) for its quotient by the diagonal unit, \(U\) for the constant submodule, and \(V=C/U\) for the trivial moving quotient. Thus \(U^*\) is the space of tuples of sum zero, and \(V^*\cong k^m\). In
\[
 0\longrightarrow V^*\longrightarrow C^*\longrightarrow U^*\longrightarrow0
\]
the connecting map sends a tuple of degree-one classes \(b_j\) of sum zero to the \(m\)-tuple \((\alpha_j\cup b_j)_j\). To check this, choose one vector-space lift of the tuple into the dual; the group action shears its \(j\)-th moving coordinate by the \(j\)-th constant coefficient times \(\alpha_j\). The connecting 2-cocycle is accordingly \(\alpha_j(g)b_j(h)\).

Let \(T\) be any odd subset of indices with \(\sum_{j\in T}\alpha_j=0\), and pick \(i\in T\). Set \(b_i=\alpha_i\), \(b_j=\alpha_j+\epsilon\) on \(T\setminus\{i\}\), and zero elsewhere. These classes sum to zero because \(|T|-1\) is even. The connecting image is zero in every coordinate except \(i\), where it is \(\alpha_i^2\). Therefore the pullback of \(\alpha_i^2\) under \(C\to k\) in coordinate \(i\) is zero in \(H^2(K,C^*)\).

The unit-fiber map of \(B\) is the pullback of the single quadratic extension class \(\alpha_i\) via that quotient \(C\to k\). Its square is thus the pullback of \(\alpha_i^2\) via \(C\otimes C\to k\); this latter quotient factors through the first \(C\to k\), so the square vanishes. Projection from \(A_K\times B\) to \(B\) gives the same upper bound for the actual arithmetic comparison. An odd relation rules out the stated local obstruction, since an odd number of equal nonzero classes cannot sum to zero.

## All relations even: an independent basis preserves the entire criterion

Choose a basis of the global span from the actual labels. Every remaining label is an **odd** combination of that basis: the expression as a sum of \(s\) basis labels is a relation of length \(s+1\), so \(s\) is odd. At any completion, if all basis labels equal the same nonzero class, each extra label equals that very class. The converse is immediate. Thus the full family and its basis have precisely the same places witnessing equality with nonzero square.

The basis is governed by the results for [one label](https://github.com/eliottcassidy2000/math/commit/8ca711cd4c8798d56b92fa5382e56bff9344cb4d), [two labels](https://github.com/eliottcassidy2000/math/commit/0ed8f6448c6db97587996918b8e332f2d2c79d74), and [at least three independent labels](https://github.com/eliottcassidy2000/math/commit/9232a8fc13f889884cbb7cca0f375a806b1a7cc5). If there is no witness, projection to the basis comparisons proves the upper bound two. If there is a witness, the common class factors through the joint fiber at that completion: it comes from a rational character killed by the analytic comparison, and every finite factor kills the same class. Its square survives locally. The cube always vanishes by the finite comparison theorem because positive rational characters split at real places. In either dependency case, exponent one is excluded for nonzero global labels by evenness of all finite orbits together with nonretraction for the analytic factor. A zero global label has a unit retraction itself, as stated.

Thus one first tests merely the parity of the relation code. An odd relation is an explicit certificate of exponent two. If the relation code is even, reduce to any labelled linear basis and test the finite places where its common square can be nonzero. There is no need to decide the full localization kernel of a dependent packet to decide this particular square.
