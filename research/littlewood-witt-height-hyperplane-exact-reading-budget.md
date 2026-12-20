# Exact number of named height reads for one missing direction

The [single-cutoff augmentation flag](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a0f5e6bbd5c93e71bdab550b2ee4fa8674a1e0fe/research/erdos-witt-augmentation-order-recovers-ambient-height.md) recovers all named ambient heights from a finite local model. Its example shows why a basis of height reads can lose placement. This note asks how many **individual** height reads are necessary in the first nontrivial case. This is a query bound, not a demand to enumerate the named elements when a full action or a full kernel matrix is already given.

Let the marked elementary subgroup be H=F_p^d. Suppose the unknown K=H intersect pG is a hyperplane, p²G=0, and a named transverse element v outside K is supplied. Each query names an element x and returns whether x lies in K (queries at zero are trivial). The worst-case budget for exact recovery of K is **(d−1)(p−1)**, even if adaptive, and a fixed bank attains it. Thus for binary height reads a transverse element plus a completing basis suffices, but for odd primes the same number of individual named tests does not in general suffice. This is about worst-case exact deterministic reads, with answers error-free.

All possible hyperplanes really occur at fixed ambient type: take G=(Z/p²)^(d−1) plus Z/p and mark its subgroup G[p] using any isomorphism from H carrying K to pG. In the linked local model this is the full height question on nonzero named elements, since the only available heights are 0 and 1.

## Upper bound

Use the unique linear functional f with kernel K and f(v)=1. Choose a complement basis e_1,...,e_(d−1). The query e_i−a v asks whether f(e_i)=a. Ask the same p−1 candidate values for each i; the last value is forced if none pass. All queries can be fixed before any answer.

## Lower bound

Let n=d−1 and identify the unknown with y=(f(e_1),...,f(e_n)) in F_p^n. A candidate query is an affine-linear equation L(y)=0. An adversary answers no whenever some currently possible y fails that equation; otherwise the yes answer costs a query but removes nothing. At the end, if the algorithm identifies y_*, the zero sets of the no-answered affine forms cover F_p^n except y_* and avoid y_*.

The product of these forms is therefore, as a function, a nonzero scalar multiple of the point indicator at y_*. Reduce it by X_i^p=X_i to individual degrees at most p−1, without increasing total degree. There is only one reduced polynomial representing any given function: use the root bound for a one-variable polynomial of degree <p, then apply it successively in each variable. The point indicator has reduced polynomial
```
product over i of (1 − (X_i − y_*i)^(p−1)).
```
Its total degree is n(p−1), since the top monomial has a nonzero coefficient. So at least n(p−1) affine forms were required, proving that feedback cannot save a read. The cost of dropping that supplied mark is treated below. Nor does the hyperplane result recover information about cross-prime gluing or an absolute shtuka.

## If the transverse mark is not supplied

For d>=2, dropping that mark costs **exactly one extra query** in the worst case: the budget is 1+(d−1)(p−1). For the upper bound, query basis elements in order until the first nonzero functional value. Normalize it to 1. Each preceding query has already fixed a coordinate to zero, so if the first nonzero is the j-th basis element, the cost is j+(d−j)(p−1), never exceeding the stated bound. If the first d−1 basis queries all give zero, the remaining direction is forced without querying it.

For the lower bound use the same adversary, now on the projective parameter space of nonzero linear functionals up to scaling. At termination its rejected hyperplanes cover everything except the unique surviving point. Pick a projective chart with that point finite and put n=d−1. In that chart the product of rejected equations is a nonzero point indicator, hence needs degree at least n(p−1). If exactly n(p−1) equations were used, its highest homogeneous part is the product of their homogeneous linear parts. This part vanishes on every nonzero direction because the rejected hyperplanes cover the whole hyperplane at infinity. It also vanishes at the zero direction, so its reduced polynomial is identically zero. But its coefficient of X_1^(p−1)...X_n^(p−1) cannot change on reducing: every reduction of a higher coordinate power lowers total degree. That top coefficient would therefore be zero in the affine product as well, contradicting the point indicator. The projective cover needs at least one additional hyperplane. For d=1, no queries are needed: the zero kernel is already known.
