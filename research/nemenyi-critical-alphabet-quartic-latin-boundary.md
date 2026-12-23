# Critical alphabet boundary for high-moment boards

Follow-up to [the finite alphabet moment support lemma](nemenyi-finite-alphabet-moment-rigidity-for-figurate-trades.md). For every d≥5, a d×d array of pairwise distinct coefficient vectors having identical row/column moments through degree d−2 cannot use an alphabet of size at most d−1 in every coordinate. This sharpens the previous necessary lower alphabet size by one; it does not establish sufficiency at size d.

Write q=d−1≥4. Assume all d² labels are distinct. Fix any row and column and cancel the unique common cell. Their difference μ has exactly 2q distinct support points and annihilates total degree≤q−1. In any coordinate with s distinct values occurring in its support, each occupied slice annihilates degree≤q−s. By the earlier support formula each slice has at least q−s+2 points if 2≤s≤q, giving
[
2q \ge s(q-s+2)=2q+(s-2)(q-s).
]
Thus **s must be 1, 2 or q**. This holds for every chosen row-column pair, not only one.

Next fix a coefficient coordinate. Its entire alphabet has at most q values. Equality of univariate moments through q−1 forces identical marginal counts on all rows and columns: use Lagrange indicators of degree≤q−1. Let m≤q denote the common number of occupied values. Since every row contains q+1 cells, some value is repeated. Choose a shared cell having that value; removing the cell leaves exactly m distinct coordinate values on either shore, so the previous restriction forces m∈{1,2,q}. If m=q, the multiset has one duplicated value and q−1 singletons. Choose a shared cell with a singleton value; removal leaves q−1 occupied values, strictly between 2 and q because q≥4. This contradicts the slice restriction. Consequently m≤2 in **every** coordinate.

The global label space is now binary after discarding constant coordinates. A nonzero signed measure annihilating degree q−1 on a binary product needs at least 2^q support points, by the same lemma at alphabet size 2. But 2^q>2q, contradiction.

The method needs pairwise distinct labels, not a claim that all nondistinct arrays have identical shores at this boundary. At d=4, q=3, the inequality gives no forbidden intermediate slice; the separate exact ternary Latin-square theorem used additional centered-square constraints. At d≥5 the shared cell and marginal singleton force the extra alphabet symbol. This is a two-level obstruction, analogous to checking the marked remainder after a bulk signature agrees.

Three distinct archive roots: [circulant eigenvalue-modulus multiset](https://github.com/eliottcassidy2000/math/commit/82771de553d7a081a60b278522534a2bb970b254), [cyclotomic panel rank Latin box](https://github.com/eliottcassidy2000/math/commit/e16ff681d2d62a3f2d868893c666db8026a4f95e), [six-by-nine physical parity trade](https://github.com/eliottcassidy2000/math/commit/c5841e29b23b58dbd802cdeea06407249be674e3). The distinction between aggregate moments and named support is what lets the shared entry eliminate the critical q-symbol chart.

Application to rough-integer product constructions: a genuinely independent linear chart with all d−2 moments matched and all d² factors distinct must have some coefficient coordinate with at least d different choices. No assertion about actual prime gaps, primality of the factors, or arbitrary nonlinear constructions is made.
