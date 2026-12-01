# Prime-order symmetries of the conditional affine Moore design

Use the [14-branch affine reduction](MOORE-AFFINE.md). If the restricted exact-converse encoding exists, its 13-slot point and line missing-partner covers are connected. This does not assume that all degree-57 Moore graphs come from the encoding. Here an automorphism respects the point and line sides and induces the same permutation of the 14 branch indices on both.

## Common slopes and small prime orders

As in the last section of the affine note, connectedness of each missing-partner cover forces every group-to-group permutation of an incidence automorphism to be affine: conjugating a nonzero closed-walk translation gives a nonzero translation. Comparing across incidence matchings forces all slopes equal, say \(\lambda\). If all branch indices are fixed, the closed walks are unchanged and force \(\lambda=1\); incidence then forces all offsets equal. Thus the kernel of the branch action is exactly common translation, of order 13.

Suppose the induced permutation \(\pi\) has prime order \(\ell\ne13\); then \(\lambda^\ell=1\). If \(\lambda=1\), compose with a global translation to kill the \(\ell\)th power, possible since \(\ell\) is invertible mod 13. If \(\lambda\ne1\), the \(\ell\)th power already vanishes: it is a global translation commuting with an element whose slope is \(\lambda\). Changing origins around each orbit now sets all offsets to zero, including fixed groups (on these, if \(\lambda=1\) the offset is zero; otherwise choose the unique fixed slot). In these gauges \(b_{\pi(i),\pi(j)}=\lambda b_{ij}\).

- If \(\lambda=1\), two fixed row groups and two distinct columns in a moved orbit would repeat a row difference. So there can be at most one fixed branch.
- If \(\lambda\ne1\) there cannot be four fixed groups, since all off-diagonal entries among fixed groups would have to be zero.
- For order two and slope \(-1\), two distinct transpositions are already impossible: taking one as rows and the other as columns gives the same row difference at both columns. A single transposition leaves 12 fixed groups, also impossible. An involution of the branch quotient must therefore have slope 1 and seven swaps.
- For order three the fixed-group count is 2 modulo 3. The only surviving possibility is slope a primitive cube root and exactly two fixed groups. This is necessary, not a construction.
- Order seven requires two 7-cycles and slope 1. Orders 5 and 11 are excluded by the fixed-branch rule, since \(\lambda^\ell=1\) implies \(\lambda=1\) for those two orders and 14 leaves at least three fixed groups.

## No 13-cycle of the branch groups

Assume the induced permutation has order 13. It fixes one group \(*\) and cycles the other thirteen, indexed by \(i\in\mathbb F_{13}\). The common slope must be 1. The automorphism's 13th power is a common translation, and is zero at the fixed point group (the restriction there is itself a translation). Hence the automorphism has order 13 and can be gauged to zero offsets on the moved groups. Let its translations on the fixed point and fixed line groups have sizes \(u,v\). In these charts
\[
 b_{ij}=f(j-i)\quad (i,j\ne *,i\ne j),\qquad b_{i,*}=b_{0,*}+vi.
\]
Changing the moving point and line coordinates to \(x_i+vi\) and \(y_j+vj\) keeps \(b_{ij}\) a function of \(j-i\) and makes all \(b_{i,*}\) equal.

For the two moved rows \(0,d\), the fixed column now supplies difference 0. Hence \(f(k)-f(k-d)\) for \(k\notin\{0,d\}\) must be 11 distinct nonzero values. Taking every \(d\ne0\) makes \(f\) injective on the nonzero arguments; translate its values to make the omitted field element 0 and scale to \(f(1)=1\). Define \(f(0)=0\). The sum of the 11 differences is \(f(-d)-f(d)\), by summing the full derivative over the field then subtracting the excluded terms. The unique unused nonzero difference must therefore be \(f(d)-f(-d)\). This gives an additional linear equality to forbid at every eligible \(k\).

The exact replay exhausts the permutations of \(\mathbb F_{13}^{\times}\) with \(f(1)=1\) satisfying these restrictions, assigning one residue at a time and rejecting any completed forbidden equality. It terminates after 17,429 search nodes without a solution. The checks at primes 3 and 7 have positive controls. This rules out order 13 in the action on branches; the ubiquitous internal slot translations of order 13 are not ruled out. By Cauchy's theorem, any prime divisor of the order of the branch permutation group must now be **2, 3 or 7**. The prime order restrictions apply to this conditional incidence chart, not to automorphisms of an arbitrary Moore graph.

Run **node affine-prime-branch-replay.js**.
