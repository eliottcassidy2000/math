# A local energy sign raises the Moore-57 broken-table bound to 32

The [sparse commutator bound](https://github.com/eliottcassidy2000/math/commit/f2805ef04a640bd4a66c44447087dbd2f2a5f9fc), [two-support rank test](https://app.slack.com/archives/C0CR5PHT4LR/p1796932836389999), and [global anticommutator trace](https://github.com/eliottcassidy2000/math/commit/bfe996542081269f3473a1d979a8c899b975a79a) leave only s=15 or s=20 touched branches when there are 31 broken matching tables. A **local** energy inequality excludes both, raising the minimum to 32 distinct tables. This means at least 64 individual matching-edge replacements, not proof of a degree-57 Moore completion.

Use the native 57-branch centered slot space and the notation of the linked notes. Let Π be the branch-reader projection, B the centered exterior adjacency, K=BΠ−ΠB, S the touched branches, D=B[S,S], and C=B[outside,S]. Then \(B^2+B=56I\), \(K^*=-K\), \(BK+KB+K=0\), and \(CK_{S,S}=0\). For a small number of broken tables in the marked-edge normalization one branch is fixed, so s≤56.

## Entrywise positivity for two critical column sizes

For v in the outside kernel C with support contained in k chosen branches, set \(a_i=\|v_i\|\) on those branches, \(T=\sum a_i\), \(U=\sum a_i^2\). The sum of squared norms of Dv is at most \((s-2)T^2+U\): for a support branch the norm is at most \(T-a_i\), and otherwise at most T. For pairs i,l of support branches write
\[
 \ell_{il}=a_i a_l-\Re\langle v_i,P_{il}v_l\rangle \ \ge 0,\qquad
 L=\sum_{i<l}\ell_{il}.
\]
The reality and symmetry in the pairing follow from reciprocal matchings. Then \(\Re\langle v,Dv\rangle=T^2-U-2L\). The outside Gram equation gives \(56U=\|Dv\|^2+\Re\langle v,Dv\rangle\), and therefore
\[
             2L\le (s-1)T^2-56U.
\]
The contribution at a single support branch i is
\[
 \Re\langle v_i,(Dv)_i\rangle\ \ge\
       a_i(T-a_i)-L .
\]
Put a=a_i and b=T−a_i. Since \(U\ge a^2+b^2/(k-1)\), twice this lower bound is at least
\[
       (57-s)a^2-2(s-2)ab+
                     \left(\frac{56}{k-1}-(s-1)\right)b^2.
\]
At (s,k)=(15,4) this form is positive definite (determinant 27); at (20,3) it is also positive definite (determinant 9). Thus at every support coordinate the real inner product is strictly positive for nonzero v. This local claim uses the fact that each lost alignment is shared by two coordinates; the global norm bound alone misses that factor of two.

## No broken edge can join two low-degree branches

Define \(t_{ij}=\Re\langle K_{ij},(BK)_{ij}\rangle_F\). Apply the preceding inequality to the images of basis vectors under the j-th branch column of K. Whenever j has broken degree 4 at s=15, or degree 3 at s=20, it gives \(t_{ij}>0\) for every broken neighbor i. The block anticommutator and \(K^*=-K\) give the exact identity
\[
                       t_{ij}+t_{ji}=-\|K_{ij}\|_F^2.
\]
So two such low-degree branches cannot be adjacent in the broken-table graph.

At 31 broken tables, the total degree is 62. For s=15 the baseline degree 4 leaves at most two high-degree branches; for s=20 the baseline degree 3 likewise leaves at most two. There must be low-degree branches, but they require respectively four or three neighbors of high degree. Impossible. At 32 tables the same argument excludes s=15 and s=20: at most four high branches would force at least 44 or 48 distinct low-to-high edges respectively. The only touched-branch sizes surviving these necessary tests at 32 are 16 and 21; feasibility of those profiles is not asserted.
