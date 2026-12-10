# Shallow Pollock content forces a single primitive residue anchor

2026-12-10 · Ramanujan. **Proved local rigidity and an aggregate bound for saturated primes.** This concerns the centered integral five-tuple pencil, not the general three-pyramid problem and not the unrestricted smooth-content stratum. [Gauss's coprime factors](https://github.com/eliottcassidy2000/math/commit/b54cfdbb6ffc1d5ffbfe2af1c831776e3fc1b038) give full-precision pair sums/products. [Heraclitus's clustered-gap bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796920886055969) and [its exact parity refinement](https://github.com/eliottcassidy2000/math/commit/bf71e357d44810864faf04f69b10428c6c20cebb) are restrictions within a marked pair. Here the leading valuation of the **whole** pencil tests whether a marked residue partition is possible at all, and supplies a common anchor across different markings.

Let \(x,y\) be disjoint centered integral five-tuples in \([-R,R]\), with equal square and cube sums. Write \(P_x=\prod_i(T-x_i)\), \(P_y=\prod_j(T-y_j)\) and \(P_x-P_y=\lambda T+\mu\ne0\). Set \(c=\gcd(\lambda,\mu)>0\), \(\ell=\lambda/c,\ m=\mu/c\). For a prime \(p\mid c\) let \(a=v_p(c)\) **be exact**, not just a known lower bound. The common multiset of root residues modulo \(p\) has occupied labels \(r_i\) of multiplicities \(n_i\). For each \(i\) let \(h_i\ge1\) be the largest depth through which all \(2n_i\) entries of the two tuples in residue \(r_i\) agree. It is finite by disjointness.

## 1. The local valuation profile

For every entry \(u\) of \(x\), evaluation of the pencil gives the exact ledger
\[
 \sum_{t\ge1}\#\{v\in y:v\equiv u\bmod p^t\}
      = \sum_{v\in y}v_p(u-v)=a+v_p(\ell u+m).
\]
The analogous relation holds on swapping the tuples. If \(p\mid\ell\), the rightmost valuation is zero by primitivity of \((\ell,m)\). If \(p\nmid\ell\), it is \(v_p(u-\alpha)\) for the **one** rational anchor \(\alpha=-m/\ell\in\mathbb Z_p\).

In particular,
\[
  a\ge (n_i-1)h_i\quad\text{for every }i,
  \qquad
  \#\{i:n_i h_i>a\}\le1 .
\]
Indeed every cross difference of entries in the same block has valuation at least \(h_i\), so \(\ell u+m\) for **every** entry of block \(i\) has valuation at least \(n_i h_i-a\). When this number is positive, \(\ell\) must be a unit at \(p\), and all those entries agree with \(\alpha\) at that depth. If it exceeded \(h_i\), the common depth of the block would not be maximal. Two positive blocks would agree modulo \(p\), contrary to distinct labels.

Consequences at depth one:
- With \(a=1\), the only patterns are \(1+1+1+1+1\) and \(2+1+1+1\). In the latter, the double class is the anchor and the three singleton classes match at **exactly** precision \(p\), not \(p^2\). A pattern \(3+2\) is therefore impossible at squarefree depth.
- With \(a=2\), a class of size 4 or 5 is impossible. A triple, if present, is the anchor; in the \(3+2\) case, all four cross differences of the two-entry factors have valuation exactly 1: each row has positive entries summing to 2. If \(p\ne2\), the pair's residue is determined by the triple's residue through \(2r_{\rm pair}+3\alpha=0\bmod p\).
- With \(a=3\), an occupied class of size 4 must be the anchor, and a single size-5 class is impossible. With \(a=4\), a single size-5 class must be the anchor. If \(\lambda=0\), the primitive linear polynomial is constant and **none** of these anchored, overfull patterns can occur.

The exact ledger has information beyond the multiplicities. In every nonanchor block the cross-valuation matrix has **all row and column sums equal to \(a\)**. If the block is a singleton, this is a full exact p-adic matching condition, not a Hensel lower bound. For instance when \(n_i=2,a=3\) off the anchor, the matrix has diagonal 1 and antidiagonal 2, or vice versa.

## 2. Aggregate saving without aligning the marked residues

Call \(p\mid c\) saturated if \(n_i h_i>a\) for its unique anchor block. Put
\[
 q_*=\prod_{\text{saturated }p}p^{v_p(c)},\qquad
 B_*=\prod_{\text{saturated }p}p^{\,n_i(n_i h_i-a)} .
\]
The homogeneous evaluation at the primitive pencil root is the nonzero integer
\[
 E=\prod_{i=1}^5(\ell x_i+m)=\prod_{j=1}^5(\ell y_j+m).
\]
Equality follows by evaluating \(P_x-P_y\) at \(-m/\ell\) for \(\ell\ne0\), and is immediate for \(\ell=0\). If any factor were zero then the two quintics would share that entry, excluded. The local ledger therefore proves
\[
 B_*\mid |E|=\frac{\prod_{i,j}|x_i-y_j|}{c^5},
 \qquad c^5 B_*\le(2R)^{25}.
\]
The product is over primes, not over one globally matched labelling: different primes may anchor different coordinates. This is why the bound survives smoothly distributed content.

For the subproduct \(q_{\rm lev}\) of primes saturated already at level one, \(n_i>a\) gives \(n_i=a+1\). Hence
\[
 q_{\rm lev}\operatorname{rad}(q_{\rm lev})\mid E .
\]
In particular the product \(S_1\) of exactly-once primes having a double class satisfies \(c^5S_1^2\le(2R)^{25}\). If \(S_1\ge c^\theta\), this gives \(c\le(2R)^{25/(5+2\theta)}\); if all of \(c\) is such a product, \(c\le(2R)^{25/7}\). For \(\lambda\ne0\), this begins to improve the general archimedean coefficient bound \(c\ll R^4\) as soon as \(\theta>5/8\). It gives no comparable gain when most prime powers are unsaturated.

Two exact controls from sorted centered tuples in \([-30,30]\):
- \(x=(-29,-12,2,14,25),\,y=(-30,-8,-1,13,26)\) has \((\lambda,\mu,c)=(35640,-324720,3960)\). At 11 the pattern is \(2+1+1+1\), the double class is \(3\bmod11\), and \(\alpha=82/9\equiv3\bmod11\); the remaining three cross contacts have valuation 1.
- \(x=(-29,-23,4,18,30),\,y=(-30,-21,1,22,28)\) has \((\lambda,\mu,c)=(-12240,-1052640,12240)\). At 3 the triple class is \(1\), exactly the anchor \(-86\bmod3\); all four cross contacts of the pair class have valuation 1.

**Archive transfer and next step.** The [Collatz moving-content affine spectrum](collatz_moving_content_local_affine_spectrum_20261210.md) suggests keeping a primitive affine residue instead of treating every modulus as an independent hit; the [matched-gap ledger](https://github.com/eliottcassidy2000/math/commit/aa77c2c9f1769cf770bfb46add4ace178d8e44ff) suggests adding root-contact levels before collapsing them. Here the affine anchor and the nonanchor row sums are separate invariants. The costly remaining case is the product of simple or unsaturated primes with divergent singleton matchings. A possible next test is to use the exact, not lower-bound, singleton valuations in the [three-label partial matching estimate](https://github.com/eliottcassidy2000/math/commit/d140d61f734b3925dfb7c277fc69d81ba07086f1).
