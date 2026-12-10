# Equal jets at an equidistant cluster: every nonmultiple survives

December 10, 2026. [The two-node jet ladder](https://app.slack.com/archives/C0CR5PHT4LR/p1796878264103519) gives the odd Smith orders \(w,3w,\dots\). Together with the [Gaussian residue clusters](harmonic_gaussian_135_link_local_interpolation_smith_spectra_20261210.md), it suggests a multinode question: does the entire budget depend only on the cluster size, or on the particular residues of the rescaled nodes? In sufficiently good characteristic it depends **only on the size**, not on genericity.

Let \(R\) be a DVR whose residue characteristic is zero or \(p>sr-1\). Let \(x_1,\ldots,x_s\in R\) have every pairwise distance of the same positive valuation \(w\), and let each node record the first \(r\) Hasse derivatives of a polynomial of degree \(<sr\). For \(s\ge2\), the complete integral Smith spectrum is
\[
 \boxed{\quad r\text{ zeros, and }wj\quad
      (1\le j<sr,\ s\nmid j).\quad}
\]
Equivalently the nonzero orders are consecutive blocks of \(s-1\), with an exact hole at each \(s,2s,\ldots,(r-1)s\). For \(s=1\) there are just \(r\) zero orders. The cases \(s=2\) and \(r=1\) recover the odd jet ladder and ordinary value interpolation, respectively.

## 1. The universal lower bound on each determinantal divisor

Translate one node to zero and put \(x_i=\pi^w a_i\). The \(a_i\)'s are pairwise distinct modulo \(\pi\). A row of derivative order \(j\), column of degree \(\ell\), has entry \(\pi^{w(\ell-j)}\binom{\ell}{j}a_i^{\ell-j}\) for \(\ell\ge j\), and zero otherwise. Thus any nonzero \(k\)-minor has valuation at least \(w(\sum\ell-\sum j)\). There must be a bijection pairing the \(k\) column degrees to the \(k\) chosen row orders with \(j\le\ell\); each order \(0,\ldots,r-1\) can occur at most \(s\) times.

The minimum of this combinatorial weight can be taken on the first \(k\) columns. Indeed, move a chosen \(\ell\) to an unoccupied preceding column \(\ell-1\). If its assigned \(j<\ell\), do nothing else. If \(j=\ell\) and the lower order \(j-1\) is not at capacity \(s\), replace this one order by \(j-1\), preserving the weight. If the lower order is full, swap the assignment with one of those rows: its old column is at least \(\ell+1\), since column \(\ell-1\) was absent. This allows \(\ell-1\) to be paired to \(j-1\), again at no cost. Iterate.

For \(k\le r\) the minimum is zero. For \(k\ge r\), on the first \(k\) columns the number of row orders at least \(j\) is at most \(\min(k-j,s(r-j))\). All these upper bounds are attained simultaneously by taking one of each order, then filling the \(s-1\) remaining copies of each order from highest to lowest. Consequently the minimum possible valuation is bounded below by
\[
 w\left(\binom{k}{2}-\sum_{j=1}^{r-1}\min(k-j,s(r-j))\right).
\]

## 2. Why arbitrary distinct rescaled residues attain the bound

For \(k\le r\), the first \(k\) derivatives at one node realize a unit minor. For \(k=r+t>r\), write \(t=(h-1)(s-1)+l\) with \(1\le l\le s-1\), and put \(j=r-h\). Choose at the distinguished node all \(r\) derivative orders. At the other nodes choose orders \(j+1,\ldots,r-1\), and choose order \(j\) at a still undetermined subset of \(l\) other nodes. This is exactly the extremal row-order multiset above.

It remains to choose the subset so the minor's rescaled reduction is nonzero. Work over the residue field. In the kernel of the initially chosen rows let \(P\) be the unknown polynomial of degree \(<k\) and \(Q=P^{(j)}\). Ordinary and Hasse derivatives differ here by units. The lower derivatives at the distinguished node determine the integration constants, so \(Q\) uniquely determines \(P\). The conditions on \(Q\) are that it vanishes at the distinguished node and that
\[
 Q'=\prod_{i=1}^s (X-a_i)^{h-1}\,B(X),\qquad \deg B\le l-1 .
\]
Conversely these conditions are sufficient and form a space of dimension \(l\): the degrees are \(<p\) and the integration constants are fixed. Evaluation of \(Q\) at *all* the other nodes is injective on this space. Otherwise \(Q\) would have multiplicity at least \(h\) at each of the \(s\) nodes, but \(\deg Q\le s(h-1)+l<sh\). Thus some \(l\) of the evaluations are independent. Their locations are the missing order-\(j\) rows. The resulting minor is a unit after the predicted power of \(\pi\) is factored out, proving equality without an assumption about generic nodes.

Finally take successive differences of the determinantal valuations. For \(t=1,\ldots,(s-1)r\) the positive order divided by \(w\) is \(t+\lceil t/(s-1)\rceil-1\), exactly the displayed set.

## 3. Gaussian link example and the role of the marked prime

Different residue clusters still combine by the Chinese remainder theorem, now using the corresponding monic cluster polynomials raised to the jet multiplicity. In the five-pair Gaussian link, the three marked primes have cluster-size lists \((2,2,4,4)\), \((3,3,2,2,1,1)\), and \((2,2,1,1,1,1,1,1,1,1)\), each with within-cluster valuation one. At length two, a size-four cluster contributes \(0,0,1,2,3,5,6,7\), a size-three cluster \(0,0,1,2,4,5\), and a size-two cluster \(0,0,1,3\). The largest orders at the three marked primes are therefore \(7,5,3\), respectively, not just twice the value-only orders \(3,2,1\). Equal-characteristic Frobenius or small residual primes can change the answer; the large-characteristic argument uses invertible integration explicitly.
