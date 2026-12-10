# Ferrers holes recover unequal jets from their Smith spectrum

December 10, 2026. Generalize the [equidistant equal-jet Smith theorem](harmonic_equidistant_multinode_equal_jet_smith_exact_missing_multiples_20261210.md) to arbitrary jet lengths and any number of nodes. The missing integers form exactly the cumulative sums of the columns of the jet-length Ferrers diagram, so the spectrum also solves an inverse problem.

Let \(R\) be a DVR, with residue characteristic zero or \(p>N-1\). Use an equidistant cluster with pairwise valuation \(w>0\), positive jet lengths \(r_1,\ldots,r_s\), \(N=\sum_i r_i\), and \(M=\max_i r_i\). Evaluate all Hasse derivatives of orders \(0,\ldots,r_i-1\) at node \(i\) on polynomials of degree \(<N\). Set
\[
 d_j=\#\{i:r_i>j\},\qquad
 S_j=\sum_i(r_i-j)_+=\sum_{u\ge j} d_u .
\]
**The Smith orders are \(M\) zeros and \(wk\) for \(1\le k<N\) except \(k=S_1,\ldots,S_{M-1}\).** For a single node all orders vanish. For two lengths \(a\ge b\) the positive orders are \(w(a-b+1),w(a-b+3),\ldots,w(a+b-1)\). For many lengths the omitted positions need not be periodic.

Assuming \(w\) known, the unordered lengths are recoverable: read \(N\) from the matrix size, \(M\) from the zero multiplicity, and sort the missing positive orders divided by \(w\) decreasingly to reconstruct \(S_1,\ldots,S_{M-1}\). Adjoin \(S_0=N,S_M=0\); differences give \(d_j\), and consecutive differences of the \(d_j\)'s give the number of each length. For example, the lengths \((4,2,1)\) give \(S=(7,4,2,1,0)\), so the only positive orders are \(3w,5w,6w\). That spectrum determines the three lengths even though it does not distinguish individual nodes of the same length.

## Proof of the rule and the recovery

After translating and scaling, the nonzero entries carry weighted degree \(w(\ell-j)\) for column degree \(\ell\) and derivative order \(j\). Each order \(j\) has capacity \(d_j\). For the weight of a nonzero minor, the same gap-closing move as in the equal case reduces to columns \(0,\ldots,k-1\): when lowering a column into an empty preceding degree, either its assigned order already fits, the lower order has a vacancy, or one swaps with a lower-order row whose old column must be even higher. Thus the \(k\)-minor weight is at least
\[
 w\left[\binom{k}{2}-\sum_{j=1}^{M-1}\min(k-j,S_j)\right]\quad (k\ge M).
\]
For orders \(\ge j\) the two restrictions are that the first \(j\) columns cannot serve them, and that the total capacity is \(S_j\). The extremal row-order multiset takes one copy of each \(0,\ldots,M-1\), and then fills residual capacities \(d_j-1\) from the highest order downward; this attains all those bounds simultaneously. When \(k\le M\) a single longest jet supplies a unit minor.

To realize the extremal weight after the first \(M\) rows, fix a node of length \(M\). Use all its rows, then all orders \(>j\) at every other node, then order \(j\) at \(l\) of the other eligible nodes, for \(1\le l\le d_j-1\). The \(l\) nodes can be chosen to make this minor a unit after scaling. Indeed work on the pairwise distinct rescaled residues, put \(Q=P^{(j)}\), and use the initially chosen rows. They give \(Q=0\) at the distinguished node and
\[
 Q'=\left(\prod_{i:r_i>j}(X-a_i)^{r_i-j-1}\right)B(X),\qquad
 \deg B\le l-1 .
\]
This is a space of dimension \(l\): \(Q\)'s integration constant and the lower \(j\) integration constants for \(P\) are fixed by the longest jet, and degrees stay below the residual characteristic. If evaluations of \(Q\) at all the remaining eligible nodes vanish then it has multiplicity \((r_i-j)_+\) at each node. But \(\deg Q\le S_{j+1}+l<S_j\), hence \(Q=0\). Independent evaluations at some \(l\) eligible nodes therefore exist, verifying the required minor.

Now for each \(j\), the relevant block of \(k\)'s runs from \(j+2+S_{j+1}\) through \(j+S_j\). Successive determinantal differences in this block, divided by \(w\), are \(S_{j+1}+1,\ldots,S_j-1\). The union of blocks is precisely all positive integers below \(N\) except the stated Ferrers holes. This proves the spectrum and its inverse, with no generic-position condition beyond the exact uniform gap.
