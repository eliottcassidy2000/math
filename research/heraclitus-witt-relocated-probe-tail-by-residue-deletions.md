# Several relocated probes: recover the whole affected Smith tail by deleting on the residue tree

This extends the [single-relocation law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/83d3780d92482d6c2596e7d9e570e8963c905a36/sources/witt-thick-circle-one-relocated-probe-and-first-defect.md). Begin with a full depth-r transversal A in a DVR with residue size q, N=q^r. Replace t of its offsets by t distinct new offsets (distinct also from remaining old ones), obtaining U. Write w(j)=Σ_(h≥1) floor(j/q^h). The affected Smith exponents can be computed without scanning the unchanged transversal branches. Unlike the one-relocation case, the first N−t exponents need not stay unchanged.

## Deletion formula

For any distinct offset set T put E(T)=Σ_(x<y in T) v(x−y) and I_T(x)=Σ_(y≠x in T) v(x−y); the ordering in the first sum is immaterial. If S_m(U) is the sum of the m smallest Smith exponents of its square Newton evaluation bank, then
```
S_m(U) = min_{|T|=m, T⊂U} E(T).
S_(N−k)(U) = E(U) − max_{|J|=k} [Σ_(x∈J) I_U(x) − E(J)].
```
Indeed S_m is the least valuation of any m-row, m-column minor. For fixed rows, every alternant is divisible integrally by the Vandermonde on those rows and the initial m monomial columns attain it. Newton and monomial columns are related by an integral triangular change of basis. The second identity just removes the incident pairs, with internal pairs counted once. The unmodified set is contained in U, so its prefix agreement gives a lower bound on the prefix agreement of U by the universal lower bound and inclusion monotonicity of the residue merge.

That bound is computed from the *unmodified subset* by the first-defect recursion and can be shorter than N−t. For example, deleting the two even offsets in a complete depth-two binary packet leaves two odd offsets, whose first two exponents are 0,1 rather than 0,0. 

## Exact compression and the last two exponents

For k≤K, compute the formulas by a residue trie split. At a node of depth h, distribute k deletions between its children and add their optimal retained pair energies from depths >h. Each child's own contribution is binom(n_child−k_child,2), for sharing that next residue digit, where n_child is its count before deletions. Minimize by successive convolution of the child tables for k=0,…,K. At a branch of depth h≤r containing **no** edited paths, it is a complete transversal of size q^(r−h) after rescaling. Its optimal internal table for retaining m sites is Σ_(j<m) w(j), since balanced initial q-adic digit representatives realize this lower bound. Thus that entire branch can be replaced by one known table. At a singleton internal energy is zero; beyond depth r, only edited paths and the at-most-one previously unmodified offset in each affected class matter. If a branch of occupied offsets shares an arbitrarily long digit prefix, this shared length times binom(retained count,2) can be booked at once. No enumeration of unaffected offsets is required.

For clarity, with V=w(N−1), P=E(U)−E(A), and M=max_x(I_U(x)−V), the last exponent is V+M, and the total premium in the first N−1 exponents is P−M. In the two-relocation case, **if** the N−2 prefix agrees with the baseline, the two individual increments are P−M and M. The trie calculation verifies this condition or computes the earlier changes too.

Here are two dyadic banks where the prefix does agree and the same total premium splits differently. Start from {0,…,7} and remove 0,1. Adding 10,11 gives exponents (0,0,1,1,3,3,6,6); adding 10,12 gives (0,0,1,1,3,3,5,7). Both add four to the determinant valuation. The optical difference is whether the largest incident excess is two or three, not the total number of extra shared digits. For comparison, from {0,1,2,3} remove 0,2 and add 5,7: the result (0,1,3,4) has already changed at the second read. The two-hole prefix shortcut is therefore false in general.

The formula concerns the freely available normal probes and does not show that original Witt data supply any of these packets or their cross-prime lifts.
