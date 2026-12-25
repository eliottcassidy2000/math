# Optimal noiseless forced-sign query and logarithmic redundancy for one erroneous triangle read
2026-12-25. Companion to [mod-four triangle sign bit](https://github.com/eliottcassidy2000/math/commit/aa459a996522cf167a514dd72f460f70fad975ab) and the [minimum angle cut bank](https://github.com/eliottcassidy2000/each-problem/commit/80d45a11dc632ac806d8cceab9d7115e0e127b84).

In the anti-involution quotient Q on m paired orbits, normalize the internal arc +→−. For each quotient arc write its negative forced-sign bit b_e. For any subset S of pairs, look only at the even induced tournament on their 2|S| vertices (omit the fixed root, if present). Its length-resolved triangle count supplies
q(S) = (c3(T_S)−c3(all-positive lift of Q[S]))/2 mod2
     = Σ_(e⊆S) b_e mod2.
This is a literal clique-parity linear observer on the quotient's unoriented edge bits, independent of Q's orientations. In particular S={i,j} gives a four-site read of exactly one bit. The m(m−1)/2 pair reads reconstruct every sign; for rigid Q this is information-theoretically minimal, since the 2^binom(m,2) lifts are nonisomorphic. With an odd-order root keep E separately, since including the root erases the mod4 triangle signal.

## One arbitrary wrong binary measurement
Let N=binom(m,2). Ask the N four-site queries, plus r larger induced-subset queries. Each additional query is specified by a subset S_l⊆[m]. Give a vertex its membership vector v_i∈{0,1}^r. The syndrome column for a data-edge error ij is v_i AND v_j (coordinatewise), while a parity-query error has a standard basis column. Thus one-error correction is equivalent to requiring all edge intersection signatures distinct and of Hamming weight at least two. Then an error syndrome either identifies a data edge, a bad additional query itself, or zero.

There is always such a bank with r=ceil(10 log2(m+1))+10. Independent membership with probability 1/√2 proves existence by a single union bound:
- For disjoint edge pairs their membership AND bits are independent Bernoulli(1/2), so collision probability 2^−r.
- For two edges sharing a vertex, in each coordinate their AND bits differ with probability 2p²(1−p)=1−p. Thus collision probability p^r=2^(−r/2).
- For any prescribed edge, signature weight below two has probability (r+1)2^−r.
The expected number of bad events is at most m⁴2^−r + m³2^(−r/2) + m²(r+1)2^−r <1 for the stated r and m≥2. (No conflict at m=1, when no data bits exist.) Therefore some bank works for every Q, and the bank can be chosen deterministically by conditional expectations (using rational p=2/3 instead, or exact arithmetic with √2). Total queries N+O(log m); the Hamming bound of at least N+ceil(log2(total+1)) queries shows logarithmic redundancy necessary. This is an explicit combinatorial design theorem; the constant in r is not claimed sharp.

The decoder computes syndrome by XORing the measured extra-query parities with the parities predicted by the N local reads, then uses the distinct edge-intersection signatures or unit columns. Unlike a graph cut code on root-angle sites, these syndrome columns are pairwise intersections of *vertex membership* signatures, because physical mod4 triangle queries produce induced cliques. They cannot be arbitrary binary columns. This is the missing geometrical constraint if optimizing the redundancy.

Archive parallels: [tournament tile count vs class](https://github.com/eliottcassidy2000/math/commit/29e4a44d450ec98ab0bec439ee89790edc36e1e0), [literal correction paths vs read count](https://github.com/eliottcassidy2000/math/commit/34e49c1e921f8a4fa762f83a68c0fd633dddd0e5), [canonical path rather than multiset](https://github.com/eliottcassidy2000/math/commit/249955fb0078043a6b67dd1b5291a2ad47f90f89). Noise model: one binary error in the extracted mod4 sign quotient, not unrestricted errors in the raw triangle counts or missing quotient data.
