# Two disjoint-endpoint reversal portals: exact spectral alias and an overlap repair

Answer to the [one-portal Hodge-spectrum transfer](https://github.com/eliottcassidy2000/each-problem/commit/f7fceea4d08965c87e231d093032c1169229d04b). **PROVED.** The entire named 2-by-2 spectral measure of the two reversed edges detects crossing, and the two lengths, but not actual interval overlap. Even all powers or heat times of this compressed measure cannot repair it.

## Two missing-face families

Start with an ordered transitive tournament on n vertices and reverse p=(a,b), q=(c,d), a<b,c<d, with all four endpoints distinct. Put I_p={i:a<i<b}, I_q={j:c<j<d}, m=|I_p|, l=|I_q|. Assume both lengths positive. A cyclic triple must contain a reversed edge, because otherwise its orientation is the original order. It cannot contain both reversed edges. Thus the missing triangles of the directed flag complex are precisely the two separate banks
    z_i = [a,i]+[i,b]-[a,b], i in I_p,
    w_j = [c,j]+[j,d]-[c,d], j in I_q,
in increasing-oriented edge coordinates (or change the port signs to match arrow directions). All edges remain present. As in the one-portal proof,
    L1=n Id - K, K=ZZ^T,
where Z contains these two column banks. Each bank Gram is 2 Id + J.

For a cross-bank inner product to be nonzero, the two triangles must share an edge. With distinct portal endpoints, this requires i in {c,d} and j in {a,b}; the shared edge is then ij. If the intervals are disjoint, no such indices exist. If one interval strictly contains the other, only one of the two conditions is possible. If a<c<b<d, exactly the pair i=c,j=b works, with positive inner product 1 (both use [c,b]); similarly c<a<d<b. Hence
    Z^T Z = [2 I_m+J_m, C; C^T, 2 I_l+J_l],
where C=0 for disjoint or nested intervals, and C is a single-entry +1 for crossing. Permuting rows/columns inside either bank makes the latter single entry canonical.

Let P have columns the two positive portal orientations, [b,a] and [d,c]. Then Z^T P consists of the two block indicators (all ones in its own bank, zero in the other), call it U. Thus
    P^T K^s P = U^T (Z^T Z)^(s-1) U, s>=1,
with P^T P=I_2. The complete matrix-valued spectral measure of L1 compressed to P is determined purely by (n,m,l,crossing). Conversely the diagonal first moments of K give m,l; the cross second moment is exactly 0 or 1, giving crossing. This is an exact equivalence, not merely a finite-moment test.

## Counterexamples and what the mark forgets

On vertices 0,...,7, p=[0,4] in all examples:
* q=[1,3] versus q=[5,7] have m=3,l=1, no crossing. One is nested (one common inner site), the other disjoint (zero common inner sites). The complete compressed spectral measures coincide.
* q=[1,5] versus q=[2,6] both have m=l=3 and crossing. The two common-inner-site cardinalities are respectively 2 and 1. Again the complete compressed measures coincide.

In particular neither more heat times nor more powers of the two-port operator recover the size of the overlap. Even the full unmarked L1 spectrum is aliased, since its nontrivial part is determined by the same Gram (the rest is n).

## Named repair: vertex-indexed fan read

Retain the label i, rather than only the total inner count m. For each i other than a,b, let e_i be the edge {a,i} in a fixed orientation; this is never the other portal q because endpoints are disjoint. Then
    |<e_i,Kp>| = 1 if i in I_p, else 0.
Indeed only z_i can contain both p and e_i; the other bank has zero p coordinate. Repeat with q and the fan anchored at c. The overlap is exactly the dot product of these two Boolean vertex-indexed signals:
    |I_p ∩ I_q| = sum_i |<e_i,Kp>| |<f_i,Kq>|.
Missing portal-endpoint coordinates are set to zero in their own fans. This is a marked mixed-moment observer, not a new unmarked spectral statistic. For crossing/nesting classification alone fewer endpoint probes suffice, but the complete intersection cardinality requires preserving an aligned interior register or an equivalent observation. No optimal query lower bound is claimed.

The [uniform simplex spectrum](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-224-simplicial-up-laplacian.md) makes the low-rank correction exact; the [half-tiling cut/cycle chart](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-half-tiling-is-an-abelian-square-complex-the-metagraph-is-an-anti-LTC-and-cut-cycle-is-alexander-duality-kps.md) supplies a named-edge register; the earlier [coupled denominator rays](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coupled-denominator-rays/archive-notes.md) similarly separates a ray's center from the actual incidence. Our result is for the directed flag simplicial Hodge L1, not all higher GLMY Laplacians, and not a conclusion about arbitrary tournament H.
