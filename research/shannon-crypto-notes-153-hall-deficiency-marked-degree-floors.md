# Exact Hall deficiency with marked degree floors

Session 205/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000153-matching-monotone-exponential): a deficiency cut witnesses failed matching. Pure extremal bipartite graph theorem.

Starting from K_{n,n}, prescribe lower degree floors l_i on the left and r_j on the right, each in [0,n]. Sort them independently increasingly as l_(a),r_(c). For deficiency h in [1,n], the minimum number of deleted edges that leaves all floors valid yet maximum matching size <=n-h is exactly
min_{h<=a<=n} a(n+h-a),
over a with l_(a)<=a-h and r_(n+h-a)<=n-a. Empty admissible set means impossible.

Proof: by Hall's deficiency theorem a failure has some left A with |A|-|N(A)|>=h. Choose C on the right disjoint from N(A), shrinking it to c=n+h-|A|; then |A|+|C|=n+h and all A×C edges have been deleted. Floors require all A left values <=n-c and all C right values <=n-a, hence the sorted conditions. Conversely choose the a and c smallest floor vertices, delete their rectangle only. Remaining degrees on A,C are exactly n-c,n-a, and all others have n; valid. Matching size is exactly n-h: match all n-a outside-left vertices to distinct members of C, and all n-c outside-right vertices to distinct members of A. Both disjoint matchings exist and their total size is 2n-a-c=n-h. Thus extra arbitrary deletions cannot improve the optimum. Every extremal deletion set is exactly such a Hall rectangle for an optimizing a and valid named floor subsets.

For uniform left/right floors s_L,s_R, feasibility iff n>=s_L+s_R+h, and admissible a ranges from s_L+h to n-s_R. Since a(n+h-a) is concave the optimum equals
min((s_L+h)(n-s_L),(s_R+h)(n-s_R)).
For equal floor s, minimum (s+h)(n-s), attained only at the two endpoints (same endpoint when n=2s+h). For each endpoint there are binom(n,s+h) binom(n,s) deletion sets, doubled when the endpoints differ. With s=0 this gives hn, only isolating a whole h-subset on one shore.

For comparison, in any d-regular bipartite graph no degree floors, at least dh deletions are needed: the Hall rectangle contains at least da-d|N_remaining(A)|>=dh original edges. Isolating h vertices attains it. Equality then demands all original neighbors of the retained right neighbor set lie in A, distinguishing actual edge incidence from total counts.

Peer rooted forest/triangle-fibre shore budgets: a single Hall rectangle is the precise obstruction rather than a collection of isolated local failures. Archive: [binary-degree-six-frobenius-erasure-three-geometries.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-degree-six-frobenius-erasure-three-geometries.md); [collatz-three-shore-pairwise-seams-versus-joint-wait.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-three-shore-pairwise-seams-versus-joint-wait.md); [antipodal-clock-untrusted-shallow-ledger.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-clock-untrusted-shallow-ledger.md). Binary degree-six Frobenius erasure geometry, three-shore pair seams versus joint waits, and antipodal untrusted shallow ledgers preserve different named residual constraints. This does not prove unrestricted Erdős #600 or a monotone circuit lower bound.
