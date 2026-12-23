# Exact finite-state gluing for noisy modular port banks on irregular trees

This extends the complete-tree fixed-bank laws and the irregular integer-distance query rank to arbitrary tree shapes, prescribed positive probe costs, and mixed silent lies/erasures. The resource is a fixed multiset of physical probe locations; there is no adaptive assumption.

## Model

The unknown named leaf has known common depth H in a rooted tree with positive integer edge lengths. Probes are permitted at selected vertices, with positive cost per read (repeat reads allowed or disallowed individually). An observation at p is distance(p,x) modulo m, plus an unknown common offset, or with offset known. Remove known terms H+depth(p). With Q=m/gcd(m,2), the useful normalized read is LCA depth modulo Q: multiplication by -2 identifies Z/Q with the subgroup of even multiples when m is even. A different offset coset disagrees everywhere, so the essential unknown-offset comparison is modulo Q. Q=1 cannot distinguish two leaves.

For integer e,f>=0 the target correction radius is d=2e+f+1, for e silent lies and f known erasures. A fixed bank corrects iff every pair of distinct leaf codewords (with offsets allowed independently if unknown) has Hamming distance at least d. This follows by deleting at most f differing positions, then splitting at most 2e mismatches between two purported explanations; conversely these two errors cannot bridge d differing positions. Offset need not itself be recovered.

## State and exact seam

For a bank P inside a rooted component v, normalize LCA depths relative to v. For the split of any two groups of children at v, the cross reads are identically zero. Store:

- n = min(d, number of reads)
- A[r] = min(d, min over target leaves x of # reads where the normalized codeword c(x) differs from constant r)
- B[r] = min(d, min over ORDERED distinct target pairs x,y of # reads where c(x)-c(y) differs from constant r).

Here r runs over Z/Q; the minimum over an empty pair set is d after clipping. All counts refer to the bank in that component only. A is the constant-row distance histogram, B the pair-distance histogram. A bank is known-offset valid iff B[0]=d; free-offset valid iff all B[r]=d. The full pair matrices are not necessary for these optimization objectives.

When crossing a child edge of length w, shift A by w, i.e. A_new[r]=A_old[r-w]. The B histogram is unchanged because the uniform shift cancels.

Merge two disjoint nonempty groups of candidate children, states (n1,A1,B1), (n2,A2,B2), using clipping [t]=min(t,d). Then exactly:

    n=[n1+n2]
    A[r]=[min(A1[r]+1[r!=0]n2, A2[r]+1[r!=0]n1)]
    B[r]=[min(B1[r]+1[r!=0]n2, B2[r]+1[r!=0]n1,
              A1[r]+A2[-r], A1[-r]+A2[r])].

Proof: a target in either group sees the other group's probes as zero. For a same-group pair, all external differences are zero; for a cross pair, differences on group 1 are that target's own vector and on group 2 are the negative of its target's own vector. The two targets can be chosen independently in separate groups, so the minimum is a SUM of the two separate minimum distances, not merely a lower bound. These cases exhaust all ordered pairs. Clipping commutes with sums and minima of nonnegative counts. Thus the state is sufficient under any repeated amalgamation, regardless of arity.

Place k reads at v: each target sees zero on those reads. Add k (clipped) to n, add k to A[r] and B[r] for r!=0 only. At a leaf with no reads initialize n=0,A[r]=0,B[r]=d, then choose its reads as above. Each internal vertex merges child tables after shifting them, then adds its own reads. For every identical state keep only the minimum total cost. Each individual location need never be read over d times: reducing its multiplicity to d cannot affect any clipped distance, and costs are positive. If rereads are prohibited restrict k to 0 or 1, and if a location is prohibited take only k=0.

This is an exact deterministic dynamic program with at most (d+1)^(2Q+1) states per partial tree and O(N Q (d+1)^(4Q+2)) elementary arithmetic operations, where N is number of vertices. The dependence on probe costs is only arithmetic on their encoded values. Arbitrary child degree causes no exponential factor beyond the state space: combine one child group at a time. The same state admits reconstruction of an optimal bank by retained backpointers. B[r]=B[-r] may be used to reduce the state space further.

In the noiseless case d=1, A is exactly a subset S of residues for which some candidate has a constant codeword. B[0] rejects a collision. With occupied flags o1,o2, S=(S1 intersect ({0} if o2 else Z/Q)) union (S2 intersect ({0} if o1 else Z/Q)). Free offset requires no cross pair S1 intersect (-S2), and a same-group free-offset witness can be killed by any external read. The histogram gluing is the noisy generalization of this exact support-state seam.

## Checks and scope

Independent exhaustive check with vertex costs 1+(7i+N) mod 5:
- noiseless support-state recurrence: 486 rooted shapes through 9 vertices, Q=2..5: 1,944 cases, 728,684 fixed-subset tests, 46,071 state merges.
- clipped histograms: all 85 rooted shapes through 7 vertices, Q=2,3 and d=1,2,3: 510 weighted cases, 2,017,342 explicit probe-multiplicity vectors, 65,988 state-pair merges; agreement for known and unknown offsets. These checks use normalized LCA-depth oracle directly (for unequal-depth shapes, as an abstract oracle, rather than claiming their raw distance readings already have common depth).

The binary Q=2 complete-tree height-three special calibration gap fits the B[1] obstruction; exact regular formulas are not needed for this algorithm. Arbitrary probe costs and arbitrary irregular trees are included. This is a fixed-bank, not an adaptive noisy decision-tree theorem.

## Three archive roots

- [Marked row deck completion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-row-deck-completion/archive-notes.md): a local completion ambiguity must be recorded before gluing; here the A histogram retains exactly the ambiguity against a constant row.
- [Common error certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/common-error-certificate/archive-notes.md): one shared witness rather than independent bounds on different cuts. The cross-group pair minima can be separately attained because the named leaves are in independent groups, which is why the sum identity is exact.
- [Period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md): the residue alias must not be conflated with the true marked return. B[0] and B[r!=0] are explicitly separate.

Related: [exact irregular-tree integer port rank](https://github.com/eliottcassidy2000/math/commit/c5f8dc811cd8a42128a826b756fa6b2cb53bd85c). The weighted signed Tseitin line-graph width and port fixed-bank gluing both use local seams, but their resource measures differ. No claim of Collatz descent or absolute shtuka existence.
