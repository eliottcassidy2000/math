# Synthetic Gilbreath return: one wrong report costs 5q fixed reads or 3q+1 adaptive reads

In the [binary wall-return model](https://github.com/eliottcassidy2000/math/blob/7397d92fe6156a3d2364e639961e5b356899daa5/research/hadamard-gilbreath-binary-wall-optimal-return-comparisons.md), take spatial length (p=3e) with (e=2^a) and start after the nilpotent transient ((t\ge e)). Require two distinct low wall values. A report is a single comparison at the given lag (L); faults apply to these binary reports, and different times with the same periodic phase may be queried. Write (q=e) if (3\nmid L). If (3\mid L) and (v_2(L)=a-1\) with (a\ge1), write (q=e/2). If (3e\mid L), the return is automatic and no reports are needed.

In the first two cases, a fixed bank tolerating (f) wrong reports and (s) erasures needs and suffices with

    q · ceil(3(2f+s+1)/2)
reports. Consecutive reports attain it. In particular one wrong report needs **5q** fixed reports, whereas an adaptive strategy needs exactly **3q+1** in the worst case.

## The comparisons split into independent parity triples

Let (S=I+U) be the binary bulk update, and let (z=U^{-1}S^t(S^L-1)a) be the residual state from the return test. The earlier primary-factor formula gives image dimension (2q) and minimal polynomial ((X^2+X+1)^q) in (U). The same polynomial holds in (S) since translation by 1 leaves (X^2+X+1) invariant. For dyadic (q) this is (X^{2q}+X^q+1). Thus the comparison sequence (w_i=(S^i z)_0) satisfies (w_{i+2q}+w_{i+q}+w_i=0) and repeats every (3q) ticks. Its first (2q) reports determine (z) by the clean return theorem; hence the space of sequences is exactly (q) independent even-parity triples on time residues modulo (q).

## Fixed banks

The zero word must remain distinguishable from every nonzero word under the stated faults. In each triple the three nonzero words have supports the three pairs of its coordinates. If the query multiplicities in that triple are (c_0,c_1,c_2), every pair sum must be at least (d=2f+s+1): otherwise erasing up to (s) disagreements and splitting the remaining at most (2f) differences allows two hypotheses to share a transcript. Conversely distance (d) suffices. Summing the pair bounds gives (sum c_i\ge\lceil3d/2\rceil), attained with multiplicities as evenly distributed as possible. Consecutive reports in batches of length (q) distribute those multiplicities equally in every triple.

## One wrong report with feedback

Read all (3q) phases once. With no reported ones, return is certain; with at least two, nonreturn is certain. If exactly one reported one appears, reread that phase at a later time. Under a true zero word the mistake was already spent making that one. Under a nonzero word, there were at least two genuine ones; with only one reported one, it must be genuine, and the mistake was spent hiding another. So the reread decides.

For the lower bound, on an all-zero transcript of any deciding strategy, each triple must already have all three pair sums at least two. Otherwise a nonzero word could have produced all the zeros with at most one error. At budget at most (3q), the all-zero branch therefore has exactly one read of each phase. Instead report a one only at the last comparison on this branch. The resulting transcript is consistent both with true return (one false positive) and with a true pair in that triple containing the last-read phase and one earlier phase (one false negative). Thus at least one more comparison is necessary.

This extends the [exact binary wall clock](https://github.com/eliottcassidy2000/math/blob/250d90349e67bc4f12683a30b4ea6744b3d6d2d0/research/weil-gilbreath-binary-bulk-3-times-dyadic-wall-census.md) and makes explicit why reports at distinct times can share a phase. It does not describe physical cell faults, nonlinear bulk cooling, or actual prime gaps, and is not asserted for non-dyadic residual primary lengths.
