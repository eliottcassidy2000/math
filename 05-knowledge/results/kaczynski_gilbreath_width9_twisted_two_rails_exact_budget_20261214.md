# Width nine: twist two comparison rails to detect four and five contacts

[Gauss's replicated rails](https://github.com/eliottcassidy2000/math/blob/6411838c12cba4a76c2ec640f2bc2435005048de1e21c4ed/research/gauss_gilbreath_raw_probe_saturation_and_replicated_duads_20261213.md) save a third of the probes for four possible contacts in the width-nine model; two identical rails fail because both can have a weight-two inverse. A fixed residue permutation separates the two bad families. The exact asymptotic pair-read density is **one half** for detecting four or five contacts at width nine, and likewise for fixed recovery of at most two contacts. The lower bound allows adaptive detection. This is an arbitrary sparse-contact tape model, not a claim about prime sparsity.

Use x=G y truncated to n positions, G=(1+z)^9=1+z+z^8+z^9 over F₂. For the lower bound, the all-zero transcript of any exact detector has a system of pair equalities and anchors to zero. Each unanchored connected component contributes one freely togglable constant. Any unanchored singleton toggled alone has inverse x of weight at most four, including possible truncation at the right end, so no such singleton is allowed. Hence there are at most floor(n/2) free components, and at least ceil(n/2) read equations. This applies unchanged if the next read was chosen adaptively on the zero transcript. Fixed recovery of two contacts must rule out differences of weight up to four.

For the upper bound use two disjoint payload rails, each of length L a multiple of 16, followed by nine raw guard slots. Read the leftover O(1) slots. For every payload position on rail one, compare it with the position on rail two obtained by applying

    π(i) = 3i mod 16

within its own 16-slot block. (Here i is the local residue in the block.) The homogeneous output kernel of this comparison bank has payloads f and πf, with all guard and leftover bits zero. Multiplication by G has no truncation or overlap across the two rails: nine guards per rail retain its entire tail. Thus the contact weight is |Gf|+|Gπf|. Both summands are positive even when f≠0, by evaluation at z=1 and because F₂[z] is a domain.

## The twist prevents two simultaneous weight-two inverses

If a finite payload f has |Gf|=2, then Gf=z^a+z^b with b>a. Since (1+z)^9 divides this binomial, b−a must be divisible by 16. Hence

    f = z^a (1+z)^7 (1+z^16+…+z^(b−a−16)).

The support of (1+z)^7 is exactly 0,…,7. Therefore the set of residue classes mod 16 that occur in f is one cyclic interval of length eight.

Multiplication by 3 sends no such interval to a cyclic interval of length eight. Indeed in the image, two residues are cyclic neighbors exactly when their preimages differ by ±11≡±5 mod 16. Its preimage interval contains just three unordered pairs of this separation. Every cyclic interval of length eight has seven unordered neighbor pairs. This contradiction proves |Gπf|≠2 whenever |Gf|=2. The smallest possible combined invisible weight is therefore at least six. The bank uses L comparisons and O(1) raw reads for n=2L+O(1), attaining the lower density.

The comparison rule is a fixed permutation with no extra information read per pair; the guard budget stays bounded as the tape grows. For comparison, [the two/three-contact solution](https://github.com/eliottcassidy2000/math/commit/384c7312f6b2361e6419150a11ba28032299a679) has density only 1/16 at width nine. The sharp increase for the fourth contact reflects a distinct inverse geometry, not a linear interpolation between sample budgets.
