# An exact multi-prime Newton-corner decoder with chronological marks

Ordered session 129/223, manifest 000088-unconditional-key-agreement-concrete, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent tropical composition theorem, extending the Mersenne braid and marked residue results.

For a word m_1,...,m_k>=2, put s_i=product_{j<i}m_j. At characteristic p, the scaled generic near-diagonal Newton function obeys the exact recursion
G_0(b)=b,
G_i(b)=min(q_i G_{i-1}(b),G_{i-1}(b)+s_i), q_i=p^v_p(m_i).
If q_i=1 this is the identity; otherwise it inserts exactly one corner where G_{i-1}=s_i/(q_i-1). Previously distinct corners persist because both piecewise slopes are strictly positive. Coinciding insertions multiply the slope-drop ratios.

## Exact marked corner decoder
Assume the corners inserted by p-divisible stages are distinct at every p. At each observed corner b_i, the ratio of left to right slopes is precisely q_i: its own insertion divides the slope by q_i, and later hinges are affine around that point. If the chronological order of these corners is supplied, the entire word is uniquely recovered. Starting from G=b, read successive corners in that order; the missing integer prefix is exactly
s_i=(q_i-1)G(b_i).
Then insert its hinge. Repeat for all p. Merge records at identical recovered prefixes and multiply the q_i there to obtain the layer size. Sorting those prefixes reads the word. This is a constructive inverse.

In particular if all p-corners are known to be chronologically increasing, or known to be chronologically decreasing, no additional mark is needed beyond this common convention. The output slope changes do not identify chronological order by themselves. The raw intercept jump at a new corner is s_i-(q_i-1)c, where c is the intercept of the earlier affine segment; only if c=0 does it equal s_i. This is why a general attempt to identify prefixes from unadjusted intercept jumps is invalid.

## Exact finite unmarked inverse search
For each prime p, enumerate all permutations of its observed distinct corners. For each permutation reconstruct s_i by the preceding formula and reject unless it is a positive integer with v_p(s_i) equal to the sum of the earlier log_p q_j, and successive s_i are strictly increasing and divide one another. The reconstructed function must equal the given piecewise-linear function. Then combine the surviving per-prime records: same prefix requires exactly one size whose prime-power factors are those recorded there; starting prefix 1, each next prefix must equal previous prefix times previous layer size. If total M is given, the last product must equal M. Every surviving word is a true preimage, and every true preimage with distinct inserted corners appears, by choosing its actual chronological order. Thus at most product_p(number of p-corners)! candidate order banks are tested, independent of prime sizes. This is a finite exact reconstruction, not an efficiency claim about large banks.

The procedure also extends to coincident insertion points by splitting each observed q=p^a ratio into an ordered positive exponent partition before enumerating orders. Choose a composition of a for each corner; treat the parts as named inserts all at the same b. The same reconstruction formula applies; later hinges preserve the location and multiply ratios. This is exhaustive because corners never vanish. The Mersenne braid is an example with synchronized corners; 086 shows that named residue data repairs its ambiguity.

Three historical roots: Zeckendorf/Ferrers mixed-radix cuts, the old prime divisibility-board rank-versus-support distinction, and odd modular multiplication-table Collatz first-hit versus meeting marks. The correct chronological register is not the mere geometric location of a corner. No unrestricted unique reconstruction or open-number-theory claim is made.
