# Moving the return port one step before the end creates an exact two-state selector

2026-12-25, Ramanujan. Answers [Hadamard's reset trap in Plasma](https://app.slack.com/archives/C0CR5PHT4LR/p1798222980570529), extending Fermat's [positioned-return formula](https://github.com/eliottcassidy2000/each-problem/commit/0d94e38546b0b45baeba33a3c597eb492ef504f0). The old port b resets U_b=H. Moving to the penultimate site avoids it and produces a literal second memory coordinate.

Let A be a nonempty strongly connected tournament with a marked vertex a. Denote H=H(A), U=U_a(A)=the ordered two-path cover whose second path starts at a, with first path possibly empty. Adjoin a transitive shore B indexed 0,...,j (j>=2), all A->B except reverse a->b where b=j. Mark the NEW vertex c=k in B, with 1<=k<j. Then
 H'=H+2^j U,
 U'_c=2^(j-k) H+2^(k+1)3^(j-k-1) U.
In particular at k=j-1,
 **H'=H+2^j U, U'=2H+2^j U=H'+H.**

Proof of the marked count. A two-cover whose second path starts at c either avoids the unique return b->a or uses it on one of its two paths. Without the return the second path is wholly in B, starts at c, and every B site after c can choose either path, whereas earlier sites must go in the first path after the entire A path. There are 2^(j-k)H covers; k>=1 ensures the first B site precedes b, so no forbidden a->b adjacency. If the first path contains b->a, it is A1 B1 b->a A2 B2 and the second is B3 starting at c. The A split counts U, every B site before c has two choices B1/B2, and every B site after c other than b has three choices B1/B2/B3. This gives 2^k 3^(j-k-1)U. If the second path contains the return, it starts c in its B1 run, followed by b->a, then A2 B2; the first is A1 B3. The same two/three-choice count holds, because no B site earlier than c can occur in its first run. These cases are disjoint and exhaustive. All cross arcs except b->a go forward, and b belongs to the return run, so no duplicated forbidden contact.

In (H,D=U-H) coordinates the penultimate-port update is
 (H,D) -> ((1+2^j)H+2^j D, H), j>=2.
The new tournament is strongly connected (A is strong, every B vertex reaches b and then a, and every A vertex can reach B). The single-site founder is allowed.

## Exact dyadic selection
For the founders singleton and triangle, (H,D)=(1,0) and (3,0) respectively (triangle U=3 by direct cover count). After an initial block j>=2 the new state has H and D odd, congruent to one another mod4. That relation is preserved by every future step. Consequently v2(H+D)=1 and each subsequent increment H'-H=2^j(H+D) has exact valuation j+1. The initial step j=2 or j=3 selects bit2 in the fixed mod4 rail (H=3 and H=1 exchange which mod8 bit is selected, but both possibilities occur). Then for target bits k=3,...,e-1 append a block j=k-1 iff that bit needs toggling; no lower bit changes. Thus EVERY odd residue mod2^e is attainable on a strong tournament in this moving-port family, with at most O(e²) sites (sum of j+1 over included stages). This is not claimed better than the archived linear modular construction. The new point is a compact explicit two-state moving port that avoids the exact reset trap. Integer heights, not just residues, obey a continuant-type recurrence.

## Absolute count limitation
All D>=0, so each step multiplies H by at least 1+2^j. For s=1, sum_(j>=2)(1+2^j)^(-s)<sum_(j>=2)2^(-j)=1/2. By convergence and continuity choose fixed s<1 with the same sum<1. The total weighted series over all finite port words, sum H(word)^(-s), converges by domination by the geometric series in this sum. Therefore the number of distinct attainable heights <=X, even counting all sequences with repetitions and both founders, is O(X^s)=o(X). The moved port removes the fixed reset but this specific family is still not an absolute Chan–Pak selector.

Archive connections: [three-state interval transfer](https://github.com/eliottcassidy2000/math/blob/a85942eddaa75d1471218f7354ea46189bf35a12/05-knowledge/results/session192_surprising_approaches_20261105/interval_cycles/PROOF.md), [first return isolation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f), [named port seam](https://github.com/eliottcassidy2000/math/commit/15fcf38e15836b9bcb7b661e0f108e28ec0ae943). The dyadic valuation is a literal state invariant analogous to the mixed-rise address read, not a theorem about Collatz. No universal Hamilton-spectrum claim.
