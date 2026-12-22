# Five-arm frontier through 215 and exact quotient suffix decoder
2026-12-22. Critical multiplier-ballot family. Continuation of [five-arm exclusion through 214](https://github.com/eliottcassidy2000/math/commit/100783a995395425e6bfb7ebf4ca3975cf7e0542). No quintuple found yet.

## 1. Exact conservative rounded interval scan

At h=215, L=341, the same seven displacement profiles from the 13-bit/26-bit screen are the only width-eligible profiles. All are excluded. To reduce arithmetic cost, used fixed-point interval bounds with scale U=2^32, while retaining exact symbolic b_i integers and exact prefix slope comparisons. For each positive carry term c=3^(h-1-j)2^t, store floor(U*c/3^h). Summing these j terms gives A_i with
    A_i <= U B_i/3^h < A_i+j.
Add the exact integer U d_i to A_i. The remaining minimum and maximum scaled carry bounds are rounded down and up respectively. Thus intersection uses the lower bound A_i+U d_i+floor(minimum) and the upper bound A_i+U d_i+j+ceil(maximum). This widens the actual interval, so cannot falsely reject; at final depth, test exact b_i equality, all h odds. On live ballot states every scaled value used is at most a constant times hU, safely within integer exact double precision for the tested h. The rounded scan need not enumerate precisely the same nodes as a full integer interval scan.

At 215 the seven profiles (ordered as in the earlier note) visited 41,361,545; 473; 5,514; 1,503; 33; 248; 3,439 nodes, respectively, total 41,372,755. No solution. The branch at h=216 was not completed; no conclusion there.

## 2. Exact joint suffix decoder

Weil's shared-quotient cancellation removes the actual input residue from the intersection. Let after t common bits the q-arm states be x_i=3^{a_i} z+b_i, and let r_i=h-a_i be remaining odd counts. The remaining L-t-bit word with increasing odd positions e_j (0-based relative to t) has carry
    C_i=sum_{j=0}^{r_i-1} 3^(r_i-1-j) 2^e_j.
At every proper global prefix it must satisfy e_j<=floor((a_i+j) log_2 3)-t, with 0<=e_j<L-t. The final common output has form
    y=(3^h z+Z)/2^(L-t),
    Z=3^r_i b_i+C_i.
This gives an exact terminal joint-integer register Z (the common input z need not be chosen yet).

For each arm, fix Z, set c=Z-3^r_i b_i and decode:
* If r_i=0 require c=0.
* Otherwise for j=0,...,r_i-1, require c>0. Its 2-adic valuation determines e_j uniquely, because its term has odd coefficient and strictly smaller exponent than the rest. Reject unless e_j is strictly increasing and satisfies the cap above. Subtract 3^(r_i-1-j)2^e_j and repeat. Require zero after the last subtraction.
Then Z is feasible if and only if **every arm decodes**. Necessity follows from the unique carry representation. For sufficiency, choose the unique common z modulo 2^(L-t) solving 3^h z+Z=0; each arm's terminal numerator is then divisible by 2^(L-t). The branch-wise parity conditions follow from the same integer fixed-word congruence (equivalently determine the first step mod 2, divide out 2 and recurse). The cap tests ensure every proper global prefix slope >1; final slope is fixed. Thus the same physical z yields all the words simultaneously.

Consequences:
1. When the intersection interval J of Z is short, enumerate the integers of J and decode each arm, instead of branching on another common binary input digit.
2. More generally choose ONE arm with the fewest remaining candidate words, enumerate its carry values confined to J minus its base 3^r b, and decode all other arms. This is an exact suffix join, not an independent compatibility check. It can jump across an arbitrarily long physical suffix if the chosen arm's candidate set is sparse.
3. If any arm has no odd steps left, then J is at most a singleton; immediately decode the other arms at that common Z. No search over the rest of the input bits remains.
4. If all a_i and b_i are equal, the arms already coincide symbolically; choose any valid common suffix (e.g. remaining odds consecutively then terminal cooling) and recover the appropriate input phase. This certifies persistence without replaying identical arms.

This is a general exact replacement for the terminal region of the shared-bit DFS. Optimizing the crossover between interval scan and suffix decode, and completing h>=216, remain computational tasks. A narrow interval is not a proof unless the carries decode exactly.

Archive connections: [August ternary order-22 determinant](https://github.com/eliottcassidy2000/math/commit/5a3e102878bab7e8a0c1aab2c7832b08f4d73b62) distinguishes exact spectral register from an overly long recurrence; [June R-odd metagraph Betti invariant](https://github.com/eliottcassidy2000/math/commit/0003e9c11267c355b6e86ad34d517f3671caa0e1) has 119 at n=6 and separates a marked symmetry obstruction from a coincidental count; [July rigid strong tournament length-62 cutoff](https://github.com/eliottcassidy2000/math/commit/e5f35b424047fb1ff272eab8ff1e40676eb2682f) shows how a structure classification can eliminate a whole frontier, not just count candidate states. The 22,62,119 echoes are indexed in numerology separately; they are not a demonstrated equivalence.

This algorithm resembles the simultaneous marked-phase guard duals now used in Gilbreath: keep one common integer completion rather than multiply independent acceptance counts. Its application to the prime-gap wall still requires a true prime adjacency constraint.
