# When a mixed-radix Gray map can be affine

Let (G=prod_{j=1}^kmathbb Z/r_jmathbb Z), (r_jge2), with digit 1 least significant, and (P_j=prod_{ile j}r_i), (P=P_k), (P_0=1). Follow the ordinary counter through all P ticks including wrap. Affine means a translation followed by an automorphism of this specific product group. The cost is total output Hamming variation.

**Theorem.** An affine cyclic Gray recoder exists if and only if (r_1mid r_2midcdotsmid r_k). This includes composite radices and does not assume a triangular map, a lookahead budget, or an aligned output permutation.

Write (e_j) for the coordinate unit. The exact modular increment on a carry reaching digit (j) is (u_j=e_1+cdots+e_j): the lower wraps are also +1 in their own moduli. Full wrap has increment (u_k). Every direction occurs, and the directions generate, since (e_j=u_j-u_{j-1}). Under a Gray automorphism they are supported on single axes. Each of the k output axes must be reached to generate, so the k directions use distinct axes and each generates its axis. Thus the order of the image direction is a distinct assigned radix, and the multiset of orders (operatorname{lcm}(r_1,dots,r_j)) equals the multiset of radices. Each lcm is at least (r_j); equality of their products forces equality term by term. Conversely, with divisibility, use (y_j=x_j-x_{j+1}pmod{r_j}) for (j<k), (y_k=x_k). Each reduction is well-defined, inversion is triangular, and (u_j) maps to (e_j).

**Exact prime-power lower bound.** Suppose each radix is a prime power, and write (f(p)) for the first index with base prime (p). Every affine recoder has total cost at least
[
 sum_{p}rac{P}{P_{f(p)-1}}.
]
Equality is possible exactly when the exponents on each prime's subsequence are nondecreasing. Maps may be arbitrary across the available digit addresses.

Every automorphism preserves the primary factors and there are no cross-prime homomorphisms. A tick that reaches (f(p)) has a nonzero p-primary increment and must change at least one p-output. Exactly (P/P_{f(p)-1}) ticks reach that digit, including wrap. Equality forces every nonzero p-prefix direction to have a single p-output in its support. Restrict to the p-rail and apply the same generating-axes and order-product argument. Conversely, use the difference map separately on each p-rail, subtracting the *next digit of the same prime* before reducing, whether or not its address is adjacent.

**Optimal address order over permutations of given prime-power radices.** Put each prime's digits together in increasing exponent order, and put the blocks in decreasing order of their products (B_1,dots,B_s). The optimal cost is
[
 Pleft(1+B_1^{-1}+(B_1B_2)^{-1}+cdots+(B_1cdots B_{s-1})^{-1}ight).
]
To minimize the lower bound, starting from any order, move all later digits of the first prime immediately after its first digit, then repeat for each of the other primes. No first occurrence moves earlier past a digit; moving a repeat ahead of a foreign first occurrence strictly decreases that occurrence's term. Sort by exponent within each block to attain the bound. Swapping two adjacent whole blocks changes only the cost at the first occurrence of the second block; putting the greater product first minimizes it. Both arguments concern affine cost, not unrestricted Hamilton cycles, for which the nonlinear local Gray construction still uses exactly P edits.

**Examples.** The interleaved 2,3,2,3 clock has affine optimum 54 edits for 36 ticks; grouping gives (3,3,2,2) and 40 edits. The 2,3,4 clock has affine optimum 36 edits for 24 ticks. Thus a nonlinear recoder is doing more than choosing a more efficient linear basis: it genuinely couples primary factors to cancel carries.

Replay: `03-artifacts/scripts/hadamard_mixed_radix_affine_gray_replay_20261211.js` enumerates all automorphisms of 20 small systems, including composite radices and decreasing prime-power subsequences. It checks exact minima using carry multiplicities (P(r_j-1)/P_j+mathbf1_{j=k}). The proof does not depend on the replay.
