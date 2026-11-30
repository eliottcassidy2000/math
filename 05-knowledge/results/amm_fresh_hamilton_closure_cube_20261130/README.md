# Closing arcs as independent bits, and an AMM extractor that keeps the Collatz carry

November 30, 2026. Exact constructions and bounds, not a solution of Collatz, a new AMM deadline, or a characterization of ordinary tournament cycle counts. Builds on [AMM 12592, p. 291](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3), the [shared-carry obstruction](../amm12592_collatz_carry_guard_20261130/README.md), the [mod-12 lifting theorem](../collatz12_rh_tournament_proof_architecture_20261130/README.md) and the repo's Hamilton-frame tiling convention.

## 1. When the last arc is genuinely one bit

A Hamilton path on at least three vertices, fixed as a labelled word, does not use the edge between its endpoints. Orienting that unused edge toward the first vertex closes the word into a cycle. For several fixed words, take the union of their compulsory path arcs and check that no pair is prescribed in both directions. Among completions, the independent closing bits are exactly the distinct endpoint pairs outside that compulsory union and any other prior prescriptions. Repeated endpoint pairs give duplicate or complementary readouts according to which way the words are read. If a requested endpoint pair has already been used in any frame, its closing bit is fixed. These statements follow by assigning each unprescribed unordered pair an independent orientation. The conditioning here is on the particular listed words being paths, not on an algorithm having discovered them or on knowing the total number of paths.

In the Collatz mod-12 chart, different steps always refine the initial residue by a genuinely new high bit. Tournament frames have no such guarantee; a construction must keep their closing edges out of the compulsory union. The next lemma gets almost as many independent bits as the whole tournament has arcs.

## 2. Pack almost one independent Hamiltonian closure per arc

**Theorem.** For L distinct requested closure bits, L separate labelled Hamilton frames can live on the same tournament of order sqrt(2L)+O(L^(1/4)), with no dependence between their closing orientations. Every completion is strong. No construction of this kind uses fewer than (3+sqrt(1+8L))/2 vertices, since even one Hamilton frame prescribes n−1 of the binomial(n,2) arcs.

**Macro board.** Choose r=3m macrovertices with m≥2. Split them into equally sized parts X,Y,Z, direct X→Y→Z→X, and orient inside each part arbitrarily. There is a Hamilton path from any specified macrovertex to any different one. Start in its part, say X. If the prescribed final part is Z use m cyclic rounds, with every part occurrence a singleton. If it is Y, end with X,Y, giving m,m,m−1 occurrences; fill one Z occurrence with a directed pair of its vertices. If it is X, use m,m−1,m−1, filling one Y and one Z occurrence with directed pairs. Order the singletons so the prescribed endpoints are used. The paired parts never contain a prescribed endpoint.

**Replace each macrovertex by a directed b-cycle**, b≥3, whose other internal arcs may be fixed arbitrarily. A cycle traversal from the designated entrance e visits the whole block and exits at its predecessor f. Mark e,f as ports. For every macro-arc i→j prescribe only the cross-arcs from f_i to every vertex of j and from every vertex of i to e_j. In particular leave all pairs of nonports in different blocks free.

For any nonports a,b' in different blocks, take a macro Hamilton path between their blocks. Traverse the first block from a (exiting at its predecessor), every internal block from e to f, and the final block starting at the successor of b', ending at b'. The first cross-arc uses the next block's entrance; the last uses the preceding block's exit. All others use both ports. Since r≥3, the first and last cross-arcs are distinct. Thus the word uses no nonport cross-pair and a,b' is a free closing edge. Choose one direction for each unordered endpoint pair. The \(\binom r2(b-2)^2\) closures are independent. Their selected cycles are distinct because each such cycle uses exactly one free edge, namely its own closure. The compulsory partial board is strongly connected already: rotate internally along each directed cycle and use the constructed paths across blocks for nonport pairs. Taking r=b=3m gives n=r² and capacity n²/2−O(n^(3/2)); increasing m by a bounded constant after rounding (2L)^(1/4)/3 gives the stated upper bound.

More explicitly, take r the smallest multiple of three at least max(6,(2L)^(1/4)+2), and b=r. The capacity is at least (r−2)^4/2, by r(r−1)≥(r−2)^2. This is a constructive bound with no search over tournament completions.

This supplies a physical Hamilton-closure cube. Under independent biased orientations, choose the meaning of each arc so that cycle closed is the symbol O, with the shared bias p. Any L-bit suffix word occurs on the selected L closures. We count only the selected cycles; their sum is not asserted to be the total Hamilton cycle count.

## 3. Keep the endpoint guard and still extract fair bits

Let h denote the length of a previously fixed Collatz shortcut parity prefix, a its O-weight, and C_0 its affine carry. In a buffer of L new bits, let m be the number of O steps and C_w the carry of the suffix. For a fixed pair (L,m), sort the words into the cells

    (m, C_w mod 3^(a+m)).

Every word in a cell has the same Bernoulli probability for *every* unknown bias p. More importantly, all words in a cell share the **same set of possible integral endpoints when initial starts are allowed to vary**. Indeed the full carry is 3^m C_0+2^h C_w, so its endpoint y must solve

    2^(h+L)y ≡ 3^m C_0+2^h C_w (mod 3^(a+m)).

Conversely this condition gives an integer start by affine inversion, which has the correct parity word (the unique admissible class modulo 2^(h+L)). For sufficiently large y in the class, all the starts in any chosen cell are positive. The construction does not promise that a predetermined y lies in this class, nor that two histories start at the same integer.

**Preserve an already observed residue, too.** For a fixed odd q and a prescribed initial residue x≡r mod q, refine the cell to C_w modulo q·3^(a+m). The complete endpoint condition becomes

    2^(h+L)y ≡ 3^m C_0+2^h C_w+3^(a+m)r (mod q·3^(a+m)).

It is exact, and nonempty because 2 is invertible modulo the new modulus. For the mod-12 history, use q=3, and record the h+2 parity bits determining the entire length-h residue history before starting the buffer. Thus the fresh board bits can be glued after the *same observed mod-12 history* and to the *same integer endpoint*, without assuming there is a common starting integer. The entropy bound below loses at most log₂q extra bits, and the rejection bound gains just a factor q. For fixed q the termination region is unchanged.

**One-bit extraction.** Pair lexicographically within each cell, leaving at most one unpaired word in each. Output the parity of the rank of a paired word. Conditional on the prefix, the weight, the carry class and being paired, this is an exactly fair bit. This works equally on a fresh tape or on the literal Hamilton-closure cube of Section 2. It is a padded alternative to AMM 12592, not an extractor with that problem's deadlines.

**Many bits.** If a cell has d words, partition it by lexicographic rank into blocks of the distinct power-of-two sizes in the binary expansion of d. A block of size 2^j outputs the j-bit rank within it. Conditional on all cell data and the chosen length j, the output is uniform. All 2^j alternatives retain the same endpoint class. Moreover the expected number of output bits obeys

    E J ≥ L h_2(p) − (a+pL) log_2 3 − log_2(L+1) − 2,

where h_2 is binary entropy. Proof: H(word)=L h_2(p), and the entropy of (m,carry residue) is at most log_2(L+1)+(a+pL)log_2 3. Conditional on a cell, uniformity gives entropy log_2 d. The cost of telling which dyadic block was used is its entropy. In descending order of size, the total probability remaining after each block is at most half the previous remainder, since the smaller powers sum to less than that block's size. The mean one-based index is at most two, so comparison to the probability mass 2^(−i) on positive indices bounds this block entropy by two. The chain rule now yields the inequality. This is a quantitative guarantee that the extra congruence can be retained without throwing away all of the fair information.

## 4. Resolve rejections by padding the next stage, not forgetting the carry

For fixed a,L and observed suffix weight m, conditional rejection probability of the one-bit extractor is at most

    min(1, 3^(a+m) / binomial(L,m)).

This is because sorting leaves at most one unpaired word per carry residue. In particular, as a tends to infinity a single buffer of length ceil(λ a) succeeds with probability tending to one whenever λ>log₂3/[h₂(p)−p log₂3]. For Haar p=1/2 this picks any λ greater than about 7.64. This sufficient bound follows by restricting to weights near pL in the binomial estimate below; it is not an optimality claim. On rejection, retain the whole rejected history as part of the prefix and try again on fresh bits. At attempt i take L=(a+i+1)^2 (even simpler uniform schedules are possible), using the current prefix weight a. This bias-independent algorithm terminates almost surely for every p satisfying

    h_2(p) > p log_2 3.

In fact choose a small fixed neighborhood of p in which h_2(u)−u log_2 3 is at least some γ>0. The observed weight fraction is in this neighborhood with probability tending to one uniformly as L→∞ (e.g. by the Bernoulli variance bound). For such weights, binomial(L,m)≥2^(L h_2(m/L))/(L+1), by evaluating the largest term of the binomial law with parameter m/L. Now a/L≤1/[4(i+1)], L≥(i+1)^2, so the conditional failure bound tends to zero uniformly over all previously rejected prefixes. At every sufficiently late attempt the conditional success probability is ≥1/2. The output is exactly fair: conditional on every past rejected prefix each balanced pair has equal weight, so summing over stopping times leaves equal probabilities. For a prescribed first run shell, start with that full shell as the fixed prefix. In the Haar spatial Collatz model p=1/2 qualifies. On a fixed deterministic Collatz orbit there is no assumed random sampling, and outside the stated entropy region no termination conclusion is claimed.

This bypasses the inherited shell obstruction by allowing an adaptive buffer, not by disproving the AMM deadline obstruction. No single finite rewrite can work after arbitrary initial O-weight a: its nonzero carry difference would have to be divisible by arbitrarily high powers of 3, and distinct equal-weight words never have equal integer carries (inspect the least binary position where they differ). What survives composition is **the guarded equivalence class**, not a universal rewrite. Geometrically, a large fresh buffer does not require a proportionally large tournament order, thanks to the reusable entrances and exits in Section 2.

The replay finds, for example, positive starts 37213 and 37165 with the same initial mod-3 value and the same two-step mod-12 history (both begin with the four parity inputs OEEO). Their distinct 13-step words are OEEOOEEEOEEEE and OEEOEOEEEEEEO, and both finish at 368. The same endpoint can be paired with every larger endpoint in its refined residue class.

Run node replay.js for the macro endpoint choices, all compulsory arcs and bounds on sample cubes, and exact matched Collatz words and starting integers.
