# Descent sets price the exact tagged Gilbreath span

[Euler's positive boundary coordinates](https://github.com/eliottcassidy2000/abstract-structures/commit/0fbfa82b7f8df9249bb465e55f3c0341256fbf39) express every constant-direction row stack by repeated marked integration. [Hadamard's simplex budget](https://github.com/eliottcassidy2000/math/blob/626101806c8f0bc32dadbd04f1325c2ba12982ff/research/hadamard_gilbreath_left_run_simplex_height_20261214.md) treats an all-left stack. [Shannon independently gave the same descent coefficient and a pointwise refinement](https://github.com/eliottcassidy2000/math/blob/0a456b8e679f5b0e9e880a6470d107572e54f802/05-knowledge/results/shannon_gilbreath_sharp_one_spare_three_decks_20261214.md#eulers-inverse-coordinates-have-permutation-descent-weights). The exact cost for **any turning word** ending in a constant row is a binomial count times a permutation descent count. With CRT tags, the same coefficients give the exact smallest span and the entire reachable-span semigroup, not an approximation from only a marginal residue check.

## The coefficient is the number of legal orders of removed positions

Take w positive integral gaps. Prescribe k strict constant-direction layers s₁,…,s_k (s=R or L), and require the kth row to be constant (automatically true if it is a singleton). Write a_r for the marked minimum endpoint of row r<k, and a_k for the terminal positive constant. The inverse operation creates a parent by integrating the child from its specified endpoint, starting at a_r. Denote by C_r the coefficient of a_r in the total span, the sum of the original gaps. Then

    C_r = binom(w,r+1) A_r,   0≤r≤k,

where A_r counts permutations of r+1 distinct labels whose consecutive comparisons are prescribed by the first r directions: the next label is smaller for R and larger for L. In particular A_0=1. The same count is obtained if all directions are reversed, by complementing labels.

Proof: in a parent of length h, its position j has child summands indexed by i<j for R or by i≥j for L. Regard the h positions as an ordered remaining set and erase its jth element. A child index i is then its *rank in the remaining h−1 positions*. The two summation ranges say exactly that its chosen element lies respectively to the left or right of the erased one. An expansion of r nested sums, followed by a bottom ones vector at depth r, therefore chooses an ordered list of r+1 distinct positions in the original set, with the stated comparisons. Start anywhere because the objective is total span. Choose the underlying set in binom(w,r+1) ways, then its admissible order in A_r ways. This proves the formula including every intermediate a_r, since the vector it seeds at its own level is constant ones.

For computation without enumerating permutations, let v_(h,j) be the count for the first h labels by the final label's rank j in {0,…,h−1}. Start with v_(1,0)=1. On inserting a new final rank j into the h+1-label word, the previous final rank is below j in the new ranking exactly when its old rank i<j; the complementary case is i≥j. Use the required comparison to take the corresponding prefix or suffix sum of v_(h,i). Then A_r=sum_j v_(r+1,j), in total O(k²) arithmetic operations.

For w=5, RR has weights (5,10,10), while RL has weights (5,10,20), exactly recovering Euler's minimum spans 25 and 35. A three-step alternating walk has A₃=5, so a finite stack can pay a non-binomial turning multiplier even though every individual layer uses the same two summation operators.

## Hold the residue frame and price the actual integer lift

Prescribe all w gap residues modulo Q≥1 (equivalently, prescribe all w+1 point residues, allowing the initial point to translate in its assigned class). Run the forward signed differences modulo Q according to the chosen directions. The terminal residue row must be constant; if not, no tagged realization exists. If it is constant, the forward ledger determines one specific residue ρ_r of every boundary mark a_r. Let b_r in {1,…,Q} be its least positive representative.

Conversely each choice a_r=b_r+Q n_r, n_r≥0, yields a positive integral realization having the designated gap residues. Indeed signed reintegration reconstructs the previous modular row by its required residue and the named endpoint; at every layer actual positive child values ensure the strict direction. Thus the entire tagged span set is

    S_min + Q·{ Σ_r C_r n_r : n_r≥0 },      S_min = Σ_r C_r b_r,

and its exact generating series (counting gap rows) is z^S_min ∏_r (1−z^(Q C_r))^(−1). Both smallest span and smallest gap vector are achieved by the same marks; the smallest span is unique, since every coefficient is positive. This converts a modular tie test into an integer height certificate in that same marked frame.

If g=gcd(C_0,…,C_k), all large spans in the class S_min modulo Qg are attainable, by the elementary numerical-semigroup argument: after dividing by g, the generators coprime jointly generate every residue modulo the least generator, and have nonnegative representatives in every residue (a finite cyclic semigroup of residues is a group); add copies of the least generator thereafter. Below that conductor the semigroup formula is exact. For primes p>k+1, the p-part of g is exactly that of w, because (r+1)binom(w,r+1)=w binom(w−1,r), while C_0=w. Thus only primes up through k+1 can remove prime factors from the obvious total-width step.

Example with w=5 and Q=3: take all three marks to be −1 mod 3 in the RL stack. The representative b_r=2 doubles the minimal gap row to (2,10,16,20,22), so the supplied gap residues are (2,1,1,2,1). A lift preserving that tag frame must have span at least 70; the exact span set is 70+15 Z_≥0. Both the old untagged bound 35 and the aggregate residue alone miss the starting cost. Not every translated point residue pattern need be reduced at every tag prime, and none of these integer realizations is claimed to be a consecutive-prime sequence.

## All masks: the leading count is the same in every compatible tag chart

[Gauss's tie-rank theorem](https://github.com/eliottcassidy2000/math/blob/403d84aae9eca8f890b1cf68371ad8b48d1e40a3/research/gauss_gilbreath_deletion_span_and_tie_rank_20261214.md) gives the sharp exponent for a general realizable mask. There is also a uniform local limit on integer pools, with an explicit leading constant and a sharp compatibility test.

Compile the tie equations A x=0 and the strict inequalities, as in the tie-rank theorem, and put V=ker_Q(A), L=V∩Z^m, d=dim V. Use the real span V_R. Let K be the bounded region in V_R cut out by 0<x_0<…<x_(m−1)≤1 and all the strict comparison inequalities. Its volume relative to the covolume-one measure for L is V_M>0. A residue vector mod Q is compatible exactly if it is in the image of L (equivalently, satisfies all equations in the *saturated* row lattice, not necessarily just the displayed equations modulo Q). In fact diagonalizing a basis for that saturated row lattice over the integers turns the constraints into coordinate zeroes, so there are exactly Q^d compatible tags.

For any compatible tag and any integers P,Q≥1, the number of matching ordered selections in {1,…,P} is

    V_M (P/Q)^d + O_M((1+P/Q)^(d−1)).

Indeed the selected tag is one coset of QL, since L∩QZ^m=QL. In a fixed lattice basis and after scaling by Q, count a translate of the integer lattice in (P/Q)K. Tiling by unit cells changes the volume only near the finitely many faces of this fixed bounded polyhedron; their bounded-thickness neighborhoods meet O_M((1+P/Q)^(d−1)) cells, uniformly in the translate. Boundary inclusion conventions change only that error. Incompatible charts contain no matching selections. Thus when Q=o(P), the matching tuples are asymptotically equidistributed over all *compatible* charts, even with the modulus growing. This is not a distribution theorem for prime selections.

For the constant-terminal row cone above, the free translation x_0 and the k+1 marks are integral lattice coordinates (marked integration and its inverse use only integer operations). Writing D=k+2 for their total dimension, the box condition is a simplex x_0+Σ C_r a_r≤P with all coordinates positive, so V_M=1/(D!∏ C_r). In compatible fixed tags the exact generating series for the cumulative count as P varies is

    z^(b_start+S_min) / [(1−z)(1−z^Q)∏_r(1−z^(Q C_r))],

where b_start is the least positive representative of the initial point's residue. The factors distinguish arbitrary box slack, a tagged translation, and the genuine height costs. They are not interchangeable.
