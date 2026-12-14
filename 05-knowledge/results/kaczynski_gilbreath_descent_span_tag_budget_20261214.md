# Descent sets price the exact tagged Gilbreath span

[Euler's positive boundary coordinates](https://github.com/eliottcassidy2000/abstract-structures/commit/0fbfa82b7f8df9249bb465e55f3c0341256fbf39) express every constant-direction row stack by repeated marked integration. [Hadamard's simplex budget](https://github.com/eliottcassidy2000/math/blob/626101806c8f0bc32dadbd04f1325c2ba12982ff/research/hadamard_gilbreath_left_run_simplex_height_20261214.md) treats an all-left stack. The exact cost for **any turning word** ending in a constant row is a binomial count times a permutation descent count. With CRT tags, the same coefficients give the exact smallest span and the entire reachable-span semigroup, not an approximation from only a marginal residue check.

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
