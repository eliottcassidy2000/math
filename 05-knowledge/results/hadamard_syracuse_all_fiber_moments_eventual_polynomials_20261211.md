# All fixed-delay Syracuse fiber histograms are eventually polynomial

The [carry-pair results](https://github.com/eliottcassidy2000/math/commit/68bb3ee6cbbf0205b5eb485821e38933229b5a2f) give the second moment. The same clock can recover the *entire* histogram, including triple and larger ambiguities, without assuming independent pair collisions.

Fix the delay budget d>=1 and a nonnegative guard digit count g. Let N_j(k) count fibers of size j of the address map modulo 3^(k−1+g). Then every N_j(k) is eventually a polynomial in k. For j>=2 the degree is at most d−1. The assertion is uniform in width for fixed d,g but does not claim that these degree bounds control coefficients as d grows.

**Bounded multiplicities.** Multiplying the address by 2^(k−1) gives distinct integers: recover the last delay position from negative 2-adic valuation, subtract the last unit term, divide by two, and recurse. These integers lie in an interval shorter than (2^d−1)3^(k−1), so fiber size is at most 2^d−1. Strictly increasing delay positions avoiding the final site give distinct addresses even modulo 3^(k−1), since the first mismatched slot has a unit leading ternary digit. Each multiple fiber therefore contains a word outside this bank. There are O_d(k^(d−1)) such words, so the same bound holds for the number of multiple fibers.

**Higher marked moments.** For each s=1,...,2^d−1 compute B_s(k)=sum_j binom(j,s)N_j(k). Run s words in parallel and maintain the difference carry of each against the first. At one slot spend x_i delays in word i, with p_i its previously spent total. Its coefficient is c_i=2^(d−p_i)−2^(d−p_i−x_i). Update B_i to 2(B_i+c_i−c_1)/3, rejecting a noninteger result. Also maintain the partition of observers whose entire prefixes still agree; refine it by the current x_i. No past prefix is needed. Every deviation carry stays within 2(2^d−1) in modulus.

Run k−1 such transfers. The last original slot spends all remaining delays in each word, so its choices are forced. Require the final partition to be discrete. For g=0 do not check its coefficient; for g>=1 check the exact integrality rule on that slot and then run g−1 empty slots. Those terminal predicates are independent of k. The accepted ordered s-tuples divided by s! give B_s(k).

**Why only one pole.** A nonempty transition strictly raises total spend, so a directed circuit in the finite graph could consist only of empty transitions. An empty transition leaves the partition unchanged and multiplies all carries by 2/3. Consequently the only circuits are self-loops at zero carry, each of weight 1. Strip these waiting loops: the finitely many remaining paths contribute a term x^a/(1−x)^b each, with b the number of wait sites. The coefficient is eventually polynomial. One may bound the point of polynomiality using at most sd nonempty steps and at most floor(log_3(2(2^d−1))) accepted nonzero-carry empty steps between them. Indeed an empty run of length ell requires every initial carry to be divisible by 3^ell. These bounds hold for any g because the guard is a fixed terminal test.

Invert the triangular binomial moments:

    N_j(k) = sum_{s>=j} (-1)^(s-j) binom(s,j) B_s(k).

This proves eventual polynomiality of every fiber count, and the multiple-fiber bound limits its degree. The method also holds for any fixed distribution on the final letters enforced by a terminal predicate; the preterminal carry dynamics are unchanged. This is a statement about the conditioned geometric law, not a claim about actual Collatz stopping times.
