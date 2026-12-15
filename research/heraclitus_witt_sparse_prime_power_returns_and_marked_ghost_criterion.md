# Prime-power Witt returns: an exact test for hidden marked ghosts

[Euler's prime-square counterexample](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md) can be sharpened to a compatibility criterion. Some missing primes impose pairwise conditions between marked addresses which no amount of checking those addresses separately will find.

Use the integer-necklace coordinates in the [Dress–Siebeneicher model](https://www.math.uni-bielefeld.de/~sieben/lothar/burnside_ring_of_cyclic_group.pdf). An integer list g of ghosts is valid precisely when g(n)≡g(n/q) mod q^v_q(n) for q|n; F_a exposes exactly the ghosts at indices divisible by a. Take a bank of F_(p^e_p) for p in a set S of primes with e_p≥1. Assume a common profinite necklace lift exists and that the reports are ordinary integer necklaces. This supplies a consistent integer ghost on the visible set U={n: some p^e_p divides n}. Call its value V(n).

If n∉U and p∈S, define the anchor and modulus
```
A_p(n) = n · p^(e_p−v_p(n)),      m_p(n)=p^(v_p(n)+1).
```
This is the first visible address on the p-chain through n. Any lift necessarily has g(n)≡V(A_p(n)) mod m_p(n). An unobserved prime q∉S never has a visible address on a q-chain through a hidden node.

## Finite bank, arbitrary finite marked set

For finite S and any finite set T of hidden indices with prescribed **integer** values b_n, there is an integer lift carrying all those marks if and only if both conditions below hold.
1. Each mark satisfies every watched-anchor congruence just displayed.
2. For each q∉S and two marked indices i,j with j=i q^k, k≥1, require b_j≡b_i mod q^(v_q(i)+1).

Necessity is repeated application of the incoming ghost congruence. For sufficiency fill hidden ghosts in numerical order. For watched p prescribe the anchor residue at every hidden index, with its own exponent v_p(n)+1. Neighboring watched-index values agree at the required precision because their anchors coincide until the visible boundary. For an unwatched q, split indices into q-chains. If such a hidden chain contains marks, provisionally use the next marked value at every earlier unmarked node, then the last marked value after the last mark. Between consecutive marks use the value of the later one, so the only jump is immediately after the earlier mark; condition 2 pays exactly that edge. At an unmarked node on this chain impose the provisional value modulo q^(v_q(n)+1). Only finitely many q have such a prescription at a given unmarked node: a different marked index in its chain fixes q via a prime-power ratio. For other unwatched primes, impose just the incoming congruences from the smaller index already chosen. All these prescriptions are modulo powers of distinct primes and combine by CRT. At a marked node, every incoming edge is already covered by these rules. At a visible node, incoming edges either stay visible (where the given profinite lift certifies the same integer congruence) or come from the last hidden watched rung. That watched modulus is exactly the exponent required at the boundary. Thus the resulting integer ghosts are a valid lift.

**Sharp single-coordinate height.** For one marked index, only condition 1 survives. Its attained values form exactly one arithmetic progression with modulus M_n=product_(p in S) p^(v_p(n)+1). The least absolute value is exactly the centered CRT representative, not just a lower bound. Prescribing finitely many such centered values is legal precisely when the additional unwatched-chain congruences hold.

## Infinite banks and a genuine missing-prime obstruction

If S is infinite, each hidden n has **at most one** integer candidate solving its watched-anchor congruences, since two candidates would differ by a multiple of all watched primes. If every hidden n has that candidate, a global integral lift exists if and only if those candidates satisfy the incoming edges for primes outside S. Indeed the watched edges are automatic from their shared anchors, and visible edges are already checked in the supplied lift. When S contains every prime, there is no extra condition: testing each hidden address independently is sufficient, even if the hidden set is infinite. Equivalently, for every fixed hidden n a uniformly bounded absolute value for that one coordinate over finite subbanks suffices; the bounded set of possible integers is finite, so its nested congruence conditions have a common solution. This is a per-address condition, not a requirement of one bound uniform in n.

To see why omitting a prime changes the answer, take all odd prime-square returns, but omit F_4. Start a profinite ghost list with G(1)=0 and G(2) equal to 0 in Z_2 and 1 in every odd Z_p. Take all subsequent ghosts as the least nonnegative integer satisfying the incoming congruences, by CRT. These reports are integral since their visible indices are neither 1 nor 2. By the finite criterion, every finite set of reports has an integer lift, and either of the marks G(1)=0 and G(2)=1 is separately attainable with it. Across the infinite bank those are the unique integer candidates for the two addresses. They cannot coexist because the missing 2-edge requires G(2)≡G(1) mod 2. Thus an obstruction can be a missing **comparison** even after every individual watched-anchor test has an integer solution for those two marks; it is not just the failure of a first height estimate.

No claim is made that the released Alpöge terminal rows admit arbitrary necklace marks. The usable source-side comparison is to distinguish (i) the observed addresses, (ii) their exact connecting prime chains, and (iii) the height of the same marked integers, rather than of unrelated lifts chosen separately.
