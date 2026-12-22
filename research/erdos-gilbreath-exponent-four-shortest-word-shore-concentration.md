# Exponent-four carriers: shortest words concentrate on shore runs

2026-12-22. Extends the [Hamilton-prefix criterion](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md) and the two-shore run census to any fixed number of exponent-four shores. Counts are of signed symbols on the abstract group carrier, not prime-gap lifts.

## Theorem

Fix a>=1 and let G=(Z/4)^a x (Z/2)^m. Put s=2^a, K=G[2], |K|=2M=2^(a+m), N=2Ms. As m tends to infinity with a fixed, the number H(G) of shortest single-forbidden extinction words is

    H(G) = s! ((2M)!)^s / (2Ms)
            * [1 + 2(s-1)/(2M-1) + O_s(M^(-2))].

In particular almost every shortest word visits each of the s cosets of K in one contiguous run. The first correction is exactly the contribution of an A B A interruption isolating two elements (at either end) in A.

## Proof

Use the established listing criterion: a listing p_0,...,p_(N-1) of all group elements is legal when p_0=0 and 2(p_j-p_(j-1)) stabilizes the visited prefix. First count unanchored listings and divide by N, since translation is free and preserves the criterion.

The doubled map G/K -> 2G is an isomorphism; in exponent four, 2G is contained in K. A switch between different shores therefore has a nonzero order-two translation h that preserves each individual visited shore subset. Within a shore there is no constraint. Every switch is at an even prefix count in *each* shore, so every monochromatic run is even. A schedule with exactly one run in each shore is always legal: completed shores (and empty shores) are preserved by all of 2G. Thus the no-split count is s! ((2M)!)^s.

For a schedule with r_i runs in shore i, use its ordered positive composition M=u_(i,1)+...+u_(i,r_i), where run sizes are 2u. At a departure with a nonempty remaining set, the h-invariance condition requires the new remaining subset to be a union of h-pairs. If there were 2v elements remaining before that run and 2(v-u) after it, there are at most binom(v,v-u) choices for the new remaining set: among 2v elements at most v complete h-pairs are available. Without the constraint there are binom(2v,2u) choices. The bound does not require the old remaining set to be h-invariant. Given the schedule, h is fixed by the two shore labels, independently of which individual vertices are chosen. Multiplying the conditional ratios (and arbitrary orders inside each run), and telescoping over a shore, yields the upper bound

    (2M)! * (prod_j w_(u_j))/w_M,   w_u=(2u)!/u!.

Additional invariance constraints on other shores can only reduce the count.

Let L=sum_i(r_i-1) be the number of extra runs. The number of schedules for any such vector is at most s! binom(s+L,s) s^L <= s! [s(s+1)]^L: record the first occurrence order, choose the L extra positions (each extra is assigned to one of s gaps relative to first occurrences, giving the elementary bound binom(s+L,s)<= (s+1)^L), and fill them. Fix c=s(s+1). Define

    B_M = sum_{r>=1} c^(r-1) sum_{u_1+...+u_r=M; u_j>=1} prod_j w_(u_j)/w_M.

The weighted normalized schedule count is bounded by B_M^s. Write a(M,u)=w_u w_(M-u)/w_M=binom(M,u)/binom(2M,2u)<=1/binom(M,u). Then B_1=1 and

    B_M = 1 + c sum_{u=1}^{M-1} a(M,u) B_(M-u).

The reciprocal binomial sum is O(1/M); its interior u=2,...,M-2 is O(1/M^2) (the two end terms are O(M^-2), and from 3 through M-3 each is O(M^-3)). By induction B_M is bounded: choose a finite large threshold with c sum a<=1/2 beyond it, and a uniform bound at least 2 for the finite initial segment. The recurrence then gives B_M=1+O_s(1/M). Subtracting the exactly two-part contribution gives

    B_M - 1 - c sum a(M,u)
       = c sum a(M,u)(B_(M-u)-1) = O_s(M^-2).

For u=M-1 the summand is zero, for u=1 it is O_s(M^-2), and the interior is bounded by the interior sum. Hence all schedules with at least two extras total O_s(M^-2) times the unsplit count, as do single splits with both parts >=2 (in units of pairs).

Now count the remaining schedules exactly for M>=3. With one extra run, only A is split. Its first partial prefix, or its complement, has size two, so the entire period while A is partial admits only ONE nonzero translation h. Every switch in that interval must use the same doubled difference, so the shore walk alternates between A and exactly one other shore B. As the other shores each have a single run, the schedule necessarily contains a consecutive A B A block. Conversely this schedule works whenever the two-element end of A is an h-pair, with h the doubled difference between A and B. Its fraction among permutations of A is M/binom(2M,2)=1/(2M-1). There are s(s-1) ordered choices of A,B and (s-1)! arrangements of the resulting block plus the other shores: exactly s!(s-1). There are two unequal endpoint splits. Their total contribution relative to the unsplit count is therefore 2(s-1)/(2M-1). Divide the total unanchored count by N. QED.

## Consequence for Littlewood's coset trees

Among unsplit listings, every recursive binary coset-tree listing would make each shore chunk of size 2M a recursive block of the tree (sizes are powers of two). Its first half must be an affine hyperplane in the elementary abelian shore. A uniform shore permutation has probability at most 2(2M-1)/binom(2M,M) of that property. The split listings together have relative probability O_s(1/M). Hence the proportion of shortest words admitting the recursive coset tree tends to zero for this family. In fact the stronger exponential rarity follows for every fixed a. At a binary tree node of size n there are at most n index-two subgroups and at most n choices of relative anchor for its other child. The full number of trees is at most the product of n^2 over all internal nodes of a complete binary tree, which has logarithm 2 sum_{j=1}^{log2 N} (N/2^j) log(2^j)=O(N). At least one such listing exists by an index-two chain, so log R(G)=O(N). Stirling in the theorem gives log H(G)=N log N-O_s(N). Consequently log(R/H)=-N log N+O_s(N), extending the two-shore entropy observation. This strengthens the [strict nonrecursive boundary](https://github.com/eliottcassidy2000/math/blob/8c00d1558a909fb8e0d317a1a8f7e1dccf1d6c0e/research/littlewood-shortest-extinction-coset-tree-classification.md): nonrecursive words become typical, not just possible.

## Three archive mechanisms

* [Session 188 simultaneous interval modules](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/session188_structural_bridges_20261104/interval_modules/verify.py): its literal interval XOR replay and named polynomial witness distinguish interval chronology from a projected count. Here the shore schedule is kept as a named interval word before weighting its fiber.
* [Figurate Ferrers common diagram](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/integer_decomposition_geometry_20261203/FERRERS.md): sorting a composition forgets the ordered strips; keeping ordered positive parts is essential here, and the row weights w_u give its exact pair-selecting multiplicities.
* [Anti-coset survey S632](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/04-computation/anti_coset_everywhere_s632.py): transported symmetries form cosets of automorphisms in tournament and LRC carriers. The present doubled map instead sends the shore difference injectively to an exact translation witness; two distinct differences cannot share that witness.

Boundary: no transfer yet to unrestricted raw pair cap or prime adjacency.
