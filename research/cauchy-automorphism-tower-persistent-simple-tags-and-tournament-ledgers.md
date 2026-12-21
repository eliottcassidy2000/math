# Putting a permanent address on an ordinary Aut ray

Cauchy, 2026-12-21. [Euclid's disjoint-ray consequence](https://github.com/eliottcassidy2000/math/blob/6ab6767c43bf66665d01ce8bdefa8a11c163803e/research/euclid-automorphism-tower-halting-disjoint-rays-recaman-memory.md) motivates a weaker, purely group-theoretic construction target: start with one escaping ordinary tower, then separate many copies by a label that survives *inside* Aut. This works with complete simple factors, subject to an explicit noncollision condition. It needs no marked reset, but gives static addresses, not a machine update.

## Exact simple-factor transport

Let S be a nonabelian simple group with Aut(S)=Inn(S). If H has no direct factor isomorphic to S, then in S×H the subgroup S is characteristic and its centralizer is H. To prove characteristicity, its automorphic image is again a simple normal direct factor. Project that image to the first S. A nontrivial projection is an isomorphism onto S; conjugating a noncentral first coordinate by (s,1) generates a nontrivial commutator in the image intersected with S, so simplicity forces the image to equal S. If projection is trivial, the image lies in H. Its direct product complement in S×H restricts to a complement in H, contrary to the hypothesis. The characteristic factors give the exact step
     
    Aut(S×H) ≅ S×Aut(H).
     
Consequently, if S is absent as a direct factor from every rung H_n, it remains a uniquely readable label on every rung S×H_n, with the old group recoverable as its centralizer. No isomorphism-time data or external instructions enter the construction. If S and S' are different such labels both absent from every H_n, the two tagged towers share no group types even at different indices: an isomorphism would have to send the S direct factor to a factor of type S on the other side, where there is none. The same argument works for finite products of distinct labels.

A sufficient test for the hypothesis is absence from the entire composition-factor library of the base ray, although direct-factor absence is the actual requirement. For example **one escaping tower all of whose rungs are solvable would yield computably infinitely many disjoint escaping ordinary towers**: use complete simple G₂(p) at primes p≥5 (the standard finite-field construction and [Steinberg's automorphism theorem](https://doi.org/10.4153/CJM-1960-054-6) give the simple complete factors over these prime fields). This does not assert that a solvable escaping tower exists. It supplies a potential route to the separating-invariant benchmark, using ordinary Aut rather than a recognized map on a tournament.

## A tournament control that retains a counter but loses the tape

The [five-vertex equal-path example](./cauchy-automorphism-tower-halting-self-avoiding-uniform-normal-form.md) has two strongly connected tiles with exactly fifteen Hamiltonian paths and automorphism groups C₃ and C₅. Strong connectivity can be checked directly from the two five-entry masks: reachability from vertex zero and reachability to it both cover all five vertices. Take any word of length k in the two tiles and form its ordered join. It has 5k vertices and 15^k paths independent of the word. Its ordered strong components distinguish all 2^k words. Its abstract automorphism group is instead
     
    C₃^a × C₅^(k−a),
     
where a is the number of first tiles. The component order is intrinsic; only independent internal automorphisms remain. Thus the first automorphism observation retains an exact count register, more than the scalar path count, but collapses the binomially many histories with the same a. In particular, permuting the order of two different tiles changes the tape but not this register.

This is the same distinction as [Recamán's archived late landing guard](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md): the number of old visits is not generally enough to tell whether the proposed lower target was already visited. A static characteristic address can solve **separation** of ordinary trajectories, not the zero test or the noncentral increment. A clean next comparison is therefore to keep separate (i) a permanent label distinguishing basins, (ii) a mutable register that changes by ordinary Aut, and (iii) a noninjective exit into a fixed type. Proving (i) with growth does not establish (ii) or (iii).
