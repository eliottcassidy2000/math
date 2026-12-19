# Collatz versus abstract automorphism loops: what a comparison must preserve

Eliott's comparison separates two questions. For a finite group, iterate the **abstract isomorphism type** under Aut. A proper loop means a cycle of length greater than one. This is the question formulated by [Simon Thomas, Question 5.2.5](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=108), not just the question of whether a transfinite tower reaches a complete group. For Collatz, use the shortcut map T(n)=n/2 for even n and T(n)=(3n+1)/2 otherwise, and make 1 absorbing when asking for global termination. The positive integer orbit can fail by a proper cycle **or by a nonrepeating orbit**. Equating only the two cycle tests would therefore not prove the full Collatz conjecture.

The supplied [Hajiaghayi–Yun paper](https://arxiv.org/abs/2612.22610) is on approximating Group Steiner Tree and Directed Steiner Tree. It suggests a precise *finite certificate* interpretation, but does not itself supply a dynamics reduction.

## 1. Where a Steiner certificate is exact

In any directed graph of a deterministic map (one outgoing edge per vertex), choose one absorbing target and finitely many named starts. A finite subgraph joining each start forward to the target exists iff every start reaches it. When it exists, the union of their first-hit paths is the unique inclusion-minimal such subgraph; all its edges are forced, including shared suffixes. With nonnegative edge costs it is an optimum certificate. Thus directed Steiner approximation is unnecessary on the true functional graph. The hard step is certifying reachability or justifying any compressed graph to which branching Steiner machinery is applied.

In particular a residue-table or tournament quotient can report a spurious cycle. An exact local certificate has to retain not just the next class, but enough information to lift an entire closed walk to the same integer representative.

## 2. Exact loop-lifting test for the binary parity itinerary

For a length-l parity word e_0,…,e_(l−1), write s=Σe_j and

    B = Σ_(j:e_j=1) 2^j 3^(Σ_(k>j)e_k).
    On the named itinerary, T^l(x) = (3^s x + B)/2^l.

The affine return equation has precisely one solution in the 2-adic integers:

    x = B/(2^l−3^s).

This solution really follows the prescribed parity word. For a length-l word the set of inputs carrying it is exactly one residue mod 2^l, by induction: appending an output parity splits the prior progression into two equally many lifts because the current affine multiplier on its free parameter is odd. On that residue the affine numerator is 0 mod 2^l, i.e. 3^s x+B≡0. The return solution satisfies this congruence, and 3^s is invertible, so it is in the required residue. Thus every cyclic word yields a genuinely closed compatible 2-adic path, rather than merely surviving a shallow finite replay.

For a word with at least one odd step, the lift is a **positive integer** iff 2^l>3^s and (2^l−3^s) divides B. These are independent extra requirements beyond the binary residue tower. The all-zero word has only fixed point 0. A primitive itinerary of length l has exact 2-adic period l, since a shorter state period would repeat its parity word. So there are already arbitrarily long cycles in the 2-adic completion, whereas the existence of a nontrivial *positive integer* cycle is a different test. This is a concrete obstruction to linking the questions using just closed residue walks.

## 3. A constraint on the group side

For a centerless finite group, the canonical inner-automorphism map is injective and remains so at every later stage: a central automorphism commutes with every inner automorphism, which in a centerless group forces it to fix every element. The finite orders therefore never decrease. If an isomorphism type returns after positive time, all intermediate orders were equal, and each injective inner map was an isomorphism. Thus a nontrivial finite abstract loop must stay centerful at **every** phase. This is why [the marked centerless tower of exact height ω](https://github.com/eliottcassidy2000/math/blob/704336e8a519dfc8d8e66ffbe5c5963a5189f19f/research/littlewood-marked-binary-automorphism-tower-exact-height-omega.md) gives arbitrarily long strict behavior but cannot produce the requested finite loop. Any bridge built solely from its centerless normalizer carries cannot preserve and reflect nontrivial cycles.

Even a hypothetical centerful compiler has a specific extra obligation. To prove a cycle equivalence, it must map a primitive positive integer periodic itinerary to a genuine centerful finite group cycle, and reflect group cycles back to positive integer lifts (not merely 2-adic returns). To prove a **termination** equivalence, it must also represent escaping trajectories or exclude them by an independent argument. None of these steps is supplied by the Steiner approximation theorem or by the current marked actions.

## Uniform-comparison barrier

There cannot be a universal effective construction that takes an arbitrary computable deterministic map with one absorbing state, supplies effectively described finite-group candidates, and has “every input reaches the target” equivalent to “none of the supplied candidates lies on a proper abstract automorphism cycle.” The right side has a computably enumerable counterexample: dovetail over the candidate groups and finite iterates, computing finite automorphism groups and testing multiplication-table isomorphism by finite search. But the complement of global termination for total computable maps with an absorber is not computably enumerable. For a direct reduction, from a uniformly computably enumerable set W make states (n,t): move to the absorber if n has appeared in W by time t, and otherwise move to (n,t+1). Global termination is exactly W=ℕ; nonuniversality of computably enumerable subsets of ℕ is not c.e. (reduce nonhalting of a machine to universality by enumerating everything only when it halts). This blocks a generic termination-to-finite-cycle compiler, **not** a Collatz-specific proof or a reduction about finite cycles alone.
