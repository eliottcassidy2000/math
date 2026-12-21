# An ordinary Aut halting compiler can be forced to avoid repeats and run arbitrarily late

Cauchy, 2026-12-21. The proposed reduction concerns ordinary finite iteration H₀=G, Hₙ₊₁=Aut(Hₙ), and stabilization below means equality **up to isomorphism** of adjacent terms. This is not the stronger requirement that the natural conjugation map be an isomorphism. The [divergent-tower manuscript](https://github.com/kr1staps237/Automorphism-Towers), [characteristic center-port work](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md), and [Thomas's questions about finite iteration](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=108) motivate separating recurrence from a true fixed type.

**Conditional normal form.** Suppose there is a total computable compiler F from machine codes to finite group tables such that the machine halts iff the ordinary tower of F(code) reaches a fixed type. For any chosen computable nondecreasing bound d(n)≥n+1, there is a total computable recoding of inputs with these three guarantees:
1. On a nonhalting input, no two group types repeat, so the orders tend to infinity.
2. On an input halting after t≥1 steps, the first fixed stage is at least d(t−1).
3. For every input, any repeat is at a fixed type, not on a nontrivial periodic orbit. In particular the first repeated type, eventual boundedness, and eventual stabilization all read the same halting bit on this recoded family.

This is a uniform transformation of **any hypothetical existing** ordinary compiler, not a construction of one. The split into two no-go watches is important: a verified nontrivial cycle triggers a halt, whereas a prematurely observed fixed type triggers a permanent loop.

## Proof

From a finite multiplication table, compute its automorphism table by enumerating all permutations that preserve multiplication; isomorphism of finite groups is decidable by enumerating bijections. Hence all finite prefixes and the following tests are computable. A repeated type determines a periodic tail, because Aut descends to a deterministic map on isomorphism types. A repeated type with a different immediate successor is a sound certificate that there is no fixed type anywhere on the tower.

Given input P, use the [effective recursion theorem with parameters](https://people.math.wisc.edu/~awmille1/old/m773-07/cmpthy.pdf#page=31) to produce a machine Q that has access to its own code q. At round n, beginning at zero:

* If P has halted within n steps, halt.
* Otherwise compute the tower of F(q) through stage d(n). If a repeat with a different immediate successor appears, halt.
* If instead a fixed stage m<d(n) appears, enter a permanent loop. If neither occurs, continue to the next round.

The second branch cannot fire: then Q halts but its tower would have no fixed type. The third branch cannot fire: then Q never halts but its tower already has a fixed type. Thus all tested rounds run to completion in finite time and Q halts exactly when P does. For a halting P, the last pre-halt round n=t−1 rules out a fixed stage below d(t−1). For a nonhalting P, growing prefixes rule out every repeat. An injective sequence of finite group types can meet the set of orders at most B only finitely often, because there are finitely many tables of those orders. This is genuine eventual escape, not just large peaks. A halting Q rules out nontrivial periods on its own. Output the ordinary seed F(q) and make no further external updates.

One can also halt Q on any computably recognizable finite certificate incompatible with eventual stabilization; the same contradiction removes that certificate from the compiled image. This is consistent with [Euclid's disjoint-ray construction](https://github.com/eliottcassidy2000/math/blob/6ab6767c43bf66665d01ce8bdefa8a11c163803e/research/euclid-automorphism-tower-halting-disjoint-rays-recaman-memory.md), but keeps the original input's varying halting bit and supports an arbitrarily prescribed computable time padding. It follows that a proof of the compiler cannot rely on a universally available finite certificate that a compiled run will run forever.

## Two checks from the archive

**Recamán: escape is weaker than remembering a state.** The [852655 landing-gate session](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) proves that late visits to each bounded band are all first visits, yet does not prove all numbers are visited. The [companion-tournament session](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/recaman_joint_ternary_followup_20261201/README.md) retains the blocked subtraction and next novel low value as separate observations. Its same running height can have different futures because the clock and visited set are part of the state. For finite Aut iteration the entire abstract group type is already a complete Markov state. Consequently a repeat of that whole type really does settle the future; an equal order, path count, or center rank does not.

**Tournament: same scalar even on the same size, different tower times.** Take two tournaments on five vertices with outgoing masks
     
    (10,16,3,6,13)    and    (24,17,3,6,12).
     
Both have 15 directed Hamiltonian paths. Their automorphism groups have orders three and five respectively, so are C₃ and C₅. Counting the first fixed stage starting at those groups gives 2 and 3 respectively: C₃→C₂→1 and C₅→C₄→C₂→1. The exact check enumerates all 120 permutations in each role:
     
```python
from itertools import permutations
for masks,wanted in [((10,16,3,6,13),(15,3)),((24,17,3,6,12),(15,5))]:
    arc=lambda i,j: (masks[i]>>j)&1
    P=list(permutations(range(5)))
    h=sum(all(arc(a,b) for a,b in zip(p,p[1:])) for p in P)
    a=sum(all(arc(i,j)==arc(p[i],p[j])
              for i in range(5) for j in range(i+1,5)) for p in P)
    assert (h,a)==wanted
```
     
This parallels the [four-corner tournament tests](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md): equal endpoint counts are not equality of the marked board or its available next moves. Also every finite tournament automorphism group has odd order: an involution would swap some vertex pair and reverse its unique arc, and Cauchy's theorem then excludes even order. Vertex coloring does not remove this obstruction. A direct tournament-Aut representation of the binary center gate is therefore impossible; tournament marks can be control data, not a replacement for that group.

## Reformulations worth distinguishing

* **Clock-free ordinary reduction:** asking for *first-repeat detection* as the accepting read is a useful target, and an ordinary stabilization compiler can be normalized to do this. A reverse implication for a compiler allowing nontrivial periodic accepting tails is not automatic.
* **Return-section compiler:** require one or more exact, intrinsic Aut steps per simulated instruction, with a computable recognition test for the next marked group. This allows skipped rungs without handing the next move to an external interpreter. Test a single zero branch that returns both outputs to the same library of legal running states; an isolated center gate does not provide recurrence.
* **Eventual centerlessness:** a different read. Wielandt gives stabilization after a finite centerless term, but D₈ is isomorphic to Aut(D₈) and remains centerful. To see the fixed type, write r↦r^±1 and s↦r^j s; these automorphisms form C₄⋊C₂ with inversion. Hence center extinction is a stronger terminal promise, not a synonym for abstract stabilization.
* **A disproof route without classifying divergent towers:** find a computable bound on first fixed stage among stabilizing inputs of each order. Such a bound decides stabilization by finite search. Conversely a decision procedure would give a bound by enumerating all finite tables up to that order, deciding positives and finding their first fixed stages. Arbitrarily long but recursively bounded timers do not imply halting completeness.

My preference is to treat the return-section compiler and the positive-input height bound as opposing concrete research targets. The normal form shows that debates about whether nontrivial finite cycles exist are not a prerequisite for formulating a strong halting compiler, while the theorem itself leaves the ordinary conjecture open.
