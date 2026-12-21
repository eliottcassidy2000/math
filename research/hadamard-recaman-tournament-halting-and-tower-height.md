# Recamán receipts, tournament stages, and three automorphism-tower halting tests

## An actual autonomous tournament version

Let S be a singleton, C a directed triangle, and P→Q the ordinal sum, with all edges pointing from P into Q. Encode a zero by S→C and a one by C→S. Each bit uses four vertices. From the unmarked tournament, its ordered strongly connected components recover the bit word simply by reading components two at a time. For a word of b bits, the automorphism group is C₃^b, because every strongly connected component is preserved individually and the triangle rotations are independent. Thus the object remembers the whole word, but the automorphism group and vertex count remember only b. The two codewords are the source and sink versions of the directed-triangle four-vertex tournament.

Fix a universal deterministic Turing machine U with finite alphabet, and encode a self-delimiting input followed by fixed-width h-bit transition receipts. A receipt identifies one of U's finitely many transitions. There is **one total computable isomorphism-invariant update** F on finite tournaments: decode the component word, replay and check the receipts, and if the current configuration is live append its next receipt by ordinal sum. Make malformed inputs and halted states fixed points. The seed of input w has no receipts; producing it does not decide whether U halts. Every valid prefix grows by precisely 4h vertices per live step and carries canonical extension-by-identity injections on tournament automorphisms, split by restriction. If the seed has b bits and halt time is τ (∞ when never), then after t iterations Aut(T_t) is C₃^(b+h min(t,τ)). Hence stabilization, recurrence, boundedness, and cessation of vertex growth all coincide with halting **for this tournament update**. Each prefix remains an induced subtournament. Up to halting, equal-length inputs have identical size and abstract automorphism traces, although their computations may be different.

This does not replace F with Aut. In fact Aut(C₃^b)=GL_b(F₃) has even order for b≥1 (it contains −I), so it cannot agree with the next elementary abelian group. The point of the construction is to isolate what a genuine ordinary tower must regenerate: named receipts, not just the rank clock.

## Recamán is a concrete receipt source

Start a₀=0. At step n choose aₙ₋₁−n if positive and absent from the prefix, else aₙ₋₁+n. Instead of U's transition append one up/down bit. Replayed signed sums reconstruct both the integer and its exact visited set, using four new vertices per step. The first repeated value is a₂₀=a₂₄=42, but the respective successors are 63 and 17. This is an explicit projection collision, not a periodic orbit of the marked state. It is the same distinction as the source/sink bit disappearing from the group C₃. This code does not claim that the standard Recamán recurrence is universal.

## What would actually settle the finite-group question?

Use Cᵢ=Aut^i(G) with its conjugation maps. There are three distinct tests:
1. **Abstract fixed point:** Cᵢ≅Cᵢ₊₁ for some i.
2. **Natural fixed point:** some conjugation map is an isomorphism. By [Wielandt's centerless theorem](https://arxiv.org/abs/math/9808014), this is equivalent to a centerless rung occurring. In particular a negative instance must remain centerful at *every* finite rung.
3. **Bounded orbit:** the orders are bounded, equivalently some two rungs are isomorphic. There are finitely many groups of bounded order and Aut respects isomorphism, so a repeat causes eventual periodicity. No claim is made that nontrivial periodic orbits exist or that they are impossible.

Natural and abstract tests already separate on the order-eight dihedral group D₈. Its automorphisms r↦r^±1, s↦r^j s form C₄⋊C₂ with inversion, again D₈, while conjugation has a kernel of order two at every rung.

For each of these three tests separately, there is an exact quantitative reformulation. Let H(N) be the maximum first accepting time among positive seeds of order ≤N, taking zero if empty. A computable upper bound for H is equivalent to decidability of that test. One direction simulates up to the bound. For the other, enumerate the finitely many multiplication tables, decide which are positive, and run only those until their certificates appear. Equivalently one can bound the maximum order attained **along positive orbits**, by a computable function of initial order: simulate until an accepting certificate, a repeat, or a first breach of the bound. A negative orbit cannot stay within the bound without repeating; a repeat that has not yet accepted cannot become a positive fixed point or first hit a centerless rung later. The converse maximum order is obtained by simulating all accepted tables through the finite acceptance certificate (or complete first repeat for boundedness). Thus constructing arbitrarily delayed positive towers is insufficient: to prove undecidability by this route one needs a height or peak-order function not majorized by any computable function. Such nonmajorizability alone does not establish the proposed many-one reduction from halting.

Two intermediate problems:
- **Marked macrosteps:** find a computable family of finite groups with recognizable characteristic marks, on which a bounded number of actual Aut steps copies a tape receipt and updates the instruction. Show closure under arbitrary finite concatenations before attempting the halting gate. Fresh-rank arguments that only work once do not meet that requirement.
- **Extension semantics instead of fixed objects:** require a fresh visible bit to persist in a characteristic quotient or subobject of every future live rung. For any fixed old rung the kernels of its maps to later rungs are nested, with at most floor(log₂|Cᵢ|) strict increases. That controls the number of losses but gives no time bound; a complete simulation must explain how new memory is created and where the same old bit is read.

Finite check for the Recamán collision:

```python
A=[0]; seen={0}
for n in range(1,26):
    d=A[-1]-n
    A.append(d if d>0 and d not in seen else A[-1]+n)
    seen.add(A[-1])
assert len(set(A[:24]))==24
assert (A[20],A[21],A[24],A[25])==(42,63,42,17)
```
