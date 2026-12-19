# An outer return forces a factor of three around every odd tournament

**Status: PROVED.** A prime obstruction for a specific construction, not the unrestricted [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

Let T be any nonempty tournament. Introduce x,y with x→T, T→y and y→x, and no other edits. Write W(T) for this tournament. It is strong, even when T is not. It includes the outermost wrapper of the [odd nested residue clock](gauss-chan-pak-odd-nested-all-dyadic-residues.md), but its mod-three behavior is very different from its dyadic behavior.

If T has odd order, the full directed Hamiltonian-path count of W(T) is divisible by 3. If the core has at least three vertices, that count is composite. In particular, start with a transitive shore Q, a middle vertex, and the converse shore, in that order. Reverse any nonempty subset of the twin arcs, with no other edits. The full count is divisible by 3 regardless of the return word or number of marks. The only prime in this entire transitive-shore grammar with at least one reversed pair is 3, obtained when the greatest part touched by the returns is the innermost pair alone. This sharpens the [two-return prime test](weil-chan-pak-two-reversed-mirror-pairs.md): changing the marks alone cannot suffice if the shore is transitive.

## Proof and mod-nine refinement

Let h(T) count directed Hamilton paths, with h(empty)=1. Let P_T(k) count assignments of the vertices to k labelled boxes, with a directed Hamilton path in each box (an empty box is allowed). Paths of W(T) not using y→x are exactly x→[a path in T]→y. A path using that arc is [a path in one box]→y→x→[a path in the other box], allowing either box to be empty. Hence
```
h(W(T)) = P_T(1) + P_T(2).
```
By the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7) applied inside each box, the polynomial for these box counts is
```
P_T(k) = sum over disjoint odd-cycle packings C of 2^|C| k^d(C),
d(C) = |T| − sum over c in C of (|c|−1).
```
Every packed cycle chooses one box, and each uncovered vertex chooses its box independently. Thus each d has the parity of |T|, in particular P_T(2) ≡ P_T(−1) = −P_T(1) (mod 3) for odd |T|. There are at least two choices with only one nonempty box and at least one more ordered two-path cover when the core has size at least three (restrict any Hamilton path to its first vertex and its remaining suffix), so h(W(T))>3 there.

More precisely, for odd d one has 1+2^d ≡3d (mod 9). Term by term this gives
```
h(W(T))/3 ≡ P'_T(1) (mod 3).
```
Consequently divisibility by nine is exactly one weighted odd-cycle statistic on the core. For a transitive core of odd order n, P_T(k)=k^n and the exact wrapped count is 1+2^n; the second factor of three occurs precisely when 3 divides n.

For a transitive shore with any marked return set, the first (outermost) marked pair encloses an odd tournament T. Its outer arc is reversed and its orientations to T are uniform; any unmarked pairs outside it are successive sources and sinks, which do not change h. This reduces all return sets to W(T). It excludes prime output at every size in this grammar, except the directed triangle, without relying on any finite sweep or a conjecture on primes.
