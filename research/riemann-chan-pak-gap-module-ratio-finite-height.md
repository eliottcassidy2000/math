# A bounded gap ratio leaves only finitely many physical modules

In the [module-valued anchor transfer](https://github.com/eliottcassidy2000/math/blob/869de5e88cd579bbdbe2e74fb88ab31ddef08cc4/research/gauss-chan-pak-companion-bands-and-module-valued-rung.md), a tournament B of size n contributes h=H(B) and U=sum_{S} H(B[S])H(B[V\S]). Then
```
U/h >= n+1,
```
with equality exactly for the one-vertex module and the directed triangle (and for the empty module under the empty convention, if treated separately from the positive-gap transfer).

This gives a finite test for exact cancellation identities such as those in the [repeated newborn fan](https://github.com/eliottcassidy2000/math/blob/25e9579c9bf74a2fb0d4abd7ef0d7b4c21e760da/research/littlewood-chan-pak-identical-fan-birth-binary-classification.md): if the rational expression forces U/h<=R, then every realizing tournament module has at most floor(R−1) vertices. In particular the least nonempty ratio is **2**, only from a singleton, and the next is **4**, attained only from the two-vertex module or the directed triangle. There is no module with ratio in (2,4).

## Proof and equality

The number U counts ordered pairs of paths partitioning the module, allowing either path to be empty. Split each Hamilton path at each of its n+1 cut positions. The resulting pairs are distinct: concatenating them recovers the original path and their first length recovers the position. Thus U≥(n+1)h, and equality holds iff every such ordered pair concatenates to a directed path.

For a nonstrong module with n≥2, let x lie outside its first strongly connected component. A Hamilton path of B−x starts in that first component (choose x in a later one). No edge runs from x to its start. Hence the pair consisting of x followed by that path fails to concatenate, ruling out equality.

For a strong tournament with n>=4, there is a directed cycle of length n−1. Here is a short argument. Begin with a directed triangle. Given a directed cycle C of length k<n, insert any outside vertex having both incoming and outgoing edges with C, at a transition from an incoming neighbor on C to an outgoing neighbor. If no such vertex exists, all outside vertices either dominate C or are dominated by C. Strong connectivity then implies there are outside vertices b,a with C→b→a→C. Use a, k−1 consecutive vertices of C, and b to make a cycle of length k+1. Iteration gives the needed cycle. Let x be the omitted vertex. If some vertex of the cycle beats x, start the cyclic order there and prepend x, a failed pair. If x beats the entire cycle, end the order at any cycle vertex and append x, again a failed pair. Equality therefore fails for every n>=4, while for the directed triangle each singleton plus its complementary edge concatenates in both orders and the empty-sided pairs also concatenate.

The bound is independent of the marked root and holds for all possible higher path-cover profiles. It turns any finite target list of gap ratios into a finite tournament search rather than a need to analyze indefinitely large hidden modules. It does not claim that the remaining unbounded-ratio branches have a small set of possible counts or settle Chan–Pak.
