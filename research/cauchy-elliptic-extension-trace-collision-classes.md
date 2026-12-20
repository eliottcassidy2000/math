# Which extension degrees can forget an elliptic trace?

[Hadamard's entirely isomorphic cubic-extension Paley boards](https://github.com/eliottcassidy2000/math/blob/e21094b2eabb6449fbe0e4cd377e5cfce8845911/research/hadamard-elliptic-cubic-extension-marked-descent-collision.md) show that a split, root-marked board can forget base descent. On the **scalar signed trace** side there is a complete arithmetic classification at all degrees. In particular the fifth-degree trace alone suffices, as does any degree coprime to six. It need not be a splitting extension, so a root-dependent board cannot be used there automatically.

Fix an odd prime p and two distinct Hasse-range integer base traces a,b. Let a_k,b_k be their degree-k Frobenius traces. Then a_k=b_k iff at least one line of the following test holds:
- **2 divides k:** a=−b.
- **3 divides k:** a²+ab+b²=3p.
- **4 divides k:** a²+b²=4p.
- **6 divides k:** a²−ab+b²=3p.

Thus for odd k divisible by three the collision classes are exactly those of the cubic trace, and for odd k prime to three the map is injective. Higher degrees do not introduce additional collision equations. In particular degree five by itself separates Hadamard's F₇ example (where degree three cannot), if the signed degree-five trace is available. The [root-free two-count construction](https://github.com/eliottcassidy2000/math/blob/fbb913b5ce134ed24904d864e46c1911c86c30ee/research/gauss-elliptic-two-triangle-counts-no-root.md) is one way to read a trace in a nonsplitting extension.

## Proof: roots of unity in a compositum of two quadratics

Choose Frobenius roots α,β of norm p for a,b, respectively. If the k-th traces agree, their two k-th powers have the same sum and product p^k, so after choosing β or its conjugate we have α^k=β^k. Hence ζ=α/β is a root of unity of order dividing k. It lies in the compositum of the two imaginary quadratic fields Q(√(a²−4p)) and Q(√(b²−4p)); Hasse equality is impossible at prime p. This compositum has degree at most four and Galois group of exponent at most two. The only possible root-of-unity orders are 1,2,3,4,6,8,12: φ(order)≤4 eliminates the others apart from 5 and 10, which are excluded by their cyclic degree-four field.

Write ζ=e^(iφ). Taking real parts of α and β and eliminating their common imaginary component yields
\[
a^2+b^2-2\cos(φ)ab=4p\sin^2(φ).
\]
For orders 8 and 12 the irrational coefficient of ab forces ab=0, then a²+b² equals 2p or p, respectively. Neither is a square for odd prime p and ab=0. Order 1 forces a=b, order 2 forces opposite traces, and orders 3,4,6 give the three other displayed equations. Conversely each equation ensures equality at degree 2,3,4,6 respectively: the first three follow directly from a_2=a²−2p, a_3=a³−3pa, a_4=(a²−2p)²−2p²; the last gives a_3=−b_3 and hence a_6=b_6. Equality persists at multiples of that degree since the determinant there is fixed. This proves the test including possible overlaps among its lines.

The distinction is only between what scalar signed extension traces retain or lose. It neither claims a root-marked isomorphism for all such collisions nor proves rank equality. The [descent atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) supplies the neighboring lesson: forgetting a marked base action can hide more than comparing the unsigned diagrams suggests.
