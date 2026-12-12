# The carousel successor has degree n−2 in its own odd residue characteristic

This is the nonsemisimple companion to [Hardy's binary successor decoder](./hardy_optimal_carousel_successor_polynomial_and_coherent_odd_covers_20261212.md) and refines the [characteristic-three group-algebra calculation](./riemann_collatz_27_three_cubes_tournament_group_algebra_20261212.md).

Let n=p^m for an odd prime p and m≥1. Let S be the shift on the cyclic carrier, A=S+S²+⋯+S^((n−1)/2) the same binary carousel matrix now read over F_p, J the all-ones matrix, and a=I+2A. **The unique polynomial of degree <n recovering S from a is**

    S = I + 4 sum_{j=1}^{n−2} (−1)^j j a^j.

In particular the exact minimal degree of a polynomial in A recovering S is n−2. For ternary n=27 it is 25, the same numerical answer as characteristic two, but the mechanism is a single nilpotent block rather than the characteristic-two spectral calculation.

## Proof

Work in the shift algebra F_p[u]/(u^n), where u=S−I. Distinct shifts have disjoint first-row support, so this presentation is faithful. The constant term of a in the u-chart is 1+2·(n−1)/2=n=0; its linear coefficient is 2·(n−1)(n+1)/8=−1/4 in the field. Thus the powers of a through n−1 form a triangular basis and the minimum-degree question is unambiguous. Also J=u^(n−1) by dividing S^n−1=(S−1)^n by S−1 in the polynomial ring. Since n−1 is a multiple of p−1, the leading coefficient of a raised to n−1 is 1. Hence J=a^(n−1).

Set H=S^((n+1)/2), so H²=S. At the level of the actual binary arcs there is an interval partition: the shifts in A and HA cover all powers of S except H, giving A(1+H)=J−H. Therefore
    H = (1−a+2J)/(1+a) = (1−a)/(1+a)+2J .
Here aJ=0, and J²=0 in this characteristic. Squaring gives S=(1−a)²/(1+a)²+4J. The rational term is 1−4a/(1+a)², with coefficient 4(−1)^j j at degree j≥1. Its coefficient at j=n−1 is −4, precisely canceled by 4J, leaving a nonzero coefficient at j=n−2 because p is odd. This proves both formula and sharpness. The scalar-mode correction that would be easy to drop is exactly what reduces the degree by one.

## Examples and scope

At n=3 the formula is S=I−4a, which equals A over F3. At n=5 it reads S=I−4a+8a²−12a³ over F5. This construction has one nilpotent parameter even though the shifts themselves are invertible permutations. Cubing an ordinary matrix is still not the same as applying the linear Frobenius operator to the whole algebra. The formula is for cyclic carousel structure, not arbitrary A000568 classes, and nothing here equates the cyclic clock with Paley's finite-field clock.

Archive routes: the ordinary/digit clock split (residue characteristic changes the algebra), the Moore carousel's two half-intervals (the partition missing precisely the square-root shift), and the ternary Frobenius ladder (use the nilpotent augmentation variable rather than diagonalizing).
