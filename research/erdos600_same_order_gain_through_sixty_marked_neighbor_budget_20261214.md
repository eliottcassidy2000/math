# Erdős #600: the finite edge gap is positive through order 60

**Theorem.** At orders 59 and 60, respectively,
```
F₁(59) ≤ 588 < 602 ≤ F₂(59),
F₁(60) ≤ 615 < 618 ≤ F₂(60).
```
Here F_b(n) is the maximum edge count with one through b triangles on every edge. Together with the [order-58 theorem](https://github.com/eliottcassidy2000/math/blob/b60c9982d15c056a148f2b9e68d5deb2aaa609cb/research/erdos600_same_order_gain_through_fifty_eight_equality_carriers_20261214.md), the strict finite comparison holds for every 4≤n≤60. This is an extremal comparison at the same order, not a claim that every input graph can be upgraded by insertions, or that the unrestricted gap diverges.

## A marked-neighbor upper bound at cap one

Use the [degree-square ledger](https://github.com/eliottcassidy2000/math/blob/31c003e138f985af91507df6c05efdf228c4cb6c/research/erdos600-cap-one-equality-orders-and-schlafli-repair-obstruction.md). Every old edge has exactly one page, so m=3T where T is the number of triangles, and all degrees are even. In both orders, every triangle has degree sum ≤62: the usual bound is n+3, and at order 60 round down to even.

For each vertex v there is a second usable inequality:
```
Σ_{u∈N(v)} d(u) ≤ 2T+d(v).
```
In fact the sum divided by two counts neighbor–triangle incidences. A triangle through v contributes two, a triangle not through v at most one. This gives a bound on what high-degree vertices need from their *actual marked neighbors*, not only on the marginal degree variance.

Write degrees below 20 as 20−2w and degrees above 20 as 20+2h, with positive integer w,h. Neutral degrees are 20. Put D=Σw and E=Σh, so E−D=m−10n. For each high vertex of mark h, the preceding neighbor inequality requires
```
Σ_{low neighbors} w − Σ_{high neighbors} h ≥ 190+19h−T ≥ (209−T)h,
```
the last inequality holding for T≥190. Every high–high edge has its unique page through a low vertex: even with a neutral third vertex the degree sum would be at least 22+22+20=64. At a low vertex of mark w let j be its number of pages with two high vertices. Its number of high neighbors is at most 10−w+j, because it has 10−w page pairs. In the global sum over high vertices, high–high edges subtract at least two units apiece. The contribution credited to each low vertex is therefore at most
```
w(10−w)+(w−2)j ≤ (10−w)[w+max(w−2,0)] ≤ (28/3)w .
```
For the last inequality, w=1 gives 9; for integer w≥2 the quotient by w is 22−2w−20/w, maximized at w=3. Hence
```
(209−T) E ≤ (28/3) D.                                      (1)
```
Independently, the triangle degree-square inequality gives Σd²≤124T, so
```
8D ≤ Σ_v (d(v)−20)(d(v)−22) ≤ 124T−84m+440n.               (2)
```
The first inequality holds because a low mark w contributes 4w(w+1)≥8w, and the other degree contributions are nonnegative. The two bounds charge different things: the first spends low-degree marks at their high neighbors and pays for every high–high page; the second bounds how many marks there are.

### Order 59

The degree-square upper bound and divisibility allow at most 609. For m=609 the right-hand side of (2) is −24, impossible. For m=606,603,600, equations (1)–(2) give respectively
```
m     T    D upper       required by (1)
606   202     13          7(D+16) ≤ (28/3)D
603   201     29          8(D+13) ≤ (28/3)D
600   200     45          9(D+10) ≤ (28/3)D
```
All three are impossible (they would require D≥48, 78, and 270). For m=597,594,591, T≤199 and E>D, so (1) would force 10E≤(28/3)D, again impossible. This proves F₁(59)≤588.

### Order 60

The even triangle bound gives m≤620, hence m≤618 by divisibility. At m=618, T=206 and (2) gives D≤4, while (1) gives 3(D+18)≤(28/3)D, impossible. Thus F₁(60)≤615.

## Two explicit packet witnesses

Use the [27-line double-six carrier and triangle-packet construction](https://github.com/eliottcassidy2000/math/blob/b60c9982d15c056a148f2b9e68d5deb2aaa609cb/research/erdos600_same_order_gain_through_fifty_eight_equality_carriers_20261214.md). Each pair a_i,b_j with i≠j is an edge, and each same-letter-family pair is not an edge. For order 59 enlarge the five fibers a₀,a₁,a₂,b₃,b₄ from size two to size three; for order 60 also enlarge b₅. The enlarged sets induce K_{3,2} and K_{3,3} and no triangle, so the packet ledger 540+10t+2e(S)−3T(S) gives respectively 540+50+12=602 and 540+60+18=618. Within each triangle packet the cap-two templates for sizes 222,322,332,333 are unchanged. The old carrier has exactly one triangle per old edge, so packets neither share edges nor create extra mixed triangles.

The new upper bound is the [marked-endpoint principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/extension-ledger-and-arithmetic-guard-separators.md) in a finite extremal setting: global moments alone leave degree profiles that cannot distribute their required marks to the actual neighbors. No graph census is used at orders 59 or 60.
