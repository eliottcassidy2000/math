# A backedge cone and source pairs give an exact dyadic bit compiler

The [backedge-cone transfer](https://github.com/eliottcassidy2000/math/blob/463f18a5c9346960362fe8d484624eee8b7bb0d8/research/chan-pak-vacancy-polynomial-module-congruence-backedge-cone.md) and the [odd-cycle power-basis expansion](https://github.com/eliottcassidy2000/math/blob/3d68b788071edd21bc461bdbad21e7cb36fb627d/research/euler-chan-pak-vacancy-odd-cycle-cover-expansion.md) give a direct construction of every odd Hamilton-path residue modulo 2^t with O(t²) vertices. In fact the construction starts from either of two five-vertex tournaments, then uses only universal source pairs and the same cone. This is modular coverage, not exact odd-value coverage.

Write V(k) for the vacancy polynomial of a tournament, and H=V(1) for its Hamilton-path count. Work with odd-order tournaments of at least five vertices whose constant term is twice an odd integer. The odd-cycle expansion shows that only even powers occur, and the coefficient of k² is even: it is below the leading degree and every nonempty contributing odd-cycle collection has weight divisible by two. Consequently
```
V(2) ≡ V(0) (mod 8).
```

For even s≥0, add s successive universal sources and then apply the backedge cone. Call this move M_s. It keeps the order odd, and its effect is
```
H_new−H = 2^(s+1) V(2),
V_new(0) = 2H.
```
Indeed sources multiply V(k) by k^s; evaluate the cone formula at 1 and at 0, using evenness at 0. Every move stays in the chosen class. The change has exact valuation s+2 and therefore preserves H mod4.

## Prescribe the next bit without changing earlier bits

After at least one cone, write h for the invariant H mod4. The current constant term divided by two is congruent to h mod4, since it equals the Hamilton count just before the preceding cone (the sources did not change it). Thus each move M_s satisfies
```
(H_new−H)/2^(s+2) ≡ h (mod 4).
```
To flip bit j≥2, preserving all lower bits, take s=j−2 and apply M_s once if j is even. If j is odd, take s=j−3 and apply M_s twice consecutively. In the latter case the two normalized increments are both congruent to h, so their sum is 2h≡2 mod4. Their combined change has exact valuation j. This lets one match a target residue one bit at a time, doing nothing when the bit is already right.

For initial h=1 take the cone of the transitive triple (H=9), and for h=3 take the cone of the directed triangle (H=15). The constant terms of these initial vacancy polynomials are 2 and 6 respectively, as required. The number of vertices added for bit j is at most j when j is even and 2(j−1) when j is odd, so a simple uniform bound for t≥2 is 5+Σ_(j=2)^(t−1)2j=t(t−1)+3. No element of the construction needs prime phases or a forward search for a tournament with the target exact count.

The key carry is the constant term: the cone refreshes it from the previous Hamilton count. A pair of equal moves then buys the odd-position bits that a single move cannot reach. The high bits of the output are not controlled, so the construction does not establish Chan–Pak's eventual exact coverage.
