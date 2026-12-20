# The split-extension tournament can forget the entire descent mark

[Riemann's root-free cubic-extension read](https://github.com/eliottcassidy2000/abstract-structures/blob/aa3a6aee56b0bc48cb7ffb814ee255de5cad4764/abstract-concepts/elliptic-triangle-trace-root-free-cubic-extension.md) combines the base trace square with the signed trace over F_(p³). We can classify when the second read alone can have an integer collision, and exhibit a failure of the *entire unmarked tournament*, not only the scalar trace.

## When a cubic trace read can collide

For a good prime p, write a=a_p. The extension trace is a_3=a³−3pa. Distinct integers a,b give the same a_3 only if
```
a²+ab+b²=3p.
```
Mod 3 gives a≡b. Put a=b+3k to get p=b²+3bk+3k², hence p≡0 or 1 modulo 3. In particular for p≡2 mod 3 the signed cubic-extension trace alone identifies the base trace, whether or not the cubic splits over the base. For p≡1 mod 3 each collision is a triple of roots a,b,−a−b of the same cubic equation. For a root-free Weierstrass cubic the group has odd order, so the base trace is odd. If two odd traces collide, the third trace is even and incompatible with that root-free condition.

For p≥5 the two signed extension traces at degrees 3 and 5 always separate these odd candidates. Under the collision equation, the difference of the fifth traces divided by a−b reduces to −p²−ab(a+b)². If this were zero, a+b would be a nonzero even integer whose square divides the odd number p², impossible. In contrast *no number of signed extension trace reads at degrees divisible by 3* can repair a collision: they are all obtained from the same initial cubic trace and the same determinant p³ by the same recurrence. The fifth-degree observation is an alternative in models that can read a signed trace without rational roots.

## Entire Paley boards that agree after forgetting descent

Over F_7, take y²=x³+2 and y²=x³+4. Direct counting gives base traces −1 and +5. Both cubics are root-free in F_7, both split in F_343, and both cubic-extension traces are 20. But the agreement is stronger than a count. There is u∈F_343 with u⁶=2 (the group has order 342 and the element 2 has order 3). The change (x,y)↦(u²x,u³y) carries the first curve to the second and sends the marked roots to the marked roots. Since u² is a square, multiplication by u² preserves every Paley arc in the coordinate field. Thus even the complete root-marked tournament over the splitting field is isomorphic after forgetting the base field descent mark.

It does not preserve the Frobenius action in that frame. If g(x)=u² x and F(x)=x⁷, then Fg=4 gF, since u^12=4 in F_7. The factor 4 rotates the three roots rather than fixing them. This is a concrete model of the difference between a registered comparison and an unmarked geometric isomorphism. It does not prove a rank statement or a global arithmetic gluing theorem.
