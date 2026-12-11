# Stable zero-background front information grows at most as 2^(m/7)

The moving-frame map G(x)=(x OR (x>>1)) XOR (x>>2) turns the zero-background stable reader image into the periodic states of a finite opposite rim. Count temporal columns from a fixed highest occupied source inward; let x_0=1 and x_-1=x_-2=0. Then
```
x_i(t+1) = (x_i(t) OR x_(i-1)(t)) XOR x_(i-2)(t).
```
In any periodic solution, x_1 is identically 1 and x_2 is identically zero. Write “zero” or “one” for an identically constant temporal column.

**Zero-spacing lemma.** After any zero column j>=3, the next zero is at least seven sites farther in. The first zero j=2 can have a gap of five to its successor, but cannot have a gap below five.

Proof. The recurrence at a zero j says its two predecessors coincide. They are nonzero: otherwise a neighboring pair of identically zero columns propagates backwards to x_0=0. Let a=x_(j+1), b=x_(j+3), c=x_(j+4). The first successor evolves by XOR with the nonzero x_(j-1), so a is nonzero. The second successor evolves by OR with a, so it is identically one on a periodic solution. The next two obey b(t+1)=1 XOR a(t) and c(t+1)=1 XOR (c(t) OR b(t)). The column b is nonzero: if a were identically one then its XOR increment x_(j-1) would vanish. The column c is nonzero: otherwise b would be identically one, forcing a=0. This excludes gaps 1–4.

A zero at j+5 forces b=c. Then c(t+1)=1 XOR b(t), so b and a alternate, and x_(j-1) is identically one. By equality of the two predecessors of j, x_(j-2) is also identically one; the update at j-1 forces x_(j-3) to be identically zero. For j>=3 this contradicts the exclusion of a gap of three (or x_0=1 if j-3=0). At j=2 the boundary permits this exception. A zero at j+6 instead forces x_(j+4)=x_(j+5)=c. The two equations for c(t+1) then give 1 XOR (c OR b)=c XOR b, requiring c=b=1 at all times, again impossible because a is nonzero. This also excludes a gap of six from j=2.

**Counting.** Lifting one periodic temporal prefix by one coordinate offers at most one initial value if its immediately preceding column is ever one: that occurrence resets the new column, so two different periodic lifts cannot remain distinct. It offers at most two initial values otherwise. For an occupied m-site prefix with its highest one at the last available source position, the only branching coordinates are thus the successors of zero columns. For m>=4 there are at most 1+floor((m-2)/7) branches along any root-to-leaf path: the first eligible zero is site 2, the next is at least site 7, and subsequent gaps are at least seven. Therefore there are at most 2^(1+floor((m-2)/7)) periodic states with that highest source. For m<=3 there is exactly one per highest source. Summing the bound over all possible highest sources and adding the empty seed gives stable zero-background image size O(2^(m/7)).

This is an all-width bound on the zero-background stable image, not an upper bound for arbitrary nonzero backgrounds. The [finite-width result](euclid_rule30_front_bank_consecutive_widths_20261211.md) identifies the two through width 9. The mechanism measures retention of phase, rather than merely measuring the location of the highest source.
