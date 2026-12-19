# Six marked reads repair the old three-site resonances; equal weights split at every depth

Extend [Shannon's four-read calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/85b6eec2df52d37fd627ad846735c7f2d649f3ee/research/moonshine-three-site-four-read-exact-smith.md). On the weighted three-site path let A=a² and B=b² be the squared edges, and let T add the commuting adjacency operators on q axes. At the marked product endpoint let M_j=(v,T^j v). This concerns the finite Hankel form of the walk, not a VOA identification.

**Six-read theorem.** Take Hankel indices 0,...,5. Suppose p>5, p divides q, and p does not divide A. Put t=v_p(q) and x=B/A in the residue field. After the unit slot, all five valuations are t except possibly one. An extra depth occurs exactly at a zero of one of two mutually exclusive cubics:
```
E(x)=2x³-12x²+25x-16,
O(x)=20x³-90x²+133x-64.
```
At the two old four-read resonances x=2 and x=4/3 there is no extra depth at six reads. Thus a bad truncated principal block need not indicate a lasting defect of the larger marked span.

## Remove the unit before reading the q factor

All positive moments are divisible by q; their integer polynomial in q has linear coefficient the respective one-axis cumulant, by the set-partition moment identity. Odd moments vanish. Split off the unit at index 0 by simultaneous integral row and column operations. The remaining block M_(i+j)-M_i M_j is divisible by q, and after that common factor its reduction is the cumulant matrix. This avoids any use of a resonant nonunit diagonal as a pivot.

For s=1+x, the even one-axis cumulants through order ten, after stripping A^j from order 2j, are
```
1, s-3, s²-15s+30, s³-63s²+420s-630,
s⁴-255s³+4410s²-18900s+22680.
```
The recurrence follows from the one-axis even moments A(A+B)^(j-1). Rescale rows and columns by powers of a, a unit, to use these normalized entries. The even subblock uses indices 2,4 and has determinant -18E(x); the odd subblock uses 1,3,5 and has determinant -540O(x). A singular even block has rank one, since its initial diagonal vanishes only at x=2, where the off-diagonal is -6. The odd block has rank at least two: its first pivot is one and the next Schur diagonal is 3(4-3x); at its sole zero the Schur off-diagonal is 20. Thus each can lose at most one direction.

For disjointness put Q=10x²-39x+32. Then O-10E=3Q and 5(10E-2xQ)+21Q=111x-128. A common root would satisfy 111x=128 and Q(x)=0; substitution after clearing denominators gives 4000=0. At p=37 the linear equation itself is impossible. For p>5 neither possibility occurs. At x=2 both cubics equal 2, and at x=4/3 both equal 20/27. This proves the repair at those two old resonances. Any extra depth must use the actual p-adic determinant of the normalized block to measure its size, not just its residue polynomial.

## Equal weights at every depth

If A=B, the one-axis endpoint spectral law has mass 1/2 at zero and 1/4 at each of ±sqrt(2A). The sum law is that of sqrt(A/2) times X, a sum of n=2q fair signs. For 0<=j<=n the monic orthogonal norm is
```
h_j = (A/2)^j · j! · n(n-1)...(n-j+1).
```
To prove it, use F(z,X)=(1+z)^((n+X)/2)(1-z)^((n-X)/2). Independence gives E[F(z,X)F(w,X)]=(1+zw)^n. Its jth coefficient times j! is monic in X, giving the norm. From (1-z²)F_z=(X-nz)F the rescaled monic recurrence is P_(j+1)=Y P_j-(A/2)j(n-j+1)P_(j-1), starting at 1,Y. The coefficients are integral because n is even and j(n-j+1) is always even. Thus the power basis changes by a unit lower-triangular integer matrix, and the norms give the exact integrally split Hankel entries. Past index n use the monic annihilator at index n+1 and its multiples to get zero slots. Sort valuations at each prime for the Smith law.

This is a new finite example of the difference between partial and full marked data, parallel to [the ramified Y555 return slots](https://github.com/eliottcassidy2000/math/blob/d285dfc6bc38a40a03701e1caf0a87dbaacc7306/research/y555-ramified-return-full-six-slot-smith-law.md) and [the wired hexagon](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md). In the equal-weight case one basis works at all depths, not just one resonance chart.
