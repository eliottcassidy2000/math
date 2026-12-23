# All dominant triples, including every (3,r,s), have additive Helly price (pass 123)

Directory 000062: operational technology excluded. Independent continuation of [105-clock threshold](https://github.com/eliottcassidy2000/math/commit/83b42fb2ba7532421f6b67be00874664b4933cab). No numerical search.

For distinct odd primes p<r<s dividing q, if s>p+r−5 then the first radius of a binary word simultaneously near C_p,C_r,C_s but not near their intersection C_prs is exactly

    T=(p+r+s−3)/2.

This includes every triple beginning with 3; the dominant largest prime need not be huge. The coordinate-star construction gives the upper bound.

Suppose t<T and W is within t of each code but not within t of C_prs. Choose B in C_s at distance <=t. By triangle inequality and the quotient majority formula, B's s-period quotient is within floor(2t/s)<=1 of C_p and C_r in that quotient. Indeed 2t<=p+r+s−5<2s. The two-code lower threshold (p+r−2)/2 is at least3, so B is within one quotient edit of the common subcode. Complement per common prs-block to make the common baseline zero. B cannot be the baseline and is exactly one black s-line. Let A be additions off B and D deletions, A+D<=t. Set delta=wt(W)−t>0. Then

    delta=s−D+A−t >= s+2A−2t >= 2A−p−r+5.

For the r-direction let u be the number of positive-majority lines, h<=u the number of those containing a surviving original point of B, and A_r<=A the additions in those lines. The saving over the zero word is exactly 2A_r+2h−r u. Since nearest C_r must cost <=t,

    2(A−A_r) <= p+r−5 + 2h−ru <= p+r−5−(r−2)u.

At least one such line exists. If u>=2, RHS<=p−r−1<0. Hence u=1, one unique r-majority line.

If it meets the original s-line at a surviving black point (h=1), there are <=(p−3)/2 additions outside it. Any p-line intersects the union of this r-line and the original s-line in at most one point: they have the same fixed p-coordinate. To be a positive p-majority line needs >=(p−1)/2 additions outside, impossible.

If h=0, there are <=(p−5)/2 additions outside the r-majority line. Any p-line has at most two sites in the union of that r-line and the original s-line, as directions are distinct. To be a positive majority requires >=(p−3)/2 additions outside, again impossible.

Thus C_p cannot save even one edit over zero, contradiction. Every step works for q a multiple of prs with arbitrary extra blocks; unrelated blocks do not increase a line's intersection with the named union.

Examples (p,r,s : exact T): 3,5,11:8; 3,7,13:10; 5,7,11:10; 5,11,17:15; 7,11,17:16. The undominated remaining triples are constrained by s<=p+r−5; the argument does not settle those.

## Cross-links
- [Axis gcd gap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/axis-gcd-gap-and-reciprocal-collision-sieve.md): extract one lattice scale before spending the residual budget.
- [Common-shift Pollock capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-shift-ternary-pollock-capacity.md): shared residue offset changes the capacity, rather than independent summand counts.
- [Anchored Paley first moment](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-paley-first-moment-reads-five-branch-types.md): anchoring one line makes hidden categories distinguishable.
This is the geometric budget counterpart of Gauss's isothermal staircase: the largest prime enters a regime with exactly one exception in the quotient, and then another axis forces the missing price. No arithmetic prime-distribution conclusion is claimed.
