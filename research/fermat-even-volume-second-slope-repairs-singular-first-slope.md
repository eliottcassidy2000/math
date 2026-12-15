# The second slope can repair a singular symmetric lag read

The [unit first-slope test](https://github.com/eliottcassidy2000/math/blob/682bdb00cd2b6d396cae7f74a7ccd1630ba9bcbf/research/fermat-normalized-volume-power-read-exact-inversion-quotient.md) gives exact recovery modulo inversion from one delayed read. There is a second sharp regime where the first slope vanishes to high precision but the second slope supplies the read.

Use its notation y=(log m)², e=v_p(log m)≥1, A(y)/A(0)=1+b₁y+b₂y²+…, and R_r(y)=A(r²y)/A(y). Suppose p≥7, p∤d, b₂ is a unit, v_p(b₁)>2e, and r²+1 is a unit. For any two distinct quotient branches of one exact current reading, whose normalized square residues y_i/p^(2e) do not sum to zero mod p, one has exactly
```
v_p(R_r(y₁)−R_r(y₂)) = 4e + v_p(r²−1).
```
In particular when p≡3 mod 4 every pair of distinct quotient branches qualifies: a negative of a nonzero square is not a square. As before the inversion mates are never distinguished. The read now needs **two extra e digits** relative to the first-slope regime, not unlimited precision.

## Proof

Divide the delayed numerator difference A(r²y)−A(y) by r²−1, as in the first-slope note. The linear term is b₁ y and the quadratic term is (r²+1)b₂ y². Distinct quotient branches have v_p(y₁−y₂)=2e, by the same unit derivative on the normalized current-level equation. Their sum has valuation 2e by hypothesis. Consequently the quadratic difference has exact valuation 4e, and the linear difference has higher valuation. For j≥3, the factorial bound from the first-slope note gives valuation at least 2ej−floor(2j/(p−1))≥4e+1. Division by A(y)/A(0) does not alter the leading difference: its value minus one has valuation ≥4e, and the divided numerator itself has valuation ≥4e. Restoring r²−1 proves the formula.

For example p=7,d=3,B=341 gives b₁=(2d+3B)/24 with valuation three, and b₂ has residue one modulo seven. In fact b₂=b₁²/2−d/1440−B/192 by the logarithmic expansions of sinh and cosh. On e=1 there can be three quotient branches, coming from the three nonzero square residues, and r=2 separates them at the fifth normalized digit instead of the third. This is a local branch-recovery statement; no fixed Fermat-prime claim follows.
