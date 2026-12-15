# The cubic jet splits the square-residue pairs left by a singular even read

The [second-slope lag law](https://github.com/eliottcassidy2000/math/blob/3292e7b2d8750b019621445b6e22e01a6d51b773/research/fermat-even-volume-second-slope-repairs-singular-first-slope.md) separates most branches of a symmetric volume read. At p≡1 mod 4 it can leave genuine pairs whose normalized squares are opposite. Those pairs need not be permanently blind. **The same delayed reading splits them two e digits later**, under the following explicit hypotheses.

Use y=(log m)², v_p(y)=2e with e≥1, and write a(y)=A(y)/A(0)=1+b₁y+b₂y²+b₃y³+…. Assume p≥13, p∤d, v_p(b₁)>4e, and b₂,b₃ units. The present normalized volume is y^d a(y) up to a fixed scalar. For delay multiplier r>1 write s=r², and assume s+1 and s²+s+1 are units. The delayed ratio is R(y)=a(sy)/a(y). For distinct quotient branches of one exact present read,
```
v_p(R(y)-R(y')) = v_p(s-1) + 4e    if  y'/p^(2e) != -y/p^(2e) mod p;
v_p(R(y)-R(y')) = v_p(s-1) + 6e    if  y'/p^(2e) == -y/p^(2e) mod p.
```
This compares quotient branches y, not the actual inversion pair m and 1/m, which remains exactly invisible.

## Exact equal-present data are essential

The first case is the second-slope law. In the second case d must be even, since the two normalized residues have the same dth power. Let z=y/p^(2e). The map z↦z^d a(p^(2e)z) has unit derivative and is an isometry on each nonzero residue ball. At −z it differs from its value at z by an error of valuation at least 6e: the linear odd term has valuation >6e by assumption, the cubic term has valuation 6e, and all higher terms have valuation >6e. As −z and z' are in the same branch ball and z' gives the exact present value, it follows that v_p(z'+z)≥6e. Thus y'+y has valuation at least 8e. In particular the quadratic difference is much more divisible than a bare first-digit collision would imply.

Now divide R−1 by s−1. Its numerator before division by the unit a(y) starts
```
b₁y + (s+1)b₂y² + (s²+s+1)b₃y³.
```
For the two opposite square residues the linear difference has valuation >6e, the quadratic difference at least 10e, and the cubic difference has valuation exactly 6e, since the reduced normalized cubes are opposite nonzero units. The tails have valuation above 6e because 2ej−floor(2j/(p−1))≥6e+1 for j≥4 and p≥13, by the coefficient bound in the [first-slope note](https://github.com/eliottcassidy2000/math/blob/682bdb00cd2b6d396cae7f74a7ccd1630ba9bcbf/research/fermat-normalized-volume-power-read-exact-inversion-quotient.md). Replacing the numerator by its quotient by a(y) has no effect at this digit: the numerator is O(p^(4e)) and a(y)−1 is O(p^(4e)). Restoring s−1 proves both precision bounds.

## Eight quotient branches at 17

Take p=17, e=1, d=8, B=946566 in the even cosh/sinh volume family, and r=2. Let l_i be coefficients of log a. The first three are
```
l₁=(2d+3B)/24,
l₂=−d/1440−B/192,
l₃=d/90720+B/2880.
```
Here v₁₇(b₁)=5 and b₂,b₃ are units (b₂=l₂+l₁²/2 and b₃=l₃+l₁l₂+l₁³/6). Choose the present read from z=1. The eight square residues lift to eight quotient branches. The fifth normalized delay digit gives four pairs; the seventh gives all eight branches. I Hensel-lifted all eight residues in the z coordinate modulo 17⁷ and compared all 28 delayed pairs: 24 first differ at valuation 4, and the four antipodal square-residue pairs first differ at valuation 6. Inversion inside each quotient branch is still invisible. This is a sharper local readout law, not a claim about global Berggren parents or Fermat primality.

The older [Petersen sheet-bit distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/face-xor-and-petersen-pentagon-books.md) suggests keeping these two losses separate: the antipodal *square residues* are only a low-precision alias, whereas the inversion *inside* each quotient branch is a genuine symmetry.
