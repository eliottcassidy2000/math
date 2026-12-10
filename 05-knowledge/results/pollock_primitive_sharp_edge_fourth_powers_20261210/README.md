# Fourth powers classify the primitive sharp Pollock edges

2026-12-10. This resolves the integrality and primitivity of the exact
[rigid edge family](../pollock_shell_edge_rigidity_and_restricted_frobenius_banks_20261210.md)
in **every** fixed offset-sum layer s, without assuming all of its members
are dilations of the s=1 family.

Let s>0 and let z>s be integers. The rigid edge (j=0 in the preceding note) has
```
u = 3(z²−s²)/(2s),    w = 3u²/(4s),    m=u+w,
(a,b,c) = (m−u, m+(u+s+z)/2, m+(u+s−z)/2).
```
Then abc=m³, and the squared norm minus 3m² equals
4ms+13s²/9−(4s²/9)√(1+3m/s). All legs are positive: u,w>0 and
u+s−z=(z−s)(3(z+s)/(2s)−1)>0. A primitive triple means gcd(a,b,c)=1;
including m in the gcd changes nothing since abc=m³.

**Theorem.** Some primitive point exists in this exact edge family iff each
prime other than 3 occurs in s to an exponent divisible by 4, and the
exponent of 3 is either zero or is 1 mod 4. Equivalently
```
s=d⁴ with 3∤d,   or   s=3d⁴ with arbitrary d≥1.
```
Each admissible s has infinitely many primitive points and all their z are
described below. This does not imply that nonrigid triples at other heights
are imprimitive, or that Pollock's conjectures are solved.

## Local valuation table

For each p dividing s write e=v_p(s), h=v_p(z), and ε=1 if p=3 and 0 otherwise.
At p=2 the table also applies with e=0. The conditions are independent;
Chinese remaindering chooses z, and size z>s is then no restriction.

| Prime | Integrality condition | Exponent in gcd(a,b,c) |
|---|---|---|
| Odd p dividing s | h≥max(0,ceil(3(e−ε)/4)) | e if h≥e, and 4h−3e+3ε if h<e |
| 2, 0≤e≤3 | h=e | e |
| 2, e≥4 | h≥ceil((3e+4)/4) | e if h=e; e−4 if h>e; 4h−3e−4 if h<e |

Primes not dividing s never divide the gcd, since s is the sum of offsets
and the gcd divides m. For odd p with h<e we have v_p(u)=ε+2h−e
and v_p(w)=3ε+4h−3e. The second exponent is no greater than
v_p(u), h, or e. Since odd p allows division by 2, the gcd of the
offsets together with m is measured by the minimum of v_p(u), v_p(w), h,e.
This is v_p(w) for h<e, and is exactly e for h≥e, where both u,w have
valuation at least e. The nonnegative exponent condition for w includes
integrality of u.

At 2, integral w requires v_2(u)≥ceil((e+2)/2), which in particular makes u
even; the half-offset formulas also require z≡s mod 2. For h=e, the two odd
squares after removing 2^(2e) differ by a multiple of 8, so v_2(u)≥e+2.
The half-offsets then have minimum valuation exactly e (the normalized
half-offsets differ by an odd number). For h>e, v_2(u)=e−1,
v_2(w)=e−4, and both half-offsets have valuation e−2 whenever this case is
integral. Thus h>e is allowed exactly for e≥4. For h<e, v_2(u)=2h−e−1,
v_2(w)=4h−3e−4, and each half-offset has valuation 2h−e−2, strictly larger
than v_2(w). This case is integral precisely when h≥ceil((3e+4)/4);
it forces h≥1, so parity then holds automatically. This gives the table.

Setting the gcd exponents to zero forces h=3(e−ε)/4 at the odd prime factors
of s. At 2, the primitive rules are: z odd when e=0; h>4 when e=4; and
h=3e/4+1 when e is a positive multiple of 4 larger than 4. No other positive
e works. Conversely all these finite conditions can be enforced by a single
arithmetic progression of z (fix a unit digit for each exact valuation).
The admissible s criterion and infinitude follow.

For example, s=3 admits m=24 with legs (16,32,27); s=16 admits m=315
with legs (243,375,343); s=48 admits m=105 with legs (49,189,125).
None is just a scaling of a smallest-layer triple. The fourth power arises
because taking z through the edge equations squares it twice before measuring
the smallest leg: away from 2 and 3 the decisive valuation is 4h−3e.

[Exact replay](replay.js) compares the local rules with literal integrality
and gcd calculations.
