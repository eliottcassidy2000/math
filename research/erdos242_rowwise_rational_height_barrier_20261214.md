# Row-wise rational switching does not beat the Erdős–Straus short-bank slope

**Restricted theorem for Erdős #242.** Fix (mge4), an integer window (Kge1), and a prime (p>mK^2). Suppose that for each (1le Yle K), (pmod (mY-1)) can be represented by a nonzero reduced signed rational (arepsilon s/t) of height (max(s,t)le H), with (s,t>0) and (t) invertible modulo (mY-1). The rational is allowed to change arbitrarily from row to row and with (K,p).

Let (R=lfloor2H/(m-1)floor), (B=R^2(H+1)), and (T=min(B,K)). The number of unordered Type II solutions with smaller scaled denominator (Yle K) is at most
```
K + floor(K/m) + sum_{1 <= Y <= T} tau(Y).
```
More precisely, each row **above** (B) has at most (1+1_{mmid Y}) solutions. The bound is (K+lfloor K/mfloor+O_m(H^3log(2H))). In particular the maximum asymptotic slope is (1+1/m) even with arbitrary rational switching and growing height (H=o((K/log K)^{1/3})). For (m=4) this is **5/4**. No hypothesis has been proved for general primes, and the Erdős–Straus conjecture is not settled.

## The rays are disjoint on each row

Use [Jiang’s Type II parametrization, section 6](https://arxiv.org/html/2609.09204v1#S6) and the [fixed-rational square-divisor classification](https://github.com/eliottcassidy2000/each-problem/blob/d8239f57f0f6e857152efc75a0a60d48b1b4bf89/erdos-242/short-type-ii-rational-bank-square-divisor-rays.md). Write (Y=ach), (gcd(a,c)=1). The rational congruence gives the integral equation
```
ta + εsc = j(mach-1).
```
For (j=0), necessarily (arepsilon=-1) and ((a,c)=(s,t)), giving at most the one contribution (1_{stmid Y}).

For (j
e0), (|j|le R) and at least one of (ah,ch) is at most (R): divide the equation by (Y), use (m-1/Yge m-1), and bound the two terms (t/(ch),s/(ah)). If (ahle R), solve
```
c(jmah-εs) = ta+j.
```
A nonzero coefficient gives (cle HR+R) and hence (Yle B). If it vanishes, both sides vanish, so (j=-ta), (arepsilon=-1), (s=mt a^2h), and (t=1) by coprimality. The symmetric (chle R) branch gives the same result with the rational inverted. Thus above the cutoff the only nonzero-(j) case is (-mQ) or (-1/(mQ)), with rays indexed by (d^2mid Q):
```
Y = (Q/d)c,   gcd(c,d)=1.
```

For a prime power (q^eVert Q), put (v=v_q(Y)) and (k=v_q(d)). If (k=0), the requirement is (vge e). If (k>0), coprimality forces (v=e-k). Therefore the unique possible (k) is (max(0,e-v)), and it exists exactly when (vgelceil e/2ceil). The square-divisor rays **partition** the multiples of (Q/u), with (u=prod_{q^eVert Q}q^{lfloor e/2floor}); they do not pile up on a single row. The row count from all stable terms in the active case is exactly
```
1_{mQ divides Y} + 1_{Q/u divides Y},
```
which is bounded by (1+1_{mmid Y}). This local domination is why stitching arbitrary rational residues cannot improve the slope, even without a compatibility or consensus argument.

For small rows, Jiang’s divisor bound is pointwise: for each (amid Y), the actual (p) uniquely determines (1le cle Y/a) in a residue class modulo (mY-1). Hence at most (	au(Y)) solutions. The same rational (-m) on every row already gives the baseline (K+lfloor K/mfloor): the nonzero ray has (a=h=1,c=Y) and the zero ray appears when (mmid Y). Dirichlet supplies primes (p>mK^2) in that admissible progression.

## Why the height cutoff is genuinely cubic as a rowwise statement

Fix (m) and let (a) grow. Set (s=ma-1), (t=ma-2), (c=ta+1), (Y=ac). This is a **positive** rational with (j=1), (H=ma-1), and (Ysim H^3/m^2). The identity is (ta+sc=mac-1). We have (gcd(a,c)=gcd(t,s)=1) and (gcd(st,mY-1)=1): reduce the latter modulus modulo (t) and modulo (s), obtaining (s) and (ta), respectively. Dirichlet gives the desired prime for this individual row. This shows that no uniform (o(H^3)) cutoff eliminates every nonresonant row. It does **not** show the same extremum under a bound on the rational height of all the other rows.

Example: (m=4,a=3,s/t=11/10,Y=93,p=35951), with denominators (9012,3343443,3347900924).

## A separate compatibility consequence for fixed height

Join rows when their moduli share a divisor exceeding (2H^2). Any two adjacent signed rationals agree: the common divisor divides the cross-determinant, whose absolute value is at most (2H^2). Choose an anchor prime (ell_0>2H^2) not dividing (m). Every row with a divisor (d) in ((2H^2,K/ell_0]) connects to an anchor row: the congruence (mY'-1equiv0modoperatorname{lcm}(d,ell_0)) has a positive solution (Y'le K). All anchor rows agree. For fixed (H,m), a modulus exceeding (2H^2) and made of primes (le2H^2) has a first divisor crossing (2H^2), of size at most (4H^4). So for large (K) the rows not accounted for have a prime factor (>K/ell_0) times a cofactor at most (mell_0), or bounded modulus. The prime counting bound gives (O_{m,H}(K/log K)) exceptional rows.

The order of this error cannot generally be reduced: primes (ellin(K,mK-1]) with (ellequiv-1mod m) are isolated row moduli. A second multiple in the window would have multiplier at least (m+1). Give these rows (-1) and all other rows (-m); CRT and Dirichlet realize the bank. The prime number theorem in arithmetic progressions gives (asymp_m K/log K) such rows. This compatibility statement is independent of, and weaker for counting than, the pointwise ray domination.

## Archive transfers and next gap

- [March divisor/totient telescopes](https://github.com/eliottcassidy2000/math/blob/8e1cf562ee7dc022c6e058da3f32d7ce0aeb2d06/05-knowledge/results/new_telescopes_s90cq.out): separate prime-power local behavior from an aggregate sum. Their numerical prime-run patterns do not bound Type II multiplicity.
- [July composite-modulus runner kernel](https://github.com/eliottcassidy2000/math/blob/cbf0c53a6ce1591ab8f3bc93cc00592c7d3dd834/07-reflections/the-coprime-reduction-shrinks-route-b-to-a-handful-of-runners-kps-S127.md): the actual gcd mark is what removes a branch; here it uniquely decides whether a prime can enter the square divisor.
- [October padding complex](https://github.com/eliottcassidy2000/math/blob/ec3a6fc942b0e4479f8fe6f518e5ec27dad74c11/05-knowledge/results/tournament_padding_complex_20261019/PADDING_COMPLEX.md): a marked witness can make a dimension identity canonical. Here the total totient sum is replaced by an actual unique (d) on each covered row; tournament parity itself does not transfer.

Next: determine what a globally consistent high-height palette can do on the exceptional row layer, or handle primes having no low-height representative for most moduli. Neither follows from a fixed-residue argument.
