# Even after changing side or parity, the next optimal triangular refinement is cubic

[Heraclitus's marked refinement CRT](https://github.com/eliottcassidy2000/math/blob/3047eabbfafb43216d0c5c26d738bd8fdf8db74b/research/heraclitus-triangular-optimal-quotient-refinement-crt.md) gives cubic spacing on one side and a quadratic lower bound when reflections and parity changes are allowed. The exact CRT arithmetic upgrades the latter to **cubic in every case**, and gives the eventual first compatible deeper optimum. This is for maps preserving both named generators between the sharp finite local models, not arbitrary models or abstract isomorphisms.

Write m=h+c, N=(3h²+δ²)/4 and L=h+4 (even) or h+6 (odd). A target depth has height h', rotation m'=h'+c' and depth h'+4 or h'+6 according to its parity.

## Odd source

Odd-to-even is impossible by the inherited lattice test. Put (P=(h²+3)/4) and (M=m/\gcd(m,6)). In the reflected target write (h'=-h+2Pk). The rotation congruence becomes (12k\equiv-12\pmod{2m}), since (h=m-3) and m is even. Thus (k\equiv-1\pmod M), and for large h the earliest deeper compatible height is
```
 h' = −h + 2P(M−1).
```
It precedes the same-side height h+2PM. This gives leading depth ratio (1/(2\gcd(m,6))) after dividing by L³.

## Even source

Put (e=\gcd((h-2)/2,2)) and (P=N/e), so e=1 if h≡0 mod 4 and e=2 otherwise. If 7 divides m, **no reflected or odd target is possible**, and the next height is h+2Pm/7. If 7 does not divide m, the reflected even target has
```
 7k = a m + 4e,    h' = −h+2Pk,
```
where a is the unique member of {1,…,6} for which the right hand side is divisible by 7. Indeed (4N\equiv7\pmod m) and the reflected rotation condition is (2Pk\equiv2\pmod m). This target precedes the original-side target h+2Pm for large h.

Odd targets are possible only for e=1. The inherited lattice test then writes their heights as (h'=\varepsilon(3h/2)+Nk) with k odd and ε=±1. The rotation condition gives
```
 7k = b m − (12+6ε),
```
where b is the unique odd member of {1,3,5,7,9,11,13} making the right hand side divisible by 7. If 7 divides m neither sign works, as neither 6 nor 18 is divisible by 7. Otherwise take the smallest positive k for each sign; the formulas above give it once m>18.

For e=1 and 7 not dividing m, all three candidates can be compared by their distinct leading coefficients: the reflected even target uses coefficient 2a, and odd targets use b, in units (Nm/7). Thus the following table gives the winning route for sufficiently large h:

| m mod 7 | h≡0 mod 4 | h≡2 mod 4 |
|--:|--|--|
|0|same side, even|same side, even|
|1|reflected even (a=3)|reflected even (a=6)|
|2|odd ε=−1 (b=3)|reflected even (a=3)|
|3|reflected even (a=1)|reflected even (a=2)|
|4|odd ε=+1 (b=1)|reflected even (a=5)|
|5|reflected even (a=2)|reflected even (a=4)|
|6|odd ε=−1 (b=1)|reflected even (a=1)|

These are first *deeper* targets: in each congruence the least positive representative in the stated range already gives h' of cubic scale, and the previous representative is negative or the original same-side height. Each entry has infinitely many source depths by integer CRT. The full successive-depth ratios now have **liminf 1/12 and limsup 9/14** after normalization by L³. Thus switching side or parity sometimes improves the leading constant, but cannot save a power of depth.

The [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates keeping both residue clocks, [the mixed word test](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md) supplies the exact parities, and [the full-CRT veto budget](https://github.com/eliottcassidy2000/math/blob/5a0de6b97d4fd2e031f6a9bb24bce8b57d2a5ba1/research/weil-gilbreath-nineteen-sites-full-crt-68-bit-optimum.md) illustrates another setting where the separate read margins do not determine whether named data glue. None of these statements gives a finite-table halting compiler.
