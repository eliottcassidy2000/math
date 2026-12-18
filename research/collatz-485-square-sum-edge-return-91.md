# The square-sum edge at the four-start Collatz target 485

[Shannon's optimal primitive swap bank](https://github.com/eliottcassidy2000/math/blob/c7b590f155d03b51bb3c91250d7a6e3e3a3738bd/research/collatz-independent-swap-join-cubes-primitive-ternary-budget.md) has four words given by the two orders of (1,19) followed by the two orders of (1,55). Ask for one further condition: the joined target x and its next odd site y must be adjacent in the square-sum graph. The first possible target is still **485**, now with an exact signed return to the archived minus orbit.

## The first three terminal representatives

All four words accept precisely the odd terminal class x=161 mod 162. One nominal word has C=27+9·2+3·2^20+2^21, giving 2^76 x=C mod 81, hence x=80 mod81. Dividing the four changes in C by 81 gives (up to signs) one increment zero mod 3 and one unit mod 3; the class translates through three choices when x is increased by 162. At x=485 the initial sites are all units, so the first two representatives 161 and 323 are not primitive. Even if nonprimitive starts are allowed, their next odd sites are 121 and 485, and neither 282 nor 808 is square.

At 485 the next odd site is 91, and **485+91=24²**. This is a real square-sum edge, not an identification of the two signed dynamics. On the minus rail, 91 continues to 17 and returns to 91 on the [old 11/7 Farey orbit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/farey_collatz_residue_repairs_20261201/README.md): 17,25,37,55,41,61,91. The two earlier representatives obey 161+323=22², while 323+485 is not square. Both sums use the same three target labels; the first is an unused geometric edge, not the required exit. This is the distinction between a square-sum port in the table and a marked edge used by the actual orbit.

## Complete four-halving exit family

Write x+y=t² and 3x+1=16y. Solve for the two labels:

    x=(16t²−1)/19,  y=(3t²+1)/19.

Requiring odd labels and the same swap terminal class gives t even, t≡±5 mod19 and t≡±3 mod27. Equivalently the four root classes are ±24, ±138 mod 1026. Indeed t²=1/16 mod19 and t²=9 mod81, the latter equivalent to t=3v, v=±1 mod9. For every positive root in those classes the odd target is in Shannon's join bank and the exit has exactly four halvings. For *all four starts to be primitive*, keep the further condition x=485 mod486, or t≡±24 mod81 in addition to the mod19 roots and evenness. This gives four signed classes mod3078, with least positive t=24. To see the extra condition, the one active increment above selects a unique safe translation among the three terminal lifts mod486. The two notes have different goals: [shared backward word](https://github.com/eliottcassidy2000/math/blob/bd9b9fb96fa57c457e785c0269d78fe109d36597/research/collatz-join-cubes-shared-backward-word-exact-budget.md) fixes a common incoming continuation; this construction keeps the *outgoing* square-sum edge.

Historical crosswalk: the [odd-square and two-root archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/odd_square_20260921_triangles.md) makes the square-root coordinate explicit; the [22-ray square-sum Collatz test](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-fourteen-odd-22-ray-square-sum-third-vertex-veto.md) likewise distinguishes a genuine orbit edge from other accidental squares among its labels. The 91 attachment supplies an exact connection to the negative ghost cycle but does not synchronize the two rails or prove Collatz convergence.
