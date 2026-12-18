# The actual seeds 144 and 1440: exact signed join, phase read, and square exit

The seminar has used 144 and 1440 as [test horizons](https://github.com/eliottcassidy2000/math/blob/9c2bd54bda65a6b748e81ac2877dbdd14e8dc2f0/research/hardy-collatz-144-1440-fifth-split-rank-fence.md), [gaps between odd starts](https://github.com/eliottcassidy2000/math/blob/4c2ee19a3ba6699754b1c0b9a204d6ec1376c7f6/research/collatz-144-1440-shortest-joins-square-sum-exit-test.md), and physical moduli. Here use the two integers **as the actual seeds** and build their full affine continuation.

## An exact reflected affine join

Use sign s=±1, with the ordinary odd step 3x+s and even step x/2. The odd-to-odd word (2,1,1) sends x to (27x+29s)/16, and the word (3) sends y to (3y+s)/8. Equality is equivalent to y=9(x+s)/2, with x≡9s mod 32 to realize the exact first word. For t≥0, the first displayed positive representatives on the two rails are:

    + : starts 144+512t and 1440+4608t, first common odd site 17+54t.
    − : starts 368+512t and 3168+4608t, first common odd site 37+54t.

Indeed the first seed equals 16x, the other 32y, so B=9A+144s: the two rails translate by +144 and −144, not by tenfold dilation. Their first common ordinary site is twice the common odd site, at ordinary steps 10 and 8, respectively. To certify firstness rather than only a common terminal, write each prefix as a+bt, including every even state, and solve the affine equality for each ordered pair of positions. The only nonnegative integer solutions on both rails are the indicated even meeting and the following odd meeting, each for every t. In particular the coefficient 9 is the difference of two odd-step counts; the extra factor 5 in the numerical 1440 does not scale the dynamics.

## What the two moduli actually retain

For the raw first seed A on either rail, the periods of its residues mod 144 and 1440 as functions of t are 9 and 45. Thus those reads retain **no binary address digit at all**. For the common odd site, the two periods are instead 8 and 80. The first read supplies three binary digits, the second supplies four plus a mod-5 component.

For the plus rail, use the joined site as starting point and the smaller odd source x=9+32t as height fence. Under the shortcut rules, read the low t bits until the coefficient of the remaining parameter is odd. A cylinder has an exact descent certificate when its joined continuation a+bu is strictly below x on the entire half-line u≥0; compare constants and slopes. With three binary digits, exactly 3 of 8 classes descend before a new parity bit is needed. With four, exactly 8 of 16 do (equivalently 40 of the 80 actual residue classes mod 1440). Holding the actual joined coordinate fixed therefore buys real descent certificates, but the factor 5 itself buys none in this test. With six bits there are 38 of 64 certified classes, after at most six further shortcut steps. This does not claim that any of the other classes fails to descend.

    const f=(j,d)=>{
      const M=2n**BigInt(d), t=BigInt(j), x=9n+32n*t, B=32n*M;
      let y=17n+54n*t, a=54n*M, n=0;
      while(true){
        if(y<x&&a<=B)return n;
        if(a&1n)return null;
        if(y&1n){y=(3n*y+1n)/2n;a=3n*a/2n;}else{y/=2n;a/=2n;}
        n++;
      }
    };
    for(const [d,w] of [[3,3],[4,8],[6,38]])
      if(Array.from({length:2**d},(_,j)=>f(j,d)).filter(x=>x!==null).length!==w)throw Error(d);

## Exact next square-exit menu

On plus, a square-sum exit from z=17+54t at odd-to-odd exponent a exists in this family **iff a≡4 or 16 mod 18**. By the [signed square-exit theorem](https://github.com/eliottcassidy2000/math/commit/4beb95933332c48ebd373a46af965ae887bd625e), a must be even. Writing the edge sum as R², its root test is R²≡17+52·2^(−a) mod 27. The nine even exponent classes give square values only at a≡4 (residue 0) and a≡16 (residue 9). The remaining requirements are R even and 2^a R²≡1 mod 2^a+3; for even a the latter is a genuine square condition with roots ±2^(−a/2) modulo the odd denominator, coprime to 27. CRT gives infinitely many actual marked exits for each allowed exponent. The first one in height is *6821→1279*, sum 90², at t=126: a=4 requires R even, 9|R and R≡±5 mod 19, giving least R=90; any other allowed positive a is ≥16, whose numerator 3z+1 must be ≥2^16. On minus the common site is 37≡1 mod 3, and no square-sum edge can start there on that rail.

These are actual affine families, but not cycle segments with both odd starts primitive: the larger odd start is y=9(x+s)/2, always divisible by 3, so it cannot have an incoming accelerated odd predecessor on either rail. The [144 aliquot identity](https://github.com/eliottcassidy2000/math/commit/ae7c073e864d05be74fed85ba0a2bc164e026a6d), [144-wrap Petersen read](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md), and [1440 hidden tournament slot](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/prime_quotient_collatz_branch_code_20261201/README.md) are distinct occurrences; they suggest keeping the marked value and its next usable digit. Here the actual affine transport says exactly which coordinate loses a binary digit and why. This does not resolve Collatz convergence.

## The negative-rail obstruction repairs at the same 1711 as the gap-1440 test

Require one shared bridge with exactly two halvings after z=37+54t. This requires t≡3 mod 4; write t=3+4j to obtain u=149+162j. A three-halving square exit from u satisfies u=(8R²+1)/11, with R even. The two independent odd-modulus requirements are R≡±12 mod 27 (from R²≡63 mod 81) and R≡±2 mod 11. Thus the exact four root classes modulo 594 are 42,174,420,552. The first is t=31: the original ordinary seeds 16240 and 146016 first meet at 3422, then share the odd path **1711→1283→481**, where 1283+481=42². This identifies literally the same marked continuation as [Euclid's gap-1440 join](https://github.com/eliottcassidy2000/abstract-structures/blob/c6cfab2eae7f55d84ca74db5e06ae92ddd9aa6d2/abstract-concepts/collatz-144-1440-shortest-join-one-shared-step-square-exit.md), and the small marked source in [Fermat's 103-digit Pell families](https://github.com/eliottcassidy2000/math/blob/c3b86163bd1db37a73c9691ce54605c39ed5b5dc/research/fermat-collatz-minus-square-mark-two-band-exit-and-three-band-seven-step-pell.md). The incoming assumptions are different: our larger odd seed 4563 is divisible by 3, whereas Euclid's two are primitive. A shared terminal is not proof of the same incoming history.
