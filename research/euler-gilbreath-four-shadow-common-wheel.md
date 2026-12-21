# Four matching shadows and a common wheel phase

Extend the [four-shadow trade](https://github.com/eliottcassidy2000/math/blob/b1083623c56eaea99160147c304e5532244dc7a1/research/euler-gilbreath-four-shadow-eight-site-trade.md) by [Hadamard's common-phase test](https://github.com/eliottcassidy2000/math/blob/f2291418e656ff47d53647bfb32135faa778b5a3/research/hadamard-gilbreath-three-shadow-integral-trades.md).

Use the same marked row labels (-2,1,0,4,3) and (-2,0,3,1,4), with b_i=i-a_i for i=1,...,5. The four histograms a,b,a+b,a+2b agree. Choose slope 4 in half-offset units, giving the prime offsets A=(0,14,20,36,42) and B=(0,12,26,30,44). Actual windows:

    9887,9901,9907,9923,9929
    1601477,1601489,1601503,1601507,1601521

The starts differ by 53×30030; they agree modulo 2·3·5·7·11·13. Every integer in each interval was checked by trial division through its square root. The third half-difference rows are (1,0) and (4,0), so the four shadows plus starting phase miss the parity bit. This does not match individual site residues or give two literally binary rows.

## Conditional extension to arbitrary finite wheels

The union of the two offset sets has nine elements. For primes 2,3,5,7 the common allowed start-phase counts are 1,1,1,2; every prime at least 11 allows two or more phases by the union's size. Fix arbitrary finite wheel primes or powers, and choose a common safe phase by CRT. For each omitted offset in each pattern, use a distinct fresh guard prime larger than the span to make that site composite. CRT extends the wheel phase separately for each pattern. The desired prime forms are admissible on each progression: at primes dividing the modulus none is identically zero, and away from the modulus the change of variable permutes residue classes. Dickson's conjecture gives infinitely many realizations of each pattern, without further dilation, so no fixed starting-phase wheel can remove this parity ambiguity under Dickson. The explicit modulus-30030 pair above is unconditional.
