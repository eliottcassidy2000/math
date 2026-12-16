# The Fermat factor 641 separates a five-return from a lift

## The clock

The [aliquot 41 clock](https://github.com/eliottcassidy2000/math/blob/fc186761c9bdc7f67f63381d3aa234d507f719af/research/collatz-aliquot-pairs-lateral-port-and-aliquot-41-clock.md) identifies order five for the shifted 110 multiplier A=9/8 mod 41. Factor its numerator rather than using an unmarked order count:
`(9^5−8^5)/(9−8)=26281=41·641`.
Both primes therefore have A of order 5. And 641 is the classical factor of 2^32+1: 641=5·2^7+1=5^4+2^4 implies 1=5^4·2^28=−2^32 mod 641. Thus 2 has exact order 64 mod 641. (Primality of 641 is trial division through 25.) This is a particular factor of F_5, not a new Fermat-prime census.

At 41, A=37=2^12 and doubling has order 20. At 641, A=562 and its order-5 subgroup intersects the doubling subgroup only in 1. Consequently the two phase reads, doubling and fast-pair multiplication, generate 20 addresses mod 41, 320 mod 641, and 1600 jointly: doubling has joint order lcm(20,64)=320, and a common power with A must be the identity mod 641 and therefore have exponent on A divisible by 5. These comparison operations are on marked nonzero addresses, not on arbitrary physical Collatz paths.

## Translate the five-return into a Pascal stencil and lift it

In a staggered Pascal difference chart let S act on a cyclic row of length N by shifting one step and let D=I+S. This is a specified finite linear model. Mod 2 it is the usual staggered parity stencil, but over these odd primes it must not be substituted for absolute differences. Equivalently for the oriented difference S−I on an even periodic row, alternating sign conjugation replaces D by −D, so a five-return in this chart corresponds to an anti-return for that operator.

For N=ord_p(2), a geometric mode S=x returns after five stencil steps iff x^N=1 and (1+x)^5=1. The spectral parameter x=1/8 comes from the marked 9/8 identity; the other modes must still be checked. Starting with the five possibilities y=A^j for 1+x:
```
 p   N     y values                    (y−1)^N values
 41  20    1,37,16,18,10               0,1,40,40,1
 641 64    1,562,472,531,357            0,1,79,110,562
```
Hence the fixed dimensions are 2 mod 41 (x=36 and 9, shift periods 20 and 4) but only 1 mod 641 (x=561, shift period 64). In particular every nonzero five-returning row in the width-64 chart has full shift period.

The unique lifts of the eligible x roots modulo p² and the corresponding stencil defect are:
```
 p    x mod p    x mod p²     ((1+x)^5−1)/p mod p
 41    9          378          4
 41   36          487          1
 641 561       160170        163
```
To reproduce the table, for each x0 test x=x0+p j for j=0,…,p−1 against x^N=1 mod p² and then raise 1+x to the fifth power there. The nonzero defect values prove exact valuation one for all further Hensel lifts. Both p∤N and N|(p−1), hence all N shift roots lift and form a Vandermonde basis over Z/p^r: each pair of distinct lifted roots differs by a unit. Modes that weren't fixed mod p have a unit defect; each eligible mode has defect p times a unit. Thus for every r≥2 the entire five-return kernel is in p^(r−1) times the row module and has size p² (at 41) or p (at 641). In particular no nonzero return mod p is the reduction of a return mod p². This is a failure of lifting, not a failure to find a basis or a report budget.

This gives the original 41 observation a precise sibling at 641 and an independent lift test for Gilbreath-inspired linear models. The paired aliquot weights, rotated Collatz arms and first-spill exclusions retain different data: a weighted success count, a genuine named meeting, and a real-height condition, respectively. None can be deduced from this stencil return, and it makes no claim about the row at actual consecutive primes. The next test is what changes when the periodic width is allowed to grow with p-adic precision (the unit-root diagonalization above uses fixed width prime to p).
