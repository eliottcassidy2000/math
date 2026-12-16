# Every live common-residue seed has a quadratic-coordinate tail with linear gaps

The [quadratic-gap band construction](https://github.com/eliottcassidy2000/math/blob/8899e1d5272d8daec82c457cfc378bbdeac17018/research/gilbreath-live-common-residue-endpoints-quadratic-gap-band.md) gives a useful uniform finite-length estimate using the Jacobsthal function. For a **fixed live admissible seed**, a different construction gives one infinite continuation whose nth additional ordinary gap is **O_seed(n)** and whose diameter through n additional points is **O_seed(n²)**. The hidden coordinate here is a square; the gap reads are its first differences. The archive's [divisor symmetry and unit quotients](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/divisor-symmetry-unit-quotient) gives a parallel use of squareclasses to keep a residue permanently out of view.

An admissible sequence means its offset set omits at least one class modulo every prime. This does not mean the sequence itself consists of primes.

## Route once, then use one squareclass at every large prime

Write c=1 or 2 for the common residue modulo 3 of the absolute differences of consecutive positive half-gaps. For c=1 translate the residue labels so that the allowed point classes are 1 and 2. Use the state names

    A=(1,2), B=(2,2), C=(2,1), D=(1,1).

The existing [live endpoint criterion](https://github.com/eliottcassidy2000/math/blob/0efb3ceeaeae8f37370724e7b75b63af330c708f/research/gilbreath-common-residue-end-dichotomy-and-unbounded-wheel-extension.md) lets a live seed reach B via a finite admissible bridge: D first uses a successful smaller exit to A, and the other live states use the all-rising three-state cycle. This bridge is taken only once. Let E be the resulting admissible prefix of m points. For c=2 interchange 1 and 2 throughout.

Choose integers L>0 and b for the quadratic tail P(z)=Lz²+b as follows.

- L is even and is divisible by each odd prime p≤2m+1 except 3.
- For these small odd primes, choose b congruent to an already occupied class of E. Choose its parity likewise. Thus the whole tail introduces no new residue at them.
- For c=1 take L≡1, b≡1 mod 3, so zero and nonzero roots map to point classes 1 and 2 respectively. For c=2 take L≡2, b≡2. These requirements are compatible by CRT. One can take L at most four times the product of the primes from 5 through 2m+1.

At every p>2m+1, the affine squareclass image occupies at most (p+1)/2 classes (one if p divides L). Adding E contributes at most m more classes, and (p+1)/2+m<p for p>2m+1. Thus every such wheel stays open, **simultaneously for the entire infinite tail**, with no future CRT routing. At 3 the tail is contained in the allowed pair. The distinction from a round-by-round residue sieve is that even the full quadratic image leaves more room than the seed can fill.

## The square root executes the sign cycle

Start at a sufficiently large root z≡0 mod 3, so the first tail point P(z) is in class 1 and its half-gap from E is larger than the seed's last half-gap. This sends B to C by the rising rule. Choose z even larger if needed so the next step of size P(z+3)−P(z), which is linear in z, is smaller than the initial quadratic jump from E.

Then repeat the root increments (3,1,3,5), starting from C. The successive states are C→D→A→B→C: zero roots stay zero, after +1 the root is 1 mod 3, after +3 it stays 1, and after +5 it returns to zero. Apart from the initial entrance, the ordinary gaps in one cycle, divided by L, are

    6z+9,  2z+7,  6z+33,  10z+95,

and the first gap of the next cycle is 6z+81, since the base root has increased by 12. This gives fall, rise, rise, fall for the corresponding successive comparisons, with the initial entrance already chosen to give C→D a fall. Equivalently the cycle from A is rise, rise, fall, fall. The named mod-3 transitions on this sign pattern are exactly the common-c rule for absolute half-gap differences. Since the root grows by 12 every four points, the nth root is 3n+O_seed(1). The diameter is 9Ln²+O_seed(n), and the largest gap through n is at most 30Ln+O_seed(1).

For a stand-alone c=1 example take P(z)=4z²+1, begin at z=6, and use the same root steps. The first nine points are 145,325,401,677,1297,1765,1937,2501,3601. Their half-gaps start 90,38,138,310,234,86,282,550; the consecutive absolute differences are all 1 mod 3. Here the squareclass argument applies directly, with no seed or bridge.

The constant depends on the seed, so this does not replace the uniformity of the finite Jacobsthal bound when the seed is part of the input. Every finite prefix is admissible and can be conditionally realized as consecutive primes by Dickson plus [composite guards](https://github.com/eliottcassidy2000/math/blob/568d3833fc6a071767ad7465c5edfe9ecea033cd/research/gilbreath-consecutive-prime-run-translation-and-marked-overlap.md). No single translating integer is asserted to realize the infinite tail; no bound for the first actual prime realization follows.
