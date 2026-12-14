# Cubic prime-power fiber histograms and the second-moment transition

Extends [the collision-pair formula](https://github.com/eliottcassidy2000/math/blob/6e841f7194ed667b44e1a62fd5c34f49f377dc7a/research/gilbreath-cubic-wheel-exact-prime-power-collision-count.md) and [the dyadic named sheets](https://github.com/eliottcassidy2000/math/blob/d14ac982237fe3d32443f63a16c91eff55ab32b3/research/gilbreath_cubic_dyadic_critical_sheets_exact_20261214.md).

Let N_e(y) be the number of preimages modulo p^e and T_r(e)=sum_y N_e(y)^r. For x³+Ax+B at p>=5 with A a unit, put chi=(−3/p) and let d=0 or 2 count the critical points mod p. The level-one counts of fibers of sizes 0,1,2,3 are respectively (p−chi)/3, (p+chi−d)/2, d, and (p−chi−3d)/6. Use [the cubic image formula](https://github.com/eliottcassidy2000/math/blob/cdc20614b380cea65454bdc5bf33790e092bc906/research/hadamard_gilbreath_cubic_wheel_exact_fibers_20261214.md), the d critical fibers (one double and one simple point), and total mass p. All sizes other than 2 persist uniformly over each target's p^(e−1) lifts. The Pascal cubic x²(x+1) at p=3 has one empty, one simple, and one double level-one fiber, with the same critical law below.

## Exact histogram on a critical disk

The simple branch contributes 1 to every lift. At a p-adic critical point c, the other branch is h²(3c+h), with 3c a unit at the good odd primes. At p=3 in the Pascal cubic use h²(1+h). In either case h->h sqrt(1+h/u) on p Z_p (u the unit coefficient) is a bijective isometry: its difference from the identity is a contraction on this disk. The marked local map thus has the ordinary square histogram up to multiplication by a unit.

There is one center fiber of size 1+p^floor(e/2). Each integer s with 1<=s<e/2 contributes (p−1)p^(e−2s−1)/2 targets of size 1+2p^s; all other targets in this disk have size 1. Indeed a nonzero translated target must have even valuation 2s and square unit, and its two unit roots each leave p^s free high source digits. At the center h must be divisible by p^ceil(e/2). The odd-depth largest split fiber is 1+2p^((e−1)/2) for e>=3; the even-depth one is 1+p^(e/2). For p=7,e=2, the split x³+x has 14 empty, 33 simple and 2 size-eight fibers, while x³+3x has 14 empty, 28 simple and 7 size-three fibers. Their ordered triple counts are 1057 and 217.

## Bulk, critical, and center-dominated moments

Moment one is p^e. In the split cases, for 1<r<2 the shell series converges from the shallow end at scale p^e. At r=2 the shell leading contributions are equal, giving the e p^e scale. For every fixed real r>2 and d>0, put h=floor(e/2). The limit of T_r(e)/(d p^(r h)) along the two depth parities is
```
even: 1 + 2^(r−1)(1−1/p)/(p^(r−2)−1);
odd:  1 + 2^(r−1)(p−1)/(1−p^(2−r)).
```
Use d=1 for the Pascal cubic at 3. To prove this index critical shells backwards by j=h−s. The center contributes 1. For even e the limiting shell contribution is 2^(r−1)(1−1/p)p^(-(r−2)j) for j>=1; for odd e it is 2^(r−1)(p−1)p^(-(r−2)j) for j>=0. The geometric bound justifies summation; all regular and baseline fibers contribute only O(p^e).

## The dyadic marked-unit defect changes addresses but not the histogram

For the Pascal cubic at 2 every even target has exactly one odd source. For e>=4 the two even-source sheets land in disjoint target classes mod 16, centered at 0 and 4/27. On each class the multiset of extra multiplicities is four times the entire square-fiber histogram modulo 2^(e−4). This is a histogram identity, not an identity at corresponding target residues. At the nearest unit shell the marked theorem requires 5 mod 8 instead of 1. Multiplication by 5 permutes the units and leaves each fiber-size count unchanged; every deeper shell already has the ordinary square test. Outside the two classes there are no even sources. At exponents 1,2,3 the even target sizes are respectively (2), (3,1), and (3,3,1,1).

For a square modulo 2^E with target valuation 2s, put N=E−2s. The number of accepted units is 1 for N=1,2 and 2^(N−3) for N>=3, with 2^s,2^(s+1),2^(s+2) roots respectively. The center has 2^floor(E/2) roots. Substituting E=e−4 and multiplying the root sizes by four gives, for fixed r>2, the following limits of T_r(e)/(2*2^(r floor(e/2))):
```
even: 2 + 2/(1−2^(2−r));
odd:  2 + 2^r/(1−2^(2−r)).
```
Index backwards from s=floor(E/2): the center and the first possible precision shell together contribute 2, and the remaining terms form the geometric series shown. The maximum is 1+2^(e/2) for even e>=4 and 1+2^((e+1)/2) for odd e>=7. The histogram predictions were checked in 222 prime-power charts with modulus at most 25,000. These are local fiber statistics, not prime-occurrence claims.
