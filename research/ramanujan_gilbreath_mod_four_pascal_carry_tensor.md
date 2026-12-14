# Which comparisons can change the next Gilbreath bit?

**Result.** At dyadic depth n=2^k, the places where order can affect the apex mod 4 form exactly a tensor product of k binary even-parity codes on three sites. A nonzero pattern has support between 2^k and 2·3^(k−1); both extrema remain attainable when the apex is odd. The minimum patterns are boxes, the maximum are complements of affine ternary Latin hyperplanes. This classifies a precision-four observation model, not possible absolute-difference sign tapes, and not the left-wall conjecture.

This turns the residue-rise atlas's criterion into a finite query model: [residue rises on routed owners](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md) use actual oriented comparisons and distinguish quotient from borrow charges. The [Pascal boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplies the different, linear observation map. Here these two structures meet at the next digit.

## Local carry and exact influence

Let a cell be t=b+2h mod 4 with b,h binary. At a child with parents L,R, let s=1 if L<R in the integers, zero otherwise. Working in F2 on the bits,
```
b = b_L + b_R
h = h_L + h_R + (1+b_L)b_R + s b.
```
Indeed the third term is the borrow in L−R, and replacing d by −d changes the high bit just when d is odd. For actual primes the top tape uses half gaps of odd primes, so the primes mod 8 give both starting bits. All b at lower levels follow the linear Pascal array. In a named apex of depth n, the mark s at row r>=1 and index i occurs in its high-bit formula iff b_(r,i)=1 and i is a binary submask of n−r. This follows by iterating the affine update on h, with coefficient binomial(n−r,i) mod 2. Thus the apex is a known function of top mod-four digits plus precisely an XOR of the indicated comparison marks. If the marks are independently supplied bits in a query model, every indicated mark must be queried even adaptively: flipping any one unqueried mark changes the answer. This is not an independence assertion for actual comparisons or a lower bound when the observer knows integer top gaps.

## Dyadic code

Let n=2^k. Put j=n−r, and enumerate the Lucas-supported places (r,i) by the k ternary digit choices
```
j_digit=0, i_digit=0;   j_digit=1, i_digit=0;   j_digit=1, i_digit=1.
```
The parity at (r,i) is the initial-bit linear functional applied to X^i(1+X)^r. Divide this polynomial by (1+X)^n and write Z=1/(1+X). At bit d the three alternatives now give 1, Z^(2^d), (1+Z)^(2^d), respectively, whose sum is zero. The parity tensor therefore sums to zero on each ternary coordinate line. The alternatives 1 and Z in each slot, with their respective Frobenius exponents, give all Z^j for 0<=j<n. After clearing the denominator these are the n independent powers of 1+X from 1 to n. So the map has rank n and its sole binary kernel on n+1 seeds is the constant tape. The subspace of tensors with even line sums also has dimension n: prescribing the first two symbols per coordinate gives n free bits, with the third the sum of the first two; the prescriptions along different axes commute. Consequently every even-line tensor occurs, and the apex corresponds to the all-first address.

**Sharp small support.** Slice along one coordinate. The three slices sum to zero, so a nonzero tensor has at least two nonzero slices. Inductively each needs 2^(k−1) ones. Equality makes exactly two identical minimum slices; repeating produces precisely a box of two symbols per coordinate. There are 3^k such boxes, of which 2^k contain the apex.

**Sharp large support.** Each line has at most two ones, giving the upper bound 2·3^(k−1). Equality means precisely one zero on each line (in every direction since the same bound holds in every direction). The zeros thus form the graph of f:F3^(k−1) -> F3, separately bijective. Each unary permutation on F3 is affine. Its slope in any coordinate is separately affine in the remaining coordinates, by taking the difference between the values with that coordinate fixed to 1 and 0. That slope never takes value zero, so it must be constant along each axis (a nonconstant affine map on F3 hits zero). Thus f is affine with all slopes ±1. The 3·2^(k−1) choices give all maximum tensors, of which 2^k have an odd apex. All counts are modulo the constant top-tape kernel; each pattern comes from two binary seeds.

## Distribution check, not a prime model

With independent fair top bits and arbitrary depth n, write L=sum_(0<=j<n) 2^popcount(j), and K for the number of powers of two strictly below n. Given apex bit a, the mean support is (L−1)/2+a and the variance is (L−1+2(1−2a)K)/4. The non-apex forms X^i(1+X)^r are distinct and independent of the apex linear form. Two distinct non-apex forms become conditionally correlated only if their sum is (1+X)^n. Distinct r cannot work by valuation at X=1. At equal r, evaluating at X=0 forces one index 0; comparison gives 1+X^i=(1+X)^(n−r), so i=n−r is a power of two. Exactly these K pairs become equal conditioned on a=0 and opposite conditioned on a=1. At dyadic depth L=3^k, with K=k. No product model for actual primes is assumed.

**Checked:** all 65,812 inequivalent seeds at depths 2,4,8,16 for the extremal tables (65536+256+16+4); all 16,380 top seeds across depths 1..12 for the conditional moments (sum 2^(n+1)). At depth 16 the nonzero support runs between 16 and 54, with 81 masks at the minimum and 24 at the maximum. In actual prime work, this classifies the sign marks to test or certify on a finite separator; even their full mod-four resolution cannot exclude arbitrary integer heights differing by four at that separator. The needed next step remains an actual prime-side bound on quotient charges or placement.
