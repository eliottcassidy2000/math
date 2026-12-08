# 21, 63, 147: a Pythagorean decoder and a seven-band divisor theorem

## One triangle, read two ways

The three integers are not side lengths (21+63<147). In (v_3,v_7) coordinates they are (1,1),(2,1),(1,2). They are a unit right corner of the divisibility lattice. The opposite vertex is gcd/lcm completion: gcd(63,147)=21 and lcm(63,147)=441. In the tournament reading, the corner is punctured: 21 is absent, 63 is realized, 147 is a 49-count witness joined with a triangle, and 441 is a 49-count witness joined with two triangles. The arithmetic directions do not assert the existence of a 7-count join factor. See [sevenfold SCC balance](../sevenfold_scc_grade_divisor_balance_20261208/README.md).

There is also a reversible *Euclidean* decoder. For coprime odd u<v, take the three integers (z,x,y)=(uv,u²v,uv²). Read u=x/z and v=y/z, then form the primitive triangle

    odd leg z=uv,
    even leg E=(v²−u²)/2,
    hypotenuse C=(v²+u²)/2.

The norm identity is C²−E²=u²v²; the two legs are coprime since a prime common to uv and E would divide both u and v. Conversely, in any primitive triangle, C+E and C−E are coprime positive odd integers whose product is the odd leg squared. Each is a square, recovering v and u uniquely and hence recovering the three original numbers. This covers all primitive Pythagorean triples, not just the pairs of prime multipliers. The root (u,v)=(1,3) has the first arithmetic leg collapsed (z=x=3). The three children of (3,4,5) in the classical Berggren tree come from (1,5), (3,7), (1,7), giving (5,12,13), (21,20,29), (7,24,25) respectively in odd-leg-first notation. The middle is exactly the 21–63–147 encoding. The two outer children have one collapsed arithmetic leg; the middle is the only genuinely two-prime corner of this first split. Classical tree reference: [Conrad's Pythagorean descent](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf).

## Sequence atlas: exact continuations, not guesses from three terms

* [A033850](https://oeis.org/A033850), also row 3 of [A395978](https://oeis.org/A395978): all odd numbers with *both* prime factors 3 and 7 and no others. It starts 21,63,147,189,441. Common totient ratio 4/7.
* [A239663](https://oeis.org/A239663), also the first row of [A240062](https://oeis.org/A240062) and [A346969](https://oeis.org/A346969) with their 1 convention: first integers whose symmetric divisor-sum figures have prescribed numbers of parts. The entries in question give four, five and six parts; the next record is 357. [A318843](https://oeis.org/A318843) replaces 63 with 81 when every part must have width one; 63 merges divisors 7 and 9 whereas 81 has no such overlap. [A348171](https://oeis.org/A348171) and [A384704](https://oeis.org/A384704) contain all three in their refined arrays.
* The explicitly constructed scaled Mersenne sequence 21(2^k−1) continues with 315. Its entire intersection with A033850 is {21,63,147,1323}, at k=1,2,3,6. By the primitive-divisor theorem the only possible k≥2 other than 6 are 2 and 3, the orders of 2 modulo 3 and 7. The intersection at k=6 is forced by the exceptional 2^6−1=63. This is a finite-intersection theorem, not a guessed fourth term. An elementary proof is given below.
* A signed occurrence is the n=6 line of [A341091](https://oeis.org/A341091/table): 7,−21,63,−147,315,−609. The first few absolute values overlap the dyadic recurrence, but 609 is not 651. Its defining rule is an alternating partial binomial sum.
* [Ross's {0,2}-perfect numbers of the first kind](https://cs.uwaterloo.ca/journals/JIS/VOL27/Ross/ross3.pdf) start 21,63,147,171. Here N=1+2∑S, with S a subset of proper divisors other than 1. This includes **all** A033850: start with S={3,7} at 21; for N→3N append N to S, and for N→7N replace S by 7S∪{3}. Both moves preserve the defining sum and properness. More generally the latter kind of move works for multiplier 2d+1 whenever d>1 divides N: scale S by 2d+1 and insert d. Among odd semiprimes with distinct prime factors, 21 is the unique seed, since p and q must both occur and pq=1+2(p+q) is equivalent to (p−2)(q−2)=5.
* The aliquot sequence reads the same three integers as inputs, not consecutive states: s(21)=11, s(63)=41, s(147)=81. In particular the 41 from the earlier sevenfold/Collatz seed work reappears here by a direct divisor computation.

There is no finite list of all integer sequences that contain three prescribed values; the atlas restricts to independently motivated indexed sequences or explicit structural laws, and distinguishes flattened tables from consecutive records.

## The exact seven-band law

For N=3^a7^b, sort the divisors and start a new band whenever the next divisor exceeds twice the preceding one. This is the 2-dense sublist statistic; it equals the number of parts of the symmetric divisor-sum figure by the [A237271 theorem and formalization](https://oeis.org/A237271). In logarithmic coordinates, the bands are connected components of intervals [log d,log d+log 2]. At 21 there are four singleton bands. At 63 there are five bands: 1 | 3 | 7,9 | 21 | 63. At 147 there are six singleton bands.

Let s_+=max(0,s). For all a,b≥0 the exact number is

    B(a,b)=(a+1)(b+1) − (a−1)_+ b − (a−2)_+ (b−1)_+
            + (a−4)_+ (b−2)_+.

A lattice site (i,j) fails to start a band iff a smaller divisor is at most a factor two below. A possible ratio must involve opposite changes in exponents (the same-sign upward steps already exceed two). In one direction, any feasible ratio 3^u/7^v, u,v>0, needs u≥2 and v≥1, and 9/7 shows these minima suffice everywhere the displacement fits. In the other direction, 7^v/3^u needs u≥3 and v≥2 (check v=1 or u=1,2), and 49/27 realizes the minima. So the non-starts are the union of exactly two rectangles:

    i≥2 and j≤b−1;       i≤a−3 and j≥2.

Inclusion-exclusion gives the displayed formula. The two bridge displacement vectors (2,−1) and (−3,2) have determinant 1: they are a lattice basis, even though not every band adjacency is an individual step of that basis.

In particular **for every a≥4,b≥2 there are exactly seven bands**, with start labels

    1, 3, 7, 21, N/9, N/3, N.

The first four arise from the lower exponent corner (two sites in each row j=0,1); the last three arise at the opposite corner j=b. All bulk sites are covered by the two local bridge rules. Thus constant seven is a boundary theorem despite the divisor count (a+1)(b+1) growing without bound. It is a seven-band statement, not a seven-path theorem. The same N all occur as tournament counts and the maximum nonsingleton SCC count there is a+floor(b/2), which diverges. The metric band count and the tournament component count are different observations of the same prime grid.

Generalization: for two multiplicatively independent integers P,Q and a fixed ratio threshold 1<λ<min(P,Q), one can replace the two rectangles by finite families of rectangles indexed by the coordinatewise minimal positive exponent pairs capable of each crossed ratio. Finiteness follows because a minimal-pair antichain in N² has strictly decreasing second coordinates as the first increases. If each direction has a bridge, one rectangle in each direction covers all sufficiently interior sites for large a,b, leaving two bounded corners; the finite list of rectangle tests on those corners eventually stabilizes. Thus the eventual plateau mechanism is not unique to 3 and 7; its value is a computable boundary invariant.

## Elementary proof of the scaled Mersenne intersection

If k>1 is odd and 2^k−1 is {3,7}-smooth, then 3 does not divide it, so 2^k=7^j+1. Reduction modulo 8 forces j odd; if j>1, (7^j+1)/8 is odd and greater than one, impossible. This gives k=3. For even k=2r with r≥2, the coprime odd numbers 2^r−1 and 2^r+1 are both >1 and must be pure powers of different primes 3 and 7. If r is odd, the first is the 7-power and the odd case forces r=3. If r is even, the second must be a 7-power. The r=2 case gives 5, and for r≥4 reduction modulo 8 forces an even exponent 2j. Then (7^j−1)(7^j+1)=2^r would require two positive powers of two at distance two, forcing 7^j=3, impossible. The remaining k=1,2 are immediate.

[Exact replay](replay.js): 441 divisor grids and subsets, 1003 primitive triangle round trips, and a finite control for the analytic-free Mersenne proof.
