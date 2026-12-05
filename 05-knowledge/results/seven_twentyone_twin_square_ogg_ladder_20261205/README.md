# The 7→9 and 21→24 handoffs: square stops, twin wheels, and an Ogg ladder

This continues the [twin midpoint selector](../twin_centers_gap_wheel_and_square_relay_20261205/README.md), [odd-square bracket archive](../session84_guarded_unification_20261028/BRACKETS_AND_66.md), [golden 105→210 geometry](../golden_105_210_pell_packing_20261204/README.md), and [Euler return thresholds](../fibonacci_euler_return_threshold_20261205/README.md). The Chan–Pak interpretation is an analogy with exact boundary arithmetic, not an implication about Hamiltonian counts.

## Why 9 and 25 are the first square stops

If the wheel rejects all primes below q, its least surviving composite is q²: any survivor's least prime factor is at least q. A twin midpoint c passes the wheel if both c±1 are coprime to its modulus (only consider c≥3). Therefore the earliest possible false-positive midpoint is q²−1, and it occurs there iff q²−2 is prime; the latter is below q², so passing this wheel is equivalent to primality there. The sibling q²+1 sees q²+2 divisible by 3 for q>3, and cannot restore the opportunity.

Parity alone: q=3, first miss 8 between 7 and 9. Parity and mod 3: q=5, first miss 24 between 23 and 25. The candidates 6,12,18 all worked first, and 24 is the first multiple of six to fail. With primes through 5 the next false positive is 48 between 47 and 49. At the next wheel q=11, 121 is left alive but its proposed midpoint 120 is blocked because 119=7·17; the other side fails at 123. The next surviving composite 143 also cannot sit beside another surviving odd value, since 141 is divisible by 3 and 145 by 5. Then 169 succeeds as a false positive at 168 beside 167. Thus the small wheel data are q=3,5,7,11,13,17,19,23,29 with first false positives 8,24,48,168,168,360,360,840,840.

The two original square brackets (1,9] and (9,25] give precisely the primes {2,3} and {11} whose doubles stay in the same bracket. From the third bracket onward its right endpoint is smaller than twice its left endpoint, so no more such primes. Thus the same 9 and 25 are the first two odd-square cuts, not independent constants. The old three-prime Pisano lcm is lcm(3,8,10)=120, the first 95% return in the Euler-law calculation.

## A rigidity theorem for the 7/21 alignment

The arithmetic square is 7+1=8, multiplying both by 3 gives 21 and 24. In fact 7 is the **only prime p** with 3(p+1)+1 a square. For q²=3(p+1)+1, factor 3p=(q−2)(q+2). For odd q≥5 the two odd factors are coprime; the smaller is ≥3 and the larger >3, forcing q−2=3. The smaller possible q and p=2 fail directly. This is a genuine selector for the prime anchor, not just recognition after the fact.

Generalize to a=k²−1 with k positive even. If a(p+1)+1=q² with p prime, p cannot be 2 by mod 4. The factors q−k,q+k multiply to ap. The prime p cannot divide both: in that case p would divide k, not a, leaving only one p in ap. Thus one factor divides a. Immediately p≤a+2k, with equality exactly when the smaller factor is a. This gives the canonical upper rail
    p_+=(k+1)²−2, q_+=k²+k−1.
Taking a as the larger factor gives the companion p_-=(k−1)²−2, q_-=k²−k−1 when positive. It hands off exactly: p_+(k)=p_-(k+2). Primality is a separate gate, not inherited under handoff. At k=2,4,6,8 the upper rail is

    k    a      p    p+1    a(p+1)    q
    2    3      7      8        24     5
    4   15     23     24       360    19
    6   35     47     48      1680    41
    8   63     79     80      5040    71

At k=10 the upper anchor is 119=7·17, so the prime pattern is not an induction. On the handoff rail, anchor p=7 produces 24 and 120 (ending at 5² and 11²); p=23 produces 360 and 840 (19² and 29²); p=47 produces 1680 and 3024 (41² and 55²). Thus the same 11 that survives doubling inside the second bracket turns up again when the 7-anchor shifts rail, but its square does not make 120 a twin-wheel failure. The upper rail's four q's are the entire intersection of the upper rail with the [Ogg primes](https://www.sciencedirect.com/science/article/pii/S0022314X15002048) by increasing q and max Ogg prime 71. Allowing any factorization gives exactly six Ogg rows: (q,k,p)=(5,2,7),(11,4,7),(19,4,23),(29,6,23),(41,6,47),(71,8,79). Replay by testing all even k<q for each Ogg q and checking primality of (q²−k²)/(k²−1) if integral. Of those six, the first-false-positive wheel criterion accepts q=5,19,29,71 and rejects q=11,41 because 119=7·17 and 1679=23·73. No group-theoretic cause is inferred.

Each upper center is both q²−1 and eight times triangular. Its half is the even leg of the consecutive-hypotenuse triangle with odd leg q. The resulting triangles are (5,12,13), (19,180,181), (41,840,841), (71,2520,2521). In particular 1680=8·210, explicitly reconnecting the golden area-210 square-angle step, while 5040=7! is the 19th common highly composite/superabundant record and the first 99% Euler-gcd return from prior work. The upper centers 24,360,1680,5040 are all highly composite, a finite observation verified in [A002182](https://oeis.org/A002182).

## The old 16-step gap fibre versus the two adjoining clocks

For Fibonacci order Π, the exact modulus fibre of period 16 is {7,21}, from H_16=F_8=21 (its only divisors with full period). Multiplication by 3 leaves the 7-clock unchanged (lcm(16,8)=16), but doubles the clock on the adjacent rail 8→24 (lcm(12,8)=24). Also Π(9)=24 and Π(24)=24. This is a precise explanation of why the same ×3 map has two different clock outcomes on neighboring moduli; it is not a proof that the Chan–Pak gaps are carried by Fibonacci arithmetic.
