# The Fibonacci parity clock inside the primitive Pythagorean tree

This extends [the Fermat packets and Moore filter](https://github.com/eliottcassidy2000/math/commit/19c9dd2c44afd550f8ef3eb5ca6aeed7a992c1cd). There are three distinct questions: an odd number as a leg away from the one-shorter rail, as a hypotenuse, and as a parameter in one of the three branches. They admit different exact filters.

## 1. Fibonacci parity supplies the third chart

Every primitive triple with odd leg a and even leg b is
    (a,b,c)=(m²−n²,2mn,m²+n²),
where m>n>0 are coprime and of opposite parity. The resulting side parities are always odd,even,odd. The Fibonacci update Q:(x,y)→(x+y,x) rotates the three nonzero pairs modulo two:
    (1,1) → (0,1) → (1,0) → (1,1).
Reading first coordinates gives the repeating odd,even,odd pattern starting at that phase, or odd,odd,even starting one phase earlier. The Fibonacci parity cycle concerns **the parameters**, not three roles that a triple's fixed parities exchange. The two opposite-parity states give the usual Euclid chart. The both-odd state is not discarded: use the alternative chart
    (u,v) odd and coprime, 0<u<v;
    (a,b,c)=(uv,(v²−u²)/2,(v²+u²)/2).
It is the same construction after setting m=(v+u)/2, n=(v−u)/2. The chart change is the integer half-sum/half-difference, represented by J=(1/2)[[1,1],[1,−1]]. It carries the third Fibonacci phase into a genuine primitive triple rather than an imprimitive triple with three even entries.

Use F_0=0,F_1=1 and set (v,u)=(F_(k+1),F_k) for k≥2. If the pair is opposite-parity take it directly as (m,n); if it is both odd use J. Write A,B,C for the maps
    A(m,n)=(2m−n,m); B(m,n)=(2m+n,m); C(m,n)=(m+2n,n).
Words are read root to leaf, so appending BA acts by matrix product AB on a column. The root is (2,1), giving (3,4,5). For the standard tree and its unique descent see [Conrad's Pythagorean descent](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf); in these parameters uniqueness also follows from the ratio intervals below.

| Index k | Word from the root | Odd leg | Hypotenuse |
|---|---|---|---|
| 2+3j | (BA)^j | F_(k−1) F_(k+2) | F_(2k+1) |
| 3+3j | A(BA)^j | F_(k−1) F_(k+2) | F_(2k+1) |
| 4+3j | C(BC)^j | F_k F_(k+1) | F_(2k+1)/2 |

Proof: direct multiplication gives Q³=AB and JQ³J^(-1)=CB. The starting parameter pairs for the three phases are (2,1), (3,2), (4,1). The odd-leg formulas come from the difference of consecutive Fibonacci squares or from the odd-parameter chart. For the hypotenuse, the addition rule gives F_(k+1)²+F_k²=F_(2k+1), with one division by 2 in the third chart.

This is a literal Fibonacci clock in the tree. The first triangles are (3,4,5), (5,12,13), (15,8,17), (39,80,89), (105,208,233), (273,136,305). The odd leg is prime only at the first two, because the displayed factorizations have both factors >1 thereafter. In the C(BC)^j phase the hypotenuse is prime only for k=4: here 2k+1=3r with r odd, and F_(3r)=F_r(5F_r²−3). At r=3 the division gives 17; for r≥5, splitting the factor 2 between the two factors still leaves both >1. In the other two phases if 2k+1 is composite then F_(2k+1) is composite, by the Fibonacci divisor property. A prime index is necessary there, not sufficient (e.g. F_19=4181=37·113).

## 2. Odd legs off the A rail

Every fixed odd q>1 has one primitive triangle for each coprime split q=uv into odd factors u<v, and exactly one with u=1. The A-only rail consists of all u=1 and is exactly the family c−b=1. Prime powers (in particular all odd primes) occur as odd legs **only** there. All other odd composites occur both there and off it, with 2^(omega(q)−1)−1 off-rail occurrences. Here omega counts distinct prime factors, not multiplicities. Coprimality puts a whole prime power into one factor.

The ratio m/n lies in (1,2) after an A move, (2,3) after B, and (3,infinity) after C. Inverting the corresponding map produces a positive, smaller coprime opposite-parity pair. The exceptional ratios are 2, the root, and 3, excluded by opposite parity. In terms of (u,v), the last letter is A when v>3u, B when 2u<v<3u, and C when u<v<2u. Hence B or C certifies a composite odd leg. An off-rail address can still end in A.

**A full strip decomposition.** Appending A fixes u and sends v to v+2u. Every off-rail point can therefore be reached from a unique base (u,v0) with 1<u<v0<3u, by k≥0 final A's. The base's last letter is B or C; the odd legs in its strip are
    q(k)=u v0+2u² k,
with hypotenuses (u²+(v0+2uk)²)/2. For each fixed odd u≥3 there are phi(u) bases (v0 runs through the odd representatives of all nonzero residues modulo u; retain those coprime to u). The involution v0↔4u−v0 exchanges B and C and proves exactly half the bases of each type. Every off-rail leg occurrence lies in exactly one such strip. Distinct strips may contain the same odd number, meaning distinct triangles rather than a collision.

Examples:
* u=3: C has 15+18k and B has 21+18k. The first triangles are (15,8,17) and (21,20,29). The leg 21 on the A rail instead gives (21,220,221).
* u=5: the base legs are 35,45 (C) and 55,65 (B), with step 50. This gives a structural appearance of 55 on the paired strips, separate from it being triangular and Fibonacci.
* u=7: the six base legs are 63,77,91 (C) and 105,119,133 (B), with step 98. Thus 63 and 133 occupy opposite ends of one strip packet; 21 is in the packet for u=3. This is a geometric indexing of those heights, not a Chan–Pak restriction.

Odd legs below 100 that occur away from the A rail, computed by these splits (all with exactly one off-rail occurrence in this range):
    15,21,33,35,39,45,51,55,57,63,65,69,75,77,85,87,91,93,95,99.

## 3. The different filter for odd hypotenuses

A positive odd q>1 is the hypotenuse of a primitive triple if and only if **every prime factor** is 1 mod 4. It then has 2^(omega(q)−1) primitive representations: in Z[i] choose one of the distinct conjugate factors above each prime and put its entire exponent there; using both would violate primitiveness. Quotient overall conjugation and units. See [Conrad's Gaussian integer notes](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/Zinotes.pdf#page=24).

The A rail accounts for one representation precisely when 2q−1 is an odd square. Hence the exact off-rail count as a hypotenuse is 2^(omega(q)−1) minus the indicator of that square test if eligible, and zero if not eligible. Prime q=1 mod 4 occurs once, with the square test deciding where; prime q=3 mod 4 never occurs as a primitive hypotenuse, although it always occurs on the rail as an odd leg.

Below 100, the complete primitive hypotenuse catalogue is:
* Prime, A rail: 5,13,41,61.
* Prime, off rail: 17,29,37,53,73,89,97.
* Composite: 25 has one representation (A only); 65 has two (both off rail); 85 has two (one A, one off rail).

In particular 9 and 27 have only their prime-power leg occurrences and no primitive hypotenuse occurrence. By contrast 65 has a split leg and two hypotenuse roles. The two filters do not coincide. For any specific admissible hypotenuse one can recover its addresses by the Gaussian sign choices followed by the same inverse A/B/C ratio test. Asking for infinitely many prime hypotenuses on each fixed-u strip would instead be a quadratic prime-values problem; the exact combinatorial catalogue does not assert that.
