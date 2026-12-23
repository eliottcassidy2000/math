# Two tetrahedral prime powers: large-prime restriction to a prime-index Pell clock

Circular pass 52, directory 000010 (manifest only, source cryptographic methods excluded). Standalone Pollock arithmetic extending the [complete two-octahedron prime-power classification](https://github.com/eliottcassidy2000/math/commit/5d16c741c65ebea5e388722484ede11a5b4fcab3) and contrasting the [same-center tetrahedral pairs](https://github.com/eliottcassidy2000/math/commit/547ff5e199adfeb9b5de2bdb88e03e2b223bee32).

Let T(x)=(x³−x)/6 for integer x≥2 (positive tetrahedral values). For any prime p≥37 and exponent k≥1, p^k is a sum of two positive tetrahedral numbers **if and only if** k=3j for j≥1, and p^j occurs in the integer recurrence
    R_0=1, R_1=11, R_{n+2}=10R_{n+1}−R_n.
In addition necessarily 2n+1 is prime. This last condition does not assert that every prime-index value is a prime power.

Proof. Put s=x+y,d=|x−y|. Then p^k=s(s²+3d²−4)/24. Since T(x) odd iff x≡2 mod4, odd total implies s not divisible by4: if s≡0 either both indices are 2 mod4 or neither. Thus s=c p^j where c∈{1,2,3,6}, j≥0. If j=0 then s≤6, giving total at most 11. Otherwise s≥37, d≤s−4 and
    (c³/24)(1−4/s²) ≤ p^(k−3j) < c³/6.
For c=1 the interval lies between 1/p and 1; for c=3 between 1 and p; for c=6 between 1 and p. None contains a power of p. At c=2 the interval contains exactly 1. Therefore s=2p^j, k=3j. Set d=2a; the defining equation becomes 3a²−2p^(2j)=1. Conversely, if q=p^j solves 3a²−2q²=1, then x=q+a,y=q−a give the sum q³. Positivity y≥2 follows from q≥37, since (q−2)²≥(2q²+1)/3 for q≥11.

**Pell reduction.** Let X=3a,Y=q; X²−6Y²=3. Multiply by powers of u=5+2√6 until X+Y√6 is in [√3,u√3), preserving positive real value and integer coefficients. In the reduced region Y≥0 and Y<2√3, so Y=0,1,2,3 gives X²=3,9,27,57. Only (X,Y)=(3,1) survives. Therefore the positive Pell solutions are precisely (3+√6)u^n, and Y=R_n by the recurrence above.

**Prime index.** Let v=√3+√2, so v²=u and v^{-1}=√3−√2. With m=2n+1,
   R_n=(v^m−v^{-m})/(v−v^{-1}).
If m has a proper divisor d>1, then m/d=t odd and the corresponding ratio R_n/R_{(d−1)/2} is a sum of powers v^{d(t−1−2i)}, i=0,…,t−1. These are even powers and symmetric under v↔v^{-1}; the sum is an integer (each symmetric pair is u^h+u^{-h} in Z). Also the ratio >t, since all paired terms sum strictly more than 2. If R_n is a power of p≥37, then the integer divisor R_{(d−1)/2}>1 is also a power of p. Take a p-adic embedding of the unit v in an algebraic extension, v−v^{-1}=2√2 a unit. Then v^{2d}−1 has positive integral valuation exactly v_p(R_{(d−1)/2}); raising v^{2d} to t adds v_p(t) (binomial LTE for valuation >1/(p−1)). Hence v_p(R_n/R_{(d−1)/2})=v_p(t). Because the ratio is a pure p power it is at most t, contradiction. So m must be prime.

Example: R_2=109 (m=5), and 109³=1,295,029=T(198)+T(20). R_3=1079=13·83 (m=7), proving the prime-index condition not sufficient. The theorem concerns only two positive terms, not Pollock's five-term conjecture.

Three archive roots: [curried reversible hole clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-reversible-hole-clocks-and-fibonacci-short-cycles.md), [common-shift ternary Pollock capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-shift-ternary-pollock-capacity.md), and [centered simplex lattice and cube-sign symmetry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-fcc-bcc-metagraph-leaf-symmetry.md). Here the clock index itself has a necessary prime condition, and the cubic exponent restriction is a height effect, rather than local density.
