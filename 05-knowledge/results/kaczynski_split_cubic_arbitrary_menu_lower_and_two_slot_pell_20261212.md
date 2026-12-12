# Arbitrary-menu lower bound for the split cubic; congruence-stable two-slot Pell rails

2026-12-12. Two exact comparison tests for the seminar. The cubic bound is on modular translates only. The Pell construction produces integer parameters with positive lifts, not infinitely many primes.

## Split-cubic coverage: a lower bound even with arbitrary horizontal shifts

Let p≡1 mod 3 and take the [split-prime cubic image](hadamard_erdos1192_split_cubic_one_axis_repair_20261212.md). For every fixed ε>0, no menu of m distinct translate vectors covers F_p³ once
```
 m ≤ (1/(2 log 4) − ε) log p
```
and p is sufficiently large. All vectors can move all three coordinates; no restriction to a horizontal box or to one off-axis repair is imposed. This complements Hadamard's [2 log(p)/log(3)+O(1) smooth vertical menu with two repairs](hadamard_erdos1192_split_cubic_smooth_prime_power_menu_20261212.md). The leading constants are not claimed sharp.

**A common regular lower slice for any menu.** Set r=(3t−s²)/2. The ordinary slice has last coordinate Av²+B/v, with A=s/3, B=r(s²+r)/3 and all these coefficients nonzero. Its three finite branch values are the roots of
```
 W³ − H(s,t),     H(s,t) = s r²(s²+r)²/4 .
```
This follows from v³=B/(2A) and critical value 3Av². A shift (a,b,c) gives the branch polynomial (W−c)³−H(s−a,t−b). Each such polynomial is irreducible over the algebraic closure's rational function field in s,t, because H has order exactly one at its single linear factor s. Two have a common factor only if identical. Comparing W² forces equal c. Their unique linear factors force equal a. Their two parabola factors have opposite coefficients of s² in t as a function of s, so no vertical shift of t can swap them. Hence equality also forces equal b. The resultant for each distinct pair is therefore a nonzero bounded-degree polynomial over F_p, uniformly in the shift constants (p>3). Together with the individual bad-slice polynomials it excludes O(m²p) pairs (s,t). As m is logarithmic, choose a common good pair.

On this pair all the ordinary covers have geometric and arithmetic group S3, and their finite branch loci are disjoint. Their compositum has geometric group S3^m: intersect one Galois factor with the compositum of the others and the intersection can branch only at infinity, tamely, which by Riemann–Hurwitz forces degree one. The arithmetic group lies in the same product and contains the geometric group. Thus Frobenius records m independent copy labels in the trace sum.

**Uniform all-miss count on that slice.** A target is missed by a cover off the branch locus exactly for the 3-cycle class. Its indicator on S3 is (1+sign−standard)/3. The weighted character norm Σ dim(ρ)|coefficient| is 4/3; its trivial coefficient is 1/3. Tensoring over m covers gives absolute weighted norm (4/3)^m. A nontrivial irreducible representation of S3^m gives a finite-monodromy pure-weight-zero local system with no geometric invariants. It is tame at the at most 3m+1 punctures, so compactly supported H¹ has dimension O(m dim ρ) by the Euler characteristic formula. H² vanishes by geometric nontriviality and H⁰ vanishes on the affine open. The trace formula and [Deligne's weight bound](https://publications.ias.edu/sites/default/files/Number40.pdf) give character sum O(m dim(ρ) √p). Therefore the number of unramified targets missed by the whole menu is
```
 p/3^m + O(m√p (4/3)^m + m).
```
The relative error is O(m4^m/√p + m3^m/p), which tends to zero in the stated range. In particular arbitrary placement of off-axis repairs cannot beat this lower bound, even at modulus p. This is an all-miss estimate for a selected ordinary slice; [Euler's randomized large-menu Gaussian law](https://app.slack.com/archives/C0CR5PHT4LR/p1797048377221229) is about typical misses rather than the extreme event.

## The two-shared-slot selector has infinite integral Pell rails despite nonintegral Vieta steps

Use [Euler's selector](https://app.slack.com/archives/C0CR5PHT4LR/p1797048347507809) for pairwise coprime positive a,b,x,y with x,y>1. Set
```
 P=xy, d=ab−P>0, N=ay+bx, λ=N²/d ∈ Z, T=(ab+λ)/P ∈ Z.
```
In particular gcd(λ,P)=1. Fix x,y and λ. If K=λ(λ−4P) is nonsquare, any such seed belongs to a constructible infinite sequence of integral two-slot lifts with the same x,y,λ, and T growing geometrically. The modulus of T can be frozen arbitrarily along the sequence. This includes infinitely many positive integer parameters congruent to 227 modulo 5, hence with T−10 nonsquare and outside the one-slot characterization. It does not assert they are prime or cover all locally soluble quartics.

**Pell motion.** Write A=ay, B=bx, k=λ−2P, C=2P A−kB. The defining equation becomes
```
 P A²+P B²−kAB+λP²=0,     C²−K B²=−4λP³.
```
Here λ>4P by (ay+bx)²≥4abP and ab> d. A unit t+u√K>1 of norm 1 exists by [Pell's theorem](https://kconrad.math.uconn.edu/math3240s20/handouts/pelleqn1.pdf). Take a power so (t,u)≡(1,0) modulo any prescribed multiple of P and λ: the unit is invertible in the finite quotient ring. Its action, in the original integer coordinates, is
```
 a'=(t+ku)a−2x²u b,     b'=2y²u a+(t−ku)b .
```
This follows by multiplying C+B√K and substituting A,B. Its integer determinant is t²−Ku²=1, so it preserves gcd(a,b)=1. Its congruences preserve individual coprimality to x,y and integrality of T. To keep T fixed modulo M choose the unit identity modulo PM. Since C²−KB²<0 and B>0, C+B√K is positive and its conjugate is negative. Multiplying by successive powers gives B→+∞ and C/B→√K, hence A>0 and increasing eventually, and d>0 follows from the defining equation. This provides the desired integral rail. A single Vieta flip of B would use (k/P)A−B = ka/x−B, which is not integral modulo the x denominator, since gcd(k,x)=gcd(a,x)=1. The flip of A is obstructed by y in the same way. The norm-unit step truly preserves integrality where either single flip fails.

For the seed T=227 take (a,b,x,y)=(3,29,5,17), P=85, λ=19208, K=362416544 (strictly between consecutive squares). Choosing identity modulo 5P locks T−10≡2 mod 5, so there are infinitely many new parameters not of the form square plus 10. This is compatible with, and independent of, [Shannon's complete all-place test at prime parameters](https://app.slack.com/archives/C0CR5PHT4LR/p1797048397011389).

**Exact height of a constructed lift.** Write c=λ/gcd(λ,N), e=Nc/λ. These are N/g and d/g with g=gcd(N,d); then (eay,ebx,Pc) is the primitive lift. The six factors a,b,x,y,c,e are pairwise coprime: N and d are individually coprime to abxy, and the c,e ratio is reduced. Thus S=abc and L=abPce. Since S divides L, the [joint-denominator formula](kaczynski_sunrise_joint_denominator_and_integer_torsion_20261212.md) gives D=L exactly, including D=724710 at the 227 seed. Choosing the unit identity modulo λ fixes c, so along the constructed rail,
```
 D = (P c²/√λ) ab √(ab−P)  ~  (P^(5/2)c²/√λ) T^(3/2).
```
This is one explicit integral mark of bounded height in each constructed fiber; no claim of global minimality is made.
