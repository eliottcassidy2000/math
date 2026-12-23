# A prime-cube Pollock rail: 89,109 and the unique dodecahedral pair

Cycle 23/223, 000008 (protocol method excluded), independent number theory continuing the local-summand pass.

Let T(n)=n(n+1)(n+2)/6 and D(n)=n(9n²-9n+2)/2=T(3n-2), n>=1. The latter restricts the shifted tetrahedral address x=n+1 to x≡2 mod3. Write F(x)=(x³-x)/6 for x>=2.

## Exact two-term prime-cube theorem
For prime p>=7, p³=F(x)+F(y) with x,y>=2 iff p>=11 and there is a positive integer u satisfying
 3u²-2p²=1,
in which case the unordered pair is unique, x=p+u,y=p-u.

Proof: s=x+y divides 6p³ because 6p³=s(x²-xy+y²-1). Positivity gives s>6^(1/3)p>p. Also x³+y³>=s³/4, so p³>=s³/24-s/6, excluding s>=3p for p>=7. The only divisor of 6p³ strictly between p and 3p is 2p. Then x,y=p±u and the equation reduces to 3u²-2p²=1. The positivity requirement p-u>=2 is equivalent, for p>1, to p>=11. The root u is unique, as claimed. Small primes 2,3,5 checked directly: only p=2, with T(2)+T(2)=8.

All positive solutions of the Pell equation are (p_j,u_j) starting (1,1) and iterating
(p,u)->(5p+6u,4p+5u).
Proof: for p>=4 the inverse (5p-6u,5u-4p) remains positive and strictly reduces p, since sqrt(2/3)<u/p<5/6; p=2,3 are impossible, so descent ends at (1,1). Thus first pairs are (1,1),(11,9),(109,89),(1079,881),... . The user’s 109 and 89 meet at an exact arithmetic identity:
 T(197)+T(19)=109³.
Here 109±89 =198,20 are the shifted addresses. The 11 rung gives T(19)+T(1)=11³.

Furthermore prime p_j forces 2j+1 prime (except p_0=1). Indeed sqrt2 p_j+sqrt3 u_j=(sqrt2+sqrt3)^(2j+1). For a proper nontrivial divisor d of that odd exponent, the sqrt2 coefficient is divisible by the coefficient p_((d-1)/2)>1, by expansion of the odd power; the latter is strictly smaller. This is a primitive-index sieve, not a proof of infinitely many prime rungs.

## Exact dodecahedral corollary
For two D values to sum to p³, require both x,y≡2 mod3. Hence p≡2 and u≡0 mod3. The Pell recurrence modulo3 cycles through (1,1),(2,0),(1,2),(2,2),(1,0),(2,1), returning. Only j≡1 mod6 qualifies, so 2j+1≡3 mod12. The prime-index condition forces 2j+1=3, i.e. p=11. Small p=2,3,5 checked directly, no extra solutions. Hence among all primes,
 p³ is a sum of two positive dodecahedral numbers iff p=11, via D(1)+D(7)=1+1330=1331.
The local theorem in the previous pass says two suffice modulo every integer, so this is an explicit global arithmetic obstruction despite complete local coverage.

## Prime and square rails
For p prime, a sum of two positive T numbers equal to p has s|6p. For p>=7 either s<=6 (finite pairs) or s>=p, and s>=p yields minimum sum >=p³/24-p/6>p for p>=7. Direct small check gives exactly p=2,5,11 (11 from s=6). For p², p>=29 forces s>6 and hence s>=p, but p³/24-p/6>p². Checking remaining primes gives precisely p=11,13,23. More generally for fixed positive M and e=1,2, s divides 6M p^e, and s is bounded by 6M or at least p once p does not divide 6M. Yet s grows at order p^(e/3), strictly between these regimes eventually. This excludes two positive T terms for all sufficiently large prime p on each fixed M p^e rail, including fixed qr times p². No claim of uniformity over varying M or Pollock's five-term target.

## Archive joins
- [Centered five-term prime-cube antipodal rigidity](https://github.com/eliottcassidy2000/math/commit/48589d92f9b7cb607848556f7c45b26925d12dc5): our two-term balance is forced arithmetically, not stipulated.
- [Twice-prime Pell primitive-index exclusions](https://github.com/eliottcassidy2000/math/commit/dd8f1e1275cce5216ed8d39519124006dee23c62): same compositional divisibility mechanism eliminates composite odd index, then the D residue restriction closes it exactly.
- [89-ray class groups](https://github.com/eliottcassidy2000/math/commit/169f649ac798624f469857f8708c27123e4a3e1e): 89 is a different conductor there; here it is exactly the second nontrivial Pell displacement of 109, so the common number has a new named arithmetic identity, not a class-group implication.
- Peer shared-terminal exit product: the divisor factor s prices one shore while the square deviation prices the other; the global bound kills all but one factor choice, unlike the preceding local coverage.
