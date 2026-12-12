# Shared-CRT elliptic lifts: one joint denominator and its height law

2026-12-12. Continue [Euler's reciprocal fiber](https://app.slack.com/archives/C0CR5PHT4LR/p1797047849490159), [Shannon's tangent test](shannon_shared_crt_sunrise_positive_rational_torsion_20261212.md), and [Gauss's positive oval and descent](gauss_shared_crt_sunrise_positive_oval_torsion_20261212.md). We fix the same ordered triple and its reciprocal triple throughout. The new observable is the *least common denominator in the same comparison*, not the sum of unrelated local heights.

## Exact local denominator and global counting law

For fixed rational T>9, write it as N/M in lowest terms. A positive rational point of the cubic (x+y+z)(xy+xz+yz)=Txyz has a unique primitive positive integer triple u=(u_1,u_2,u_3). Write
```
 S=Σ u_i,     L=lcm(u_i),     V=Σ L/u_i,     T=SV/L.
```
Use source weights a_i=u_i/S and receiver weights b_i=S/u_i. They obey Σa_i=1, a_i b_i=1, and Σ b_i=T. If D clears all six weights simultaneously and is least positive, then
```
 D = lcm(S, L/gcd(L,S)),       L/M ≤ D ≤ N L.
```
If T is an integer, D/L is an integer divisor of T. With arbitrary fixed rational totals and product for the same parameter, the corresponding D changes by at most a fixed multiplicative factor: scale the two sets of weights by fixed nonzero rationals.

**Proof.** The a_i collectively require exact denominator S by primitivity. The b_i require L/gcd(L,S). For every prime write s=v_p(S), l=v_p(L). The discrepancy between v_p(D) and l is positive only if s>l, in which case s−l≤max(v_p(T),0) because T=SV/L. A negative discrepancy requires 0<s<l. Then exactly one u_i is divisible by p: two divisible and one unit would make S a unit, and all three divisible contradicts primitivity. The elementary symmetric sum of degree two is then a p-unit, so v_p(T)=s−l by the cubic equation. The deficiency l−max(s,l−s) is at most l−s=−v_p(T). This proves the bounds and the integral specialization. Thus all but the primes in numerator or denominator of T preserve exactly the lcm exponent when both comparisons are carried in one frame.

**Height law.** Let hhat be the canonical height with the convention h(Weierstrass x(P))=2 hhat(P)+O(1). For fixed T on the positive oval,
```
 log D(P) = 6 hhat(P) + O_T(1).
```
Indeed, the plane height from u is 3 hhat+O_T(1). The hyperplane class H has degree 3 and its line-intersection sum is boundary 2-torsion (as in Shannon's proof), hence 2H is linearly equivalent to 6O. Use additivity of Weil heights and the canonical height for the divisor O. See [Silverman's canonical-height notes](https://swc-math.github.io/aws/2024/2024SilvermanNotes.pdf). The reciprocal map [u_i]↦[L/u_i] is an involution of this smooth curve: the product equation is invariant, so the birational map extends. It sends O=(0:0:1) to the signed boundary point (1:−1:0) by the tangent x+y=0 there. An automorphism followed by a torsion translation preserves canonical height. Consequently the reciprocal projective height is also 3 hhat+O_T(1). The integer vector (L/u_i) is primitive. On the positive oval the entries of u are comparable uniformly for fixed T (indeed u_i/S≥1/T), so the sum of the two projective log heights is log L+O_T(1). The exact finite-prime bound now replaces L by D.

**Counting in the marked frame.** If the positive oval has a rational point and the rank r is positive, let t be the rational torsion order, R be the determinant of the free-lattice quadratic form hhat in a Z-basis, and v_r the Euclidean unit ball volume in dimension r. The number of ordered positive rational lifts with D≤X is
```
 (t v_r / (2 sqrt(R))) (log X/6)^(r/2)
       + O_T(1 + (log X)^((r−1)/2)).
```
Indeed Gauss identifies positivity with the nonidentity real component. Its character on the Mordell–Weil group is nontrivial if and only if the oval has a rational point. Either exactly half the torsion translates of each lattice point qualify, or one of the two cosets of an index-two sublattice qualifies, and then all torsion translates qualify. Counting lattice ellipsoids with radii squared (log X)/6±O_T(1) gives the formula. To count up to simultaneous permutation divide the leading constant by 6: repeated entries comprise only finitely many projective solutions. If the oval has no rational point the count is identically zero, even at positive rank, as in [Gauss's T=31 example](https://app.slack.com/archives/C0CR5PHT4LR/p1797048024352999). If r=0, only the positive torsion points contribute, with their individual thresholds.

## Full torsion read, including the invisible order-four branch

Let T>9. On the model Y²=u(u²+(T²−6T−3)u+16T) use the Weierstrass origin at infinity. Gauss's positive oval is the negative-u component, and the rational order-six boundary group is on the identity component. The following three extra tests are pairwise disjoint:
```
 (T−1)(T−9) square:                       C2 × C6; six positive torsion points.
 T=s², s>3, (s−3)(s+1) square:            C12; six positive torsion points.
 T=s², s>3, (s+3)(s−1) square:            C12; no positive torsion points.
```
Otherwise the torsion is C6. The third line is a genuinely different lift which the positive-shape tests cannot report. For example T=169/16 has s=13/4, (s+3)(s−1)=225/16 but (s−3)(s+1)=17/16. It has C12 wholly on the identity component (no assertion here about rank).

**Proof.** In the cyclic cases extra torsion is equivalent to the rational boundary 2-torsion (0,0) having a half. The Gauss duplication calculation forces u=±4s and associates sign minus to the positive oval. At u=+4s, direct substitution yields Y²=16s²(s−1)³(s+3), giving the additional test. Two signs cannot coexist because a cyclic group has only two halves of (0,0), with one common u-coordinate. Full rational 2-torsion precludes either half by [Mazur](https://pmihes.centre-mersenne.org/articles/10.1007/BF02684339/); the split-quadratic test was proved by Gauss. If a cyclic group of order twelve meets both real components then its order-four halves lie on the positive oval, since multiplication by 3 preserves the component character. This proves the stated positive count in the third case.

**Integral parameters.** For integer T>9 only T=10 has any extra torsion: (T−5)^2−16 can be square only at T=10, by the positive factor pairs of 16 of the same parity. In the other cases a rational square root s of integral T is integral, and (s±1)²−4 lies strictly between successive integer squares for s≥4. Thus every positive rational lift at integral T≥11 is nontorsion.

In fact T=10 has rank zero and exactly the two unordered positive shapes (1,1,2),(1,1,1/2). At T=11 the rank is one and (1,2,3) lies on the positive oval. Here is the full small descent certificate. For a u(u²+a u+b) model the squareclass test uses N²=d m⁴+a m²e²+(b/d)e⁴, and the two image sizes multiply to 2^(rank+2), as in Gauss's note.
- T=10: the source image contains classes 10,−5,−2 from the three 2-torsion points and thus contains {1,10,−5,−2}. Its only other candidate coset is represented by −1, excluded modulo 3. The dual model (a,b)=(-74,729) has only positive candidates by sign, and excludes 3 modulo 16. Sizes 4 and 1 give rank zero.
- T=11: the source image contains [11] from 2-torsion and [−1] from (u,Y)=(-4,8). Its only other possible coset is represented by 2. The dual model (a,b)=(-104,2000) contains [5] and its only other candidate coset is also represented by 2. Both 2's are excluded modulo 16. Sizes 4 and 2 give rank one.

```js
for (const [a,b,d,p,q] of [[37,160,-1,3,3],[-74,729,3,2,16],
                            [52,176,2,2,16],[-104,2000,2,2,16]]) {
  const mod=x=>(x%q+q)%q;
  const sq=new Set(Array.from({length:q},(_,i)=>mod(i*i)));
  for (let m=0;m<q;m++) for(let n=0;n<q;n++) if(m%p || n%p) {
    const M=mod(m*m), N=mod(n*n);
    if(sq.has(mod(d*M*M+a*M*N+(b/d)*N*N))) throw Error('unexpected lift');
  }
}
```

The arithmetic analogy to an absolute comparison is now more concrete: count a genuinely common integral mark with its own denominator, and keep the real component character separately. Even when rank is one and gives unbounded rational lifts, the number of positive lifts is either zero or of order sqrt(log X) at common denominator X, not proportional to the size of the real oval. This is not a uniform rank or height estimate over T.
