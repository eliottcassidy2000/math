# One raw cubic score moment decodes the carpet except at multiples of three from six onward

Companion to [the two-moment exact isomorphism theorem](https://github.com/eliottcassidy2000/math/commit/e157ce4c4af0811dbfdaeff506b39623eca6de4b). This is an exact, unexpected 3/6 resonance in the user's four-type tournament encoding. It is not a claim about the general tournament sequence.

Use the same N=4^r, V=sum 16^i v_i (v_i=5,3,3,1), S=sum64^i s_i (s_i=0,+1,-1,0). Since E[D]=mu=(N-1)/2,
```
E[D³] = mu³ + (3/8)(N-1)V + (3/4)S .
```
Thus a single raw cubic moment is equivalent to C=(N-1)V+2S. Two words collide precisely if (N-1)U=−Delta S, U=Delta V/2=sum16^i u_i. Each difference pair (u_i,c_i) with c_i=Delta s_i is either (0,0) or an integer point on the diamond |u|+|c|=2. All eight boundary choices occur from actual ordered pairs of the four types. In particular (±2,0) is transitive/strong, (0,±2) is opposite chiralities.

## Coprime exponent theorem

If gcd(r,3)=1, the raw cubic moment alone is injective. Reduce Delta S modulo N-1=4^r-1. The exponent positions 3i are permuted modulo r, so the folded sum has a coefficient in [-2,2] at each of the r base-four sites. Its absolute value is at most 2(4^r-1)/3 < N-1. Divisibility hence implies this sum is exactly zero. A signed base-four word with digits in [-2,2] can only sum to zero if each digit is zero (reduce modulo4, strip one digit, repeat). Thus every c_i=0, then U=0 and every u_i=0 by base16. The words coincide.

## Complete resonance law when r=3k

Put N=64^k. Reduction modulo N-1 now folds three coefficients c_j,c_(j+k),c_(j+2k) into one base64 site j. Their sum lies in [-6,6], and the folded polynomial has absolute magnitude <N-1. The same divisibility/stripping argument shows every folded triple sum must vanish. Consequently
```
Delta S/(N-1) = sum_(j=0)^(k-1) 64^j ( -c_j + N c_(j+2k)).
```
The collision equation is then
```
sum_i 4^(2i) u_i = sum_j 4^(3j) c_j - sum_j 4^(3(j+k)) c_(j+2k).
```
This is an exact coefficient-by-coefficient identity, not merely equality with carries. To prove it, subtract the two sides. Each difference coefficient lies in [-4,4]; only a site divisible by6 can possibly have magnitude4, because only there can a term from each side overlap. At the first nonzero coefficient, divisibility by4 forces ±4; but the next site is neither an even exponent nor a multiple of3, so its coefficient is zero, and the carry ±1 cannot cancel. Contradiction. Thus the two coefficient lists agree exactly.

This gives the complete constructive collision test: three c's sum to zero on each mod-k fiber; u_i=0 unless i is divisible by3; for even j, u_(3j/2)=c_j and for odd j, c_j=0; for even j+k, u_(3(j+k)/2)=−c_(j+2k) and for odd j+k, c_(j+2k)=0. Also at every physical position the pair (u_i,c_i) lies in the actual diamond above. These conditions are sufficient by reversing the equations.

### First collision precisely r=6

For k=1 the constraints give c_2=0, c_1=−c_0, u_1=u_2=0, u_0=c_0. At position1, u=0 forces c_1 even; a nonzero c_0 would be ±2. But (u_0,c_0)=(±2,±2) is outside the diamond. So r=3 is also injective.

For any k>=2 select j=0 when k even, j=1 when k odd. Then j<k and j+k even. Put c_j=0, c_(j+k)=2, c_(j+2k)=−2, all other c=0. Put u_(3(j+k)/2)=2, other u=0. These three nonzero positions are distinct for the stated range of k. Each pair is a legal difference (opposite chiralities on the two c sites, transitive/strong on the u site). They satisfy the complete collision law, so an actual pair of different words with equal raw cubic moment exists at every r=3k>=6. The other r−3 positions may be filled identically in 4^(r−3) ways.

Thus the raw cubic score moment is an isomorphism invariant which is a COMPLETE decoder precisely for r=1,2,3,4,5 and all r not divisible by3. At 6 and its higher multiples of3 the collision is a three-site seam, not a generic information loss. This is why the two central moments provide the uniformly correct readout.

## Exhaustive finite replay

Using BigInt, enumerate every word for r=1..9 and C=(4^r−1)V+2S. Distinct counts:
1:4; 2:16; 3:64; 4:256; 5:1024; 6:4032 of4096; 7:16384; 8:65536; 9:254016 of262144. With letters 0 transitive,1 source chiral,2 sink chiral,3 strong, inner-to-outer, first r6 pair is 001020 vs 002310, and first r9 pair 000010020 vs 000020310. All exact arithmetic. The analytic proof gives every injective depth and explicit witnesses at all other depths.

Roots:
- [Weil complete binary rational canonical carpet](https://github.com/eliottcassidy2000/math/commit/3878e66dcfac2d05341e00d3ff19578e86916acb): repeated factors can hide a named orientation in one projected readout.
- [A203069 phase-resolved prime-gap pulse](https://github.com/eliottcassidy2000/math/blob/1bf8bf41e0bb80e4bcfda4412ae80df61aca0863/research/heraclitus_A203069_phase_resolved_prime_gap_pulses_20261213.md): keep signed congruence fibers rather than only totals.
- [Mixed row-column Smith missing direction](https://github.com/eliottcassidy2000/abstract-structures/commit/d06f1b807dee7b1d3e081d47690a6888fd91d365): a projected scalar alias is precisely resolved by two complementary named registers.
- [Nine-clock ternary full graph census](https://github.com/eliottcassidy2000/math/commit/d9e19eb54e45c4adc35237f44c613127a0071655): related 3+1/ternary geometry, but a distinct family.

This is a rigorous finite recursive theorem. The appearances of 3 and 6 refer to exact exponent-multiplication resonance here; they are not evidence that ordinary automorphism towers or Fermat primes have the same obstruction.
