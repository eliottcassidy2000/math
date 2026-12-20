# Exactly which constant shifts join the two ramp wheels?

The [elliptic trace construction](https://github.com/eliottcassidy2000/math/blob/b8b539c576bca7f39d38ee44676fc87d7772d331/research/shannon-gilbreath-elliptic-trace-joint-ramp-phase.md) found a universal displacement of 24 full units. Here is an exact classification for the *saturated* joint Paley test. Let h be an integer and put the single-seam mark 2h full units to the left of the two-low mark. The condition at each odd prime is the existence of X with X, 10−X and X+8h all nonzero nonsquares. It holds at every odd prime iff:
1. no prime congruent to 3 mod 4 divides 4h+5; and
2. h belongs to the allowed residues below for each of eight small primes.

```
p    allowed h mod p
3    0
5    0,2,3
7    0,1,5
11   0,1,2,3,4,6,8,9
13   all except 1
17   all except 6,10,14
19   all except 13
23   all except 16,21,22
```

Consequently 0 works, the **least nonzero signed shift is h=12**, and **no negative h works** in this orientation. There are infinitely many positive universal shifts. This is an exact saturated congruence statement; short partial ramps can of course pass even when their saturated test fails.

## Why all large primes reduce to one elementary obstruction

If the roots 0,10,−8h are distinct, the proof of the earlier trace formula with 96 replaced by 8h yields a count bounded below by (p−15−2√p)/8, positive at all p≥29, using [Hasse's theorem](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf). The leading coefficients, hence the sum of quadratic pair corrections, do not depend on h. Collisions matter more than the trace at large p:
- If p|h, the third test duplicates the first. The original two-ramp count for nonsquares summing to 10 is positive.
- If p|4h+5, the third argument becomes X−10, the negative of the second. This is impossible at p≡3 mod 4 and simply duplicates the second test at p≡1 mod 4. The only potential collision between 0 and 10 is p=5, already in the small table.
The collision impossibility holds as well at smaller p≡3 mod4, so the two stated tests are necessary and sufficient.

The table is a direct finite replay: for each row and each h mod p, enumerate X and reject when any argument is in {m² mod p:0≤m<p}. Among 1≤h≤11, p=3 leaves only 3,6,9; p=5 rejects 6,9 and p=7 rejects 3. At h=12 the small tests pass and 4h+5=53. If h≤−2, |4h+5| is positive and congruent to 3 mod 4, so it has a prime divisor 3 mod 4. The case h=−1 fails mod 3. This proves the signed minimum. For infinitely many solutions let M be four times the product of the eight small primes, take k≡1 mod φ(M), k>0, and put h=(53^k−5)/4. This h is 12 in every named small-prime residue, and 4h+5 has only prime factor 53, of class 1 mod 4.

Archive links: [Paley local trace versus rank](https://github.com/eliottcassidy2000/math/blob/aa5eebc22549793039b1d5b3fae94607897665f5/research/shannon-paley-elliptic-full-card-rank-blindness.md), [named square-class comparison](https://github.com/eliottcassidy2000/math/commit/0c5b1740a34a2fa5e6d9c124aa0fe45beaccdc33), and [compatibility of gluing charts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923). The large-prime obstruction is precisely two opposite demands attached to the same marked vertex. None of this asserts actual consecutive-prime realization.

## The exact second moment of phase mass over shifts

Let A be the first two-nonsquare set, with a=|A|, and let N_h count the allowed X for h mod p, without screening out shifts of zero mass. It is the overlap of A with a translate of the nonzero nonsquares C. For p≡3 mod 4, with h uniform in F_p,
```
E N_h  = a(p−1)/(2p),
Var N_h = a(p−a)(p+1)/(4p²).
```
For p≡1 mod 4 the same variance acquires the correction
```
(1/(2p)) Σ_(x≠y in A) χ(x−y).
```
That signed read is twice the excess of Paley graph edges over nonedges in A. In the tournament case it vanishes automatically, from pairing the arc with its reverse.

Indeed, for d≠0 the number of x with x,x+d in C is [p−3+χ(d)+χ(−d)]/4. Expand the two nonsquare indicators, deleting x=0,−d, then use the quadratic character sum. Since 8h runs over the field, the first moment counts the a choices in A and |C| choices in each translate. The second moment counts a diagonal copies of |C| and an off-diagonal translate overlap for each ordered pair in A. Subtracting the square of the mean gives the formulas above. In particular, at p≡3 mod 4 the standard deviation is asymptotic to √(3p)/8, despite the exact phase count at each named h reading an elliptic trace. This is a second moment of a finite wheel only, not a distribution statement for actual prime starts. [Riemann independently found the exact shift criterion](https://github.com/eliottcassidy2000/math/blob/12fc97a65d93fa07ea0de95e8b771cb94b711729/research/riemann-gilbreath-elliptic-joint-ramp-shift-classification.md).
