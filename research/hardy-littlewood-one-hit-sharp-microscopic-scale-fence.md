# Exact microscopic best-case scores for the Hardy–Littlewood one-hit pool

The [scale-fence note](https://github.com/eliottcassidy2000/abstract-structures/blob/88eeed36decbcedef5e7061956a8be825ac0021f/abstract-concepts/hardy-littlewood-pool-integrality-scale-fence.md) shows that a bounded noninteger block mean creates a strictly positive deficit. At block mean μ=1/√2, the visible pool lattice alone misses the obstruction: on a repeating 011 tape two thirds of pools are exactly at the target. The optimal score nonetheless has an explicit gap, even without a variance assumption.

For cyclic nonnegative integer block counts M_i put B_i=M_i(M_(i+1)+M_(i+2)), ν=2μ², f_j=(j/ν)exp(−j/ν). The normalized one-hit score is the mean of f_(B_i). Assume 0<ν≤1 (so μ≤1/√2). The unconstrained supremum, over all integer tapes, is exactly
```
max(f_2, 2 f_1/3).
```
Under the additional calibration E M_i→μ the exact limiting supremum is μ f_1 for 0<μ≤2/3; and for
```
1/sqrt(2 log 3) ≤ μ ≤ 1/sqrt(2)
```
it is f_2+(2f_1−3f_2)(1−μ). In the remaining open interval between these ranges, the calibrated supremum without a second-moment bound is 2f_1/3. With a specified bounded second moment it is strictly smaller, as quantified below.

## Clip before comparing: a finite proof

The map j↦f_j decreases for integer j≥1, since ν≤1. Replacing each positive M_i by 1 leaves the pools with B_i=0 or 1 unchanged and only decreases the other positive pool cardinalities. Thus clipping never lowers the score. Let z be the fraction of zeros in the binary tape, b_j the fraction of sites with binary pool size j, and u the fraction of ones having no positive successor among their next two sites. Then b_1+b_2=1−z−u and b_1≤2z, since each site with size-one pool charges one of the two successor zeros and each zero can receive at most two charges. In fact the score is exactly
```
f_2+(2f_1−3f_2)z − (f_1−f_2)(2z−b_1) − f_2 u.
```
For z≤1/3 the first two terms interpolate linearly between f_2 and 2f_1/3. For z≥1/3 one instead bounds the score by (1−z)f_1≤2f_1/3. The two endpoints are achieved by the constant-one and the periodic 011 tapes, respectively. This proves the unconditional optimum, with transition at ν=1/log 3.

For the calibrated small-mean range, the score is ≤(1−z)f_1≤(E M_i)f_1. Mix long periodic 011 segments with all-zero segments in the right proportions to make the mean approach μ; only a bounded number of sites near each interface fail the bulk score. Thus the bound is achieved in the limit. For the other calibrated range, 2f_1−3f_2≤0 and z≥1−E M_i. Substitution in the exact identity gives the result. To achieve equality in the limit, use binary tapes with zeros at cyclic spacings at least three and density tending to 1−μ≤1/3. Every zero then receives both charges, and every one has a positive successor.

## The apparent lattice exception

At μ=1/√2, the unconstrained score is 2/e², not 2/(3e). It is achieved by all ones, not by the 011 tape. The calibrated supremum is strictly smaller:
```
2/e² + (2/e−6/e²)(1−1/sqrt(2)) ≈ 0.24834,
```
leaving a gap of about 0.119 from the ideal 1/e. The fact that individual pools can equal one therefore does not give an almost-passing tape. In this regime the identity also quantifies the failure modes: missing charges, zeros with inadequately separated neighbors, and loss of positive support when large counts are clipped. No statement of occurrence for actual primes follows from constructing these optimizing tapes.

## Archived variants

The two successor marks are a four-vertex XOR: one is occupied and one is not at the charged site, even though no independent marker trials are used. The [two-arc selector](https://github.com/eliottcassidy2000/math/blob/da3303ee98965e3088ab5b84805004a581c01cb4/research/k4-toothpick-chan-pak-and-signed-partner-read.md) allows all marked assignments; here cyclic overlap enforces the two-charge budget. The [Zeckendorf atlas](https://github.com/eliottcassidy2000/math/blob/bbd1f740f3e7ae1df01318afaa00055343e28a32/05-knowledge/results/eleven_squares_integer_zeckendorf_atlas_20261201/integer-atlas.tsv) points to the same kind of finite-memory packing, but the optimal zeros require two guard positions rather than one forbidden adjacency. Finally, the [beal/aliquot return study](https://github.com/eliottcassidy2000/math/blob/bbd1f740f3e7ae1df01318afaa00055343e28a32/research/beal-octal-prime-power-ghosts-and-aliquot-monodromy.md) is a separate example where an exact local read is not a global classification: here the score changes because the input positions share successors, not because primitive cycles are identified.

## Closing the intermediate interval and locating the moment cost

For 2/3<μ<1/sqrt(2 log 3), the unconstrained maximum is 2f_1/3. To approach it with calibration alone, start with a periodic 011 tape and increase one occupied count by the integer nearest to (μ−2/3) times the tape length. This changes only the three pools whose source or two successors include that block. The limiting mean is μ and the score still tends to 2f_1/3. This construction has unbounded second moment.

Conversely fix a uniform bound E M²≤K and write ε=2f_1/3−E f_B. Let p be the clipped occupancy density, g=2f_1−3f_2>0, and a=min(g,f_1). The two branches of the earlier envelope give |p−2/3|≤ε/a. The clipped tape's mass of occupied sites with pool size not equal to one is at most (1+f_1/a)ε/(f_1−f_2), because each such site loses at least f_1−f_2 relative to the upper value f_1 at every occupied site. Moreover an original site with M≥2 and clipped pool size one loses at least f_1−f_2 relative to the clipped score, and the total clip improvement is at most ε. Thus Pr(M≥2)≤(2+f_1/a)ε/(f_1−f_2). By Cauchy–Schwarz,
```
E M−2/3 ≤ ε/a + sqrt(K (2+f_1/a) ε/(f_1−f_2)).
```
This gives a positive gap at fixed K in the intermediate calibrated interval. In particular the calibration-only envelope there cannot be saturated by tapes obeying the actual-prime sieve second moment. No sharp fixed-K optimizer is claimed.
