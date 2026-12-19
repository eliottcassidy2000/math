# Exact first-descent phase ladder for the signed chord compiler

Extend the [previous-rung chord transfer and drift cutoff](https://github.com/eliottcassidy2000/math/blob/e0e79cce00a022708eae4529bb1a600b6bed2359/research/pell-chord-two-rail-first-descent-and-drift-threshold.md). This is an exact finite-horizon distribution for a prescribed periodic code and sufficiently large seeds, not an assertion that every Collatz orbit eventually enters such a code.

Write the slope as 2+f, f=a/q in [0,1], in reduced form. Compile a short rise to 10 and a long rise to 110, with 1 denoting the odd shortcut step (3n±1)/2. Put tau=log(4/3)/log(3/2). At a block boundary the q phases are equally represented by x=0,1/q,...,(q−1)/q: the number of long blocks in a length-m prefix is b_m(x)=floor(m f+x). Its multiplier is 3^(m+b_m)/2^(2m+b_m); it contracts iff b_m≤h_m=floor(m tau). This last threshold is exact because tau is irrational. The odds within a block strictly increase the multiplier, so first contraction from a boundary can only occur at a block end. All nonempty multiplier comparisons are strict, since powers of 3 and 2 cannot be equal here. Comparing each of the finitely many affine prefix maps An+B against n shows that for all sufficiently large legal seeds both signs have exactly this first-drop clock. Each finite prefix admits arbitrarily large legal seeds on both signs by the parity-residue compiler.

## The exact distribution

Before m blocks the phases that have already contracted are an initial interval of this grid. In units of 1/q their cumulative count is

```
C_0=0,
C_m=max(C_(m−1), min(q,max(0, q(h_m+1)−m a))).
```

Indeed the phases contracting at m (whether or not they contracted earlier) satisfy x<h_m+1−mf. The new phases are precisely x=j/q with C_(m−1)≤j<C_m. For these, put each phase into the shortcut-time bucket 2m+floor((m a+j)/q). Add q *interior* phases at shortcut time 1 (the final even bit of every block), and a interior phases at time 2 (second odd bit of every long block, starts at 10). This exhausts 2q+a phases. For f=12/29 this gives 29/29/12 at 1/2/5 exactly as on the snapped Pell chord. For f=17/24 the boundary-only counts are 7/7/7/1/1/1 at 2/5/8/27/46/65; the inside-block phases add 24 at 1 and 17 at 2. The 27 now occurs as an exact first-drop time on a *different* rational slope: f=7/10 gives boundary counts 3/3/3/1 at 2/5/8/27. These are exact compiler counts, not observations about the integer 27's standard trajectory.

## Sharp worst phase

The highest intercept x=(q−1)/q simultaneously realizes b_m=ceil(mf) for every m. Therefore for f<tau the sharp large-seed worst phase is
```
m*=min{m≥1: ceil(mf)≤floor(m tau)}
t*=2m*+ceil(m*f).
```
Here m*f in the last line means m* times f. The maximum intercept cannot first contract earlier; all others contract by that block, and the wait in bits is maximal there since every absolute prefix length 2m+b_m(x) increases in m and is pointwise maximized there. Starting in a block cannot worsen the time. In particular, m* is the least denominator of a rational in [f,tau), not the reciprocal drift bound. As f increases, the successive right endpoints and worst bit-times are (1/2,5), (2/3,8), (7/10,27), (12/17,46), (17/24,65), (39/55,149), (61/86,233), (83/117,317), (105/148,401), (127/179,485), (403/568,1539), … . The interval for a given right endpoint is open at the preceding endpoint. The actual traversal of the source-to-target chord, not its total area or perimeter, is necessary for the time-bucket law.

## Replay

For each q≤110, 0≤a≤q, a/q<tau (including repetitions of reduced slopes), scan each of the q boundary phase grid entries; count the first m satisfying 3^(m+b_m)<2^(2m+b_m) by multiplying by (3,4) or (9,8) per successive step block. Compare its bucket with the clipped-threshold sweep above. All 322,141 boundary phase comparisons agreed. For the threshold values through m=2500, verify the proposed h by 3^(m+h)<2^(2m+h) and 3^(m+h+1)>2^(2m+h+1), then select new rational records h/m by cross multiplication. Neither a floating comparison nor a Collatz trajectory computation enters the proof.

The three layers now have distinct readouts: the circle/Young area counts lattice sites, the marked width-two poset reads the previous Pell denominator, and the chord-to-parity map reads the first hitting time via lower rational approximants. This detects exactly what the marked path count alone forgets. No outer circle error or unbounded Collatz descent is inferred.
