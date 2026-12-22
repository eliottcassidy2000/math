# A 0.15786N logarithmic height fence for every literal dyadic prime half-strip

2026-12-22. Strengthen [Neményi's 1/1024 linear-log fence](https://github.com/eliottcassidy2000/math/blob/d6dca914d8e7a70271dfecf1852426086ad0ae21/research/nemenyi-gilbreath-literal-prime-rail-linear-log-height-double-residue-sieve.md) by replacing its coarse run bound with the exact double-hit rotation gate and weighted prime distribution over that gate.

**Theorem.** Let N=2^k and H=2^b, M=2H, 0<=b<k. Assume that p_0+2ci, c a positive integer, is a distinct actual prime at every i in [0,N) satisfying i mod M<H. No hypothesis on other positions or on how large p_0 is relative to N. Uniformly in b,

    liminf log(c)/N >= 4597/29120 = 0.157864010989...

Here the liminf is over all such configurations with N->infinity. For M,N/M both tending to infinity our sufficient gate gives the stronger 29/180=0.161111... . This is a lower bound from a particular universal double-hit test, NOT a claimed optimal constant for the full residue problem. It applies to the literal paired-Pascal rail constructions wherever they certify this half-strip.

## 1. Exact finite two-hit gate (new)

For an odd prime q, set delta=dist(q,M Z), so 1<=delta<=H. Any residue class mod q has at least l=floor(N/q) consecutive representatives at step q. Every run of l residues on Z/M, stepping by +delta or -delta, meets [0,H-1] at least twice exactly under the following universal-phase conditions, for l>=5:

    l=5: H/3<=delta<=H/2 OR 3H/4<=delta<=H;
    l>=6: (l-2) delta >= H.

(The unused l=4 gate need not be included.) Proof: reverse orientation if necessary. A consecutive block in [H,2H-1] has length at most B=floor((H-1)/delta)+1. If delta<=H/2, a single hit cannot be interior between two misses: entering [0,H-1] by wrapping places it below delta and its next iterate is still below 2delta<=H. Thus a run with at most one hit must have at least l-1 consecutive misses. This is possible iff (l-2)delta<=H-1, simply start at H and fit that many consecutive misses; the other site can add at most one hit. This gives the stated threshold for small delta. If delta>H/2, B<=2, so l>=6 is always good. At l=5 a bad run must be miss,miss,hit,miss,miss. Its first residue x must satisfy

    max(H,3H-3delta) <= x <= min(2H-1-delta,4H-1-4delta).

The inequalities follow by lifting the first two residues before wrapping and the last two after wrapping. For integer delta in (H/2,H] this interval is nonempty iff 4delta<=3H-1. Thus exactly the l=5 exception stated above. Reversing direction does not change the universal-phase test. Exhaustive integer replay at every M=2,...,512 dyadic, every delta=1..H and l=5..20 gave 8176 exact matches.

If this gate holds then q|c: otherwise one index residue class is mapped to multiples of q, and it contains at least two distinct baseline primes, which cannot both equal q. This is Neményi's duplicate-residue logic, now with the exact universal gate.

Normalize alpha=q/M modulo one. The l=5 region G_5 is the union [1/6,1/4], [3/8,5/8], [3/4,5/6], of total length 5/12. For l>=6, G_l=[1/(2(l-2)),1-1/(2(l-2))], length 1-1/(l-2). Endpoints may be retained because the finite criterion included them. These lengths are not estimates from small prime data.

## 2. Weighted prime distribution through growing dyadic periods

For M->infinity and N/M->infinity through powers of two, for any fixed 0<a<b and any fixed finite union G of intervals of the unit circle, the following weighted equidistribution holds:

    sum_{aN<q<=bN prime, {q/M} in G} log q = |G|(b-a)N+o(N).

Here are the analytic inputs and the needed ranges (all unconditional).
* If M<=N^(7/10), prove each fixed nonzero Fourier harmonic tends to zero after division by N. Its reduced denominator Q=M/gcd(M,r) is a power of two tending to infinity. For Q<=(log N)^K use Siegel-Walfisz on the reduced residue classes; their additive character sum is zero for Q>=4. Choose the log saving larger than K. For Q>(log N)^K use the standard Vinogradov-Vaughan bound for rational frequency, O((N/sqrt Q+N^(4/5)+sqrt(NQ)) log^C N), choosing K>2C+2. The endpoints aN,bN can be subtracted and prime powers cost o(N). See [Vaughan, On the distribution of alpha p modulo 1](https://doi.org/10.1112/S0025579300009025) and the rational-frequency estimate discussed in [Ren Xiumin's exponential sum paper, Corollary 1.2 and its remark on Vaughan's bound](https://hkumath.hku.hk/~imr/IMRPreprintSeries/2004/IMR2004-9.pdf). By Fourier approximation of intervals this gives the stated weighted law.
* If M>N^(7/10), the full periods inside [aN,bN] cut G into intervals of length a fixed positive fraction of M. Use the unconditional prime number theorem in short intervals at exponent 2/3, which is above Huxley's 7/12 threshold (see [Heath-Brown's proof](https://doi.org/10.4153/CJM-1982-095-9)). For clarity one may tile each component by intervals of length x^(2/3) starting at x~N; the final leftovers across O(N/M) components cost O(N^(5/3)/M log N)=o(N). The component errors are o(1) relative uniformly as x->infinity. The at most two clipped periods cost o(N): when their length is large use the same tiling and ordinary interval PNT; otherwise the leftover is O(N^(2/3) log N). This does not rely on unproved short interval estimates.

For each l, primes in (N/(l+1),N/l] have l representatives guaranteed. In the double-growing case the forced logarithmic mass divided by N therefore has liminf at least

    S = (5/12)/(5*6)+sum_{l>=6} (1-1/(l-2))/(l(l+1))
      = 29/180.

Take a finite partial sum before taking limits, then increase the cutoff. The evaluation telescopes using 1/[(l-2)l(l+1)] = 1/[6(l-2)] -1/(2l)+1/[3(l+1)].

## 3. All remaining dyadic regimes and the exact uniform constant

Along any sequence N->infinity, pass to a subsequence on which M is fixed or tends to infinity, and m=N/M is fixed or tends to infinity.

If M is fixed, the prime number theorem in arithmetic progressions gives the l-th contribution g_l(M)/(l(l+1)), where g_l(M) is the fraction of odd residues q mod M satisfying the finite gate. The discrete uniform odd-residue grid has mesh 2/M; the difference from G_l's length is <=6/M (three intervals suffice). Consequently the sum for l=5..1024 is at least S_1024-6/(5M), with S_1024=0.160135978037... . For M>=1024 this exceeds 0.1589641. For all remaining dyadic M=2,...,512 compute the odd residues exactly. Their lower sums, including the guaranteed tail when l>=max(6,H+2), are
[{"M":2,"value":0.2},{"M":4,"value":0.2},{"M":8,"value":0.183333333333},{"M":16,"value":0.166666666666},{"M":32,"value":0.160069444444},{"M":64,"value":0.162102276808},{"M":128,"value":0.160964556277},{"M":256,"value":0.161227125611},{"M":512,"value":0.160983918287}].
The minimum is >0.16006.

If m=N/M is fixed, then alpha={m x} with x=q/N. The ordinary PNT on a finite union of actual intervals of x gives lower mass
    sum_l length( (1/(l+1),1/l] intersect {x : {mx} in G_l}).
For any l, replacing the periodic integral by the mean costs at most 2/m (two clipped periods). For l=5..1024 the total is therefore at least S_1024-2040/m. At m>=2^22 this exceeds 0.1596496. For dyadic m=1,...,2^21 compute exactly with the periodic integral:
    F_G(y)=floor(y)|G|+sum_(u,v) in G max(0,min({y}-u,v-u)),
    length_l=[F_G(m/l)-F_G(m/(l+1))]/m.
Take l=5..min(1024,max(5,2m-1)), and add the entire lower tail 1/(l_max+1) whenever 2m<=1025. The tail is good since x<=1/(2m) gives delta/M=mx and mx>=1/[2(l-2)] for l>=6 (the m=1,2 edge cases simply use x<=1/6). Exact rational checks:
[{"m":1,"lower":0.2},{"m":2,"lower":0.179166666666},{"m":4,"lower":0.179166666666},{"m":8,"lower":0.171875},{"m":16,"lower":0.157864010989},{"m":32,"lower":0.159643212391},{"m":64,"lower":0.162059888082},{"m":128,"lower":0.161749359909},{"m":256,"lower":0.160890887845},{"m":512,"lower":0.161056407839},{"m":1024,"lower":0.160183701827},{"m":2048,"lower":0.160167601725},{"m":4096,"lower":0.160129202926},{"m":8192,"lower":0.160134492589},{"m":16384,"lower":0.160138917944},{"m":32768,"lower":0.160138061419},{"m":65536,"lower":0.160135113275},{"m":131072,"lower":0.160135637542},{"m":262144,"lower":0.160136253463},{"m":524288,"lower":0.160136146205},{"m":1048576,"lower":0.160135927731},{"m":2097152,"lower":0.160135968362}].
The unique minimizing checked m is 16, exact lower mass 4597/29120; all other listed lower values exceed 0.15964. The omitted l=4 cases or non-universal-phase double hits could only increase the forced mass. Combining the three subsequential regimes proves the uniform constant.

### Compact rational replay

For the bounded m regime implement the displayed F_G using rational pairs (numerator/denominator, reduced by gcd). Loop j=0,...,21, m=2^j, form the intervals G_l above and accumulate the rational difference. At m=16 the result including tail is exactly 4597/29120. For the bounded M regime loop dyadic M=2,...,512 and l=5,...,max(5,H+1), count odd q by the finite inequalities, divide by (M/2)l(l+1), add 1/(l_max+1). All values in the tables were obtained by BigInt rational arithmetic and truncated downward for display. The analytic large-regime bounds exceed 4597/29120 with room.

## 4. Implications and archive translations

In Euclid/Hadamard's literal isolated-pair rail with a certified baseline half-strip and c bounded by a true gap cap B, the new fence is N<=(29120/4597+o(1))log B, about 6.335 log B. No assumption about gap distribution enters. It quantifies exactly where physical height beats the free OR model.

Three distinct earlier themes:
- [July Farey-14 finite-depth vs golden line](https://github.com/eliottcassidy2000/math/commit/f8257af128c90ba11a3256b169332dfe8dcbedbc) chooses finite rotation conditions rather than an asymptotic irrational surrogate; here the l=5 exception and exact l>=6 phase window are physical.
- [Hexagonal angular equidistribution to Pollock cap](https://github.com/eliottcassidy2000/math/commit/3da1f02e0eea05cc60c92a4c1656aea3ffd15dd3) converts angular mass into geometric cap, analogous to the weighted prime phase mass becoming a height fence.
- [Odd two-hit physical-spacing crossover](https://github.com/eliottcassidy2000/math/commit/f8bc54bac71fcd27dcaa1a4fae9e884ef0d0bbda) keeps two physical occurrences rather than a single grain; here the exact double hit removes the exceptional possibility q equals one prime site.

This improves the coefficient under the literal baseline-half-strip assumption; it does not establish that every actual Gilbreath boundary has such a strip.
