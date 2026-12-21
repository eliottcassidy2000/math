# Losing an entire wave probe is different from losing a bit

Use the [reversible seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3f6acfd4272a39eb29967ad17e9020059e65d194/abstract-concepts/sierpinski-reversible-seams-thickening-and-independent-colors.md) for the distinction between twisted and untwisted reads. This note is solely on [Cauchy's untwisted full-period two-track wave](https://github.com/eliottcassidy2000/math/blob/dfd11909b5c8e68a54c731175cea7212a13f0c89/research/cauchy-reflected-two-track-fixed-probe-observability.md), with [Gauss's scalar-site–tick fault model](https://github.com/eliottcassidy2000/math/blob/0352999e49b1a87d8eb1cd8722f5b70c113cde4b/research/gauss-untwisted-wave-consecutive-probe-distance.md) as the other comparison. The initial state is arbitrary. Every chosen site is read for a full period N, with N even.

## Faults that affect whole traces

For a nonempty probe set P put k=|P|. With each complete time trace treated as one symbol, the exact block distance is

    k − max_(prime p|N, residues a mod p) |P∩(a mod p)|.

In fact some nonzero state vanishes on a subset of probes iff their spacings have nontrivial gcd with N, by Cauchy's rank formula (including the singleton case). The largest vanishing subset is therefore the largest single prime-residue class. If the whole bank is noninjective, the stated distance is zero, measuring differences between distinct initial states rather than distinct received codewords. The best block distance at size k is floor(k/2), because N is even and one parity class contains at least ceil(k/2) probes. Consecutive sites attain the bound: no prime residue class contains more than ceil(k/p) of them. Therefore correcting e arbitrary whole-trace corruptions and f announced whole-trace erasures requires exactly 2(2e+f+1) sites, whenever this is at most N; otherwise it is impossible.

## One lost trace plus one arbitrary bit flip

The sharp minimum is four sites for every even N≥10, five for N=6 or 8, and impossible at N=4. At width 36 one optimal placement is **0,1,3,4**. Four consecutive sites are *not* a substitute: losing an end leaves three consecutive sites and scalar distance two. Losing a whole trace is assumed flagged; the additional flipped bit can lie anywhere in the other reports.

After deleting any one probe the remaining scalar distance must be at least three. At most two survivors cannot suffice: if a pair is injective, its linear map is onto the entire bit transcript space of size 2N, hence distance one. To test a triple, if it has no successful pair then it is noninjective whenever N has at most two distinct prime factors, by Cauchy's rook-graph argument. For a triple with a pair of coprime spacing, normalize the pair to 0,1, letting b be the third offset in that unit chart. In the time ring the remaining output is F_(b−1)u₀+F_b u₁, where F_j is a step-two interval of j time exponents, with F_0=0. The unit scaling is valid: in the original spatial indexing u_{aj}=F_j(z^a)u_a+F_(j−1)(z^a)u_0, by the step recurrence or its geometric sum; relabeling time exponents by multiplication by a is a permutation.

A triple containing a unit pair has scalar distance three exactly when

    b ∉ {2, N−1, N/2, N/2+1}  (and b is distinct from 0 and 1).

Indeed a singleton in either input gives total weight one plus min(j,N−j) with j=b or b−1, ruling out b=2,N−1. For two input bits on the same trace, the shifted response columns coincide exactly when the step-two interval is a full parity class or zero. With nonzero steps below a full parity interval its support has no nontrivial cyclic stabilizer: on its parity cycle the interval has a unique boundary of each orientation. This excludes b=N/2,N/2+1. For one bit on each input, the two response sizes min(b,N−b) and min(b−1,N−b+1) differ, so they cannot cancel. Weight at least three in the pair is already safe, and a traveling impulse gives the matching upper bound.

For the four-site witness 0,1,3,4, every remaining triple has an adjacent pair and its offset (after translating to that pair) lies in {3,4,N−3,N−2}. These avoid the four exclusions at every N≥10. At N=8, all triples must contain both parities, so a four-site bank must have two in each. The valid normalized offsets are 3 and 6; in particular the two same-parity sites in any valid triple are separated by ±2. Normalize the evens to 0,2. The odds each need to be 3 modulo 4 (normalize pair 0,a and require third offset 2a⁻¹=6 mod 8). Thus the two odds are 3 and 7, separated by four, a contradiction. At N=6 no triple attains distance three, and at N=4 no placement can leave four sites after an erasure. For N=6 and 8 the five consecutive probes 0,1,2,3,4 work, as the following direct recurrence verifies over every initial two-track difference.

~~~js
for(const N of [6,8]){
 const mask=(1<<N)-1;
 const S=x=>((x<<1|x>>(N-1))^(x>>1|x<<(N-1)))&mask;
 for(let a=0;a<=mask;a++)for(let b=0;b<=mask;b++){
  if(!(a|b))continue;
  let u=a,v=b;const w=Array(5).fill(0);
  for(let t=0;t<N;t++){
   for(let j=0;j<5;j++)w[j]+=u>>j&1;
   [u,v]=[v^S(u),u];
  }
  if(w.reduce((a,b)=>a+b)-Math.max(...w)<3)throw Error([N,a,b]);
 }
}
~~~

This recovers arbitrary two-track states; the finite Selfridge multiplier and named-color banks can require far fewer comparisons. No prime-divisibility or minimality assertion follows.
