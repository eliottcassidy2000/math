# An effective finite search for the exact maximizing CRT banks

[The fifth certified prime](https://github.com/eliottcassidy2000/math/blob/c2923ade36896b40e539d6f43e63af0ac9000b6a/research/euler-gilbreath-crt-fifth-forced-prime.md) narrows the common prefix. [Eventual greediness and compactness](https://github.com/eliottcassidy2000/math/blob/51b464606d7632b7b2f78df580207587e3f25c91/research/gilbreath-crt-optima-eventually-greedy-finite-many.md) give finitely many exact optimizers but do not bound their individual entrance prefixes. Here is an **effective finite roster of greedy tails containing them all**, using the explicit cube input. It does not certify entrance at the fifth prime, nor decide equality of two different real tail sums.

## An effective scale-separation threshold

Take J₀=2^(2^52)>exp(exp(34)), so the [explicit cube entrance theorem](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/research/euler-gilbreath-crt-greedy-explicit-cube-entrance.md) applies below 1/J₀. Set L=log(100J₀). For y≥J₀ applied to shifted coordinates p−27, two successive cube intervals put two distinct shifted primes within 12(y+27)^(2/3) above y. In particular they fit inside a relative neighborhood of width 10⁻⁶, uniformly at these scales. The cube bound is [Cully-Hugill's explicit interval result](https://arxiv.org/pdf/2107.14468#page=14).

Choose an integer Q₀≥1000J₀ with

    Σ_{1000J₀ ≤ p−27 ≤ Q₀} 1/(p−27) > 1,

by ordinary enumeration; divergence of the prime reciprocal sum makes this a finite search. Put Q=2^400 Q₀. We claim that in any exact optimizer, if a selected weight x=1/P has P>Q then the next selected weight is less than x/4.

If not, the two selected weights x≥y≥x/4 force every shifted prime in [1/(x+y),1/(x+31y/32)] by the [missing intermediate prime rule](https://github.com/eliottcassidy2000/math/blob/51b464606d7632b7b2f78df580207587e3f25c91/research/gilbreath-crt-optima-eventually-greedy-finite-many.md). This first filled interval has lower endpoint ≥P/2 and log width ≥log(160/159)>0.006. In log coordinates, obtain the next filled interval from [l,h] by

    [l,h] ↦ [l+0.001+log(0.501), h−0.001+log(0.507)].

Indeed above each log level in [l+0.001,h−0.001], pick two shifted primes within relative width 10⁻⁶; their forced interval contains all shifted primes between 0.501 and 0.507 times the level in ordinary coordinates. The error 10⁻⁶ fits strictly inside [1/2,32/63] with the displayed margins. The new log width grows by more than 0.009, while each endpoint decreases by less than one. Run 230 iterations, then keep going until the lower endpoint first lies at or below L+1. The initial scale Q is more than large enough for the 230 steps; all intervals used for looking up primes have lower endpoint above L. From step 230 onwards the width is greater than two so the intervals overlap. Their union covers [L+1,log P−231], hence contains [log(1000J₀),log Q₀]. Every prime in the defining sum for Q₀ would be selected. This exceeds even the total crossover budget (<1), a contradiction.

## Bound the first prime after Q using a rational denominator

Use shifted coordinates throughout. Let D=∏_(389≤p≤Q+27)(p−27). In any exact maximizing bank, take its restriction through Q and let U be the normalized advantage there. This is the exact integer CRT difference divided by the product for the selected primes. In particular U≥1/D because the restriction is strictly winning by the [infinite attainment theorem](https://github.com/eliottcassidy2000/math/blob/4246a9b104248446c9417c07935867b9b6df4137/research/gilbreath-crt-exact-supremum-compactification.md).

Let p be the first selected prime after Q, x=1/(p−27), and m the tail mass including x. The above separation gives m≤4x/3. Changing the advantage by adding this tail has absolute cost ≤16m: telescope each factor product separately and sum 4·1+4·2+1·4 over the three channels. The final advantage is zero, so

    1/D ≤ U ≤16m ≤64x/3,
    p ≤ 27+64D/3.

After this prime the further mass is m′≤x/3. Its affine cap satisfies |t−m′|≤45(m′)² by the quadratic product bound and V≥0.4. Hence t<x/2<1/J₀: all primes above the new cutoff are unused and the explicit greedy entrance condition holds. This combines the atlas's two ideas of preserving the marked prime capacity and reading a single global overlap: the geometric separation bounds masses, and the exact rational denominator prevents the first actual site after Q from escaping the finite roster.

## The finite roster and what can be certified

Enumerate subsets of primes through Q+27 that contain the forced prefix. Append a candidate next prime in (Q+27,27+64D/3]. Discard a branch unless its rational score is positive, V≥0.4, and 0<t<min(x/2,1/J₀). Also keep only branches for which the mass interval from its prefix to its fractional cap lies inside (log 2,log 3); the margin is large here and can be tested using any rational inner interval containing the certified crossover and these caps. The remaining branches each define one exact greedy sum. Every optimizer occurs in the roster. Conversely the finite prefixes of each retained greedy branch are honest finite winning banks by construction; no branch value can exceed the true supremum. Thus the crossover is exactly the **maximum of an explicitly constructible finite list of computable real sums**.

For each branch, exact rational partial sums and its current affine remainder give lower and upper endpoints. Strictly suboptimal branches will eventually be eliminated by interval comparison. That need not decide equality of branches or certify that elimination has finished if more than one maximizer survives. The construction is astronomical; its point is effectivity and an exhaustive stopping bound on the *non-greedy* part, not a practical alternative to the near-prefix prime certificates.
