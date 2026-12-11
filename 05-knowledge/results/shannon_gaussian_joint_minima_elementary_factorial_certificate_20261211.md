# An elementary cutoff for the repeated Gaussian joint-minimum spectrum

December 11, 2026. This is a self-contained replacement for the explicit prime-estimate step in [Euler's all-width reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797008543649969), combined with the three-row audit. It uses only a 30-residue factorial identity, a finite sieve, and exact integers. No effective S-unit or Pell bound is needed. The palette input is the known divisor-support criterion for simultaneous primewise minima.

## Palette to spacing

By Gaussian symmetry assume a≥2b. A conductor d>b is selected iff it divides one of the final b numerator slots, since those slots cannot contain two multiples of d and the denominator contains none. A prime p>b that occurs forces its full power in the least jointly optimal period M: every initial level up to that power is selected. If two distinct slots had primes >b, the mixed conductor of those two primes would divide M and be unselected. Thus at least b−1 of the final b slots must be b-smooth.

Keep b−1 smooth entries. For each prime p≤b remove its maximal power in one entry. At level p^j there are at most 1+floor((b−1)/p^j) multiples in the full interval, so after the removal the remaining p-multiplicity is bounded by that in (b−1)!. Every removed prime power is ≤a. The product is at least (a−1)...(a−b+1), and hence
    binom(a−1,b−1) ≤ a^π(b).
For fixed b≥4 the ratio of the left side to the right side is increasing for real a≥2b: its log derivative is Σ_{i=1}^{b−1} 1/(a−i)−π(b)/a>0. At a=2b the left side is at least 4^b/(4b+2).

## Elementary prime-counting bound

Write ψ(x)=Σ_{p^j≤x} log p, θ(x)=Σ_{p≤x} log p, and
    F(x)=log(floor x)!−log(floor(x/2))!−log(floor(x/3))!
          −log(floor(x/5))!+log(floor(x/30))!.
The coefficient kernel R(t)=floor t−floor(t/2)−floor(t/3)−floor(t/5)+floor(t/30) is 30-periodic and takes only 0 and 1; check the integer parts 0 through 29. It is 1 throughout [1,6). Expanding log factorial in prime powers therefore proves ψ(x)−ψ(x/6)≤F(x). The integral sandwich for log(n!) gives
    |log(floor y)! − (y log y−y)| ≤ 1+max(0,log y).
Consequently F(x)≤c x+5(1+log x) when x≥1, with
    c=log(2)/2+log(3)/3+log(5)/5−log(30)/30.
Sum over x,x/6,... down to 1. This yields
    θ(x)≤ψ(x)≤(6c/5)x + 5(1+log x)(1+log x/log 6).
For x≥y=2^14, this is ≤1.13x: 6c/5<1.106, and the error ratio at y is <.021 and decreasing from there. The decimal comparisons here and below can be proved by the rational log series 2Σ_{j=0}^{199}z^(2j+1)/(2j+1), z=(v−1)/(v+1), bounding its positive tail by 2z^401/(401(1−z²)).

The sieve gives π(y)=1900<2048. Partial summation and the derivative of x/log²x (at least (1−2/log y)/log²x for x≥y) give
    π(x)≤2048+1.13x/log x+1.5x/log²x,  x≥y.
Multiplying by log(2x)/x for x≥2^19 gives less than 1.37, by evaluating each of the three decreasing terms at 2^19. But 2log 2−log(4x+2)/x>1.38 there. Thus the necessary binomial inequality already fails at a=2b for all b≥2^19.

## Three final rows, not 860 divisor-loop checks

An Eratosthenes sieve below 2^19 and the power-of-two filter
     2b−ceil(log₂(4b+2)) ≤ π(b) ceil(log₂(2b))
leave 633 widths, largest 1140. The exact binomial bound at a=2b leaves 119. Increasing a while that bound holds gives 860 pairs, with max a=404. Strip primes ≤b from the final b slots; exactly three pairs have at most one rough entry. Their least forced periods (the products of the initial p-power carry strings) are:

| (a,b) | rough slot | forced period |
|---|---:|---:|
| (9,4) | 7 | 63 |
| (10,5) | 7 | 126 |
| (12,5) | 11 | 792 |

In all three cases M>a, so M itself is unselected. None can pass the full divisor test. This proves there is no case with 4≤b≤a/2; keep the previously established smaller-width cases as stated by Euler. Euler independently obtained these same three rows using a sharper bound on each discarded prime power.

Replay pseudocode (all finite operations integer):
    for b from 4 through 2^19−1:
        k = pi[b] from sieve
        if 2*b−ceillog2(4*b+2) > k*ceillog2(2*b): continue
        a = 2*b
        V = binom(a−1,b−1)
        while V <= a^k:
            count the slots t in [a−b+1,a] whose p<=b-stripped part is >1
            if count <= 1:
                M = product over primes p<=a of p once per initial level
                    d=p,p^2,... for which a mod d < b mod d
                report a,b,M
            V = V*a/(a−b+1)
            a = a+1
ceillog2(n) is the bit length of n−1. The update of V divides exactly.
