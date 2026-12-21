# Promote an exception-patch cap using the two-gap wheel

[Euler's graded cap](https://github.com/eliottcassidy2000/math/blob/379ac7f857ca89d29e0b40d4f0fa449f22eaf1a4/research/euler-gilbreath-exception-patches-graded-outside-caps.md) already verifies the exceptional cones at height 67 using 315 exact half-gaps, but the ordinary cones were only certified at 69. The [all-cap two-gap wheel](https://github.com/eliottcassidy2000/math/blob/1a593340bf67affac0a4b5084cb70e93b3387538/research/littlewood-gilbreath-exact-two-gap-wheel-all-caps.md) closes exactly that gap, without any new measurement.

For a chosen outside raw cap B and depth d, include the full patch of indices from e-d to e+d for every exceptional raw half-gap e>B (clip at the tape ends and merge touching patches). The ordinary-region prime chain, with jump length at most 2B, verifies the raw cap outside the exact patches. Inside patches every gap is known. Therefore each cone which does not meet an exceptional raw gap consists of positive true half-gaps bounded by B, even when it overlaps a patch. If d reaches the uniform wheel depth R(B), the wheel theorem gives cap B-2 on each of these cones. All cones meeting an exceptional gap use only the corresponding exact patch and are checked directly at the **same** depth. The conclusion is a uniform cap if these checks also give B-2. This uses the prime adjacency of the raw tape, not an invalid one-mark deep-shell claim about an arbitrary row.

## Million-gap panel

There are 1,048,576 genuine normalized half-gaps from prime 3 through 16,290,089. All the following certificate counts are independently replayed. The jump count includes the last jump in each of the disjoint ordinary segments with their endpoints included, matching Euler's convention. Separate raw gap observations include values and positions; the sparse prime chains do not supply arbitrary rank information.

| Outside raw cap | Depth | Uniform output cap | Exceptions | Exact half-gaps | Ordinary-region prime jumps | Exact cone maximum |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 76 | 2 | 74 | 3 | 15 | 116627 | 73 |
| 75 | 13 | 73 | 4 | 108 | 117645 | 64 |
| 74 | 10 | 72 | 5 | 105 | 120716 | 67 |
| 73 | 5 | 71 | 7 | 77 | 122171 | 71 |
| 72 | 8 | 70 | 8 | 136 | 123248 | 70 |
| 71 | 10 | 69 | 9 | 189 | 125676 | 67 |
| 70 | 10 | 68 | 11 | 231 | 127424 | 67 |
| 69 | 10 | 67 | 15 | 315 | 129323 | 67 |
| 68 | 11 | 66 | 21 | 483 | 132193 | 66 |

Uniform **67 at depth 10** now uses 315 exact half-gaps and 129,323 ordinary-region jumps, rather than 525 and 133,695 for a directly certified raw outside cap of 67. That saves 210 exact half-gaps and 4,372 jumps. Uniform 66 at depth 11 uses 483 exact half-gaps; uniform 71 at depth 5 uses 77. These are full-patch counts, not an assertion of optimality against selective interval reads.

## Reproduce the certificate

Sieve all primes p[0]=3 through p[N]=16,290,089, N=1048576. Set g[i]=(p[i+1]-p[i])/2, 0<=i<N. Verify the wheel bound R(B) from its formula. The exception index lists for the two central cases are:

```
B=69: 149687,325850,415067,491235,515908,566212,597309,681368,685901,733586,786920,887311,925060,941551,983013
B=68: 149687,271741,325850,415067,491235,515908,523607,566212,597309,674300,681368,685901,733586,757411,786920,887311,910186,915371,925060,941551,983013
```

For each e with g[e]>B, retain the raw indices max(0,e-d) through min(N-1,e+d). To count exact affected cones, form the union of start indices max(0,e-d) through min(e,N-d-1). At each such start repeatedly replace consecutive entries by the absolute difference on its exact d+1-gap tape, and check the single remaining value against B-2. On each contiguous run of omitted raw slots [l,h), begin at p[l] and repeatedly take the largest index k<=h satisfying p[k]-p[i]<=2B. Check primality and each jump. This certifies no other raw gap exceeds B; nothing requires the sparse witnesses themselves to be consecutive. When reproducing from the sieve, verify the exact patch indices and the lengths of all ordinary segments. The scheme gives a finite cap input, not a binary reset or a bound without raw prime data.
