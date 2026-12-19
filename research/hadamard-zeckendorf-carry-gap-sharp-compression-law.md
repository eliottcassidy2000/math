# Sharp compression rate for the count-weighted carry-gap law

This follows the [two persistent gap atoms per layer](hadamard-zeckendorf-gap-law-two-atoms-and-prime-adjacency.md), the [exact spacing law](hadamard-zeckendorf-exact-carry-mesh-and-rule90-transport.md), and the [deepest-mark atom](zeckendorf-carry-stack-superlacunary-and-deepest-atom-law.md). The gap label is the ordered pair of its delimiting marked cuts; lengths are distinct, so either decodes the other. The results below are for uniform *count-weighted gaps*, not the gap containing a uniform phase point.

## Cut-count survival bound

Write C_h for the mod 2^h cylinder where the older cut h is present and b_h={(2^h−1)α} for its position. If C_(h+d)⊂C_h, then the two cut positions differ by 2^h times the difference of (2^d−1)α from an integer. This follows from the marked address equality of their integer parts modulo 2^h. Since the positions are less than 1 apart, ||(2^d−1)α||<2^(-h). The quadratic norm gives >1/(3(2^d−1)); thus d≥h−1. This uses only effective, elementary spacing, not a Diophantine approximation theorem with uncontrolled constants.

Each of the two gap types born at h initially has expected multiplicity 2^(-h) per fine cell. A later cut can destroy occurrences only on a cylinder inside C_h. The total mass it can destroy, summed over all such later cuts, is at most sum_{s≥2h−1} 2^(-s)=2^(2−2h) for h≥2. Normalize by limiting expected gap count 2. The two atom probabilities satisfy uniformly

```
p_(h,±) = 2^(-h-1) (1 + O(2^(-h))).
```

Here ± refers only to the side of the new cut at birth, not to a phase sampled from that gap. It follows that the high-layer pair becomes balanced and that for cutoff H the total omitted count mass is

```
ε_H = 2^(-H) + O(4^(-H)).
```

In the infinite law, keeping the 2H+1 largest atoms and suppressing all others has exactly this error for all sufficiently large H. Indeed all the finitely many shallow atoms have positive mass, and eventually the smallest atom at level h outweighs the largest at h+1 by the displayed uniform estimate. There is no alternative bounded dictionary capturing more count mass than the largest atoms; normalize the kept distribution and its total variation distance from the full law is the omitted mass.

## The omitted bucket has almost exactly three bits of entropy

Put the discarded atoms into a single overflow bucket while preserving every shallow label. Conditional on overflow, relative level j=h−H≥1 and side ± have probabilities

```
q_(j,±)=2^(-j-1) (1+O(2^(-H))) uniformly in j.
```

The reference distribution is an independent fair side and a geometric level with P(j)=2^(-j); their entropies are respectively 1 and 2 bits. A uniform relative perturbation here changes entropy by O(2^(-H)), since the expected reference information j+1 is exactly 3 and the logarithm of the relative perturbation is uniformly O(2^(-H)). The chain rule therefore gives the sharp lost entropy on compressing to the shallow labels and one unnamed overflow bucket:

```
H(full label) − H(compressed label) = 3·2^(-H) + O(4^(-H)) bits.
```

There is no independence assumption on the marks in a cell. The three bits are an asymptotic statement about this one tail conditional law. The same error is not asserted for phase weighting, and none of these distributions supplies prime adjacency.
