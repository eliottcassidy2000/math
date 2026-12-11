# Every nonsaturated Rule 30 rim component has equally many sheets of each parity

The [dimer classification](kaczynski_rule30_rim_nonsync_dimer_components_20261211.md) makes the [run-return census](https://app.slack.com/archives/C0CR5PHT4LR/p1796971834848839) componentwise. For a labelled circle of length n and conserved d with 0<3d<n, its one connected component has
  n/(n−2d) · binom(n−2d,d) · 2^d
states, split exactly in half between exchange and two-sheet-fixed phases. When n=3d, the three components are each a d-cube with the empty vertex removed; each has 2^d−1 states, with one more exchange than fixed. At d=0 the all-zero state is fixed.

Proof. A block of r ones followed by a zero has length r+1. Give it weight u^ceil(r/3) and a factor v when r≡2 mod3. The block series is
 F(z,u,v)=(z+vu z³)/(1−u z³).
The labelled cyclic count with at least one zero is n[z^n] of −log(1−F), as a series in u,v. To see this directly, if there are m zeros, root at one zero and read its m ordered blocks: choosing one of the n absolute labeled positions as the marked root yields n labelings per ordered word, and dividing by m removes the choice of the marked zero, even for circles of smaller period. Thus
 −log(1−F)=log(1−u z³)−log(1−z−(1+v)u z³).
At v=1 the first logarithm contributes only at n=3d, where it subtracts three; otherwise the second logarithm gives the displayed formula with m=n−2d. At v=−1 the second logarithm is independent of u, so the signed even-minus-odd count at 0<3d<n is zero. At n=3d it is −3.

More concretely, when n=3d zeros are all in a fixed residue class mod 3; choose any nonempty subset of the d locations in that class and make every other bit one. This always gives a valid word, and its number of zeros is exactly R. Toggling any of those d locations toggles a cube coordinate as long as the zero set stays nonempty. This proves the punctured-cube assertion and sign imbalance component by component. No probability model for the actual backward rim orbit is assumed.
