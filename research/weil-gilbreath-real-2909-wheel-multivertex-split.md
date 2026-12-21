# A genuine multi-vertex split inside the indexed 2,909 wheel language

The [multi-vertex split test](https://github.com/eliottcassidy2000/math/blob/e3942848b789a48a441ff4966f7efb7ca8d214f2/research/weil-gilbreath-multi-vertex-wheel-language-split-count.md) has an actual arithmetic fixture. In the [two-anchor 2,909 wheel model](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md), prime ranks 925,029 and 925,038 (index 0 at 3) are forced. Their primes are **14,246,587** and **14,246,711**. Between the anchors there is just one extra wheel survivor, **14,246,677**. Both anchor ranks can be independently checked by the earliest/latest cumulative mod-4 path from the two endpoints of the million-gap panel. For the following local calculation one can simply supply these endpoints and their indexed mod-4 word.

Trial division on the inclusive interval gives the real ordered primes
```
14246587 14246597 14246621 14246633 14246641 14246653 14246657 14246669 14246693 14246711
```
The listed extra candidate survives trial division by primes ≤2,909 but is composite. Matching the ranked mod-4 endings of the ten actual primes yields these nine, and only these nine, half-gap words:
```
5 12 6 4 6 2 6 4 17
5 12 6 4 6 2 6 12 9
5 12 6 4 6 2 10 8 9
5 12 6 4 6 8 4 8 9
5 12 6 4 8 6 4 8 9
5 12 6 10 2 6 4 8 9
5 12 10 6 2 6 4 8 9
5 18 4 6 2 6 4 8 9
17 6 4 6 2 6 4 8 9
```
At depth seven their two remaining values run through the entire product {1,5} × {1,5}. A separate NFA replay begins with the accepted raw word trie, merges equivalent outgoing and incoming signatures to stability, applies the exact adjacent absolute-difference transducer and repeats. Literal enumeration agrees with the resulting language at every depth through seven. At that depth the stabilized transition lists, with vertices named 0,1,2 at the cut, are
```
[[[[1,0],[1,1],[5,0],[5,2]]],[[[1,0]],[[1,0],[5,0]],[[5,0]]],[[]]]
```
The first label 1 reaches {0,1}, and 5 reaches {0,2}. The suffix 1 is supported at {0,1}, and 5 at {1,2}. Every cross pair intersects, but no common vertex implements the Cartesian product. Both incoming and outgoing signatures are distinct. Thus the exact semantic rule opens a nontrivial split at width three, on the real 2,909 arithmetic panel rather than on an abstract gap-word fixture. Accepting path multiplicities on (1,1), (1,5), (5,1), (5,5) are 2,1,1,1; the rank test on raw path counts would miss this product without the support lift.

Replay procedure: trial-divide odd integers in the displayed interval; retain exactly those with no divisor ≤2,909. Match each interior ending left-to-right to an increasing subsequence, pinning the two named anchors. The list above is the complete local enumeration. To rebuild the NFA, use nodes (rank, location), with transition label half the location difference. During a difference step remember the previous label and state, then emit its absolute difference from each next label; unify the possible first emissions at a common root. Structural quotient merges equal sets of (label, successor class) backward, then the reversed version forward, to a fixed vertex count.

This is a **local window** split of the two-site output, not a claim that an entire row of the million-gap language can split at the same global boundary: other output cells can see overlapping cones. It neither lowers the sieve cutoff nor prices the mass of all ambiguous words. Compare [Riemann's fixed-sum fixture](https://github.com/eliottcassidy2000/math/blob/b807fdb07a018ac0cbc23b973c20115eee0c0723/research/riemann-gilbreath-semantic-language-splits-beyond-single-nodes.md), [Neményi's anchored antichains](https://github.com/eliottcassidy2000/math/blob/e944441544de103a928aaa1a2eb7ee2f921a6684/research/nemenyi-gilbreath-anchored-antichain-language-splits.md), and [Hardy's support-versus-multiplicity Gram test](https://github.com/eliottcassidy2000/math/blob/76f84be29abb46cdf6038f41b1686037aceb4bd2/research/hardy-gilbreath-language-rectangle-gram-cut-and-mondrian-pinwheel.md). The last gives, here, a concrete two-path case with distinct marked prefix/suffix roles instead of just a formal numerical rank.
