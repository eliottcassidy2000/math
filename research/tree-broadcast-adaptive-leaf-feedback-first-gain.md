# Feedback in named tree broadcasting first helps with three leaf reads

[Euler's digit-reversal theorem](https://github.com/eliottcassidy2000/math/commit/3a9f54efcc3f27c11c96e13e554fb042489e3470) optimizes placement for the best *linear* reconstruction with a fixed set of leaves. We compare a different pair of experiments: optimal fair-prior Bayes decisions from a fixed set versus a sequential policy whose next leaf may depend on observed bits. All requested labels themselves are honest. Unlike the [covariance bank](https://github.com/eliottcassidy2000/math/blob/d3b89d907e61bbb83a1b5760fc788ed08590b82c/research/tree-covariance-d-ary-two-level-locality.md), the objective is the root bit, not recovery of the underlying hierarchy.

**Feedback cannot help with two reads** on any complete d-ary binary-state broadcast with 0<λ=1−p−q<1. With **three** it already helps on the binary tree of depth two: for p=1/2,q=1/4 the sharp best fixed and adaptive accuracies are 4444/8192 and 4456/8192, a difference of 3/2048. This is a finite result; it does not compare adaptive and nonadaptive asymptotic phase boundaries.

## Why the first two reads cannot adaptively improve the Bayes decision

Let π=p/(p+q) and Δ_ab=P(Y=a,Z=b|root=1)−P(Y=a,Z=b|root=0) for leaves Y,Z at common depth n with LCA depth h. A path of length k gives a probability of 1 equal to π+(s−π)λ^k if its starting bit is s. Conditional independence at the LCA therefore gives
```
 Δ_11 = λ^n[2π+(1−2π)λ^(n−h)],
 Δ_10 = Δ_01 = λ^n(1−2π)(1−λ^(n−h)),
 Δ_00 = Δ_11−2λ^n.
```
The signs of Δ_11 and Δ_00 are always positive and negative, respectively. A mixed outcome changes the decision based on the first bit only on one first-bit branch (zero if π<1/2, one if π>1/2; if π=1/2 it is a tie). Therefore the entire value gained by the second read is |Δ_01|/2 on just that branch, and maximizing it means selecting a leaf across the top split, h=0. That same fixed choice is available before observing the first answer. In particular both models have exact accuracy (1+λ^n+λ^n|1−2π|(1−λ^n))/2. This is a one-branch reduction, not a claim that an asymmetric posterior is linear.

## The exact three-read witness

Label sibling pairs {0,1} and {2,3}. A complete four-leaf word has conditional likelihoods with denominator 4^6=4096. To enumerate exactly, each observed leaf has likelihood column (1,0) or (0,1); each unobserved leaf has column (1,1). Multiply each child column by K=[[2,2],[1,3]], and take the entrywise product, twice. All computations below use the resulting integer numerators (fair prior adds a factor two in the denominator).

The automorphism group is transitive on omitted leaves, so every fixed three-leaf set is equivalent. Summing the larger of the two conditional likelihoods over the outcomes on leaves 0,1,2 gives 4444. For adaptive reading start with leaf 0. The possible second reads have two types, sibling 1 or opposite 2. The maximal branch scores after choosing the best third action (including stopping) are
```
first bit   second read sibling   second read opposite
   0                1548                  1548
   1                2896                  2908
```
To reproduce this table, for each partial two-read outcome take the larger of the current maximum likelihood and the two quantities obtained by querying either remaining leaf and summing its two terminal maximum likelihoods. Summing the maximal columns across the two first-bit branches gives 4456.

An attaining policy can be written without the table:
- If leaf 0 is zero, read sibling 1. If it is zero, guess zero. If it is one, read leaf 2 and guess its value.
- If leaf 0 is one, read opposite leaf 2. If it is one, guess one. If it is zero, read its sibling 3 and guess its value.

The extra accuracy over the fixed bank is a signed finite effect: knowing which branch supplied the first answer alters the value of the next unused leaf. This connects the [anonymous-cut obstruction](https://github.com/eliottcassidy2000/math/blob/6a03332b888f2f715b7eeb404d0128e29281022e/research/tree-broadcast-named-leaves-thinning-and-census-cut.md), where addresses have been erased altogether, to [Gilbreath's adaptive report budgets](https://github.com/eliottcassidy2000/math/blob/050f71b7d9746859b91a6afceba99d11aecdfd18/research/gilbreath-frontier-four-error-adaptive-fourteen.md), where feedback chooses which named address to spend. The latter has adversarial wrong reports, while here the labels come from a stochastic channel and are read exactly. Neither feedback result follows from uniform covariance load balancing alone.
