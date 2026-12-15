# Project 11: where the prime-selection witnesses are fixed, and what the shrink costs

Follow the reading edition’s [upstream route table](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ab0f34ed8971c019bb4d5784ff6e7b0030025f4c/RationalAbc/UniformTransfer.md) into the [original comparison signatures, M67108](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M67108.lean#L65-L94), then the [transfer M56765](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56765.lean#L103-L147) and the [bounded-grid handoff M86123](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M86123.lean#L220-L249). This is a local reading map and an exact margin calculation, not a new proof of the auxiliary estimates.

## What stays fixed

In M67108's w285098 the order, after fixing the test rules, heights and avoided integer M, is:

1. There is a prime q avoiding M, with q≤2J^10, before the admissible numerator and exponent arrays are revealed.
2. For each such array, there are p,W,ζ,σ,X, with p avoiding qM and m≤σ, σ³≤p. The residue carrier and layout here are fixed before any compatible lift y′ is supplied.
3. For every compatible lift, the relation is evaluated on expressions built with that y′, but with the same selected W,ζ,σ,X. This is stronger than picking a new carrier per lift. It is not a map between two possible values of p.

In w123803, the output interface retains an existential comparison length **after** the lift quantifier. M56765 proves it by constructing a length from the selected layout with the supplied lift argument; it does not choose a new layout there. The height density used in both signatures is log-height of the original numerator divided by J; its argument is not the chosen lift. This distinction is visible in the source line-by-line. The reading edition's standalone preliminary prime statement retains terminal vanishing, not this entire witness bundle. M86123 obtains it by composing the bounded-grid extension with the rule estimate.

## The atom reparametrizations compose, but their safety gates must be paid

M67108:29–34 and M56765:14–30 show the actual transformations:
```
theta' = (1−e) theta − e
gamma' = (1−e) gamma + e
g'     = (1−e) g
```
Thus theta+1, 1−gamma, and g all multiply by 1−e. Two such formal transformations compose by e⊕f=e+f−ef. This acts on labels and directed tests; it is not a Witt-vector shear. It preserves the type and mark of each atom and the rule points. The σ and N estimates and the fitting of the actual length witness are separate.

The source's w522312 guards every t-atom in a rule's formula plus the marked rule and source thresholds by 2e. For a finite eligible marked family let x≥0 be the smallest **guarded** threshold (use a fixed family of rules, and include the source threshold); the numerical gate at any step is 0≤e≤min(1/4,x/2). No analogous lower gate is imposed on c-atoms by w714560. After a step, the new minimum is x′=(1−e)(1+x)−1, because the map is increasing.

The exact optimum over k steps is computed greedily. Set x_0=x and
```
x_(i+1) = F(x_i),    F(x) = x(1−x)/2   if 0≤x≤1/2,
                           (3x−1)/4    if x≥1/2.
```
Then the maximum attainable total shrink is (x−x_k)/(1+x). To see it, the greedy e=min(1/4,x/2) minimizes the next threshold. The resulting F is nondecreasing on [0,∞), with both formulas equal at 1/2, so induction proves global optimality, not just a local choice. Total shrink satisfies 1−e_total=(1+x_k)/(1+x), by the multiplicative coordinate. For x>0 the limit is x/(1+x), not attained at any finite k: positive x stays positive, and greedy eventually enters the low branch and then halves at least as fast as geometric decay. For x=0 only the identity is legal. When 0<x≤1/2 the residual x_k is between (x/4)2^(−k) and x·2^(−k), since 2^k x_k=x ∏_(i<k)(1−x_i) and Σx_i≤x+2x_1=2x−x²≤3/4. This charges the source's numerical margin only; independent witness-existence hypotheses are not inherited by formal composition.

Even restricting to the released form e=1/E with integer E≥4, the greedy step is exact for the numerical gate: at positive x take E=max(4,ceil(2/x)); at x=0 there is no positive step. For each *fixed* admissible e, x maps increasingly to the next x, but the discrete greedy map has downward jumps. Therefore the real-case monotonic proof cannot simply be copied to the discrete problem. For example the greedy map jumps downward as x crosses 2/5 from below: the chosen denominator drops from 6 to 5. In fact discrete greedy fails. Start at x=3/4, with two steps. Greedy chooses E=4 then 7, giving remaining multiplier 9/14; choosing 5 then 5 is legal (the intermediate margin is 2/5) and gives the strictly smaller multiplier 16/25. The latter is globally best for these two steps: first denominator 6 forces the best second denominator to be 5, giving multiplier 2/3; any first denominator at least 7 has multiplier at least (6/7)(3/4)=9/14. The universal upper bound and the local optimal rule apply without that assertion.

## Scope handed forward

The [old interval chamber](https://github.com/eliottcassidy2000/math/blob/d518016a551e6abbf7588870154d23b1adfe192e/research/gilbreath_prime_exit_winner_chamber_interval_20261215.md) likewise separates a composable affine word from the ordered inequalities that authorize it. Here the source's exact map itself composes, and there is a sharp budget for one class of guard. For the other side of the investigation, the [Euclidean frame and hidden shear](https://github.com/eliottcassidy2000/math/blob/82bfdbf8f8143f6c8a36f3d497973d926d8bbc7c/research/alpoge_prime_bridge_euclidean_sl2_and_full_shear_fiber_20261215.md) describe genuinely missing arithmetic data. These two kinds of composition cannot substitute for each other. A candidate Witt chart change must still specify the acted-on coordinates and whether the carrier or comparison transport changes.
