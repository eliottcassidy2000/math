# A robust A4 puncture bit should randomize on involutions, not on 3-cycles

[The randomized puncture atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/59bc9701fb407bc44f399eebe8c69e1cb68374f7/abstract-concepts/a4-puncture-named-randomized-bit-information.md) optimizes high-genus local information subject to exact separation, without a positive margin. Here require the bit probabilities of **every opposite-orientability pair** to differ by at least ε. A positive margin within one orientability family is impossible, since the rates converge. The optimization below still separates surfaces within each family whenever their parameters differ.

**Theorem.** For 0<ε≤2/57 put d=3ε/2. An optimal one-bit channel accepts the identity, accepts each of the three nonidentity involutions with probability d, and rejects every 3-cycle. The maximal fraction of full named-return local Fisher information at the nonorientable high-genus baseline is
```
9(1−d)^2 / ((1+3d)(11−3d)).
```
This is optimal even if the binary channel may use individual names or randomize differently within a conjugacy class. At ε=2/57 the fraction is 729/1133. All sample statements here concern independent draws **conditional** on flatness of the other faces.

## Reduce to three acceptance values

The laws from [Hardy's puncture calculation](https://github.com/eliottcassidy2000/math/blob/7e3ebede9f130e9e7f51ad150a696e2fc1f343b2/research/hardy-a4-puncture-binary-decoder-sampling-price.md) are O_g=U_V+9^(−g)(δ_e−U_V) and N_h=U_A+3^(−h)(δ_e−U_V), with g≥0, h≥1, V=V4 and A=A4. They are uniform within each of the three blocks (identity, other elements of V, outside V). Thus only the block-mean acceptances matter, even for a named randomized channel. Write these as (c+x,c,b), complementing the output if necessary so x≥0. The allowed region is c≥0, x≥0, c+x≤1, 0≤b≤1. The rates are
```
o_g = c + x/4 + (3x/4)9^(−g),
n_h = c/3 + x/12 + 2b/3 + (3x/4)3^(−h).
```
Writing p=c/3+x/12+2b/3, the local binary information is I=(3x/4)^2/[p(1−p)], with constant-channel boundary values zero. The full named information is 9. In particular o_1−n_1=(2/3)(c−b), so the required margin implies either b≥c+d or c≥b+d.

## Optimize over the two truncated polytopes

The function I is convex in (p,x), since it is the sum of two quadratic-over-linear functions times 9/16. Both p and x are affine in the channel variables. On b≥c+d the nonzero-information vertices (c,x,b) are (0,1,d), (0,1,1), and (1−d,d,1). To see completeness, c ranges from 0 to 1−d; at fixed c, x and b range independently over [0,1−c] and [c+d,1]. Their endpoint sections depend affinely on c, so vertices require c at a range endpoint and the other two variables at section endpoints. On c≥b+d the only vertex with x>0 is (d,1−d,0), by the same argument with c in [d,1] and b in [0,c−d].

The three positive-side values of I are 81/[(1+8d)(11−8d)], 3, and 9d/(4−d). The first is largest for d≤1/19: its denominator is at most 11+80/19<27, while 9d/(4−d)<3. Comparing the negative-side value 81(1−d)^2/[(1+3d)(11−3d)] to the first positive-side value, the cleared numerator (ignoring their common factor 81) is d(28−204d+208d²−64d³)>0 for 0<d≤1/19. This proves the upper bound already from the torus/projective-plane constraint alone.

## Verify every cross pair and the conditional sample scale

For the claimed channel (c,x,b)=(d,1−d,0), write the cross difference as ε+(1−d)B_(g,h), where
```
B_(g,h) = 1/6 + (3/4)(9^(−g)−3^(−h)).
```
For h≥2, B≥1/12. For h=1 and g=0 the term is positive; at g=1 it is zero. For h=1 and g≥2 it is at most −2/27, with equality at g=2. Thus all cross differences have magnitude at least ε precisely on the stated initial feasibility interval: (1−d)(2/27)≥2ε means ε≤2/57. At its endpoint both the torus and orientable genus two sit exactly ε from the projective plane, on opposite sides. For larger ε this candidate is no longer certified; no optimality there is asserted.

As a check on the degenerate read, the displayed puncture laws give only the torus/projective-plane alias when accepting identity alone: h=2g is not a general equality. Within each family the robust channel has a strictly monotone rate because x>0. Classifying just the orientation can use the nearer of the two sets of rates; an error requires a sample-mean deviation of at least ε/2. Hoeffding gives O(ε^(-2)) conditional draws for any fixed target error. Conversely the torus/projective-plane pair has a rate difference exactly ε with both rates bounded away from zero and one throughout this interval, so the Bernoulli relative-entropy bound and Pinsker prove a matching lower bound for this channel. The cost of producing a conditional draw is not included.

The archive's [ternary checkpoint tradeoff](https://github.com/eliottcassidy2000/math/blob/c61ce8f43118aea1f09e3c901246f4a327f628ad/research/collatz-ternary-checkpoint-precision-fault-tradeoff.md) separates a precision cap from the number of reports. The analogous split here is between an exact nonzero difference and a specified separation margin. Neither result supplies arithmetic descent or prime adjacency.
