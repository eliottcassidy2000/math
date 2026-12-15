# A single semicircle count gives the exact uniform-class wheel tariff

The [unmatched-prime-mass argument](https://github.com/eliottcassidy2000/each-problem/blob/2cccf206ab8c09472951f4c71f99ff01242fff43/gilbreath/synchronized-wheel-unmatched-prime-mass-repair-density.md) charges repairs using the fraction of labels inaccessible to cheap pairs. There is a sharper exact transport problem, given the same uniform prime-class hypothesis: in the synchronized wheel mod 15,015, the minimum quotient cost is **16.140625 per gap** (32.28125 per pair), rather than about 2.26 per pair. The lower bound only needs one marked cyclic arc count. This complements the [positive-span coverage problem](https://github.com/eliottcassidy2000/abstract-structures/blob/839f8a4710501dd793818bd1ec40a16f183da95c/abstract-concepts/wheel-positive-span-christoffel-start-cover.md): coverage retains whether each label occurred; here its multiplicity carries the stronger information.

## From the plateau to a directed circle

Take the hypothetical odd three-loss plateau with gaps 2(1+Ht), t a nonnegative integer, and an odd modulus W coprime to H. All relevant primes are units mod W. Normalize each prime P to z=−P/(2H) mod W, and take b as the least positive representative of −H⁻¹ mod W. Then each step has the rule z′=z+b−t. In the synchronized case H≡−2 mod W this gives b=(W+1)/2.

For a cut c on the circle put f_c(z)=(z−c mod W) in {0,…,W−1}. For each directed backward step i→i−1 the potential drop is 1 except across c, where it is −(W−1). Thus every edge with cost t satisfies t≥f_c(z+b)−f_c(z′). For a block with N gaps let M_c count its **N starting labels** whose f_c(z) is at least W−b. Adding the inequalities proves the unconditional finite certificate
     
    sum t ≥ b N − W M_c + f_c(z_0)−f_c(z_N).
     
This does not require class uniformity or periodic order. Under uniformity of the starting labels in every reduced class, put U=(Z/W)^×, φ=|U| and u_c=|{z∈U : f_c(z)≥W−b}|. The limiting per-gap lower bound is b−W min_c u_c/φ. The span consequence multiplies that normalized quotient cost by 2H and adds 2 per gap.

## Sharpness in the uniform wheel model

In one exact unit of uniform outgoing and incoming mass, place one source at each z+b with z∈U and one sink at each z∈U. Each source-to-sink match consumes the backward circular distance, i.e. the smallest allowed t. Move mass backwards along the unit edges of the circle. The balances at each vertex fix all edge flows up to adding a common circulation; subtract the minimum flow to make one cut edge carry zero. This gives the least possible total flow cost, as every extra circulation adds W. The nonnegative integral flows on the resulting linear order can be decomposed into a matching of sources and sinks by sending the waiting units to successive sinks. For the cut with zero flow the potential computation is equality throughout the used paths. It follows that the optimum is exactly φb−W min_c u_c. The induced assignment on unit residues is a permutation; repeat its cycles equally often in each state and join the runs by finitely many extra legal wheel steps. This yields a single long walk with nearly uniform frequencies and mean cost arbitrarily near the bound. It is not a construction of prime gaps.

## Exact values and scope

A sliding window counts u_c, or one can accumulate the differences between unit indicators and shifted unit indicators and normalize the minimum prefix sum to zero. The following are for H≡−2 mod W:

| W | φ(W) | optimal unnormalized transport cost | mean quotient cost per pair |
|---:|---:|---:|---:|
| 3 | 2 | 1 | 1 |
| 15 | 8 | 19 | 4.75 |
| 105 | 48 | 234 | 9.75 |
| 1,155 | 480 | 4,860 | 20.25 |
| 15,015 | 5,760 | 92,970 | 32.28125 |
| 255,255 | 92,160 | 2,343,375 | 50.8544921875 |

At W=15,015 specifically, c=58 gives u_c=2,874, b=7,508. Six missing labels relative to exactly half the unit classes already have large leverage because a wrap costs a full turn. Given a count from the actual prime block one can use the same cut with no assumption about the other classes. Under the [fixed-modulus short-interval asymptotic used in the unmatched-mass proof](https://github.com/eliottcassidy2000/each-problem/blob/2cccf206ab8c09472951f4c71f99ff01242fff43/gilbreath/synchronized-wheel-unmatched-prime-mass-repair-density.md), this yields the claimed rate with o(1) error on the same physical subblocks. It does not by itself certify a finite location cutoff: at this modulus the arc-count error is multiplied by 15,015, so a good explicit estimate for that arc is necessary.
