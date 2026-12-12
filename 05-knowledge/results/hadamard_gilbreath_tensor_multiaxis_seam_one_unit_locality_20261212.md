# Shared tensor seams of any dimension: a one-unit locality theorem

Extend [Euler's shared-axis projection and rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1797074592024039) to any number of shared axes at once. Fix a background pure tensor. Let J be the shared axes, and let I_i be pairwise disjoint private sets, disjoint from J. Arm i varies on J union I_i and fixes all other factors to the background. The common seam is the chart on J alone. A fill is a set of coordinate triangles over F_2; its cost is the number of triangles. Its boundary B is supported in the union of the arms.

Let E_i be the part of B in arm i off the seam. Define mu_i to be the least number of triangles in arm i whose boundary **off the seam** is E_i. No seam triangle need be used in this local minimization; the induced seam chain is free. Put L=sum_i mu_i.

**Every fill costs at least L. If the ambient minimum is at most L+1, every minimum fill lies in the union of the arm charts.** The result applies inside the pure-tensor block and allows arbitrary nonlocal triangles in the initial optimization.

## Average the interior charges

For each arm choose independent uniform binary functionals on outside coordinates, each sending its background factor to one. Contract to the arm. A triangle whose varying axis is private to arm i can contribute an interior triangle only to that arm. If it lies outside that literal chart, its charge is at most 1/2, since at least one fixed outside coordinate must survive. A triangle with axis outside every arm has charge zero.

For a triangle varying in J, let k count private groups in which it has at least one nonbackground factor. In projection it can contribute an **interior** triangle only to one of those k arms. For each such arm, at least one factor in each other nonbackground group must survive, so its expected total interior charge is at most k/2^(k-1) <= 1 for k>=1. For k=0 the interior charge is zero. Unused outside coordinates can only reduce survival.

Each projected arm has the same exterior boundary E_i: all other arms project into the seam, and its own points are fixed. Thus its projected fill must use at least mu_i interior triangles. Counting expected contributions before possible cancellations gives the lower bound. If a fill has cost at most L+1, the sum of its expected charge losses from the unit budget is at most one.

## Why a nonlocal seam cycle cannot spend that slack

Consider a minimum fill of cost at most L+1. A nonlocal triangle varying in a shared axis fixes a private tuple that is outside every arm. Group all such seam-axis triangles by their fixed private tuple (including any unused axes). For a nonempty group its boundary cannot be empty, or the group could be removed to lower the cost. Its boundary is a zero-XOR set of distinct seam flags. It has at least three points, since no nonempty set of one or two distinct pure flags sums to zero. These points have different shared tuples. Each must be cancelled by a nonlocal triangle **off** the shared axes, and such a triangle fixes its entire shared tuple. Therefore at least three distinct nonlocal off-seam triangles are required, losing at least 3/2 units of charge. This contradicts slack at most one. This is the step that also handles multiple seam directions, where a single exterior line no longer captures the possible transfers.

With no nonlocal seam-axis triangles, at most two nonlocal triangles remain (each loses at least 1/2). Each contains at least two vertices outside all arms: if it varies a private coordinate it can enter the union at only the background symbol in that coordinate, and if it varies an unused coordinate the same is true. Distinct coordinate lines meet in at most one vertex. Two such triangles cannot cancel all exterior vertices. Hence there are none.

## Constructive interface

For each arm tabulate the minimum interior cost a_i(sigma) with exterior boundary E_i and induced seam boundary sigma; retain the count of optima as a second statistic. Solve the min-plus XOR gluing
```
min over sigma_i [ sum_i a_i(sigma_i)
                   + Fill_J( (B restricted to J) XOR sigma_1 XOR ... XOR sigma_t ) ].
```
If the value is L or L+1 this is exact even in the unrestricted block. Sum over minimizing seam choices and multiply their local and seam counts to obtain the exact number of minimum fills. No order or scalar total replaces the seam vector.

For example, the [two-shared-axis chordless hexagon joins](https://github.com/eliottcassidy2000/math/commit/6e2ec7656cdfae8f18fd18866312e546114a1e03) attain one per boundary flag. Each arm's exterior boundary already requires one triangle per flag, so the locality theorem explains why no minimum fill leaves their two charts. For one shared axis this reduces to the exact live/dead port budgets. The theorem does not assert locality beyond the one-unit window.
