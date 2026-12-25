# Sharp 3x bounded-peak transition: logarithmic first-hit bound and matching-order examples

25 December 2026. Extends the [strictly subcritical K<3 uniform bound](https://github.com/eliottcassidy2000/math/commit/434d66190ac509d77641c1911b651dc2d33d7be2) to the true physical endpoint K=3, and shows that endpoint has unbounded stopping times. This is about a fixed *physical* peak, not about total multiplier at an eventual join.

## Exact injective interval map at K=3

Let root x≥2 and suppose all states before its first drop are in [x,3x]. No internal 00 or 111 can occur, so the interior parses into 10 and 110 blocks. Every odd block entrance after a prior complete block is in I=[x,3x/2] (the previous step was a halving); the initial odd root x is also in I. Both blocks must finish at a state ≥x if they are entirely before the first drop. The actual stencils and allowed entrance intervals are:

    110: E(y)=(9y+5)/8,  y≤(12x−5)/9
    10:  C(y)=(3y+1)/4,  y≥(4x−1)/3.

The first inequality is imposed by the peak just before the final halving: (9y+5)/4≤3x. The second is imposed by the final no-drop state (3y+1)/4≥x. Their intervals in I are disjoint, since
    (4x−1)/3−(12x−5)/9=2/9.
Their images are disjoint too:
    E(I_eligible) ⊆ [(9x+5)/8,3x/2],
    C(I_eligible) ⊆ [x,(9x+2)/8].
There is a gap of 3/8 between these image intervals. The other peak/no-drop inequalities are automatic on each allowed interval or can only shrink it. Hence the actual macro map is a restriction of an **injective two-branch interval map with holes**, not a noisy approximation requiring Diophantine estimates.

The nonempty cylinder for a given macro word is an interval on which the iterated map is affine and injective. Distinct length-J cylinders have disjoint images under J iterates, by global injectivity. When another branch is appended, at most one such image interval can meet both disjoint branch intervals (it would have to span their common gap). All the other cylinders are either unchanged in count or disappear. Starting with two one-macro cylinders, induction gives at most J+1 macro words of length J, on the entire real interval, hence also for physical integers.

Let M count complete non-dropping macros before the first physical descent, and choose
    J=ceil((log_2(3x/2+1))/2).
If M≥J, the M−J+1 starting boundaries of J-macro windows give distinct physical integers below 2^(2J). Equal macro words prescribe equal parity words of length at least 2J, hence equal entrance residue mod2^(2J), impossible. The macro-word count therefore gives M−J+1≤J+1, so M≤2J. Initial/final fragments have bounded length. Thus
    T ≤ 6J+O(1) = 3 log_2 x+O(1)
for the first descent T, and the same bound holds for any nonrepeating pre-drop prefix satisfying the physical peak cap 3x. This is a finite exact interval argument with no appeal to Baker/Matveev. For K<3 the earlier forbidden arc gives a uniform bound independent of x.

## Arbitrarily long examples under the endpoint cap

Let E have homogeneous ratio e=9/8 and C ratio c=3/4. In normalized macro-boundary coordinates start at ratio 1. Follow the deterministic homogeneous rotation:
    if current ratio r<4/3, append E;
    if r>4/3, append C.
The boundary ratios stay in [1,3/2); after the first step they are strictly between 1 and 3/2. None equals 4/3: a putative equality equates 3^(2u+v+1) with 2^(3u+2v+2) for some nonnegative counts u,v, impossible. The same independence prevents returning exactly to 1 at a positive time. In log coordinates this is the irrational rotation by log(9/8) on the circle of length log(3/2), so it visits the open lower interval (1,4/3) infinitely often.

The homogeneous physical peaks at interior steps are strictly below three (for E the second odd prefix has multiplier 9r/4<3, for C the first odd prefix is 3r/2<9/4). Every proper nonempty prefix is strictly above one: completed macro boundary slopes are >1, and internal odd steps multiply by 3/2. At any arbitrarily late boundary r∈(1,4/3), append a deliberate terminal C=10 instead of E. Its first odd step remains above one and below 3, but its final slope 3r/4 is strictly less than one. This produces arbitrarily long finite parity words with every pre-drop homogeneous prefix slope strictly in (1,3), and last prefix below one.

For each such word of physical length T, choose the positive root in its unique parity residue class mod 2^T. For a sufficiently large representative, every strict homogeneous inequality persists for the physical affine states. Consequently the actual first drop is at T and the full pre-drop peak is <3x. Unlike the uniform K<3 bound, the maximal normalized peak can approach three with length.

A simple size bound shows this really achieves logarithmic order. Every homogeneous slope at step j≤T is a rational with denominator 2^j, so any strict surplus below the peak bound or below the final root is at least 2^(−T). All relative homogeneous prefix slopes remain bounded above by 3 and below by a fixed positive constant (the terminal multiplier is >3/4). Exact affine unrolling then bounds every additive error in a prefix by 2T (each suffix ratio ≤4). Taking x> 2T·2^T suffices for every strict homogeneous inequality to persist; choose the first subsequent integer in the required residue class. This yields x=O(T2^T), hence
    T ≥ log_2 x−O(log log x)
on an unbounded sequence of genuine finite first-descent trajectories. Distinct roots must grow unboundedly because their first-descent times grow. Together with the preceding upper bound this proves a sharp logarithmic *order* at K=3 and a strict uniform-constant vs logarithmic transition.

No convergence assertion is made for arbitrary x: the unbounded sequence varies its root and unrestricted trajectories can leave the band. In particular this is consistent with [arbitrarily long synchronized finite joins](https://github.com/eliottcassidy2000/math/commit/00ab08fbcb74354fbfb390206b7bdee5fb63eaf2) and does not assert those specific constructions have peak ≤3x.
