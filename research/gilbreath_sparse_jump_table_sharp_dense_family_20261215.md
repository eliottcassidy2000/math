# A sharp dense family for the sparse Gilbreath jump table

The [fixed-modulus counting algorithm](https://github.com/eliottcassidy2000/math/blob/2c8d2ea1450911de58df3776c2e3b456a21fcced/research/gilbreath-fixed-modulus-first-tie-count-sparse-periodic-jumps.md) stores differences f(x)−f(x−M) of multiplicity. Its O(tM) explicit forward state bound is sharp in order of growth, even with a first tie named, earlier zeros excluded, and the initial height cap truncated to the sum of the drivers. Below is a positive-tape construction. This is a lower bound for the **unpruned forward jump representation**, not a computational lower bound for counting or other codecs.

## Drivers that preserve each jump and add every reached residue

Let M≥3 be odd, s=ceil(log₂ M), and t≥s+2. Choose positive decreasing drivers A_1,...,A_t from the right with A_t≥2M and A_i≥4A_(i+1)+4M. Set A_1≡0 mod M, and for 2≤i≤s+1 prescribe 2A_i≡2^(i−2) mod M; choose arbitrary residues of the other drivers. Oddness of M permits these choices. Let S_i=Σ_(j>i) A_j. Start with every positive multiple of M up to S_0, with multiplicity one. Let f_i be the multiplicity at depth i after discarding zero on every fold before t. The designated first tie is fold t. Denote by R_i the formal residue set obtained by allowing either sign, beginning at {0}.

For i<t, f_i on [1,S_i] is constant separately on each residue rail, positive precisely on R_i there: if 1≤y≤S_i, then 1≤A_i−y≤A_i+y≤S_(i−1), so its two preimages contribute precisely the sum of the two preceding rail values. This induction starts with the indicated multiples. The formal rails become all M residues at i=s+1: expanding the folds gives independent signs of A_2,...,A_(s+1), since the first step is zero mod M. Their signed-sum residues are one translate of the subset sums of 1,2,4,...,2^(s−1), which include an entire residue system. All rails remain occupied after that.

For a stronger count, use the jump table D_i(y)=f_i(y)−f_i(y−M), taking f_i(y)=0 at y≤0. Initially its two jumps are one at M and a negative front jump at S_0+ε for some 1≤ε≤M. For y>M the recurrence for the next table is
`D_i(y)=D_(i−1)(A_i+y)−D_(i−1)(A_i−y+M)`.
The correction for suppressing a zero is confined to y≤M, where D_i(y)=f_i(y). At i<t main jumps split into four nonintersecting regions:
1. The new boundary at y=1,...,M has exactly |R_i| jumps by the baseline argument.
2. The front translates to S_i+ε, strictly between M and A_i because A_i>S_i+M and S_i≥2M.
3. Each previous boundary jump 1≤x≤M goes to A_i+M−x, with reversed sign, in [A_i,A_i+M−1].
4. Each previously planted jump has x≥A_(i−1). It goes to x−A_i>A_i+M, preserving its sign; this group is empty at the first step.
There are no other jumps by induction, and no two members of one group coalesce. Thus the exact size at i<t is 2+Σ_(j=1)^i |R_j|. In particular before the named final tie it is at least 2+M(t−s−1), and when t≥2(s+1) it is Ω(Mt).

The starting cap S_0 loses no first-tie candidate since each fold can decrease height by at most its driver. Embedding these drivers into a literal positive even-gap block uses the [inverse-addition construction](https://github.com/eliottcassidy2000/math/blob/7463e3dd01adf0e83f8c00e118d9cbb1566ed353/research/gilbreath_terminal_tie_residue_ambiguity_subset_sum_20261215.md): in half-gap coordinates give the right edge its prescribed driver list, and reconstruct each parent with left=right+child, then double gaps. The construction does not produce consecutive primes.

## What the lower bound does and does not buy

The footprint is for raw forward storage. If one adds the backward restriction x_i≤S_i (necessary to reach zero), all the planted jumps in this example lie outside that cap and can be dropped. On this specially dominant bank another exact codec counts by modulo-M subset sums of the independent signed drivers, rather than by a forward height profile. Thus Ω(Mt) is *not* a lower bound for a forward/backward decoder, and is not a claim that every long driver bank costs as much. It locates precisely the records that a backward height cut must erase. The replay verifies 160 banks. At M=193, t=48, the pre-tie jump table has exactly 7,784 records while the binary encoding of the starting cap has 104 bits.

## Rolling height cap is weaker than exact backward support

Keep the first t−1 drivers but replace the last by T>8A_1 with T≡−Σ_(j<t) A_j mod M, and let S_i=T+Σ_(i<j<t) A_j before the tie. The only starting height that ties finally is S_0: it is a multiple of M, and backward from T each other predecessor A_i−y is negative because T>A_i. Nonetheless the rolling cap x_i≤S_i removes no supported point: when x≤S_(i−1), the positive and negative branches are bounded respectively by S_i and A_i−1≤S_i.

The same exact jump count holds. In the baseline argument use [1,A_i−1], where both preimages lie in the preceding constant-rail interval. The front jump S_i+ε remains above all previously planted jumps, which are at most A_1+M, rather than below that group; the other separation inequalities are unchanged. At modulus 193 and 48 folds the table still reaches 7,784 jumps although exact backward support is a singleton. [Replay](https://github.com/eliottcassidy2000/math/commit/caaf0c389dde7396d722a2f6a02828cb9a7f3779). The [independent generic-placement construction](https://github.com/eliottcassidy2000/each-problem/commit/41d6aed71f86c7ab403b7911d1c4add4df780251) also attains the order of forward-state growth; the extra feature here is the explicit comparison between rolling-height pruning and exact backward support when the tie determines a unique endpoint.
