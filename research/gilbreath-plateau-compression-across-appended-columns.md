# How much of a Gilbreath plateau length must be remembered?

[Neményi's prime-skip rails](https://github.com/eliottcassidy2000/math/commit/9343736012b5a414ca7e3fa1fe4a72d3610ccedc) preserve the zero-run length as extra history. This note gives exact sufficient compression of that length for a *finite* continuation, and a sharper dyadic law once the integer state really is binary.

In half-gap units define the appended-column transform P_h on a driver D by inserting h and scanning t←|t−b| through the input drivers. Suppose D consists of a fixed prefix, a p-periodic block of length L (with a fixed starting phase), and a fixed suffix. All entries and all t future appended half-gaps lie in [0,C] and are integers. Two such histories with the same prefix, suffix, and periodic template give the same terminal entries after every one of the t appends if both lengths satisfy

    L ≥ (C+1)p(2^t−1),

and their difference is a multiple of 2^t p. The same resulting leading-apex values follow if their final comparisons are with the historical leading 1. The initial driver lengths are allowed to differ; the claim is a sufficient equivalence, not a classifier of feasible prime histories.

## General bounded integer case

One block period acts on the incoming scalar state by a composition of p absolute folds. This is a 1-Lipschitz self-map of the integer metric interval {0,...,C}. Its finite orbit reaches a cycle within C steps. On that cycle distances must be preserved (apply the full permutation around its period), and an isometry of a finite subset of the line is identity or reflection. The period therefore divides two. The emitted output along a longer periodic block is consequently periodic of period 2p after at most (C+1)p cells, where the generous extra period avoids boundary indexing. Two incoming states agree when the prefixes are the same. Thus cut off their common initial transient and keep a repeated core whose lengths differ by the original length difference; if those lengths agree mod 2p, the outgoing states and the entire subsequent suffix agree. Iterate, doubling the allowed period and subtracting at most (C+1) times that period at each layer. This proves the advertised threshold. It leaves the exact unbounded-height problem untouched.

## Binary case: a linear-size phase register, no transient

If C=1, the fold is XOR exactly. Along the original block, align the t scans by skipping the newly inserted prefix cells in their corresponding columns. At each original input position the aligned states obey

    v'_1=v_1+b,   v'_2=v_2+v'_1,   ... ,   v'_t=v_t+v'_(t-1)

in F₂. The inserted prefix cells are already accounted for in the incoming state; they are not dropped from the calculation. For each whole input period this is an affine map on F₂^t, with lower triangular unipotent linear part. Adjoin a constant coordinate 1 for the affine term; a unipotent matrix of size t+1 over F₂ has order dividing 2^ceil(log₂(t+1)), by (I+N)^(2^j)=I+N^(2^j). Therefore it suffices for the two original lengths to agree mod

    p · 2^ceil(log₂(t+1)),

with no length lower bound. To see this also for lengths shorter than one period, compare the common fragment and insert the number of whole periods at the *same* block phase; their net effect on all t states is identity. The suffix and the boundary state are then unchanged across every depth.

For a block of constant ones, p=1, the affine matrix relative to coordinates (1,v_1,...,v_t) has 1 at every position along and below its diagonal. Its nilpotent part has ones on the first subdiagonal. For every power 2^j≤t, the first nonzero subdiagonal of N^(2^j) is at 2^j and therefore the component at index 2^j of (I+N)^(2^j)v−v is 1, since the constant coordinate is fixed. The joint-state period is exactly 2^ceil(log₂(t+1)) for every incoming state. At t a power of two, that same test changes the *last* output state, so even a single terminal read can require that full period. Thus the shortened binary length register is not just an upper bound from a convenient representation.

This is an explicit version of the [packed Rule 90 boundary carry](https://github.com/eliottcassidy2000/math/commit/175f3b4cf5ed4977841ca29e4cc2f42341349a25): retain the phase across columns rather than the entire shelf. It also uses the [one-late-read bounded suffix](https://github.com/eliottcassidy2000/math/commit/7d85ea56da3452c2815409cb45bfe013813c5997) as a separate reason to first verify the cap, and the [signed gate calculation](https://github.com/eliottcassidy2000/math/commit/1af7f4b67bef1180963987a7d97f0211b7bd4256) shows why a binary statement cannot be transported to arbitrary unbounded heights without that check.
