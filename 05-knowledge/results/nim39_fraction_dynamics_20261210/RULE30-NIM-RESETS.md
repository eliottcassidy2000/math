# A single Rule 30 column excludes exponentially many periodic tails

**PROVED with a finite-exact certificate.** On every Rule 30 tape with a leftmost live site, each fixed column excludes at least
$$
 42138644399603327740\,(79/50)^{p-129}
$$
distinct length-$p$ period words for every $p\ge129$, independently of onset. For all sufficiently large $p$ this includes $\Omega(1.58^p/p)$ primitive necklaces. The result concerns the actual column, including the single black seed. The excluded fraction supplied by this bound goes to zero, and period two remains open.

Here is a test for a candidate word, together with an exact deadline. Track $h$ sites just east of the candidate center, low bit nearest, and allow an arbitrary external input $b$ at each step. Under center bit $a$ the next state is
$$
 z' = ((2z+a)\oplus(z\vee\lfloor z/2\rfloor\vee 2^{h-1}b))\bmod 2^h .
$$
Start with all states. Advance the set under both choices of $b$ for each state. A step is **forced** if either $a=1$ or all states before that step have the same low bit. These are exactly the steps where the visible bit $(1-a)(z\bmod2)$ is predetermined in the controlled strip. This uses the same local read as [the seven-site observer](../../../research/rule30-eastern-moments.md). The new direction is to keep center labels only along transitions that force the auxiliary observation.

Fix a word $w$ of length $p$. Run the set process on $ww\ldots$, including any unforced steps. If all steps from some point on are forced, the visible bits are eventually periodic. Indeed the sets at successive copies of $w$ form a decreasing chain by monotonicity from the full set, so the periodic regime has period dividing $p$. The [two-column decoder](../rule30_two_spatial_columns_finite_rim_decoder_20261211.md) then rules out this tail. Thus at every width a surviving candidate needs a phase with two possible visible bits even after stabilization. This is necessary. Free exterior input can exaggerate ambiguity.

In the family counted here every step is forced immediately. Suppose the center begins with $w$ at date $T$ and agrees at lag $p$ throughout $[T,T+L]$. The two copies have identical visible bits there because their inputs are the same prefix of $www\ldots$. Translate the observed site to zero and let $\ell$ be the initial leftmost live site, with $T\ge\max(0,\ell)$. Then
$$
                   L<T+p-\ell.
$$
Otherwise at date $T$ the inverse update reconstructs equality between the two rows down to $\ell-T-p$, live only at the later date. The first step uses the OR of the center with its neighbor, which is determined by the visible bit and center. Further steps shorten the common time interval by one apiece.

## Counting

Take $h=8$. Twenty center ones carry the full set to a set $S$ invariant under another one. Starting from $S$, keep only forced steps. The resulting labeled graph has 154,316 reachable vertices. Write $A$ for its adjacency matrix with label multiplicity and $e_S$ for the unit column vector. The [integer certificate](rule30_resets8.py) verifies
$$
 v=A^{109} e_S,\quad v_S=42138644399603327740,\quad 50Av\ge79v.
$$
Run `python3 -B rule30_resets8.py` from this directory. The checker uses only the standard library.

Prepend twenty ones to any length-$(p-20)$ loop at $S$. Every repeat is forced from the outset. Since the set update is deterministic for each center label, distinct walks give distinct words. The displayed bound follows by multiplying the inequality by successive powers of $A$. There are at most $\sum_{d\le p/2}2^d$ imprimitive words, and $79/50>\sqrt 2$. Quotienting the remaining words by rotation costs at most $p$.

A shorter explicit family is all periodic words whose cyclic runs of ones have length at least nine. After nine ones the nearest two eastern bits are $0,1$ by the [five-site latch](../rule30_strip_adversarial_latch_sharp_three_buffer_20261211.md). A following zero therefore sees a zero neighbor, and any further consecutive zeros see a one by OR. Every visible observation is forced after rotating to a run of ones. The constant zero word is separate. Under a zero center the neighbor is nondecreasing and so eventually constant.
