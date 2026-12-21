# At cap three, physical reads can beat named Pascal reads exponentially

[Hardy's fair-gate read budget](https://github.com/eliottcassidy2000/math/blob/f5b35899d7f3a26f4339a9e223b853350893298d/research/hardy-gilbreath-fair-boundary-read-budget.md) optimizes pre-observation of the named Newton coordinates. Here we instead query **physical input gate bits**, still in the single-spike binary-background model, with fair initial gates. At cap three, q adaptive error-free physical reads give the exact survival optimum
`2^(-T) (1+min(2^q,T))`.
Thus ceil(log₂ T) physical reads already achieve everything full lookahead can. By contrast q named Newton reads give only q+2 accepted words while q<T. These are information budgets for the certified lane, not a property of consecutive prime gaps.

## The only candidate words

Use zero-based positions 0,…,T−1. In Newton coordinates b the gate words eligible for survival are exactly b=0 or b=e_k for some k. Indeed Hardy's boundary cost is Σ(a_j+2(1−a_j)b_j), with a the chosen binary-background column, and the cap-three allowance is 1. A tail a=e_k accepts exactly the zero word and the kth unit; a=0 accepts zero alone. Any other tail accepts none. The inverse Pascal map (which is involutive mod 2) encodes e_k into physical bits
`g_i = 1{k is a bitwise subset of i}`.
Thus a physical query at i is a containment question about the hidden impulse index k. The all-zero word need not be decoded separately: it is accepted by every candidate tail.

Each transcript can accept at most one impulse. With q reads there are at most 2^q transcripts and T impulses in total. For any query strategy one can accept one impulse in each leaf reached by impulses, plus zero in its leaf, even if that is the same leaf as a chosen impulse. Since the 2^T physical words are equiprobable, it remains to maximize the number of occupied leaves.

## Two exact query banks

If q≤floor(log₂ T), choose B=2^floor(log₂ T) and use the q queries i=B−1−2^j, j=0,…,q−1. Among impulses k<B those queries read the complements of the corresponding bits of k, because i includes every other bit position below log₂ B. All 2^q transcripts are occupied. This part needs no adaptivity and works even if there are additional impulses k≥B.

For q≥ceil(log₂ T), distinguish all T impulses by descending their most-significant-bit prefix tree. At a node the candidate indices share a binary prefix and lie in a contiguous dyadic interval truncated at T. If both children are present, query the largest index i in the lower full child, which is <T. Within this prefix, containment in i is equivalent to having the split bit zero; all lower bits are allowed and all prefix bits agree. If only one child is present, descend without a query. Thus at most ceil(log₂ T) reads identify every impulse. Extra reads are unnecessary. The case T=1 is immediate.

The physical-versus-named difference comes from a real structural feature of Pascal: a physical bit can split a whole subcube of impulse indices, whereas an unread Newton unit is invisible until its own coordinate is named. Neither witness presumes independent noises or parity in prime-derived rows.
