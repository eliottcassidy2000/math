# Universal Gilbreath prefixes: the wheel reads equality classes, not named residues

Improve the lower bound in [the base-two universal-prefix theorem](https://github.com/eliottcassidy2000/math/blob/78a9989a837f1b8a2c4c9d0f07e7d7a337837ded/research/gilbreath-universal-prefix-length-base-two.md). Let P(n) be its least worst-case prefix length, and M_n=binom(n,floor(n/2)). Then

    P(n) = Ω(M_n / log n),

improving Ω(M_n/n). The upper bound O(n M_n) is unchanged. The lower bound permits arbitrary integer prefix gaps and either width-eight optional mask.

Put T=P+1+8n. Only primes through T can veto a subset. At an active wheel list the 8n named optional address slots (branch and step), but do not retain any actual residue label. Keep only their equivalence partition under equality modulo p. Mark which blocks of the partition correspond to actual holes left by the prefix. Such a marked partition determines precisely which branch subsets cover the wheel: the chosen branches must meet every marked block. A hole not reached by any branch makes the wheel inactive, requiring one extra symbol. In particular there are at most 1+B_(8n)·2^(8n) local patterns regardless of the size of p. We count all formal partitions, including unrealizable ones; B_d≤d^d suffices. The bound does not depend on rank, statistics of the gaps, or the original 16-gap stem.

Thus at most exp(O(n log n · π(T))) families have a prefix of length at most P. Universality of all subfamilies of the middle layer as minimal forbidden sets implies M_n≤O(n log n · π(T)). Using π(T)=O(T/log T) and the initial weaker consequence T=Ω(M_n/(n log n)), we get log T=Ω(n). Substitute back to obtain T=Ω(M_n/log n), and subtract 1+8n.

An even smaller local encodable object comes from the actual mask mechanics. At fixed p and masks each slot is a linear form in the at most n+1 variables of marked gaps and common filler. Once the parameter vector is chosen, take the span of all pairwise difference forms that vanish. A basis from the at most binom(8n,2) forms determines all equality pairs, because a form in the span automatically vanishes and all vanishing difference forms belong to the span by construction. Hence at most Σ_{i≤n+1} binom(binom(8n,2),i) partitions occur per fixed mask; the leading upper cost is roughly n log n bits, rather than 8n log n. Neither variant needs to recover physical marks or assume that formal lower-bound witnesses are realized by primes.
