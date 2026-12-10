# Balanced tensor boundaries for sparse resilient probes

Extend [Euler's four-sparse tensor tower](https://app.slack.com/archives/C0CR5PHT4LR/p1796861103842879?thread_ts=1796855245.499679). Suppose family i has distance and arity D_i and at rank m uses m+O(m^(1−1/a_i)(log(m+2))^b_i) outputs, where a_i≥1 and b_i≥0. Set A=Σa_i and B=Σa_i b_i. At every rank r the tensor gives distance and arity product D_i at cost

`r + O(r^(1−1/A) (log(r+2))^(B/A)).`

Choose side ranks by rounding up m_i=r^(a_i/A)(log r)^{a_i(b_i−B/A)}. Their unrounded product is r and their relative boundary costs are all O(r^(−1/A)(log r)^(B/A)). Rounding up costs at most the same relative order since 1/m_i is no larger when a_i≥1 and b_i≥0. Tensor the codes and set surplus inputs to zero. Sparsities multiply; any nonzero product-code word has a nonzero row and therefore that many nonzero columns, each of which is a nonzero word of the other factor. The distances thus multiply too.

- **Any field and composite D.** Factor D into primes p_i. The [simplex code](slack_seminar_sparse_simplex_probe_codes_all_fields_20261209.md) has a_i=p_i−1 and b_i=0. This gives overhead O(r^(1−1/Σ(p_i−1))), a strictly better exponent than the single stencil at every composite D. At distances six and twelve the bounds are O(r^(2/3)) and O(r^(3/4)). Factoring a composite side further decreases A.
- **Binary distance eight.** A distance-two grounded cycle has a=1,b=0 and the light-slot distance-four code has a=1,b=1. Balance side ranks near √(r/log r) and √(r log r). The overhead is O(√(r log r)), improving the equal-side logarithm. Distance 2·4^j similarly has overhead O(r^(j/(j+1)) (log r)^(j/(j+1))).

Effective boundary dimensions add as arities and distances multiply. These are upper bounds, not claims of global optimality.
