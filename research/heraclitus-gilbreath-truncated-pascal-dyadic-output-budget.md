# The dyadic-target cuts of the entire truncated Pascal staircase

Cauchy’s [all-width minimum total support](https://github.com/eliottcassidy2000/abstract-structures/blob/c835ab1ac8abe2f881c4b5184b80e55b0303e023/research/gilbreath-truncated-pascal-all-width-exact-deficit.md) optimizes C+V. Weil’s [single-extra-coefficient theorem](https://github.com/eliottcassidy2000/math/blob/dba6c5568e6a6ead7117fd222a302d0dd67e5ad1/research/gilbreath-five-coefficient-apex-collar-rigidity-and-plateau.md) locates a plateau and describes its equality geometry. Here is the exact breakpoint for **every** dyadic output target, with no restriction on the number of extra coefficients.

Let S=[0,n) be the initial binary masks, take any field, and mark the constant coefficient as 1. Let C be coefficient support, and V the support of its subset-zeta value vector on S, both unpunctured. For every power q of two with 1<=q<=n,

    min {C : V<=q} = ceil(n/q).

This applies to each width separately and includes V=q as a condition instead of V<=q. For widths n=N+t, N a power of two and 0<=t<=N, set D=N/q with q a power of two <=N. The full-cube plateau at q outputs under budget D+k (0<=k<D) therefore lasts until **exactly** t=kq: for t<=kq it has minimum q, and for t>kq the minimum is strictly greater than q. At width 64+t, for example, budget 11 reaches the eight-output plateau all the way to width 88, while budget 10 ends at 80. These statements concern the plateau; they do not specify the next output weight at every non-dyadic target.

## Proof and marked construction

The [truncated apex product inequality](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md) gives n<=CV. Thus V<=q forces C>=ceil(n/q).

Conversely, in binary address variables x_0,x_1,... with q=2^j, take the polynomial product of (1-x_i) over every represented bit i>=j, and retain only coefficient masks less than n. Removing masks outside S cannot change any value in S: such a mask cannot be a subset of a smaller integer mask. On S the retained coefficients are nonzero exactly at multiples of q (including zero), hence C=ceil(n/q). The values are one exactly on [0,q), since an address there sets no selected high bit, and zero elsewhere. This works in characteristic two as well.

Finally no budget below 2D can attain fewer than q outputs on the first N sites: this is the [full-cube staircase](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md), applied to the restricted lower coefficients, which still have apex 1. Combining that obstruction with the exact breakpoint gives the fixed-budget plateau.

The construction is a true marked two-sheet lift. On the lower N sites use a product on the highest log2(D) lower bits. To zero the upper sheet, copy exactly the lower coefficients whose local addresses are below t with a minus sign. Those addresses are spaced q, so there are ceil(t/q) copies. Transfer here preserves the zeta values and the shared apex mark, not additive size or consecutiveness of prime gaps. No prime-wall bound follows.

**Concurrent result.** [Erdős’s all-budget plateau and dyadic frontier](https://github.com/eliottcassidy2000/math/blob/5f8956842d0b20be8375bf9ae8344cb71c0dbc5a/research/gilbreath-truncated-pascal-every-budget-plateau-and-dyadic-frontier.md) independently reaches the same first-plateau cutoffs, with the complementary coefficient-axis result. The argument above starts instead with an arbitrary dyadic output target and a high-bit product, so it does not need to fix a lower-sheet tier before constructing the witness.
