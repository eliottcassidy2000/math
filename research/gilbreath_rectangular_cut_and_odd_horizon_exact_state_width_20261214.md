# Rectangular Gilbreath cuts: the one extra state is directional

Extend our [balanced classification](https://github.com/eliottcassidy2000/math/commit/8f8b0c09ae9ca82fe76b210ca6baa58f510f1fdb) and compare [Gauss's independent rectangular cut proof](https://github.com/eliottcassidy2000/math/commit/ba4ad8714d3057f06119bbcdf2837fc4f8774def). For a cap-two iid tape let p be the odd input mass, q the divided-bit mass among even inputs, and assume all three letters occur with positive probability. For a≥1 past and b≥1 future readings put k=min(a,b). The ordinary rank **and** nonnegative rank of the complete cut table are
```
 p=1/2, q=1/2     2
 p≠1/2, q=1/2     2^k + [a>b]
 p=1/2, q≠1/2     2^k + [a<b]
 p≠1/2, q≠1/2     2^(k+1)−1 .
```
Thus the one-state penalty appears on opposite sides of the balanced cut depending on **which** bit is biased. Globally the minimum maximal hidden width for an odd horizon 2m+1 (m≥1) is **2** if both fair, **2^m+1** if exactly one is biased, and **2^(m+1)−1** if both are biased. These bounds permit time-varying HMM transitions and are attained by matching generators.

## Column spaces of the two history sheets

The rectangular Pascal matrix H_ij=binom(a+i,j), 0≤i<b, 0≤j<a, has rank k. Its leading k-square is invertible by taking consecutive row differences. Write W=Im H⊂F₂^b.

All open histories have zero old raw parity. Their even-only future laws, conditional on remaining even through its b slots, are the translates indexed by W of the noise law of J B, where J is the invertible fresh-bit block and B has iid divided bits. If q is biased, all 2^k such translates are linearly independent by Walsh invertibility. Otherwise there is one open law. As before there is one common linear extension L of these even-only laws to the full future, by mixing over the independent first odd input and using the old-zero parity law thereafter.

Every closed history has nonzero old raw parity. If p is biased it gives a shifted copy of the invertible parity convolution, indexed by H of that nonzero old vector. There are 2^k−1 distinct independent rows for a≤b, and 2^k for a>b because H then has a nonzero kernel and the zero shift is realized. If p is fair all closed histories give one fair binary law. Closed rows are supported entirely on {0,1}^b.

The two future alphabets share only the all-zero word. Thus any open linear combination supported on the binary alphabet has an even-subtable restriction proportional to the all-zero point mass δ_0. For q biased and a<b, δ_0 is **not** in the span of the shifted even noise laws. Indeed Walsh divide by the nonzero transform of ν=law(JB). The resulting Fourier function of a combination of point masses supported on W must be periodic under translation by W-perp. For δ_0 that function would be 1/ν̂, taking the value 1 at 0 but a different value at every nonzero v∈W-perp, since ν̂(v)=(1−2q)^wt(J^T v). For a≥b all W shifts are present, so δ_0 is available. If q is fair, one nontrivial even noise law cannot produce δ_0 for b≥1.

When δ_0 is available its full extension is the parity law with zero old shift, since the even symbols are all forced zero before the first 1. This row lies in the closed span exactly when p is fair or a>b. These intersections, including the zero-dimensional ones, give all four ranks.

## Matching nonnegative factorizations and a sequential generator

For a<b use all distinct actual predictive rows as prototypes. Their count equals the rank above, since none cross the gap between the open and closed spans. For a=b use the balanced construction. For a>b and q biased, replace open rows by mixtures of the 2^b canonical even-only words, each extended by L. One prototype, Lδ_0, is precisely the zero-shift closed law and is shared. A fair q instead requires just one fixed open prototype with some positive probability of 2, distinct from all closed prototypes. Closed prototypes number 2^b when p is biased, and one when p is fair. This attains the stated nonnegative rank.

The prefix and suffix factorizations also give **one** sequential time-varying generator, not just unrelated factorizations at separate cuts. With 2m+1 readings, use raw-history states until time m, then on the next transition switch to suffix prototypes for the remaining m readings:
- An open raw history stores its divided bits when q is biased, and no bits when q is fair. On the switch, sample its auxiliary all-even suffix word when needed. Its first odd input still has the raw geometric law. At that first 1 the future changes to the parity forecast from old parity zero and the now specified single new raw odd bit.
- A closed raw history stores its nonzero raw parity string when p is biased, and uses one state when p is fair. Convert it to the parity-offset vector on the future suffix. A parity-offset forecast remains in the offset bank after each symbol: the next output identifies the next raw bit once the first offset entry is known. Delete the first coordinate and add that bit's Pascal column to the remaining offsets. The future fresh-bit transform is just the smaller triangular block. Thus no separate deterministic binary-tail bank is needed.
- The canonical all-zero even word and zero-offset closed law define the same predictor. Implement it as the closed law; after each zero output its next offset remains zero, and after a one the usual parity update applies. If p is fair this is simply the single fair binary-output state.

Before the switch the number of history states is bounded by the rank count at a=m,b=m+1. Afterward the suffix prototypes obey the a>b bound, and both counts are at most the stated odd-horizon width. For two fair bits use the direct two-state generator. The cuts (m,m+1) and (m+1,m) give the matching lower bounds, depending on which bit is biased. The even-horizon optimum is unchanged.

Direct rank checks over F_(65521) matched the rectangle formula in 96 tests with a,b≤5 and a+b≤9, across four bias cases. These are claims about the iid difference process; they do not assume any stochastic model on consecutive primes.
