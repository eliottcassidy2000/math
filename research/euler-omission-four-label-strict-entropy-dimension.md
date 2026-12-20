# Three-bit counts sharpen the dimension of the four-label deficit

The [six-state carry law](https://github.com/eliottcassidy2000/math/blob/3940cbcd6e90b31c8f4b84aa1caeb7b468cfef19/research/erdos-omission-four-label-binary-carry-gluing.md) bounds the dimension of the fractional binary output by H₂(1/3), using its switch frequency. The exact three-bit law strictly improves that bound and proves that the binary output is not a first-order Markov chain.

With stationary raw state S having law (1,4,1)/6, sum both integer-carry possibilities in the six-state matrix formula. In lexicographic order 000 through 111 the probabilities are
```
(45,19,13,19,19,13,19,45) / 192.
```
For a direct replay, start the row vector at (1,1,4,4,1,1), multiply by the linked M matrices along a word of length three, then dot with (3,1,2,2,1,3). Divide by 24·8³; the eight numerators before reduction are 2880,1216,832,1216,1216,832,1216,2880.

The next bit flips with conditional probability 19/64 after a repeated pair and 13/32 after a switched pair. These differ, although given just the last bit the probability is 1/3. Thus the conditional entropy given the previous two bits is exactly
```
H_* = (2/3) H₂(19/64) + (1/3) H₂(13/32)
    = 0.9097880085… < H₂(1/3).
```
The strict inequality also follows without decimal evaluation from strict concavity of binary entropy, since the two probabilities have weighted average 1/3.

In particular the four-label deficit has a full-measure set of Hausdorff dimension at most H_*, including its integer part. For a direct covering argument, give every length-h word a reference mass by a uniform initial pair and the displayed two-bit conditional probabilities thereafter. These masses sum to one. Under the stationary carry law, ergodicity gives convergence of the empirical triple frequencies, so the negative log base two of that reference mass divided by h tends almost surely to H_*. The same event holds on conditioning the stationary chain on its initial raw state S_0=1, since that event has positive mass. At each h at most 2^(h(H_*+ε)) of the reference words have mass at least 2^(-h(H_*+ε)); their dyadic cylinders give the dimension bound by covering all typical words at all sufficiently large depths. Adding either integer part just translates that cover. This is a strict bound, not an assertion that the entropy rate equals H_* or that the process has memory exactly two. It concerns the reference digit model only.
