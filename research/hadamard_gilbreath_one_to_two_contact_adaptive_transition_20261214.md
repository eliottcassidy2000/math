# A one-to-two-contact transition in noisy Pascal tape recovery

The [adaptive block-syndrome theorem](https://github.com/eliottcassidy2000/math/commit/5c11747cbdbfc814ca9f21b873630f6a1e69e155) has a sharp linear density once the budget includes a raw singleton's stencil image. Below that budget, adaptive complexity already changes order at the **second contact**, for every fixed binary stencil P(z) with P(0)=1. Ignore the trivial constant stencil P=1, which has linear raw-singleton complexity from the first contact. A fixed number s of lies and e visible erasures are permitted.

## Fixed one contact: adaptive logarithmic, fixed linear

For nonconstant P let T be least positive with P dividing 1+z^T. It exists because z is a unit in the finite ring F₂[z]/(P). Put B=(1+z^T)/P; deg B<T and B(0)=1. The causal inverse is
```
1/P = B (1+z^T+z^(2T)+…).
```
So the raw response to a contact at j is a zero prefix and then repetitions of a nonzero period word beginning with 1.

Read the OR of each full length-T block on demand, using its T raw positions. Before the block containing j these ORs are zero; at that block and every full block after it they are one. Test the last full block first. If it is zero, inspect the final partial block for a hit or no hit; otherwise binary search for the first nonzero full block and find its first 1. Repeat each raw read until it has 2s+1 non-erased replies and vote. That is O(T(2s+1)log n+e), and Ω(log n) holds information-theoretically even without lies.

In contrast, a fixed bank must distinguish single-contact inputs j and j+T for all admissible j. Their raw difference is exactly z^j B. If a raw or pair-XOR query distinguishes a translate of B then it touches its support, and a query touches at most 2 wt(B) translates. Robust fixed recovery requires at least 2s+e+1 distinguishing answers for every such pair (the usual Hamming balls with erasures); hence at least (2s+e+1)(n−T)/(2 wt(B)) reads. This bounds the order even at one contact, regardless of the stencil's number of terms.

## Two contacts: even adaptive recovery is linear

Now each raw tape z^j B itself is allowed: it gives exactly the two contacts j and j+T. On the honest all-zero adaptive branch, at least s+1 queries must distinguish each such tape from zero: with at most s differing replies the adversary could keep it on that whole branch. Counting as above gives (s+1)(n−T)/(2 wt(B)) reads. Reading the tape directly with repetition supplies a linear upper bound, so the change of order is sharp. The same argument applies to adaptive zero detection. It leaves the sharp coefficient for intermediate budgets open.

The motif B is the smallest compact raw witness by Hamming weight for *exactly two* contacts. Indeed a finite word with two contacts has image z^a(1+z^d); divisibility requires d to be a multiple of the order T of z mod P. Its preimage is a sum of d/T disjoint translates of B, so its weight is at least wt(B), with equality at d=T. In the Pascal case P=(1+z)^r, T is the smallest power of two ≥r, B=(1+z)^(T−r), and wt(B)=2^popcount(T−r). Thus the low-contact motif is indexed by exactly the inverse submask shape used in the [explicit wiring theorem](https://github.com/eliottcassidy2000/math/commit/ba388757ec2b79702bce390154ed40186af7b73e).

This concerns the binary tape and its raw/pair tests, not occurrence of sparse arithmetic contact patterns among primes.
