# Reversible hidden labels: a sharp short-packet bias detector

The [hidden-chain carry model](https://github.com/eliottcassidy2000/math/blob/3a3c8b11fd1553fe32fa7e67234e0ea38c53683c/research/gilbreath-cooling-carry-criterion-hidden-markov-labels.md) broadens the endpoint process. Here is a finite-window theorem for its signed-offset packet limits. Suppose the hidden transition matrix P is strictly positive, reversible and invertible. A hidden state emits a deterministic sign f in {−1,1} (the proof also permits conditionally independent emissions whose conditional sign means are all nonzero). Take Y to be the sitewise product of 2^w independent copies, w≥1.

* Every **positive even** offset has a nonfair singleton. An odd positive offset has a nonfair adjacent pair.
* At zero offset a biased marginal is already visible at one site. An unbiased marginal may look fair even on two adjacent sites, but a three-site packet always detects it under the stated hypotheses.
* In the signed deficit law with d fair initial bits and order-d differences distributed as Y, at most d+3 sites detect nonfairness; d+1 suffice if the marginal is biased. The d+3 bound is attained.

This tests against the fair packet, not full parameter identification. The model is a stationary hidden chain, not a law for consecutive prime gaps.

## The palindrome argument

For an even positive Pascal offset T, the submask support lies on the even indices and is symmetric under reflection about T/2. It has an even number of sites. Split the ordered support at its central gap 2g. Let v be the conditional expected product of labels on the first half given the hidden state at its last site. Reversibility makes the analogous vector on the other half exactly the same: the gaps on the two halves occur in reverse order. The whole spin moment is

    <v,P^(2g)v>_π = ||P^g v||²_π.

Here π is the stationary law. The vector v is a product of transition powers and diagonal emission operators applied to the nonzero vector f. All those operators are invertible, so v≠0 and the displayed moment is strictly positive. Raising it to 2^w preserves positivity. For odd positive offset s, the adjacent XOR corresponds to replacing s by the positive even offset s+1. This extends the [two-state even-sublattice test](https://github.com/eliottcassidy2000/math/blob/b7ebab442ab001f99c95b496605692a3343d7f78/research/gilbreath-markov-positive-offset-two-site-detection.md) without assuming that the two-state recursion applies to the observed process.

At s=0 with zero mean, the lag-two spin moment is ||Pf||²_π>0. The order-d triangular change of coordinates in a negative-offset law identifies each packet of length d+J with the independent d fair bits plus a J-site packet of Y. So exactly the corresponding Y test transfers to a packet at most d sites longer.

## The third site can be necessary

Take four equally likely hidden states, vectors f=(1,1,−1,−1), g=(1,−1,1,−1), h=(1,−1,−1,1), and

    P = (11ᵀ)/4 + (fgᵀ+gfᵀ+hhᵀ)/16,

where 1 is the all-ones vector. The matrix is symmetric, row stochastic, and every entry is at least 1/16. Its eigenvalues are 1, 1/4, −1/4 and 1/4. With emission f, Pf=g/4, so the one-site mean and the adjacent pair mean both vanish. The lag-two pair mean is 1/16. Thus Y is fair on two consecutive sites, but not on three. The same example in a negative-offset packet gives exactly d+3 sites. Reversibility and invertibility are used explicitly; the result does not assert a three-site detector for arbitrary hidden chains.
