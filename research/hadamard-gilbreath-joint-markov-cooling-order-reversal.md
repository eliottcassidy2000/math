# A three-state Markov cooling model reverses the dyadic ordering

With an iid endpoint mask and positive Markov labels inside runs, [the matched depth just before a power of two retains more ceiling cells](./hadamard-gilbreath-markov-endpoint-dyadic-cooling.md). That ordering can **reverse** if the endpoint labels and the run boundaries are generated together. The distinction is between a collision of two words with the same law, and a match of differently biased entrance and exit words. This is a random-tape control, not a prime-gap model.

## General formula

Generate the tape by a strictly positive stationary three-state Markov chain on 0,H,* (the symbol * is any one value strictly between 0 and H). Let T be the 2×2 block of endpoint-to-endpoint transitions, u the row from * to the two endpoints, and v the column from the endpoints to *. Write rho for the Perron root of T, and choose positive right and left Perron vectors r,l with l r=1. Let π_* be the stationary probability of *. Define
```
    C=(u r)(l v),
    L=C/(1−rho),
    Q=T⊙T,
    R=(u⊙l) (I−Q/rho)^(-1) (r⊙v),
```
where ⊙ denotes entrywise multiplication. The inverse exists since Q<T entrywise. For depths t→∞ and n rho^t→s>0, the no-ceiling probabilities tend to
```
    t=2^k:     exp(−π_* s [L−R])
    t=2^k−1:   exp(−π_* s [L−(C+rho R)/2]).
```

A ceiling at depth t requires all its t+1 inputs to be endpoints; the subsequent rule on those values is XOR. A run with length t+j, j≥1, starts after one * and ends at the next *. Its transition-weighted probability is u T^(t+j−1) v, giving scaled limit C rho^(j−1) after division by rho^t. At t=2^k its j outputs pair the first block with the last: each first-block site i pairs with site t+i. For a no-hit run, the first and last j-letter words must be equal. The transition between these blocks is T^(t−j+1), and its Perron approximation gives scaled safe weight
```
    rho^(1−j) (u⊙l) Q^(j−1) (r⊙v).
```
Sum in j to get R. At t=2^k−1, for j≥2 the successive differences of the outputs compare the first and last j−1 labels. These two blocks now have transition T^(t−j+3) between them, giving rho times the previous scaled safe weight at size j−1. The initial window parity is asymptotically fair conditional on both blocks: choose nonadjacent sites in the untouched Markov bridge interior and condition on all other sites, so strict positivity of T makes each conditional bias uniformly less than one in absolute value. Thus safe weight is half the bridge-match weight. At j=1 the sole parity contributes half the total weight C. This gives (C+rho R)/2. The sums may pass to the limit by the uniform geometric bound from the powers of T. Return excursions from * are independent. Their count per input site converges to π_*, and either incomplete end-run reaches the relevant length with probability O(rho^t). The renewal sandwich yields the stated probabilities.

## Explicit reversal

Take transitions in order 0,H,* to be
```
    [ 0.09   0.81   0.10 ]
    [ 0.01   0.09   0.90 ]
    [ 0.90   0.01   0.09 ]
```
The endpoint block is rank one, with rho=0.18 and r=(9,1), l=(1/18,1/2). In a long run of a given length, the entrance label has probability vector (810,1)/811; the exit label has vector (1,81)/82. All intermediate labels are independent fair bits, because the products of row and column factors of T agree on the two labels. The chance the entrance and exit match is 891/66502, less than 1/2. For j≥2 the two endpoint words have disjoint labels and their probability of matching is 2^(−j). Consequently R is strictly smaller than C/(2−rho), the value obtained if the j=1 match probability were also 1/2. This is equivalent to R<(C+rho R)/2. So at a matched power-of-two depth the tape **retains** its ceiling more often than at the preceding-depth sequence. Conditioning on long runs and then erasing which end was which would incorrectly forbid this reversal.
