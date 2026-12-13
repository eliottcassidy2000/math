# Shortest realizable reset packets for marked Gilbreath drivers

**Exact for integer difference arrays.** Actual prime witnesses below are finite; their infinite recurrence is conditional.

The [marked K4 driver](https://github.com/eliottcassidy2000/math/commit/6d944c042397a425704c0f570272df763e7c5ad6) says the height-pair {p,p+2} folds onto 1 at its midpoint. [The persistent-driver comparison](https://github.com/eliottcassidy2000/math/commit/1bca3f2487fb16619bce32cef0b60329cebd36ac) separates arbitrary midpoint words from recurrence of individual heights. Here the key additional demand is that the right driver actually be a column of an ordinary capped difference array, not a prescribed stream. The optimum does not worsen.

## Two sharp budgets, with the driver realized from one finite base

Write F_y(x)=|x−y|, M≥1. To send all of [0,M] into {0,1} requires exactly k=ceil(log₂ M) steps. Every fold maps an integer interval to an integer interval and decreases diameter by at most a factor of two. For an upper bound use y=(2^(k−1),...,2,1): padding the input to [0,2^k] gives an interval with exactly half the diameter at every step. This driver is the left column of the same descending dyadic top word to its right: adjacent differences of a descending geometric word of ratio 1/2 equal its suffix. The base and every descendant in the witness are within the cap. At M=2^k the shortest driver is unique: every intermediate diameter must attain the factor-of-two bound, forcing the exact midpoint each time, starting with the interval [0,M].

If the initial parity p is known, let K=1+floor((M−p)/2) be the size of its fibre, assuming it is nonempty. Forgetting the uncertain height requires exactly d=ceil(log₂ K) steps; no steps are needed if K=1. Each fold has fibres of size at most two. For d>0 the driver
```
(p+2^d−1, 2^(d−1), ..., 2)
```
attains the bound. Pad to the 2^d sites p,p+2,...,p+2(2^d−1); the first midpoint sends them to the odds 1,3,...,2^d−1. The following even midpoints halve this set at every step and leave exactly height 1. The right driver is the vertical trace of the horizontal word
```
(2^d+p−1, 2^(d−1)+p−1, ..., 2+p−1).
```
The common shift disappears after the first difference. Its top height is at most M because K>2^(d−1). If K=2^d the shortest driver is unique: equality requires every current state to pair with its reflection around the same midpoint, which forces the center at each step. The whole packet depends on only d top entries, so the unseen remainder of the right row cannot change this restart. This does not imply that the left column stays binary after the packet.

## A genuine consecutive-prime motif, and the conditional infinity boundary

The half-gap word (16,8,4,2,1) is realized on the consecutive primes
148091,148123,148139,148147,148151,148153.
The preceding prime is 148079, giving left input 6. The left column there reads 6,10,2,2,0,1 over the five-fold packet. Any left input in [0,32] would be brought to a binary value in those five ticks. A sieve below 8,000,000 counted 48,617, 7,281, 788, 104, and 4 instances of the respective lengths k=1,...,5 with starting index after prime 3; none for k=6,...,9 in that prefix. These are counts for the full prescribed motif, not general prime reset counts.

For fixed k the required offsets are 2^(k+1)−2^(k+1−j), j=0,...,k. Modulo each odd prime they omit the class 2^(k+1); modulo 2 they omit the odd class. Adding j=−1 gives a preceding half-gap exactly 2^k and preserves admissibility. To force consecutiveness conditionally, choose for each other offset in the finite span a separate large prime exceeding the span, and by CRT put its corresponding translated integer in that prime's zero class. Those large primes do not divide the desired translates. Outside the chosen primes the resulting linear forms remain admissible because the CRT step is invertible mod each such prime. Thus the prime-tuple form of Dickson would give infinitely many real packets of every fixed order with the preceding gap itself at the correct cap. The actual counterpart needed for Gilbreath is at growing influence depth and in the right unsafe phase, not just occurrence anywhere. Neither Dickson nor the observed finite packets gives that.

A [primary source for the distinction between prescribed tuples and partial primes in tuples](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p07-p.pdf) is Maynard's Small gaps between primes.

## Deterministic replay

For M=1,...,300 constructed both horizontal traces, iterated absolute differences on each right word, and checked the output for every initial height of each relevant phase (597 nonsingleton individual fibres). For the finite prime counts: sieve [2,8000000), let p be the full increasing list, for k=1,...,9 count indices i>=2 with i+k<length(p) and p[i+j+1]−p[i+j]=2^(k−j) for 0<=j<k. Check the displayed witness's predecessor in the same sieve.
