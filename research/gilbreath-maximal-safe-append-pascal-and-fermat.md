# Maximal safe Gilbreath appends: Pascal transport, repair, and the Fermat boundary

This concerns the prime-2 leading value, but a maximal hypothetical append is not asserted to choose a prime. It extends the [exact gap-hole test](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md).

## An exact operation on the dominance profile

Write the original L half-gap drivers in reverse order, b_0,...,b_(L-1), beginning at the apex end. Its signed excess at k is
```
e_k = b_k − 1 − sum_{j<k} b_j.
```
The safe half-gaps fill the entire interval through the ceiling U=1+sum b precisely when every e_k<=0. Whether or not there are holes, x=U itself is safe. Indeed each subtraction stays on the nonnegative branch, with final carry 1.

On appending x=U, the new reverse driver list satisfies
```
b'_0=1,     b'_(k+1)=1+sum_{j<=k} b_j.
e'_0=0,     e'_(k+1)=sum_{j<=k} e_j.
```
The first line is direct forward subtraction, listed in reverse. The second follows upon subtracting 1 and the preceding b' entries: the contribution from b_j in that subtraction is k−j−1 for j<k. In particular a maximal append preserves a hole-free edge. There is no corresponding implication for every currently safe input: for chronological drivers (2,1) the ceiling is 4, but appending 3 gives (3,1,0), which has a hole at 0.

The excess operation is multiplication by z/(1−z), truncated to the new length. After r>=1 such appends, the coefficient at r+m is
```
e^(r)_(r+m) = sum_{j=0}^m binom(r+m−j−1,m−j)e_j.
```
If all initial excesses vanish, the reverse list is exactly (1,2,4,...). Otherwise let j be the first index with e_j!=0. Its transported coefficient at r+j stays e_j exactly. If e_j>0 the edge never becomes hole-free. If e_j<0, every subsequent coefficient, as a polynomial of r, has leading term e_j r^(m−j)/(m−j)! and is eventually negative. The edge therefore eventually becomes hole-free and stays that way. Examples: the chronological driver list (4,0,0) heals at exactly the second maximal append, whereas (5,2,1) never heals. In both cases each maximal append itself is safe for the current leading value.

## Exact link to Fermat numbers and the failure of maximal gaps as a route to primes

From the rooted list (2,3) there are no half-drivers. The maximal safe appends give successive half-gaps 1,2,4,... and odd endpoints
```
3, 5, 9, 17, 33, 65, 129, 257, ... = 2^k+1 (k>=1).
```
Every leading value is 1. But if k is not a power of two, write k=2^a u with odd u>1 and factor X^u+1 at X=2^(2^a). The prime endpoints of the maximal run can therefore only be Fermat primes. This is a statement about precisely this deterministic extension, not a proof that there are only five Fermat primes and not a result about a subsequence of consecutive primes. The run already skips 7 and appends the composite 9.

In fact every finite starting edge has infinitely many composite maximal endpoints. To see this, subtract the dyadic reference b_k=2^k before transporting: d_k=b_k−2^k follows the same prefix-sum rule. For fixed starting length L, the next half-gap after r maximal updates is
```
2^(L+r) + sum_{j=0}^{L−1} binom(r+L−1−j,L−1−j)d_j.
```
Consequently endpoint q_r is 2^(L+1) 2^r plus a rational polynomial in r (plus the included starting constant), by summing these increments. The formula also holds for L=0 with an empty sum. Pick any prime divisor ell of any odd endpoint q_r>1. Modulo ell the exponential is periodic, and the polynomial has a period divisible by ell times a common coefficient denominator. Thus that endpoint residue is zero infinitely often while the endpoints strictly increase. A sufficiently late one is composite.

The maximal feedback rule is an explicit infinite positive example and an exact repair classification. It does not control the actual prime choice within the ceiling, which is the missing renewal step in the [finite rooted continuation](https://github.com/eliottcassidy2000/math/blob/6bf79d0506e8a8086d15c32da1e54e06acf29e72/research/fermat-gilbreath-exact-pascal-suffix-weight-dyadic-recursion.md).
