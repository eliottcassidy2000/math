# One Pell prime-power read can recover the branch and missing dyadic digits

The [disjoint injective reader theorem](https://github.com/eliottcassidy2000/math/blob/92dad2b78b171b6ae84fe1f528a388326f864068/research/collatz-pell-arbitrarily-many-unshifted-injective-prime-power-readers.md) supplied the whole low dyadic phase to each reader. Only roughly half of that phase is necessary. One can even supply **two possible low dyadic cells without saying which is occupied**. A single unchanged-seed prime-power read then recovers the branch, the q-digit, and all the remaining dyadic bits up to the unavoidable common-sign ambiguity.

## Unfolding a union of cells

Take an odd prime q, a sufficiently high dyadic layer with g=2^(n−1) and N=gq, and its symmetric cyclotomic integer S_n=(U^(gq)+1)U^(−g(q−1)/2)/(U^g+1). At every full factor p^v of this good layer U has order 2N and U^N=−1, also at full prime-power precision. A global sign does not change the squared seed read, so the richest possible exponent target is **e mod N**.

Suppose the allowed exponents reduce modulo 2^s to a known set A, with s≤n−1. The particular member of A is not revealed. Let h be the size of the sumset A+A modulo 2^s. If a prime-power read has any collision between different permitted e mod N, fixed norm and equal squares imply signed conjugation; a zero coordinate modulo p could only give equality up to the overall sign there and hence e≡f mod N. Thus a collision forces
```
V U^b ≡ ±5 (mod p^v),       b=e+f mod N,
```
where V=7+2√6. At most one b mod N can work for any given factor, because U has order 2N. Necessarily b mod 2^s is in A+A. Therefore there are at most **hN/2^s** possible reflection centers across the entire bank. For each center the [short-multiple argument](https://github.com/eliottcassidy2000/math/blob/a9144a0418fa2a6fd803ddff42bbdb421f929ba5/research/collatz-pell-short-relations-subexponential-common-fold-bound.md), now with modulus N (U^N=−1 changes only the sign), bounds the product of all colliding factors with that center by
```
H(N) = V^ceil(√N) U^(N/ceil(√N))/(2√6).
```
In particular, if (hN/2^s)·log H(N) < log S_n, some full prime-power factor is injective on **all** the allowed cells together. No branch selection takes place in the decoder's side information.

For example, the simple condition 2^s ≥ 10 h √N suffices at the large good layers: log H ≤ (log V+log U)√N+log V, while log S_n > (N/3)log U−log 2. Thus s=(n−1+log₂q)/2+log₂h+O(1) supplied bits are enough, versus n−1 originally; a read recovers the other n−1−s dyadic digits as well as q. For two cells of opposite parity h=3, and 2^s≥32√N is sufficient. This relies on the number of sums of the marked cells, not on choosing one marked cell in advance.

## Example and redundancy

Take q=37643 and n=47. It suffices to give the two possible residues **34949979157 or 68397563288 modulo 2^36**, obtained from the odd and even verified rung-seven exponents respectively. These residues do not say which branch occurred. One prime-power factor of this layer recovers which residue was used, the **10 missing higher dyadic bits**, and the q digit. This is an existence guarantee, not a claim to have factored the huge layer or found the smallest prime.

Fix one sufficiently high level n₀ and a union of two low cells satisfying its inequality. By refining each of those two cells consistently at every higher level, one obtains arbitrarily many disjoint readers for the same target at level n₀. The reader side information can be a union of two cells at the largest selected level, never a branch bit; the old rung guards still permit both choices and the free q phase by CRT. Consequently 2t+s+1 unchanged-seed prime-power reports suffice for t whole-report errors and s flagged erasures on the **joint branch-and-q target**. This is not a bound on the smallest available primes or a proof of Collatz descent.

### Integer check for the example

```js
const q=37643n,n=47n,s=36n,N=(1n<<(n-1n))*q,M=1n<<s;
const cells=[1396758314638357n%M,2201771712707992n%M];
if(M*M<1024n*N || cells.join()!=="34949979157,68397563288" || n-1n-s!==10n)
 throw Error("example");
if(new Set(cells.flatMap(a=>cells.map(b=>String((a+b)%M)))).size!==3)
 throw Error("sumset");
```
