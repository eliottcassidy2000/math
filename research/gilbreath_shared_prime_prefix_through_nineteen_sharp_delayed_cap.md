# The M+6 Gilbreath sign-alias cap is attained with the true prime prefix through 17

[Weil's sharp-cap classification](https://github.com/eliottcassidy2000/math/blob/28430963a3ecd2bf81e369d5f00fa64ff5982d59/research/gilbreath_sharp_cap_binary_alias_classification_prime_prefix_20261215.md) rules out an alias at cap M+4 that shares the actual prime prefix through 11. The next even cap is attained even through 17, with arbitrarily delayed failure on finite tapes. The actual next prime after 17 is 19, which this construction happens to share too, but it then inserts 21. It is not a counterexample about consecutive primes.

Let M≥8 be even. Use the actual gap prefix A=(1,2,2,4,2,4), starting from 2, then append n≥1 copies of 2 and one final gap 6. In the second tape change only this final gap from 6 to M+6. If n≡5 mod 8, the full signs (including ties) and all residues mod M agree. The entire low wall is 1 after row zero. The high wall is also 1 until its final row, where it is 1+M. Thus M+6 is the minimum cap for these finite aliases with a shared prefix at least through 11 (and also for a shared prefix through 19), using Weil's lower bound. This does not establish a similarly sharp cap for two infinite prime-like extensions.

## Pascal count of the terminal drivers

More generally let A have length ℓ, initial gap 1, first even gap 2 and all further gaps in {2,4}; use zero-based indices, S={i : A_i=4}. After n≥1 gaps 2 the final adjustable gap at the right sees driver 2 at depth 0 and driver 1 at the final depth. The latter is the left wall of the unchanged prefix: on the right, after the first absolute difference of the even gaps, all entries are in {0,2}; hence subtracting from wall 1 always preserves 1. Until that final crossing the right-edge driver at depth r≥1 is
```
2 × ⊕_(i∈S) [binom(r, ℓ−1+n−i) mod 2].
```
Indeed the even gaps are 2 plus twice a single binary word with spikes S; their absolute differences from depth 1 onward are exactly the XOR differences of that word, scaled by two. Only r=n+j for 0≤j≤ℓ−2 can contribute. By binomial symmetry its ith summand tests whether the bits of j−(ℓ−1−i) are contained in n+j; a negative lower index contributes zero. Thus this finite driver word depends only on n mod the next power of two above ℓ−2.

If the driver word has exactly one 1, the entire driver sum is 2+2+1=5. Appending 6 makes every comparison along the moving diagonal strictly positive, and its endpoint is exactly 1. Increasing 6 to M+6 retains all those signs, shifts exactly that diagonal by M, and supplies the final 1+M. Conversely for a large endpoint shift at this cap that keeps every affected comparison positive, a good wall and this frozen coast require that same total 5.

| True prefix used before padding | ℓ | S | Residues of positive n with exactly one 1 |
|---|---:|---|---|
| through 11 | 4 | 3 | 3 mod 4 |
| through 17 (the first padding gap also gives 19) | 6 | 3,5 | 5 mod 8 |
| through 23 | 8 | 3,5,7 | none mod 8 |

The last row only rules out this coast-and-one-spike mechanism, not other joint deformations. The [terminal driver atlas](https://github.com/eliottcassidy2000/math/blob/6e60fcc79ca0f48e400ec3dc854b03bcc6efd262/research/gilbreath_remote_spike_after_periodic_wheel_tail_20261214.md) supplies the right-edge transport view, [the dyadic strip result](https://github.com/eliottcassidy2000/math/blob/3c3eb8e234a99e333c287c909e6d9cd8646590f2/research/gilbreath-dyadic-strip-sharp-width-and-first-overflow-bit.md) supplies the Pascal-cone comparison, and [the wheel-through-seven model](https://github.com/eliottcassidy2000/math/blob/ea673986aa16dcdb55ff5e93707632e8b3edf0b0/research/gilbreath_full_sign_alias_through_seven_sharp_walk_cap.md) instead keeps an infinite wheel-safe tape at a larger cap. These are different constraints: the constant-2 coast here knowingly introduces composite labels.
