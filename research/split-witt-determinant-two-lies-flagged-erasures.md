# Eight determinant flags: exact cost of two lies plus flagged erasures

Extend [Hadamard's seven-adaptive/eight-fixed result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a02b20ee2eed4d8253c764c71e94de0ff4ee45d9/sources/split-witt-eight-determinant-bits-two-lie-feedback.md). There are eight native flags (a sign and seven possible valuation flags), at most two wrong reports anywhere, and at most e flagged erasures anywhere, including native reports. Count only the additional fresh prime queries. The exact budgets are:

| Flagged erasures e | Adaptive | Fixed linear bank |
|---:|---:|---:|
| 0 | 7 | 8 |
| 1 | 8 | 9 |
| 2 | 9 | 11 |
| 3 | 10 | 12 |

The adaptive formula 7+e holds for every nonnegative e. The fixed table is for linear parity probes, as realized by the indicated Legendre-symbol tests. It does not claim a result about nonlinear synthetic queries.

## Flagged erasures cost exactly one per event with feedback

More generally, take a native bit bank followed by parity queries, and allow every parity to be realized at infinitely many physical probes as in [the determinant squareclass register](https://github.com/eliottcassidy2000/absolute-shtuka/blob/414ca985a365402b3a62c7be2efa7a6de9fafb9d/sources/split-witt-determinant-squareclass-optimal-fault-checks.md). If Q_t is the optimum with t lies and no erasures, the optimum with t lies and e erasures is Q_t+e.

For the upper bound, fill any missing native reply by a fresh prime querying its singleton parity. During recovery, if a query is flagged erased, ask the same *parity* at a different prime. Relative to the clean-no-erasure protocol exactly one extra query is spent per flag, even when the flag came in the native phase. Each accepted reply may still be wrong, but the number of wrong ones is at most t. For the lower bound, erase the first e auxiliary probes, leaving native reports intact. Emulate this known initial erasure path for free to obtain a no-erasure strategy with at most Q−e queries out of any putative successful Q-query protocol. If an easy native transcript terminates before all e erasures are spent, the derived no-erasure protocol simply terminates there without queries. In the determinant application t=2, on every native transcript there are at least two possible classes, by flipping one native bit. Thus Q≥7+e. The general statement is intended for Q_t>0: if some easy native transcripts terminate early, the simulated no-erasure strategy simply terminates there at no query cost. If Q_t=0, correction of erased native flags can require separate attention and the argument for the lower bound does not apply.

## Fixed linear banks and the missing intermediate lengths

Minimum distance must exceed 4+e. If a binary [N,8] linear code has minimum weight w, puncturing the support of any minimum word leaves dimension seven and minimum distance at least ceil(w/2). Indeed the only words in the kernel are the zero word and the chosen word; any other word and its translate have total weight w plus twice the punctured weight.

- At e=1 a hypothetical length-16 code of distance at least 6 would give length at most 10, dimension 7 and distance at least 3. Its one-error Hamming balls cannot fit. Length 17 is attained by appending total parity to Hadamard's length-16 code of distance 5.
- At e=2 a hypothetical length-18 code of distance at least 7 would give length at most 11, dimension 7 and distance at least 4. Puncture one more coordinate and use the same Hamming bound. Length 19 of distance 7 is attained by shortening the binary Golay code, with an explicit realization below.
- At e=3 a hypothetical length-19 code of distance at least 8 would puncture to length 18 of distance at least 7, just ruled out. Length 20 is attained by appending total parity to the length-19 code.

For the available matrices take all binary products f(X)g(X) with deg f<8, using g=313 or 2787 in bitmask notation for lengths 16 and 19, respectively. The latter is the [shortened quadratic-residue construction](https://www.codetables.de/BKLC/BKLC.php?q=2&n=19&k=8). Both multiplier polynomials have constant term one so the first eight positions can be taken as the systematic native bits. The actual fresh-prime coefficient masks for length 17 are
```
60,121,242,216,141,39,79,158,235
```
and those for length 20 are
```
242,22,45,91,183,157,200,99,199,124,249,174
```
Drop the last check to get length 16 or 19. A short exact replay checks all 255 nonzero input messages at each of the four distances:
```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(const [N,d,R] of [
 [16,5,[60,121,242,216,141,39,79,158]],
 [17,6,[60,121,242,216,141,39,79,158,235]],
 [19,7,[242,22,45,91,183,157,200,99,199,124,249]],
 [20,8,[242,22,45,91,183,157,200,99,199,124,249,174]]
]) {
 let w=N;for(let x=1;x<256;x++)w=Math.min(w,pop(x)+R.reduce((a,r)=>a+(pop(r&x)&1),0));
 if(w!==d) throw Error([N,w]);
}
```

These are exact report costs for the determinant squareclass only, not for height bounds on the auxiliary primes or transport of whole local frames.
