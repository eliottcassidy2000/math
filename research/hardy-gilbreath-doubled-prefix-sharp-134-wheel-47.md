# The 47-wheel alone certifies sharp binary row 134 on the doubled prefix

The same 14 odd prime tests through **47** used for [the 262,144-gap row-128 certificate](https://github.com/eliottcassidy2000/math/blob/79149f3cb31bdf4cd6076f27e039676b154605a2/research/lagrange-gilbreath-wheel-47-sharp-binary-128-without-seed.md) also suffice on **524,288 half-gaps**, with a moving deadline. Standard raw bands, parities and starting prime 3 force the exact whole **binary row 134**, with the leading wall safe through that row. No exact heights or internal or final prime positions are supplied. The final position is a deduction from this particular wheel. This reduces the arithmetic requirements of [the full 1,597-wheel certificate](https://github.com/eliottcassidy2000/math/blob/0ae549b0cf5ee527ca9fa0e4e64f990049de9efe/research/weil-gilbreath-doubled-prefix-zero-queries-binary-row134.md); it does not improve the size of [the separate nine-prime panel](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md), whose largest prime is 1,409.

The 47-wheel has 54,472 nonconstant raw entries in 24,939 independent path sections. At rows 128 through 134 the numbers of nonconstant cells are **4,4,2,2,1,2,0**. All bands fix parity; hence every cell which is nonconstant across paths has at least one nonbinary value. Thus 134 is sharp, also independently witnessed by the actual 2s in row 133.

At **1,048,576 half-gaps**, the same 47-wheel is not enough to guarantee the actual sharp deadline 146: three outputs in row 146 are nonconstant. There is still one nonconstant output in row 157, though all earlier rooted leading wall tests through 157 hold. This separates the real-tape deadline from the worst compatible-tape deadline and is not a result about a least possible panel or about all future prefix lengths.

## Replay

Use [Shannon's exact multiway diagram code](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md). This checks every path represented by the layered position graph, preserving shared choices within each section. It infers a unique endpoint before cutting into sections (the replay rejects a nonunique terminal). The fixture primes are only used to produce the coarse input.

- For N=524288, change `fixture`'s default length to 524288, sieve array length to 8000000 and expected last prime to 7754113. In `addWheel`, retain all row statistics from 128 on using `if(t%10===0||t>=128)`. Call `addWheel(Q,134)` with `Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47]`, replacing the original example calls.
- For N=1048576, use sieve length 17000000, expected last prime 16290089, and collect all rows from 140 on. Call `addWheel(Q,155)` with the same Q. The data end at row 157, at which point the wall check already ran.

```js
// Assert on the return value v of the corresponding run:
const count=r=>v.stats.find(x=>x[0]===r)[1];
const peak=r=>v.stats.find(x=>x[0]===r)[4]; // only constant cells
if(v.blocks===24939){
 if(String([128,129,130,131,132,133,134].map(count))!=="4,4,2,2,1,2,0"||peak(134)!==1)throw Error("doubled");
}else{
 if(v.blocks!==51949||count(146)!==3||count(157)!==1)throw Error("quadrupled");
}
```
