# An optimal dyadic reset with an admissible prime-gap motif

[Kaczynski's marked four-height driver](https://github.com/eliottcassidy2000/math/commit/6d944c042397a425704c0f570272df763e7c5ad6) identifies when a *given* right trace erases the upper bit. There is also a shortest trace that erases every unknown height bit above parity at **any** finite cap. It has a realization as an ordinary difference cone whose top half-gaps are geometrically descending, and that finite gap word passes every prime wheel. This is a reset result, not a proof that the prime wall stays binary.

## Exact least reset length, plus rigidity

Let x∈{0,…,M} initially, M≥1. A known right-hand trace y₀,… updates x by F_y(x)=|x−y|. We want all initial heights with the same parity to agree after the trace (the two parity classes cannot mix, since F_y(x)≡x+y mod 2). A nonempty integer interval maps to a nonempty integer interval. If its diameter is D, a fold has resulting diameter ≥ceil(D/2): a fold outside is an isometry, and an interior fold must leave the longer of the two arms. Thus to get a two-point image, at least k=ceil(log₂ M) updates are necessary.

Set Q=2^k. Use the driver
```
Q/2, Q/4, …, 2, 1 .
```
Each midpoint fold halves the enclosing dyadic interval. The final value is 0 or 1, and for k>0 it is 1−(x mod 2) because the driver has odd sum. For M=1 the empty word already suffices. **At M=Q≥2, this optimum word is unique**: if any diameter exceeds its exact dyadic half, the remaining folds cannot reach diameter one. An exact half can only be the midpoint, with image starting at zero. Induct through the listed word.

For one marked input parity, write its available heights as p,p+2,…,p+2K. An optimal fold of this marked progression has diameter in two-unit steps floor(K/2): choose the integer midpoint p+K, including an opposite-parity center when K is odd. Conversely each output has at most two preimages, so a singleton needs ceil(log₂(K+1)) folds, exactly what repeated midpoints attain. This is the general interval rule underlying Kaczynski's cap-three midpoint criterion. On the original marked K4 of heights 0,1,2,3, the word (2,1) gives maps (2,1,0,1) then (1,0,1,0); the two parity fibers collapse but remain distinct. The archive's XOR reads those fibers, not the integer claim that the range is {0,1}.

## The trace is an ordinary Gilbreath cone, not a fictional boundary

Take the right-hand top row to begin with the same geometric word Q/2,Q/4,…,1. For the finite cone over those entries, adjacent differences of the geometric row form the geometric row scaled by 1/2 (and shortened by one). Thus its left column delivers the needed driver at every tick. This construction reads no artificial boundary beyond that cone. If the top row farther right is an arbitrary **binary** tape, then from the first 1 onward the right tail stays binary, the geometric prefix shortens one position per step, and after the reset the selected cell stays binary too. The binary-tail assumption is deliberately not asserted for actual primes. In the finite motif alone, the reset is at one named time; future heights need the future right trace.

## Odd multiplication-table phase is exact for this word

The raw gap word is Q,Q/2,…,2. Including its starting point, its k+1 partial offsets are a constant 2Q minus consecutive powers of two from 2Q down to 2. At every odd prime q their residue set has exactly min(k+1, ord_q(2)) classes and omits 2Q. At 2 they are all even. Thus the endpoint tuple is admissible. This is a concrete use of the [old odd-table marked wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/collatz_zero_padded_address_and_two_staircase_comparison_20261209.md): the ordered multiplicative clock keeps the offsets, while its closure period alone does not supply exact consecutive primes.

Conditionally on [the Dickson–Hardy–Littlewood conjecture for admissible linear forms](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0010437X16007296), each fixed word occurs infinitely often as **consecutive** prime gaps. For completeness, assign each intervening off-tuple position a distinct guard prime exceeding the span. Use CRT to force that position divisible by its assigned prime. No retained position collides with a guard residue. The resulting retained linear forms on the CRT progression are still admissible: at guard primes none vanishes, and at any other prime the former residue count is preserved by the invertible CRT step. For sufficiently large positive inputs the assigned intervening positions are composite, proving the conditional assertion.

The actual consecutive-prime scan below ten million found the first occurrences:
```
k   consecutive primes
1   3,5
2   7,11,13
3   89,97,101,103
4   3433,3449,3457,3461,3463
5   148091,148123,148139,148147,148151,148153
```
None of the words with k=6,…,10 occurs within this finite range. The k=5 word resets any left height in [0,32] to its now-known binary value after five ticks at that location; it is not a claim about all later rows nor about the fixed leftmost prime column. Every new right driver resets its own marked neighbor, not automatically the left wall. A proof would need to place or transport reset certificates coherently to that wall, and to certify its integer contacts after each reset.

Replay: exact full interval check at every cap through 1,024 and search of literal consecutive odd primes through the displayed cutoff.

```js
const cap=10000000,S=new Uint8Array(cap+1),P=[];
for(let n=2;n<=cap;n++)if(!S[n]){P.push(n);for(let d=n*n;d<=cap;d+=n)S[d]=1;}
const hits=[];
for(let k=1;k<=10;k++){
 const word=Array.from({length:k},(_,i)=>2**(k-i)),found=[];
 for(let i=1;i+k<P.length;i++)if(word.every((w,j)=>w===P[i+j+1]-P[i+j])){
  if(found.length<3)found.push(P.slice(i,i+k+1));
 }
 hits.push([k,found]);
}
for(let M=1;M<=1024;M++){
 let k=Math.ceil(Math.log2(M)),q=2**k;
 let v=Array.from({length:M+1},(_,i)=>i);
 for(let w=q/2;w>=1;w/=2)v=v.map(h=>Math.abs(h-w));
 if(v.some((h,i)=>h!==((i+(k>0?1:0))&1)))throw Error('reset');
}
console.log(hits);
```
