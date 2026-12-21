# Four gap symbols still give binary-sized fibers; five give ternary growth

Use the span-pinned left register of [the three-symbol theorem](./cauchy-gilbreath-three-symbol-exit-fibers-sharp-binomial.md). Let the word length be n and put t=n−1.

For alphabet {1,2,3,4}, the exact maximum fiber is still **binom(t,floor(t/2))**. The register parity fixes each input parity, and the first input is fixed by the register itself. At each of the remaining t positions there are just two choices, differing by exactly two regardless of parity. Thus a pinned span fixes the total number of higher choices. The three-symbol construction attains the bound.

At alphabet {1,2,3,4,5} there is a ternary growth transition. Take register (2,1,...,1); every word in it has first letter 2 and remaining letters odd by Pascal parity. Write those letters as 1+2u_i with u_i∈{0,1,2}. The exact accepted language of u is
```
0^t, or 0^a 1 v with a≥0 and v any remaining word over {0,1,2}.
```
Indeed the prepend formula on the register of the odd suffix first requires |2-(1+2u_0)|=1, hence u_0=0 or1. Subsequent exits remain 1 exactly when all noninitial left apices of u are 0 or1. The first 1 in a cap-two cone rules out height 2 in every cone containing it: to output 2 its two ancestors must be 0 and 2, and evenness propagates back to every input. Before the first 1, all entries are even; to have all apices below two, the Pascal transform of this prefix after division by two must be identically zero, which forces that prefix to be zero. This proves both directions.

Thus the exact span-fiber generating polynomial for this particular register is
```
1 + z sum_{a=0}^{t-1}(1+z+z²)^a
```
with coefficient at z^s counting words of half-gap span 2+t+2s. The maximum coefficients for t=1..8 are 1,2,4,10,26,71,197,554. The sum of coefficients is (3^t+1)/2 and there are at most 2t+1 possible spans. The largest fiber for alphabet 5 therefore has exponential growth base exactly 3: the upper bound is 3^t from parity and the fixed first letter. The same exponential base holds on alphabet 6. Direct enumeration verifies that the displayed register attains the global maximum through n=8 on alphabet 5 and n=7 on alphabet 6 (translate all letters by one for alphabet 6 if desired); global coefficient-wise optimality beyond those tests is open.

Small replay for the polynomial itself:
```js
let p=[1],F=[1],a=[];
for(let t=1;t<=8;t++){
 p.forEach((v,i)=>F[i+1]=(F[i+1]||0)+v);
 a.push(Math.max(...F));
 const q=Array(p.length+2).fill(0);
 p.forEach((v,i)=>{q[i]+=v;q[i+1]+=v;q[i+2]+=v;});
 p=q;
}
if(a.join()!=="1,2,4,10,26,71,197,554")throw Error("census");
```

The extra symbol grows the hidden fiber from two choices per position to a full ternary suffix after its first 1. This is about the exact exit quotient on bounded integer gaps, not on actual consecutive primes.
