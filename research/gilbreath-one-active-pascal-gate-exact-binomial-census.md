# Exact one-active-gate census in a Pascal cone

The [polynomial count for low-loss paths](https://github.com/eliottcassidy2000/abstract-structures/blob/5a21e9c07f498ae867d6898a2faeab21c833adac/abstract-concepts/gilbreath-pascal-gate-low-loss-path-polynomial-count.md) becomes an exact read at cost one. For T initial sites let L be the minimum number of active (one) gates on a nested interval path ending at the full interval. The number of tapes with L=1 is exactly

     F(T) = sum from d=1 to T of min(2^ceil(log₂ d), T−d+2).

The zero tape is the only tape with L=0. For example F(14)=70 and F(128)=4,875. On fair independent gates, (1+F(T))/2^T bounds the probability that a marked site can stay above one from initial height at most three, uniformly over initial odd heights chosen after seeing the gate tape. This is exact for the path test, not a claim that every path witness sustains integer height.

## A unique active interval determines a binomial tape

Let d be the length of the single active interval. All earlier nested intervals had zero gate: adding one endpoint at a time forces every site in the penultimate interval to be zero. Thus the active interval has exactly one physical 1, at an endpoint (also true for d=1). All later gates on the path vanish.

Over F₂ consider the bi-infinite polynomial sequence

     f_d(j)=binom(j−1,d−1) mod 2,

using integer generalized binomial coefficients when j−1 is negative. Its (d−1)-st forward difference is identically one and its d-th difference is zero, by Pascal's identity. It is 1 at j=0, 0 at j=1,…,d−1. The reflected pattern is a translate, since f_d(−j)=f_d(j+d) mod 2. Place the appropriate translated sequence on the active interval. It then fits each later zero gate. This fit is forced, since each enlarged interval introduces a single unknown endpoint with Pascal coefficient one. Therefore every L=1 word of active length d is a window of f_d containing either pattern 10^(d−1) or 0^(d−1)1. Conversely, grow through the zeros, add the marked 1, and extend to the full window: the later tests vanish by the degree. No two different d can supply the same window, because its highest nonzero full difference order is exactly d−1.

## Counting the physical phases

For d>1, Lucas's rule makes f_d the period-P indicator that d−1 is a submask of j−1, where P=2^ceil(log₂ d). This is its minimum period, because translation by P/2 changes the required top bit. Within one period the occupied indices lie between d and P, with both endpoints occupied (P represents 0). Thus the wrap gap has size d, and every other gap is shorter since P−d<d. The two required length-d patterns begin at consecutive phase positions 0 and 1 across that gap. A T-site window contains one of them in exactly min(P,T−d+2) phases. No phases are counted twice: equality on d consecutive sites would imply global equality by the recurrence whose two endpoint coefficients are one. The formula also covers d=1, where the unique tape is all ones.

As a check, for a dyadic T≥2 the sum becomes F(T)=7T²/24+3T/4+1/3. Below is a fully separate exhaustive replay through T=16: propagate the cheapest cost and parity simultaneously rather than generating binomial words.

```js
const F=T=>Array.from({length:T},(_,i)=>Math.min(2**Math.ceil(Math.log2(i+1)),T-i+1)).reduce((a,b)=>a+b,0);
for(let T=1;T<=16;T++){
 let n=0;
 for(let w=0;w<2**T;w++){
  const a=Array.from({length:T},(_,i)=>w>>i&1), c=a.slice();
  for(let m=T-1;m;m--)for(let i=0;i<m;i++){
   a[i]^=a[i+1];c[i]=Math.min(c[i],c[i+1])+a[i];
  }
  if(c[0]===1)n++;
 }
 if(n!==F(T))throw Error("gate census");
}
```
