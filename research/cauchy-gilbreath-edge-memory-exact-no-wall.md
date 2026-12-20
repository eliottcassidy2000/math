# No permanent edge wall in the Gilbreath difference rule

Inspired by [Fermat's permanent Rule 172 chamber separators](https://github.com/eliottcassidy2000/math/blob/40e92f5cd1af04a6b282fc8f08004cd9f6b049c0/research/fermat-rule172-random-chamber-lattice-extreme-law.md). On a base (x,v_1,...,v_t) in [0,M], fix the tail and let only x vary. Among all fixed tails, the **smallest possible diameter of the apex's range** is M/2^t over the reals and ceil(M/2^t) over the integers (integer M≥1). In particular no fixed buffer can cut the extremal causal edge altogether. Integer neighbors at the exterior endpoint always give opposite apex parity, regardless of the fixed tail.

Let c_j be the leftmost value after j−1 differences on the fixed tail. The apex is the composition of t folds x↦|x−c_j|. An interval [a,b] maps to the interval with endpoints dist(c_j,[a,b]) and max(|a−c_j|,|b−c_j|). Its diameter loses at most a factor of two, with equality for a midpoint fold. The same interval description holds for consecutive integers under an integer pivot; the lower bound then rounds up. The parity claim also follows at once because each fold modulo 2 is addition by its pivot, i.e. the endpoint has coefficient one.

* Real case: v_i=M/2^i has c_j=M/2^j, since the differences of a halving progression are the same progression shifted one place. Each pivot exactly bisects the previous range.
* Integer case: let s=min(t,ceil(log_2 M)) and N=2^s ceil(M/2^s). If s≥1, N/2≤M≤N. Take v_i=N/2^i for i≤s, and zero thereafter. The first fold sends [0,M] onto [0,N/2]; the next s−1 give [0,N/2^s]. If s<t this last interval has diameter 1. All additional folds preserve that diameter, since adjacent integer inputs always map to adjacent integer outputs. For M=1 or t=0 the same conclusion is immediate. Later tail entries do not affect the first s pivots.

```js
const diameter=(M,t)=>{
 let s=Math.min(t,Math.ceil(Math.log2(M)));
 const N=2**s*Math.ceil(M/2**s);
 let row=Array.from({length:t},(_,i)=>i<s?N/2**(i+1):0), a=0,b=M;
 while(row.length){
  const c=row[0],u=a,v=b;
  a=Math.max(0,u-c,c-v);b=Math.max(Math.abs(u-c),Math.abs(v-c));
  row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
 }
 return b-a;
};
for(let M=1; M<=1024; M++)for(let t=0;t<=18;t++)
 if(diameter(M,t)!==Math.ceil(M/2**t))throw Error([M,t]);
```

This identifies a deterministic obstruction to importing independent reset chambers from Rule 172. It is an *edge* result: it does not exclude a reset on a restricted set of admissible prime tails, nor weaken the genuine prime-2 boundary claim. Compare the [four-lane parity code](https://github.com/eliottcassidy2000/math/blob/0ee24a9f561b4b657227ab3b04483162358c2f43/research/cauchy-gilbreath-depth51-four-lane-prime-parity-certificate.md), which retains named edge bits, and the [near-cap endpoint budget](https://github.com/eliottcassidy2000/math/blob/f428ab7609ba6d853444d7ce1bfad5ecbcfd0524/research/euler-gilbreath-shared-endpoint-sperner-budget.md), which asks how deviations grow in the opposite direction.
