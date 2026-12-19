# Sharp Fibonacci capacity of a single Rule 90 pulse

This is a uniform version of the [stationary fixed-seed packet](https://github.com/eliottcassidy2000/abstract-structures/blob/9d2775359005872d082688cce4c75363c4a9fe00/abstract-concepts/rule90-stationary-center-exact-dyadic-packets.md), in which the distance from the pulse to the observer can now grow with the observation window.

## Exact bound

A single Rule 90 pulse can light a fixed site at most F_(m+2) times in any window of 2^(m+1) consecutive times. The bound is sharp for every m≥0. For a pulse at distance j≥0 from the observer, the exact count in the window of relative delays j through j+2^(m+1)−1 is obtained by the following two-coordinate recursion. Start with (A,B)=(1,0); read the m low bits of j in low-to-high order. On 0 replace (A,B) by (A+B,B); on 1 replace it by (A,A+B). Return A+B.

Indeed the only eligible delays are j+2k with k≥0. The Pascal coefficient is one iff k AND (k+j)=0. The states A and B count the two possible carries in adding k+j, subject to this restriction on all processed bits. If the incoming carry equals the bit of j, the output equals the bit of k, so that bit of k must be 0. The carry is preserved. If they differ, the output is complementary, so either bit of k is legal and selects the next carry. This yields the two updates. When k<2^m, higher bits of k are zero and impose no further restrictions. An arbitrary window covers at most 2^m consecutive eligible k, each with a different residue modulo 2^m, so its count is bounded by the same recursion.

After m steps the sorted coordinates are bounded componentwise by (F_(m+1),F_m): one coordinate becomes their sum and the other is retained. Equality is attained by selecting the update retaining the larger coordinate. For m=0 there is one empty residue word; for m=1 the maximizing bit is 1. For m≥2 the maximizing words begin with 1, have either choice of second bit, and strictly alternate after that second bit, for exactly two residues. To see necessity, equality requires both coordinates tight at each earlier step and retention of the larger one whenever unequal. Choosing the full first-arrival window attains the bound. Thus the sharp growth is Θ(T^log₂φ), as in the [speed-one-third rational ray](https://github.com/eliottcassidy2000/math/blob/dec6a84530f48273874178afb49f4b0861c42202/research/rule90-rational-rays-forbidden-block-and-fibonacci.md) but here for a different observable: one stationary site and one optimally placed spacetime pulse.

## Constraint on sparse approximations to the public Rule 30 singleton

Use the [Rule 90 forcing decomposition](https://github.com/eliottcassidy2000/math/blob/09078cbeb85767ee2fd0f1e474b564d8ec1ad25f/research/euler-rule30-sparse-two-slab-rule90.md) u_(s+1)=Lu_s+v_s, where L is Rule 90 and v_s(i)=u_s(i)(1+u_s(i+1)) over F₂. Interpret each nonzero source as one unit pulse at time s+1. Even allowing artificial pulses at arbitrary sites and times, a bank of B pulses can light the center at no more than B F_(m+2) of its first T observations, for 2^(m+1)≥T. XOR may lower the actual count further. The original centered singleton contributes only at time zero in the pure additive term, since k AND k vanishes only for k=0.

So approximating any target with W ones to at most E bit errors in T center observations, including that initial term, requires B≥max(0,ceil((W−E−1)/F_(m+2))). A fair Rule 30 center, if established, would therefore rule out o(T^(1−log₂φ)) pulse representations with o(T) mismatches. This is a restricted representation bound, not a proof of fairness or of a running-time lower bound: a symbolic description could represent many pulses at once. Unlike the two-slab proof, this counting argument does not use cancellation; obtaining a larger exponent would need overlap or cancellation information for the actual source locations.

## Replay

The following exhausts distances modulo 2^m through m=10, checks four displaced windows per distance, and checks the forcing recurrence for the first 161 singleton steps. It prints 10396.

```js
const F=[0,1];for(let i=2;i<30;i++)F[i]=F[i-1]+F[i-2];
const test=(k,j)=>(k&(k+j))===0;
function count(m,j){let a=1,b=0;for(let i=0;i<m;i++)if((j>>i)&1)b+=a;else a+=b;return a+b;}
let checks=0;
for(let m=0;m<=10;m++){
 const n=2**m;let max=-1,J=[];
 for(let j=0;j<n;j++){
  let c=0;for(let k=0;k<n;k++)c+=test(k,j);
  if(c!==count(m,j))throw Error([m,j,c]);checks++;
  if(c>max){max=c;J=[]}if(c===max)J.push(j);
  for(let k0 of [1,n-1,n+3,3*n-1]){
   let s=0;for(let k=k0;k<k0+n;k++)s+=test(k,j);
   if(s>c)throw Error([m,j,k0,s,c]);checks++;
  }
 }
 if(max!==F[m+2]||J.length!==(m<2?1:2))throw Error([m,max,J]);
 for(let j of J)for(let i=2;i<m;i++)if(((j>>i)&1)===((j>>(i-1))&1))throw Error([m,j,i]);
}
const O=600n,at=(x,i)=>(x>>(O+BigInt(i)))&1n;
let row=1n<<O, A=row;
const left=x=>x<<1n,right=x=>x>>1n;
for(let t=0;t<161;t++){
 if(A!==row)throw Error(t);checks++;
 const source=row&~right(row);
 A=left(A)^right(A)^source;
 row=left(row)^(row|right(row));
}
console.log(checks);
```
