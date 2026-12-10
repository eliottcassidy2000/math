# The best two-target measurement bank at squarefree modulus

**Status: PROVED** for stacks of separate exact multiplication-mask readings, not their sum. Uses [the common integral coverage basis](hardy_stacked_mask_integral_coordinate_cover_20261210.md) and complements [the seminar's prime-power budget optimum](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941992009229).

Let n be squarefree with at least one odd prime factor. Let p₀ be its smallest odd prime factor, and put R=2^[2|n]·∏_(p|n,p odd)(p−1). The highest rank of a stack of two exact targets is

    R + R/(p₀−1).

An optimal pair: one label nonzero at all odd primes; the second label zero at p₀ and nonzero elsewhere. If 2 divides n, take both labels zero there. At n=2 a single zero label already gives full rank.

## Proof

At an odd prime p the local nonzero reading spans p−1 coordinates, the zero reading spans two, and their intersection spans one. Here the common coordinate is the constant on the nonzero shell, with the zero column exclusive to the zero reading. At p=2 the zero reading spans everything and contains the nonzero reading, so take both zero there.

At odd primes where both readings use the same type, choose the wider nonzero type (tie at 3). This cannot lower the two-label union rank, because that identical factor tensors the union on the other factors. Let D be the odd primes where the types differ. Put c_p=2/(p−1). Let S⊆D list the primes at which the first label is zero, so the second label is zero on D minus S. Relative to R, the union rank is

    ∏_(p∈S)c_p + ∏_(p∈D minus S)c_p − 1/∏_(p∈D)(p−1).

The first two products have fixed product C. If their values are x,y∈[0,1], then x+y≤1+xy, with equality if one is 1. Thus for any fixed D the optimum can be achieved with the zero choices all on the same label. The rank gain over R is then R·(2^|D|−1)/∏_(p∈D)(p−1).

For fixed d=|D|≥1, the denominator is smallest using the d smallest odd primes. Adding the next odd prime divides by at least 4, while increasing the numerator by a factor (2^(d+1)−1)/(2^d−1)≤3. The gain strictly decreases after d=1. Therefore choose just p₀. The gain is positive, so the case D empty cannot be optimal. All these ranks are independent of the field by the integral basis theorem.

For example at modulus 105 the ranks from the three one-prime flips are 72, 60, and 56, starting from R=48. Spreading the changes over all three primes adds only 7 to R. The smallest-prime gain is an exact extremum for a two-target budget, not evidence for a greedy rule at larger budgets.

## Replay

Node.js; expected 3055 target pairs. This checks every pair by direct F₂ elimination at each squarefree modulus from 3 to 31.

```js
function rank(n,a,b){
 const piv=Array(n).fill(0);let r=0;
 for(const c of [a,b])for(let x=0;x<n;x++){
  let t=0;for(let y=0;y<n;y++)if(x*y%n===c)t|=1<<y;
  for(let j=n-1;j>=0;j--)if(t&(1<<j)){
   if(piv[j])t^=piv[j];else{piv[j]=t;r++;break;}
  }
 }
 return r;
}
let pairs=0;
for(let n=3;n<=31;n++){
 const primes=[];let t=n;
 for(let p=2;p<=t;p++)if(t%p===0){primes.push(p);t/=p;if(t%p===0){t=0;break;}}
 if(!t)continue;
 const odd=primes.filter(p=>p>2),R=(n%2?1:2)*odd.reduce((a,p)=>a*(p-1),1);
 let best=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){best=Math.max(best,rank(n,a,b));pairs++;}
 if(best!==R+R/(odd[0]-1))throw Error([n,best]);
}
console.log(pairs);
```
