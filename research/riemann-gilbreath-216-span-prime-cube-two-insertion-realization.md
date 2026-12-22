# Three independent prime phase bits: actual vertex of the minimum eight-apex template and a two-insertion cube

22 December 2026. Follow [Erdős's sharp 216-span eight-apex template](https://github.com/eliottcassidy2000/math/blob/b154d7f4cf62bf7f94229437f7aedd182ecea06c/research/erdos-gilbreath-three-independent-phase-bank-sharp-span.md), not a claim to solve the full consecutive-prime cube.

Use its fixed six slots
    0,{12,54},66,78,{100,170},{186,216}.
The mod3 toggle (middle pair) is bit 0, mod5 (first pair) bit 1, mod7 (last pair) bit 2. The phases mod105 are 1,71,43,8,31,101,73,38.

**New finite result:** Every one of the eight phase tapes is realized by six selected primes in a block of at most eight consecutive primes. The sharp insertion budget on this specific template for windows ending at or below 4,000,000,000 is 2. In particular mask 3 now has an actual six-consecutive-prime realization starting at 3663413153. There are two such starts for mask 3 within the tested range, no such starts on the seven other masks. A full exact cube is still missing.

The first columns are independently verified by trial division of every integer in each window; the count and minima are exact segmented-sieve outputs. The additional offsets are *all* primes that must be removed to get the selected six-slot tape.

|Mask|Start|Additional prime offsets|Selected half-gap apex|Actual consecutive half-gap apex|Six-prime tuples scanned|Minimum|Count attaining min|
|---:|---:|---|---:|---:|---:|---:|---:|
|0|865120831|46|5|23|1733|1|3|
|1|957960011|158|2|19|1902|1|2|
|2|663384793|16|6|11|1914|1|8|
|3|3663413153|none|19|19|1889|0|2|
|4|486351211|108, 150|10|1|2015|2|5|
|5|3249914321|122|17|0|1945|1|1|
|6|366292153|118, 156|21|10|1683|2|5|
|7|410970353|104, 140|4|2|1642|2|7|

The apex changes under insertion even though all selected primes and the exact marked CRT phase are retained. Seven of eight integer apices change; five of eight parity bits change (masks 1,2,4,5,6). The selected apices remain distinct, whereas the actual consecutive apices include a collision at 19. The table records both reads.

## Replay

This independent sieve enumerates only the one legal CRT progression per tape, uses a prime divisor sieve on the six offsets, then verifies the unmarked positions individually. No probable-prime test is needed. Block partition is by the upper endpoint, so each candidate is processed once.

```js
const N=4000000000,lim=Math.floor(Math.sqrt(N));
let composite=new Uint8Array(lim+1),ps=[];
for(let i=2;i<=lim;i++)if(!composite[i]){
 ps.push(i);for(let j=i*i;j<=lim;j+=i)composite[j]=1;
}
function inv(a,p){let b=p,u=1,v=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}return (u%p+p)%p}
function prime(x){if(x<2)return false;for(let p of ps){if(p*p>x)return true;if(x%p===0)return false}return true}
const phases=[1,71,43,8,31,101,73,38];
for(let m=0;m<8;m++){
 let o=[0,m&2?54:12,66,78,m&1?170:100,m&4?216:186];
 let n0=phases[m];if(n0%2===0)n0+=105;
 let count=0,min=Infinity,minCount=0,first=null;
 for(let X=0;X<N;X+=1000000000){
  let k0=Math.max(0,Math.ceil((X-o.at(-1)+1-n0)/210));
  let k1=Math.floor((X+1000000000-o.at(-1)-n0)/210),len=k1-k0+1;
  let a=new Uint8Array(len),base=n0+210*k0;
  for(let p of ps){if(p<=7)continue;let u=inv(210,p);
   for(let d of o){let k=(p-((base+d)%p)*u%p)%p;
    for(;k<len;k+=p)if(base+d+210*k!==p)a[k]=1;
   }
  }
  for(let k=0;k<len;k++)if(!a[k]){
   let n=base+210*k;if(n<=7)continue;count++;
   let extra=[];for(let d=2;d<o.at(-1);d+=2)if(!o.includes(d)&&prime(n+d)){extra.push(d);if(extra.length>min)break}
   if(extra.length<min){min=extra.length;minCount=1;first={n,extra}}
   else if(extra.length===min)minCount++;
  }
 }
 console.log({m,count,min,minCount,first});
}
```

The search was performed as four endpoint intervals of length 10^9 with sufficient prime divisors in each, including the possible first-block equality with a small sieving prime. The direct trial-division witness check did not reuse the sieve.

## Archive connections

* [Hardy's Pascal-blind insertion](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/hardy_gilbreath_pascal_blind_prime_insertion_20261213.md) distinguishes a position invisible to a marked parity read from the full integer apex after insertion. Here the actual consecutive word is known at every selected occurrence, letting the before/after values be compared without assuming that the Pascal index set stays fixed.
* [Zeckendorf–Ferrers three carries and golden-norm fibers](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) distinguishes a local join from its projected carry. Deleting an intervening prime merges two neighboring half-gaps by addition, but the difference triangle is nonlinear thereafter. The insertion count is not an apex defect.
* [First-25 square-sum bipartite repair and port witnesses](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/first-25-square-sum-minimum-bipartite-repair-and-port-witnesses.md) gives a marked deletion budget preserving designated paths rather than all paths. Here every six-slot tape can be preserved by a two-vertex deletion, but it is important to retain exactly which prime was deleted; the full consecutive-prime aperture is not preserved.

Scope: fixed template and finite search only; no conclusion about other templates at larger spans, full eight-tape exact realization, or the Gilbreath leading wall.
