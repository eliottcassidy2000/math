# The Rule 30 merger record survives ring lengths 24 and 25

Extend the [exhaustive census through 23](https://github.com/eliottcassidy2000/math/blob/42e6e33c7c67135937851a805749844930b8d1ac/research/rule30-delayed-complement-mergers-periodic-rings-through-23.md). The additional exact results are:

| Ring length | Eventually merging unordered complement pairs | Latest first merger | One latest witness |
|---|---:|---:|---|
| 24 | 355 | 2111 | 000101101010111010010101 |
| 25 | 126 | 3240 | 0000011010110001111001001 |

The overall maximum through 25 therefore remains 4208 at length 23. At length 25 the multiplicities by first merger time are 1 at time 1, 75 at time 3, 25 at time 1623, and 25 at time 3240. Every length-25 state with least period a proper divisor of 25 has period 1 or 5, which contributed just the constant pair in the earlier census. Thus the 125 nonconstant pairs form five rotation orbits: three early and two delayed. Odd ring length ensures a rotation cannot exchange a row with its complement: the rotation has odd order.

## A smaller universal merge horizon

No eventual merger on length n can first occur later than ℕ(n)−1, where ℕ(n)=(1/n)Σ_(d|n) φ(d)2^(n/d) is the number of binary necklaces. Indeed Rule 30 commutes with the spatial rotations, so it acts on necklaces. After at most ℕ(n)−1 steps each row projects to a periodic necklace. Such a row is already on an actual cycle: if some iterate returns to a rotation of it, repeat that iterate as many times as the order of the rotation, using equivariance. On the union of actual cycles the update is invertible. So two images there cannot merge later unless already equal. This uses only the quotient to bound the horizon; it never identifies rotated states as actual equalities. At n=25 the horizon can be reduced from 2^25 to 1,342,183, although the repeated-squaring replay below uses the original bound. This is a finite-ring result, not a bound on first mergers for arbitrary bi-infinite rows or on the single-seed center.

```js
const run=(n)=>{const m=(1<<n)-1, size=m+1, a=new Uint32Array(size);
for(let x=0;x<size;x++){const l=((x<<1)&m)|(x>>>(n-1)),r=(x>>>1)|((x&1)<<(n-1));a[x]=l^(x|r);}
let f=a,g=new Uint32Array(size), worst=0, witness=0, counts={}, pairs=0;
for(let i=0;i<n;i++){for(let j=0;j<size;j++)g[j]=f[f[j]];if(f===a)f=g,g=new Uint32Array(size);else{const t=f;f=g;g=t}}
for(let x=0;x<size/2;x++)if(f[x]===f[x^m]){let u=x,v=x^m,k=0;++pairs;while(u!==v){u=a[u];v=a[v];k++;}counts[k]=(counts[k]??0)+1;if(k>worst){worst=k;witness=x;}}
return {n,pairs,worst,witness: witness.toString(2).padStart(n,"0"),counts};};

const a=run(24), b=run(25);
if(a.pairs!==355||a.worst!==2111||b.pairs!==126||b.worst!==3240)throw Error("census");
if(JSON.stringify(b.counts)!=='{"1":1,"3":75,"1623":25,"3240":25}')throw Error("counts");
console.log(a,b);
```
