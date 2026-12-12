# Size-six Gilbreath fronts: exact branching at a dyadic seam

In the size-six boundary model, the two boundary extensions of a nonbinary row at front length (Q-1), (Q) dyadic, are **both** nonbinary. One preserves the old first defect age (r); the other puts its first defect in ((r,r+Q]). More generally a two-color marking of the positions carrying 2 gives the exact first defect of either extension. Using [Nemenyi's exact integer period theorem](https://github.com/eliottcassidy2000/math/commit/bf1706c70da0affc0c8744f9b05d4d282b04479b), an exhaustive pruned scan verifies the October even-front annihilator through length 256. This is not an all-length proof of paired halving or of Gilbreath.

## First-defect color, including across a seam

For a ternary input v, define its running phase (sigma(j)=sum_{i<j}(v_imod2)pmod2). The extension with boundary b has its first 2 *exactly* at
```
min { j : v_j=2 and sigma(j)=b },
```
with infinity for an absent color. Until a first 2, the running state is binary and its parity before position j is `b XOR sigma(j)`. Reading a 2 produces the first 2 exactly when that state is zero. This is the [October annihilator condition](https://github.com/eliottcassidy2000/math/commit/0165aec376477f0cdf33bb1daf6c0ae5e478ffa4) with its first-hit coordinate retained.

For a periodic row v with period Q and odd parity mass, (sigma(j+Q)=1-sigma(j)). Thus every marked 2 is offered to both boundary extensions in two copies of the row. If r is the first 2 in the first copy, its color yields r; the other color yields the first opposite-color position in that copy, or Q+r if absent. The latter alternative is exact since there are no 2s before r in either copy.

In the size-six model, after (L=Q-1) front digits the parity rational function has exact pole order (Q) and denominator (1+z^Q) with numerator 1 at (z=1). Thus the initial period block has odd parity mass. Nemenyi's integer seam theorem makes the two-copy argument legitimate. If (A(L)) counts the nonzero binary front words of length L whose integer row contains a 2, we get
```
A(Q) = 2 A(Q−1) + 1     (Q a power of two, Q≥2).
```
The +1 is the unique first-1 extension of the all-zero word; it gives a 2 at age zero. Words already binary never create a new 2. At every other level each surviving word has at least one surviving child, so (A(L+1)≥A(L)+1).

## Finite exact replay and the new count conjecture

One only has to propagate nonbinary rows (plus the all-zero word). At each level use the exact power-of-two integer period as the storage length. Keeping different front words as separate entries, even when their states coincide, this enumerates precisely the surviving fronts, with no probabilistic sampling. It verified 216,417 nonbinary even parents through length 256; **every one has exactly one nonbinary child**. Including binary parents adds no cases to the annihilator property. The earlier exact replay through length 14 in the October note remains consistent.

The increments through length 257 satisfy
```
A(L)−A(L−1) = (3^v2(L)+1)/2.
```
In particular observed (A(1),A(2),A(4),\ldots,A(256)) are (1,3,9,\ldots,6561). The increment law is a finite observation; the recurrence at a dyadic seam above is proved, but does not prove (A(2^a)=3^a) on its own.

```js
const N=257;let S=[],zero=new Uint8Array([3]),A=[0],checks=0,total=0;
for(let L=1;L<=N;L++){
 const Q=2**Math.ceil(Math.log2(L+1)),T=[];
 const next=(v,b)=>{
  const out=new Uint8Array(Q);let x=b,hit=false;
  for(let j=0;j<Q;j++){x=Math.abs(x-v[j&(v.length-1)]);out[j]=x;hit||=x===2;}
  return [out,hit];
 };
 for(const v of S){
  let c=0;
  for(let b=0;b<2;b++){const [u,h]=next(v,b);if(h){c++;T.push(u);}}
  if(L%2===1){checks++;if(c!==1)throw Error("even front");}
 }
 const [o,h]=next(zero,1);if(h)T.push(o);
 zero=next(zero,0)[0];S=T;A.push(S.length);total+=S.length;
 let e=0,n=L;while(n%2===0){n/=2;e++}
 if(A[L]-A[L-1]!== (3**e+1)/2)throw Error("increment");
}
if(checks!==216417||total!==432963||A[257]!==6562)throw Error("tally");
```

The forward [maximum-mask theorem](./cauchy_gilbreath_exact_maximum_cone_pascal_kernel_20261212.md) and this inverse-prefix model share a binary marked carrier but have different dynamics. Here the global seam parity changes which branch receives the marked defect, while in the forward cone an interior nonextremal input removes a maximum. The three original cross-history draws were [March marked tournament codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c), [July Pascal/Kummer](https://github.com/eliottcassidy2000/math/commit/5ad1080f424397999ee5a4dec6b935abec4cf968), and [December multiplication masks](https://github.com/eliottcassidy2000/math/commit/faa6575c4ccba4ea6098b1818025a0bb426db707). The main prime-specific challenge remains legal deletion of composites or a uniform next-gap certificate, not periodicity of the bounded model.
