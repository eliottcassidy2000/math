# Two exact descent probes for the least-gap 0110 fifth split

The [target-adjacency rank test](https://github.com/eliottcassidy2000/math/blob/7b88f8442eead3545591de1bbe2d614730cb1bc5/research/collatz-0110-split-target-adjacency-one-residue.md) leaves the named cycle minimum m=25,339+24,576t and a second mandatory site p=45,217+49,152t, for nonnegative integer t. Test the ordinary shortcut orbit of each. A site below m on either orbit rules out this chart; if that site is even, subsequent halving still gives a smaller odd site. The minimum of a hypothetical positive cycle is not allowed to move as the probes evolve.

Shannon's two mod-eight witnesses extend to mod four:

- For t=1+4s, the m-source word 110110111010100 gives 29,984+59,049s, strictly below 49,915+98,304s=m.
- For t=2+4s, the p-source word 1010110111010100 gives 43,106+59,049s, strictly below 74,491+98,304s=m.

At depth three only the class 0 mod 8 remains. Keeping both named sites leaves 3,762 residues at depth 19 (versus 49,180 for either alone), 59,166 at depth 24, and **1,576,791** at depth 30, out of 2^30. Thus 99.8531% of the depth-30 parameter classes have an exact certificate of descent. Remaining classes are unresolved, not predicted cycles. This excludes shapes in the least-gap target-adjacency chart, not ordinary periods.

## Exact replay

Each row represents all nonnegative integer s in that cylinder; coefficients and comparisons are exact. Make deterministic shortcut moves on each probe while its slope is even, stopping if an affine inequality certifies strict descent for the whole cylinder. Compare with the original marked minimum, not the current value of the other probe. Split s=2s′ or 1+2s′ only when neither probe has yet given a certificate. Dropping a row is sound because its affine intercept is smaller than the minimum's intercept and its slope no larger. The test need not recognize every possible smaller point.

```js
function replay(max){
const a=[[25339n,24576n,25339n,24576n,45217n,49152n,0]];
const counts=[], mins=[];
const advance=(b,m,B,M)=>{while(true){if(b<B&&m<=M)return null;
if(m&1n)return [b,m];if(b&1n){b=(3n*b+1n)/2n;m=3n*m/2n;}else{b/=2n;m/=2n;}}};
let cur=a;
for(let d=0;d<=max;d++){
 let nn=[], num=0,min=Infinity;
 for(const [B,M,p,a,q,b,u] of cur){
   let P=advance(p,a,B,M);if(!P)continue;let Q=advance(q,b,B,M);if(!Q)continue;
   num++;min=Math.min(min,u);if(d===max)continue;
   nn.push([B,2n*M,P[0],2n*P[1],Q[0],2n*Q[1],u],[B+M,2n*M,P[0]+P[1],2n*P[1],Q[0]+Q[1],2n*Q[1],u+2**d]);
 }
 counts.push(num);mins.push(min);cur=nn;
}
return {counts,mins};
}
const r=replay(30);
if(r.counts[3]!==1||r.counts[8]!==11||r.counts[19]!==3762||
   r.counts[24]!==59166||r.counts[30]!==1576791)throw Error("audit");
```

The calculation uses the [original marked affine wedge](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-moving-wedge-first-hit-and-long-signed-joins.md) and the [0110 inverse histories](https://github.com/eliottcassidy2000/math/blob/c70ef7b412a0fc14f53ad114d9a15821738ebeee/research/collatz-0110-depth-27-oldest-unit-separation.md): keep both names through the first-hit check before forgetting any branch.
