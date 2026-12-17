# Exact distance for every prefix of a trusted-base Pascal lane

Extend the [trusted-base distance result](https://github.com/eliottcassidy2000/math/blob/e18c808c80ed192d669f6c0c14ee61d281ed4056/research/gauss-gilbreath-safe-bank-trusted-base-sharp-distance.md), which treats a full lane and deletion of its final scan. In the same normalized one-lane model, let L=2^b, b>=1, and retain the first l scans in every non-base band, where 1<=l<=L. This is an exact formula for *individual report faults*, not for erasure of an entire band, which is a different coordinate model.

For the arbitrary underlying bits y_1,...,y_(L−1) take y_s=0 beyond that range and read

    R(v,j) = XOR_(h submask j) y_(v+h),    v=1,2,4,...,L/2,    0<=j<l.

The dimension (rank) of the report code and its minimum nonzero Hamming weight are

    rank(l) = min(l,L/2) + sum_(i=0)^(b−2) min(l,2^i);

    dist(l) = 1                          if 1<=l<L/2,
              b−ceil(log₂(L−l))          if L/2<=l<L,
              2b                         if l=L.

Thus all marked varying coordinates are recoverable without error at l=L/2, although the code distance there is only one. If at least one terminal scan is discarded, one arbitrary bad report is still correctable exactly when b>=3 and at most 2^(b−3) terminal scans were discarded. This does not protect the trusted base or imply all actual horizons produce the same normalized lane lengths.

## Rank

Within each band the triangular Pascal read recovers each coordinate in [v,min(v+l−1,L−1)]; the terms leading up to it are the earlier coordinates in that same interval. Thus the combined rank is the cardinality of the union of those intervals. Starting at L/2 gives min(l,L/2); adding an earlier interval increases the union by min(l,gap to the next start). The successive gaps are exactly 2^i for i=0,...,b−2. In particular for l>=L/2 there is no kernel.

## Distance

For l<=L/2 the isolated bit y_(L/2+l−1) gives exactly one report, at the last retained scan in the largest band. Earlier bands cannot reach that coordinate. The full-lane case is the cited 2b theorem.

For L/2<=l<L use m=L−l and a=ceil(log₂ m). The bit y_(L−1) appears in band v at just the two scans L−1−v and L−1, because L−1−v lacks only the bit of v. The second scan is discarded and the first is retained exactly when v>=m. The word therefore has weight b−a.

For the lower bound it suffices by monotonicity to take l=L−2^a, with 0<=a<=b−1. It is important that monotonicity is applied only at l>=L/2, where no varying vector lies in the kernel. The base a=b−1 has just been proved. Otherwise set M=L/2 and split the retained scans into the first M and the remaining M−2^a.

- If the tail y_(M+1),...,y_(2M−1) is nonzero, XOR the corresponding scan reports in the two halves for each v<M. The differences are exactly the smaller lane on that tail at prefix length M−2^a, by separating submasks according to the high bit. Each nonzero difference needs at least one nonzero report, in disjoint paired slots. Induction gives at least (b−1)−a reports there. The v=M band contributes at least one more because its first M rows transform (y_M,...,y_(2M−1)) invertibly.
- If that tail vanishes and y_M=1, all l reports in the largest band are one.
- If both vanish, the nonzero prefix y_1,...,y_(M−1) has a complete smaller lane in the first M scans of the lower bands. Those reports already cost at least 2(b−1)>=b−a.

These cases exhaust nonzero y and attain the witness bound. In particular a single terminal deletion takes the full distance from 2b to b, but the later losses are a logarithmic staircase rather than linear.

## Replay

The following exhausts every prefix and every varying word for b<=4. For l<L/2 the minimum is taken only over nonzero report vectors, because the read is not injective there.

```js
const pop=y=>{let n=0;for(;y;y&=y-1)n++;return n;};
for(let b=1;b<=4;b++){
 const L=1<<b, A=[];
 for(let v=1;v<L;v*=2){
  const row=[];
  for(let j=0;j<L;j++){
   let x=0;for(let h=j;;h=(h-1)&j){if(v+h<L)x^=1<<(v+h-1);if(!h)break;}
   row.push(x);
  }
  A.push(row);
 }
 const min=Array(L).fill(Infinity), observed=Array.from({length:L},()=>new Set());
 for(let y=0;y<1<<(L-1);y++){
  let word=0n,w=0;
  for(let j=0;j<L;j++){
   for(let i=0;i<b;i++){const v=pop(y&A[i][j])&1;w+=v;if(v)word|=1n<<BigInt(b*j+i);}
   if(w)min[j]=Math.min(min[j],w);
   observed[j].add(word);
  }
 }
 for(let l=1;l<=L;l++){
  const a=l<L/2?1:l===L?2*b:b-Math.ceil(Math.log2(L-l));
  let q=Math.min(l,L/2);for(let i=0;i<b-1;i++)q+=Math.min(l,2**i);
  if(a!==min[l-1]||2**q!==observed[l-1].size)throw Error([b,l,a,q]);
 }
}
```
