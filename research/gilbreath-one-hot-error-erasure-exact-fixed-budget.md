# Exact fixed banks for one-hot cooling with errors or erasures

Consider one marked hot height x in a known low front, with N>=2 candidate heights x_i=a+2(i-1), a>=3. Independently query positive hypothetical appended half-gaps, never repeating an input. The answer is a bit: does the marked site cool? This is the physical query model of [the noiseless fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/a0eac8e95d4af2d2423141c32957877d6ede043b/research/gilbreath-one-hot-nonadaptive-query-exact-budget.md).

The exact nonadaptive minimum is **N for one flagged erasure**, **ceil(3N/2) for one wrong answer** (also for two flagged erasures), and **2N+1 for one wrong answer plus one flagged erasure when N>=3** (4 for N=2). Two wrong answers are impossible to correct with distinct probes.

## Physical bank

Before the mark, ignore zeros and let c be the number of cold ones. Successive folds by 1 subtract c when h-c>=2, and otherwise leave 0 or 1. Because all candidates are at least 3, a yes answer for candidate i occurs exactly at h=c+x_i-1, c+x_i, c+x_i+1. Thus write s_i for the selection bit of the center query and e_i for the selection bit of the midpoint between i and i+1; e_0 and e_N are the exterior queries. All other queries are uninformative. In order the register alternates e_0,s_1,e_1,s_2,...,s_N,e_N. Each codeword consists of the three incident physical reads that were selected.

Two adjacent candidates have distance
```
d(i,i+1)=s_i+s_(i+1)+e_(i-1)+e_(i+1).
```
The shared midpoint cancels. Nonneighbors have disjoint supports and distance equal to the sum of their weights. Correcting t wrong and r erased answers requires and suffices for distance at least 2t+r+1.

Let Q be the size of the bank. Summing the N-1 adjacent distances gives 2Q-D, where
```
D=s_1+s_N+e_0+e_1+e_(N-1)+e_N.
```
Repeated subscripts when N=2 are counted with multiplicity.

## Three exact thresholds

**Distance 2.** The center queries alone suffice. If Q<=N-1 then the sum formula forces D=0; both end codewords would be zero, impossible.

**Distance 3.** At each end, the nearest adjacent constraint forces s_1+e_0>=1 and s_N+e_N>=1. If D were only 2, the end words would both have weight 1 and would be at distance at most 2. Thus D>=3 and Q>=ceil(3N/2).
For attainment, use e_2 through e_N, and read centers 1, 2 and every odd index >=3. Adjacent pairs have distance at least 3 by the displayed formula. The first word has weight 1, all others weight at least 2; hence nonneighbors also have distance at least 3. This works at N=2.

**Distance 4.** Each of the four terms in each adjacent constraint is forced. When N>=3, their union is all 2N+1 useful probes. This full bank works, since nonneighbors then have distance 6. At N=2 only the four exclusive probes are needed. Distance 5 is impossible because of any adjacent pair.

The retained mark is a *named physical read*, not only the number of positive readings. Adjacent states share a midpoint in the same way that [a reflected fold can erase its two branches](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md). The error bound charges just the reads that can tell the two sides apart. This is about chosen hypothetical gaps, not about their availability on the anchored prime tape.

## Exhaustive small-bank replay

```js
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let N=2;N<=8;N++){
 const best=Array(5).fill(Infinity);
 for(let mask=0;mask<(1<<(2*N+1));mask++){
  let d=6;
  for(let i=0;i<N;i++)for(let j=0;j<i;j++)
   d=Math.min(d,pop(mask&((7<<(2*i))^(7<<(2*j)))));
  for(let k=2;k<=4;k++)if(d>=k)best[k]=Math.min(best[k],pop(mask));
 }
 if(best[2]!==N||best[3]!==Math.ceil(3*N/2)||best[4]!==(N===2?4:2*N+1))
  throw Error('wrong budget at '+N);
}
```
