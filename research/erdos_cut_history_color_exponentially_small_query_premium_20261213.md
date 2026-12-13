# The cost of adding the blue/black label to an optimal cut-history read

A marked tournament tiling has a directed Hamilton spine on n vertices. Raw queries inspect individual off-spine chord bits. The full ordered cut history records, for each cut and each of the two bits, the first crossing span at which that bit appears. Blue means that the tiling is fixed by spine reflection. Use the uniform independent model, or fix the outer chord to choose a canonical member of each complement line. The outer chord is reflection-fixed so that pin does not affect the agreement tests below.

Let A be the optimal expected cost of history alone, C of history and color together, and K and B of history given black and blue respectively. Let M=binom(n−1,2), r=n−2, and let p₂=2^(−floor(r/2)) be the probability that the span-two word is palindromic. Write q for the probability that all reflected pairs of spans at least three agree; these pairs are disjoint and independent of the span-two word, so the blue probability is p=p₂q. In particular q=2^(−Θ(n²)) as n grows.

Then
```
0 ≤ C−A ≤ 4 p₂,
0 ≤ A−[(1−p)K+p B] ≤ 4 p₂ + r q + pM.
```
Consequently the unknown-color versus known-black history costs differ by O(2^(−n/2)), not just O(1). These are upper bounds on the premiums, not matching lower asymptotics. They refine the finite [block and color comparison](https://github.com/eliottcassidy2000/math/blob/3fb47794b6d5d0b83b55abb76df5581c29a923ca/research/erdos_cut_history_optimal_query_block_gluing_and_blue_rate_20261213.md) and [parallel folding argument](https://github.com/eliottcassidy2000/abstract-structures/blob/e15d4967f9e5e01e571caf74c71efbf2a16faf08/marked-tournament-projection/optimal-cut-history-query-cost-by-color.md).

## Color as an extra output

The ordered history already reconstructs every span-two bit, as in the [span factorization note](https://github.com/eliottcassidy2000/math/blob/3a99c1d8d536a23efae8b8d930c2bdf9252aefe1/research/littlewood_tournament_cut_history_query_optimum_span_factorization_20261213.md). The first cut reads the bit of its only span-two chord. The next cut distinguishes equality from inequality of the first two bits, so it reads the second, and induction reads the word. This deduction uses both endpoint histories or, equivalently, which of the two bits first appears at the cut.

Run the optimal history tree. If the span-two word is not palindromic, output black immediately. Otherwise compare the remaining independent reflected pairs until the first mismatch, reusing any reads. Had none of the remaining bits already been queried, the conditional mean cost of this comparison run given the span-two word would be less than four, from the fair independent tests. Prior queries can be ignored for the decisions and reused to avoid paying for a bit twice. This domination is pointwise, so conditioning on the history tree's complete transcript is unnecessary. The additional unconditional cost is at most 4p₂.

## Color as an input promise

The nonnegative lower bound follows because a reader given the promise can simulate an unrestricted one. For the other direction, start with a black-optimal tree and move all span-two reads to the beginning. This may increase cost, but only when all the *later* reflected pairs agree. Indeed, fix a later-span assignment with some mismatch. Its possible span-two inputs form the whole r-bit cube, and on that cube the black-optimal tree must recover the span-two word exactly. Each of its realized paths with those later bits fixed must therefore have queried every span-two bit. Otherwise flipping one unread bit keeps the input black and must change the output. Front-loading these reads adds no cost on those paths, since the old tree can be simulated and its repeated reads skipped. On remaining black inputs, the increase is at most r. In the unconditional average, restricted to black inputs, this adds at most rq.

Now run the front-loaded black tree on the whole input space, testing the color after reading span two and before simulating the rest. The color test again costs at most 4p₂ in expectation, with no extra tests when the span-two word is not palindromic. If actually blue, finish by reading all remaining bits, for at most M queries apart from the color test. This constructs a full exact history algorithm with cost at most (1−p)K+4p₂+rq+pM. It even reports color. Since B,K≤M, this and the lower bound also prove the claimed exponentially small absolute difference |A−K|.

## Finite optimal decision trees

The following recursion enumerates all feasible completions of a partial word. If their target outputs agree, terminate; otherwise minimize over the next coordinate. It returns the sum of query counts over the input domain and the domain size. The replay checks the independent model (no outer pin).

```js
function solve(n,mode) {
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const M=E.length, W=1<<M, full=W-1;
 const R=E.map(([i,j])=>E.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
 const Y=Array(W);
 for(let x=0;x<W;x++){
   const blue=R.every((h,i)=>((x>>h^x>>i)&1)===0);
   if(mode==="black"&&blue||mode==="blue"&&!blue)continue;
   const H=Array(2*(n-1)).fill(n);
   E.forEach(([i,j],h)=>{for(let k=i;k<j;k++){const t=2*k+(x>>h&1);H[t]=Math.min(H[t],j-i);}});
   Y[x]=H.join(",")+(mode==="both"?"/"+blue:"");
 }
 const memo=new Map();
 function opt(known,val) {
   const key=known*W+val;if(memo.has(key))return memo.get(key);
   const free=full^known;
   let out,count=0,hetero=false;
   for(let x=free;;x=(x-1)&free){
      const y=Y[x|val];
      if(y!==undefined){if(count&&out!==y)hetero=true;else if(!count)out=y;count++;}
      if(x===0)break;
   }
   let cost=0;
   if(hetero){
     cost=Infinity;
     for(let u=free;u;u&=u-1){const h=u&-u;cost=Math.min(cost,count+opt(known|h,val)[0]+opt(known|h,val|h)[0]);}
   }
   const r=[cost,count];memo.set(key,r);return r;
 }
 return opt(0,0);
}
console.log([4,5,6].map(n=>[n,...["history","both","black","blue"].map(k=>solve(n,k))]));
// [4, [24,8], [24,8], [8,4], [8,4]]
// [5, [368,64], [368,64], [264,48], [56,16]]
// [6, [8188,1024], [8292,1024], [7632,960], [284,64]]
```
In particular the exact color output has no extra optimum cost at orders four and five, but it is not literally free at order six: its premium is 13/128 of a query.
