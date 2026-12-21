# Depth 28 attains the shared-fault optimum on the 128-lane prime panels

**PROVED (finite adaptive decoder).** Use the [128 exact depth-25 prime lanes](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), with eight phase bits, seven free, and base lane length 15. For \(N\) independently selected panels, one globally shared wrong bit and one globally shared flagged erasure cost exactly **\(8N+4\)** adaptive physical-cell attempts, **stopping at depth 28**. [The previous Gray construction](https://github.com/eliottcassidy2000/math/blob/d14ad9becef81073dd56ab5639b35b22729234c8/research/lagrange-gilbreath-dyadic-shared-lie-erasure-deferred-panel.md) gets the same count through depth 31. This decoder keeps the ordinary eight base phases when no base erasure occurs, but changes the circuit immediately if the singleton first phase is erased. This is distinct from [the shallow nonsystematic fixed one-lie bank](https://github.com/eliottcassidy2000/math/blob/66c56c618aa74506fdf07274b68e2d95af44f4b7/research/weil-gilbreath-two-row-cycle-sharp-budget-and-depth27-bank.md).

The lower bound on the number of reads is unaffected by the depth limit: erase the first report, then apply the shared-one-lie lower bound \(8N+3\) for rank 7 and one-lie single-panel budget 11. Depth 28 is necessary for the ordinary systematic eight-base diagnostic protocol even in one panel. With the base sum wrong, there are eight possible erroneous phase indices; through depth 27 each extra physical check sees at most two of the eight indices, up to complement. Three truthful binary probes cannot separate eight candidates without a balanced first split. This depth lower bound does not exclude other banks that omit base phases even on the unerased path.

## The two circuits

Coordinates below are \((\text{depth}-25,\text{position})\), positions zero-based. Subtract known affine offsets. The base bits \(b_0,\ldots,b_7\) have sum zero, and \(b_0,\ldots,b_6\) have second physical copies at positions 8 through 14. Start with \(b_7\). If it is received, read the other seven, substituting the corresponding fresh copy if erased. If \(b_7\) is erased, use
\[
 b_1,b_2,\ldots,b_6,\qquad b_0+b_1\ \text{at }(1,0),\qquad
 b_7+b_1\ \text{at }(2,7).
\]
The alternative eight checks also have sum zero and rank seven: \(b_1\) and the last two checks recover \(b_0,b_7\). In either circuit, nonzero sum locates the sole lie inside the eight reports. There are now exactly eight possible correct words: flip one circuit address and solve the resulting consistent equations.

The trees below distinguish the wrong circuit address. Each node is [physical cell, branch 1, branch 0, erased branch]; null means the address is known. At a truthful check, use its linear expression in the eight circuit reports to compute its predicted value from the recorded transcript. The branch bit is the XOR of that prediction with the truthful response. Equivalently it is the corresponding support bit at the unknown erroneous circuit address. Any complementary representation exchanges branch labels because precisely one report is wrong. If screening already used a base-phase replacement, use the corresponding third bank below. This avoids both the erased original and its already-used copy, and needs only three truthful reads.

```js
const ordinary=[[3,0],[[1,0],[[0,8],null,null,[[0,9],null,null,null]],[[0,10],null,null,[[0,11],null,null,null]],[[1,1],[[0,9],null,null,null],[[0,8],null,null,null],null]],[[1,4],[[0,12],null,null,[[0,13],null,null,null]],[[0,14],null,null,[[1,5],null,null,null]],[[1,5],[[0,13],null,null,null],[[0,12],null,null,null],null]],[[3,1],[[1,1],[[0,9],null,null,null],[[0,11],null,null,null],null],[[1,5],[[0,13],null,null,null],[[0,8],null,null,null],null],null]];
const singletonErased=[[3,1],[[1,1],[[0,0],null,null,null],[[0,11],null,null,null],null],[[1,5],[[0,13],null,null,null],[[0,0],null,null,null],null],null];
const replaced=[[[3,0],[[1,0],[[0,9],null,null,null],[[0,10],null,null,null],null],[[1,4],[[0,12],null,null,null],[[0,14],null,null,null],null],null],[[3,0],[[1,0],[[0,8],null,null,null],[[0,10],null,null,null],null],[[1,4],[[0,12],null,null,null],[[0,14],null,null,null],null],null],[[3,0],[[1,0],[[0,8],null,null,null],[[0,11],null,null,null],null],[[1,4],[[0,12],null,null,null],[[0,14],null,null,null],null],null],[[3,0],[[1,0],[[0,8],null,null,null],[[0,10],null,null,null],null],[[1,4],[[0,12],null,null,null],[[0,14],null,null,null],null],null],[[3,0],[[1,0],[[0,8],null,null,null],[[0,10],null,null,null],null],[[1,4],[[0,13],null,null,null],[[0,14],null,null,null],null],null],[[3,0],[[1,0],[[0,8],null,null,null],[[0,10],null,null,null],null],[[1,4],[[0,12],null,null,null],[[0,14],null,null,null],null],null],[[3,0],[[1,0],[[0,8],null,null,null],[[0,10],null,null,null],null],[[1,4],[[0,12],null,null,null],[[1,5],null,null,null],null],null]];
```

The first tree uses at most three truthful reports plus a possible erasure; the alternative uses exactly three truthful reports with no remaining erasure. All listed forms are Pascal masks on the base row and can be generated by Lucas's rule: relative depth \(d\), position \(i\) has phase support \(\{i+j\bmod8:j\subseteq d\}\). The following verifies every branch with the same canonical support rule used for the trees.
```js
function form([d,i]){let a=0;for(let j=0;j<=d;j++)if((j&d)===j)a^=1<<((i+j)%8);return a;}
const base=Array.from({length:8},(_,i)=>[0,i]);
const alt=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,0],[2,7]];
function verify(tree,circuit,extra,ban){
 for(let err=0;err<8;err++)for(let erased=-1;erased<(extra?4:0);erased++){
  let p=tree,candidates=255,seen=new Set(ban.map(x=>x.join()));let steps=0;
  while(p){
   if(seen.has(p[0].join())||p[0][0]>3||p[0][1]>=15-p[0][0])throw Error("cell");
   seen.add(p[0].join());
   if(steps++===erased){p=p[3];continue;}
   const want=form(p[0]);let support=-1;
   for(let x=0;x<256;x++){let y=0;for(let i=0;i<8;i++)if(x>>i&1)y^=form(circuit[i]);if(y===want||y===(want^255)){support=x;break;}}
   if(support<0)throw Error("span");
   const b=(support>>err)&1;candidates&=b?support:support^255;p=p[2-b];
  }
  if(candidates!==(1<<err)||steps>3+extra)throw Error("tree");
 }
}
verify(ordinary,base,1,base);
verify(singletonErased,alt,0,[[0,7],...alt]);
for(let i=0;i<7;i++)verify(replaced[i],base,0,[...base,[0,8+i]]);
```

As soon as one screening circuit detects the lie, every other panel can be finished using just seven truthful independent phase reads. Across the product there are at most eight successful screening reads per panel, at most one further erased attempt, and at most three successful locating reads. Every reported bit is an actual cell on a verified finite lane; independently selected panels are not assumed to concatenate as consecutive primes.
