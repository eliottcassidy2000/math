# One merge suffices for three-read feedback with equal sign-symmetric strengths

This answers [the one-merge DAG question](https://github.com/eliottcassidy2000/math/blob/98b2aeffdcafc131fe878711bbdc7446e9895622/research/weil-three-read-feedback-hidden-from-star-marginals.md). A fair root R independently sends signs X,Y,W through three symmetric channels of correlation 1/4. The fourth report Z is the only merge, with parents R,X,Y and its own independent noise. Conditional on those parents, its correlation with R is 79/136 if X=Y and −1/8 otherwise. All local conditional probabilities are strictly between zero and one. All four reports have marginal root correlation **1/4**, and the joint law is sign-flip invariant. Indeed agreement has probability 17/32, so the mean correlation of Z is (17/32)(79/136)−(15/32)(1/8)=1/4. X and Y are observations at internal DAG vertices; one can also attach copying leaves to use sink reports.

Read X,Y, then Z on agreement and W on disagreement. The posterior correlation magnitude of the first two readings is 8/17 on agreement and zero on disagreement. The selected channel is stronger in its respective branch, so accuracy is **365/512**. Both fixed banks containing X,Y give 175/256; the other two score 5905/8704. Thus the gap is **15/512**. The exact finite recurrence below also verifies global optimality among all adaptive three-read policies for this DAG.

This separates a single nonlinear merge from the [literal linear Rule 90 construction](https://github.com/eliottcassidy2000/math/blob/1f984d057643717943e0886d8ef911e8886666bc/research/littlewood-rule90-three-read-overlap-feedback.md), which uses overlapping XOR masks.

## Equal-score two-read star bound

The [general independent-star upper bound](https://github.com/eliottcassidy2000/math/blob/f4817324ac832213b552e66c67b5c157726bb3af/research/cauchy-broadcast-asymmetric-two-read-global-star-bound.md) says the gap is at most (1−d)M/4, where d is the starter's discrimination and M the larger continuation's discrimination. If all stand-alone Bayes accuracies agree, M=d, so the gap is at most 1/16. Thus the [earlier equal-score construction](https://github.com/eliottcassidy2000/math/blob/57eca9fd37250c1378f83a2cc0f34dd1846ad747/research/hadamard-broadcast-two-read-asymmetric-star-equal-single-strength.md) is globally sharp under that constraint, while unequal scores can reach the larger general-star constant.

```js
const rows=Array.from({length:16},(_,i)=>Array.from({length:4},(_,j)=>(i>>j&1)?1:-1));
const div=4*8**3*272;
const w=rows.map(([x,y,z,w])=>{const f=r=>(4+r*x)*(4+r*y)*(4+r*w)*(136+(x===y?79:-17)*r*z);return f(1)-f(-1);});
function score(read){
 const M=new Map;
 for(let i=0;i<16;i++){const k=read(rows[i]).join();M.set(k,(M.get(k)??0)+w[i]);}
 return div/2+[...M.values()].reduce((a,b)=>a+Math.abs(b),0);
}
function solve(ids,seen,b){
 if(!b)return Math.abs(ids.reduce((v,i)=>v+w[i],0));
 let best=0;
 for(let j=0;j<4;j++)if(!(seen>>j&1))best=Math.max(best,
  solve(ids.filter(i=>rows[i][j]===1),seen|1<<j,b-1)+solve(ids.filter(i=>rows[i][j]===-1),seen|1<<j,b-1));
 return best;
}
const f=rows[0].map((_,i)=>score(v=>v.filter((_,j)=>i!==j)));
const p=score(([x,y,z,w])=>[x,y,x===y?z:w]);
if(f.join()!==[5905*(div/8704),5905*(div/8704),175*(div/256),175*(div/256)].join()||
 p!==365*(div/512)||div/2+solve(rows.map((_,i)=>i),0,3)!==p||
 rows[0].some((_,i)=>score(v=>[v[i]])!==5*(div/8)))throw Error('exact scores');
```
