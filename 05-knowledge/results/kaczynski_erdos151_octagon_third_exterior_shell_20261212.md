# The third exterior shell of the 225-red octagon plateau is 227

On [Euler's 81-site board and nine-octagon frozen boundary](./euler_erdos151_eight_state_blocks_physical_polynomial_and_boundary_20261212.md), reopen exactly three of the 72 exterior shared-line registers, changing each from its frozen six-state value. Allow all internal shared and private registers to reoptimize. The minimum is **227**. So to reach cost ≤225 outside this family from its frozen boundary requires changing at least **four** exterior registers, even when any number of internal registers may move. This does not rule out the unrestricted 222–224 counts.

## Why connected supports suffice

Make a graph on the changed registers, joining two if they touch the same block of four planes. Relative to the minimum 225, costs add across components of this support graph: each changed shared register accounts for its own double charge, and each block optimizes its own four internal shared registers and four private tables. Unaffected blocks cost one each above the all-line baseline 216. The one- and two-change increments are each at least one by Euler's previous shells. Hence a disconnected triple pays at least two, without enumeration.

For the connected supports there are 17,808 triples and 2,226,000 assignments to check, with five alternative values per register. Exactly 7,056 connected assignments attain cost 227; none is cheaper. One witness in the original register indexing is (1,3), (2,4), (5,5), where the first number is a shared register and the second its new state. These counts are **exterior assignments**, not whole physical palettes.

## Replay

Use the setup of Euler's linked replay through the definition of best(i,ed), replacing its final exterior-shell loop by the block below. Each number passed to best is indexed in the original table. A return value 127 encodes infeasibility; it cannot be misread as a contender since the terms in the cost formula are all nonnegative. The third-shell replay takes longer than the first two because each connected support has 125 value assignments.

```js
const touch2=touch.map(U=>U.reduce((m,u)=>m|1<<u,0));
const pop=Array.from({length:512},(_,x)=>x.toString(2).replace(/0/g,'').length);
let supports=0, assignments=0, lo=Infinity, nLo=0, witness=[];
const S=[];
function test(){
 const h=3, vertices=S.reduce((m,i)=>m|touch2[i],0);
 const Q=S.map(i=>freeze[i]), ed=[];
 function put(p,d){
  if(p<h){const r=Q[p];for(let c=0;c<6;c++)if(c!==X[r]){ed[p]=[r,c];put(p+1,d+(c>=3));}return;}
  let q=9-pop[vertices]+d;
  for(let i=0;i<9;i++)if(vertices>>i&1)
   q+=best(i,ed.filter((_,j)=>touch2[S[j]]>>i&1))[0];
  assignments++;
  if(q<lo){lo=q; witness=ed.map(x=>x.slice());nLo=0;}
  if(q===lo)nLo++;
 }
 put(0,0);
}
for(let a=0;a<freeze.length;a++)for(let b=a+1;b<freeze.length;b++)
 for(let c=b+1;c<freeze.length;c++){
  const i=!!(touch2[a]&touch2[b]),j=!!(touch2[a]&touch2[c]),k=!!(touch2[b]&touch2[c]);
  if(i+j+k>=2){S[0]=a;S[1]=b;S[2]=c;supports++;test();}
 }
if(supports!==17808||assignments!==2226000||lo!==11||nLo!==7056)throw Error('third shell');
console.log({supports,assignments,total:216+lo,nLo,witness});
```

The support decomposition is compatible with [the old closed-walk census](https://github.com/eliottcassidy2000/math/commit/123ce1a4cfb0365edc87f27f61867a430288890e) (separate disconnected pieces), [the non-backtracking Berggren branch character](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0) (label actual paths before summing), and [the recent min-plus overlap cut](https://github.com/eliottcassidy2000/math/commit/ec43bb21) (sum independent reoptimization costs before minimizing over a common boundary).
