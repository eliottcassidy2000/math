# The actual prime-gap prefix skips binary retirement depth 133

Use all consecutive odd primes p_0=3,p_1=5,..., half-gaps a_i=(p_(i+1)-p_i)/2, and the integer fold a_i→|a_(i+1)−a_i|. Depth zero is the half-gap row. Call a cell hot if it exceeds one, and the retirement depth of a finite prefix the first nonempty row with no hot cells. A binary row stays binary until the prefix ends. Very short prefixes that run out of cells can be excluded; none can have nonempty depth 133.

The exact first binary row is depth **134** for the prefix through 10,000,000. More structurally, **no prefix of the actual odd primes has first binary row at depth 133**, even when the prime endpoint is allowed arbitrarily far beyond the finite run.

## An omitted depth from two equal first-contact endpoints

For any fixed depth d, a prefix sees a hot cell exactly when it includes the original input packet of some hot cell in the full row. Let R_d be the least right endpoint prime of such a packet, or infinity if none exists. Each resulting hot cell has a hot predecessor, so R_(d+1)≥R_d. A depth-d-to-(d+1) retirement threshold can therefore only be attained in prefixes whose endpoints lie in [R_d,R_(d+1)), provided the row exists.

Here the exact replay gives R_132=R_133=7,623,457. The sole depth-132 hot cell through ten million is at (left prime 7,621,259, right prime 7,623,457), with value two. One of its depth-133 descendants has the *same* right endpoint, left prime 7,621,249, and value two. There are no earlier right endpoints at either depth. Future primes cannot erase these witnesses or create a new hot packet among earlier primes.

The number of hot cells is not monotone: at depths 127 through 134 it is 21, 4, 5, 2, 2, 1, 2, 0. The monotone datum for this argument is the *first right endpoint*, not the total hot population.

| Upper prime cutoff | Half-gaps | First binary depth | Witness right endpoint at previous depth | Longest even / odd / divisible-by-three run at depth 127 |
|---:|---:|---:|---:|---:|
| 999,983 | 78,496 | 94 | 371,453 | 15 / 30 / 15 |
| 2,000,000 | 148,931 | 112 | 1,896,883 | 16 / 30 / 16 |
| 4,000,000 | 283,144 | 126 | 3,826,337 | 17 / 30 / 17 |
| 6,000,000 | 412,847 | 130 | 4,654,417 | 17 / 30 / 17 |
| 8,000,000 | 539,775 | 134 | 7,623,479 | 19 / 30 / 19 |
| 10,000,000 | 664,577 | 134 | 7,623,479 | 19 / 30 / 19 |

The witness column gives the rightmost hot cell, not necessarily the first contact. Each witness in the table was independently rerun from a literal consecutive packet identified by trial division, separate from the whole-row sieve. For depth 127, the Rule-90 parity calculation collapses to (p_(i+128)−p_i)/2 modulo two; it matches every literal integer fold cell in the test. Divisibility by three is computed on integer cells, not inferred from Rule 90. Reinserting the initial full gap from 2 to 3 preserves the left boundary value one until the binary half-gap tail absorbs it, in this prefix only.

The underlying distinction is the archive's [first-prefix versus binary flank](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-prefix-retirement-binary-flank-clock.md), combined with [exact residue-piece endpoints](https://github.com/eliottcassidy2000/math/blob/0baba769757cec940c861d932f0c8b1ac1954012/research/gilbreath-exact-extreme-folds-linear-residue-piece-budget.md) and the [separate integer carries at odd precision](https://github.com/eliottcassidy2000/math/blob/8c4ba32ba95d9188a6a8465afd8f91b8e56bc5b9/research/gilbreath_shared_composite_fold_strip_linear_depth_20261214.md). The inputs here are consecutive primes, unlike the simultaneous [induced guard graphs on selected primes](https://github.com/eliottcassidy2000/math/blob/54c0949f34abae15b5cac327cb8adca98d76fec4/research/littlewood-gilbreath-induced-two-hit-graphs-on-actual-primes.md). This proves one missing retirement depth and a finite census, not a uniform bound on prime gaps, retirement depths or modular runs.

## Exact replay

```js

const caps=[999983,2000000,4000000,6000000,8000000,10000000];
const N=caps.at(-1), composite=new Uint8Array(N+1), P=[];
for(let p=2;p*p<=N;++p)if(!composite[p])
 for(let k=p*p;k<=N;k+=p)composite[k]=1;
for(let p=3;p<=N;p+=2)if(!composite[p])P.push(p);
const widths=caps.map(c=>P.filter(p=>p<=c).length-1);
const a=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2);
const first=[],last=[],runs=[],tail=[],edge=[];
let left=1;
for(let d=0;d<=134;++d){
 if(left!==1)throw Error('not one on left wall');
 let k=0,nHot=0,lastHot=-1;
 let z=0,o=0,three=0,Z=0,O=0,T=0;
 for(let i=0;i<a.length-d;++i){
  if(a[i]>1){if(nHot===0&&(d===132||d===133))edge.push(P[i+d+1]);++nHot;lastHot=i;}
  if(d===127){
   const bit=((P[i+128]-P[i])/2)&1;
   if(bit!==(a[i]&1))throw Error('dyadic endpoint parity');
   z=bit?0:z+1; o=bit?o+1:0; three=a[i]%3?0:three+1;
   Z=Math.max(Z,z); O=Math.max(O,o); T=Math.max(T,three);
  }
  if(i===widths[k]-d-1){
   if(lastHot<0 && first[k]===undefined)first[k]=d;
   if(lastHot>=0)last[k]=[d,P[lastHot],P[lastHot+d+1],a[lastHot]];
   if(d===127)runs[k]=[Z,O,T];
   ++k;
  }
 }
 if(d>=127)tail.push(nHot);
 left=Math.abs(left-2*a[0]);
 for(let i=0;i<a.length-d-1;++i)a[i]=Math.abs(a[i]-a[i+1]);
}
// Independent trial division and a shrinking triangle at each last site.
function prime(p){for(let d=2;d*d<=p;++d)if(p%d===0)return false;return p>1;}
for(const [d,lo,hi,h] of last){
 const block=[];for(let p=lo;p<=hi;p+=2)if(prime(p))block.push(p);
 if(block.length!==d+2)throw Error('prime packet length');
 let row=block.slice(1).map((p,i)=>(p-block[i])/2);
 while(row.length>1)row=row.slice(1).map((p,i)=>Math.abs(p-row[i]));
 if(row[0]!==h)throw Error('prime packet height');
}
const want=[
 [78496,148931,283144,412847,539775,664577],
 [94,112,126,130,134,134],
 [[93,370169,371453,2],[111,1895249,1896883,2],[125,3824347,3826337,2],
  [129,4652317,4654417,2],[133,7621259,7623479,2],[133,7621259,7623479,2]],
 [[15,30,15],[16,30,16],[17,30,17],[17,30,17],[19,30,19],[19,30,19]],
 [21,4,5,2,2,1,2,0]
];
const got=[widths,first,last,runs,tail];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
if(edge.length!==2||edge.some(x=>x!==7623457))throw Error('first contacts');
console.log(got,edge);

```
