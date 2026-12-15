# Full exact right-shore tradeoff for one wrong ternary reply

In the marked 192-digit pencil fixture, require each query to be a sum of components of two different meetings which share one named graph. Let r be the permitted number of right-shore sums. The minimum total fixed read count is exactly
```
max(288, 327−r−min(2r,12)).
```
In particular the first six right links save **three reads each**, the next 21 save **one each**, and anything past 27 does not help. This interpolates the [327 left-only bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/74628154ed6c8e740f4cd3c56b2ff08f75b03b21/sources/fermat-project11-ternary-pencil-one-shore-sums-only-327.md) and the [288 optimum with 27 links](https://github.com/eliottcassidy2000/math/blob/ec026bc4c8c50d683a0e8b1c03b01daaab26c995/research/project11-pencil-288-sums-exactly-27-right-shore-links.md). Repeated sums are permitted for the lower bound; the construction does not need them.

## Lower bound

Charge each left group its internal queries plus half the number k of incident right queries. For an isolated six- or eight-digit group, the sharp local prices are 11 and 13 respectively. With k>0 the singleton-word bound is internal queries ≥ ceil((3n−k)/2), where n is the number of digits in the group. Hence a six-digit group saves at most 0, 3/2, or 2 for k=0, k=1, or k≥2. An eight-digit group saves at most 0, 1/2, or 1. Equivalently each incident port can save at most 1/2, plus a bonus of at most 1 for the first port on each six-digit group. There are 12 such groups; with at most r right links there are at most 2r port incidences. Total savings from 327 are at most r+min(2r,12). The global singleton bound gives 288 regardless of r.

## Construction with a common master cycle

The following cycle uses one marked right graph for each pair of successive left groups. The six matching edges listed below it cover every six-digit group once.
```
left cycle 5 20 1 8 21 10 13 14 11 18 16 25 2 3 6 22 19 9 0 17 23 15 24 26 12 7 4
right labels 21 20 7 9 15 12 12 24 19 11 22 22 1 26 5 2 16 8 4 17 17 4 11 0 18 23 8
matching 5-20 15-23 2-25 11-18 10-21 13-14
```
For r≤6 choose any r matching edges. For 6≤r≤27 choose all of them, then any r−6 remaining edges of the cycle. Each left group has zero, one, or two ports. Use the zero-port banks of size 11/13 from the left-only result, or the two-port banks of size 8/11 from the 27-link result. At a single port use the same-meeting two-port bank, retaining port 0 and adding an internal edge incident to the other port: edge 12 for six digits, edge 16 for eight. These have exactly 9 or 12 internal reads.

In every bank any nonzero local word has at least one nonzero internal report, and internal weight plus the number of nonzero port digits is at least three. This latter count is precisely the weight when outside variables are zero. For a global word supported on at least three groups, internal weights already sum to three. If it is supported on one group, use the port-augmented bound. For two groups the separate counts sum to at least six, and canceling across their one possible common right link subtracts at most two. Thus the global distance is at least three. The costs attain all points of the frontier; for r≥27 reuse the 27-link bank.

## Replay

~~~js
const B=[[26,3,4,8],[10,19,7,20],[1,22,16],[6,7,26,1],[8,3,6,23],[8,21,10],[10,26,13,5],[23,6,1,18],[7,17,9,15],[13,16,8,20],[15,9,12],[19,24,23],[18,13,24,0],[12,5,22],[24,0,12],[4,18,17],[2,22,11,5],[13,4,17,21],[0,11,19],[2,14,18,16],[21,20,25],[15,9,12],[2,14,24,5],[25,17,6],[3,11,2,4],[3,14,22],[0,25,23,11]];
const C=[5,20,1,8,21,10,13,14,11,18,16,25,2,3,6,22,19,9,0,17,23,15,24,26,12,7,4],T=[21,20,7,9,15,12,12,24,19,11,22,22,1,26,5,2,16,8,4,17,17,4,11,0,18,23,8],P=[[5,20],[15,23],[2,25],[11,18],[10,21],[13,14]];
if(new Set(C).size!==27||B.flat().length!==96||
 C.some((v,i)=>!B[v].includes(T[i])||!B[C[(i+1)%27]].includes(T[i])))throw Error('cycle');
const M=new Set(P.flat());
if(M.size!==12||B.some((b,i)=>(b.length===3)!==M.has(i)))throw Error('matching coverage');
const K=P.map(([a,b])=>C.findIndex((c,i)=>(c===a&&C[(i+1)%27]===b)||(c===b&&C[(i+1)%27]===a)));
if(K.includes(-1))throw Error('matching on cycle');
const bank=[
 [6,[],'02 03 04 05 12 13 14 15 24 25 34'],
 [6,[0],'02 04 13 15 24 25 34 35 12'],
 [6,[0,1],'02 04 13 15 24 25 34 35'],
 [6,[0,2],'02 04 13 14 15 25 34 35'],
 [8,[],'12 03 04 34 05 25 35 06 16 46 07 17 27'],
 [8,[0],'02 03 12 14 25 36 37 46 47 56 57 16'],
 [8,[0,1],'02 03 12 14 25 36 37 46 47 56 57'],
 [8,[0,2],'02 03 12 14 16 35 37 46 47 56 57']
];
for(const [n,p,s] of bank){
 const E=s.split(' ').map(z=>[...z].map(Number));
 if(E.some(([a,b])=>(a>>1)===(b>>1))||new Set(s.split(' ')).size!==E.length)throw Error('edge');
 for(let i=1;i<3**n;i++){
  let j=i;const x=Array.from({length:n},()=>{const y=j%3;j=j/3|0;return y;});
  const w=E.reduce((z,[a,b])=>z+Number((x[a]+x[b])%3!==0),0);
  if(w===0||w+p.filter(j=>x[j]).length<3)throw Error([n,p,i]);
 }
}
for(let r=0;r<=27;r++){
 const chosen=[...K,...C.map((_,i)=>i).filter(i=>!K.includes(i))].slice(0,r);
 const d=Array(27).fill(0);
 for(const i of chosen){d[C[i]]++;d[C[(i+1)%27]]++;}
 const cost=r+B.reduce((z,b,i)=>z+(b.length===3?[11,9,8]:[13,12,11])[d[i]],0);
 if(cost!==327-r-Math.min(2*r,12))throw Error(r);
}
~~~

The graph degrees and ownership of local reads are kept explicit; no source incidence is repaired by coding its already supplied defect digits.
