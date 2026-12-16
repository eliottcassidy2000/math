# Which paid contacts can replace tiles on the long six-step rail?

In the [prefix-free 3617 long-rail bank](https://github.com/eliottcassidy2000/math/blob/ef84eb295e3ac312134a268e776e6a1113598092/research/gilbreath-3617-prefix-free-translated-six-rail.md), let 193≤k≤225. Use the standard optimal bank with type 6 on lane-0 slots and type 0 on lane-7 slots. A *paid contact* is a named address supplied externally, instead of by a foreign tile. Within that bank, there are exactly **3k−453** eligible single contacts in each of lanes 0 and 7. Any subset of eligible contacts in one lane can save one tile per contact simultaneously, and this is globally optimal by the parity lower bound. If both lanes are allowed, the largest simultaneous saving **by trimming this bank** is
```
max(2k−237, 3k−453).
```
The mixed optimum is a finite matching calculation. It is not an upper bound for savings using a different bank.

## Named cuts, not a contact count

Write addresses in rung coordinates on Z/226, so R={1,…,k}, with complement U of length m≤33. The shifts of the two selected tiles in the eight lanes are
```
A = (0,151,  0,151,118, 33,117, –)
B = (–,117,192,117,192,225, 84, 0).
```
The charged target of each tile is private. It is the *only* private requirement exactly when all its present middle-lane targets are shared with a tile from the opposite family. Thus an A-rung is ineligible iff it belongs to one of U−34, U−33, U+74. For U−34, lane 2 is a witnessing private cell because its A-shift is zero. For U−33 and U+74, the respective targets land in U+84 and U+192, disjoint from U, so those failures cannot be rescued by the boundary. The B-rung test is symmetric with U+34, U+33, U−74; witness lanes 1,6,4 give target shifts U+151, U+117, U+118. Each bad union has (m+1)+m elements because its first two translated intervals are adjacent and its third is disjoint. All are disjoint from U. There are therefore k−2m−1=3k−453 eligible rungs per family.

For single-side savings, every discarded tile's middle targets are still present from the other family. For mixed savings connect two eligible tiles if they share a required middle target. There are at most two tiles per middle target, one on each side. Tabs in an independent set are exactly those one may omit with no uncovered middle cell. By bipartite matching the largest independent set has size number of eligible tiles minus maximum matching. The replay builds this graph from actual addresses, rather than declaring an edge from the mere existence of a shift difference in another part of the wheel. Every achieved saving is optimal for its particular selected contact set by charging the remaining lane-0 and lane-7 cells.

At k=193, there are 126 individual options in each lane but 149 compatible payments with both lanes. At k=216 the mixed advantage disappears (195 either way), and at k=225 there are 222 options in each lane but at most 222 compatible payments within this bank. No interpretation as a consecutive-prime result is asserted.

```js
const N=452, E=[0,18,1,36,2085,19,2055,54].sort((a,b)=>a%8-b%8);
const mod=x=>(x%N+N)%N;
const S=Array.from({length:7},(_,i)=>E.map((e,j)=>mod((E[(j-i+7)%8]-e-E[7-i])/8)));
const F=[[],[367],[307,450,300],[57],[],[],[122,327],[6]];
for(let k=193;k<=225;k++){
const R=Array.from({length:k},(_,i)=>mod(6*(i+1))),set=new Set(R),T=R.flatMap(x=>[[6,x],[0,mod(x-S[0][7])]]);
const hits=T.map(([i,z])=>S[i].flatMap((d,j)=>set.has(mod(z+d))?[452*j+mod(z+d)]:[]));
const count=new Uint16Array(3616);for(const a of hits)for(const h of a)count[h]++;
for(const x of R)for(let j=0;j<8;j++)if(count[452*j+x]<1||count[452*j+x]>2)throw Error('bank');
const E=[],O=[];
hits.forEach((a,i)=>{const p=a.filter(h=>count[h]===1);if(p.length===1)(T[i][0]===6?E:O).push(i);});
const m=226-k,U=new Set(Array.from({length:m},(_,i)=>(k+1+i)%226));
for(const [L,A] of [[E,[-34,-33,74]],[O,[34,33,-74]]]){
const expected=R.filter((x,i)=>A.every(a=>!U.has((i+1-a+226)%226)));
const got=L.map(i=>R[Math.floor(i/2)]);
if(String(got)!==String(expected)||L.length!==3*k-453)throw Error('tap census');
}
const edge=E.map(i=>O.flatMap((j,l)=>hits[i].some(h=>hits[j].includes(h))?[l]:[]));
const M=new Int16Array(O.length).fill(-1);
function aug(i,seen){
 for(const j of edge[i])if(!seen[j]){seen[j]=1;if(M[j]===-1||aug(M[j],seen)){M[j]=i;return true;}}
 return false;
}
let match=0;for(let i=0;i<E.length;i++)match+=aug(i,new Uint8Array(O.length));
const alpha=E.length+O.length-match;
if(alpha!==Math.max(2*k-237,3*k-453))throw Error('mixed '+k);
}
```
