# Exact signed costs of the first two gaps in simple Fano lifts

A *simple signed lift* of dD uses each permutation at most once, with sign + or −, and is invariant under the marked Fano group. Thus each orbit coefficient lies in {−1,0,1}. Measure cost by the number of distinct negative rows. These two gaps in the [nonnegative simple-scale census](https://github.com/eliottcassidy2000/math/blob/d3547692d0e76bdc5527dc43902ee572bb50816f/research/septenary39-all-simple-fano-symmetric-lifts.md) behave differently:

- **Scale 4: exactly 36 negative rows, with two minimizers.** Both subtract the orbit of 1234567 (28 rows) and 1367452 (8 rows). One adds the orbits of 1235467 and 2143576; the other adds 1235476, 1254637, 1275463 and 2143576. Allowing repeated positive rows drops the cost to [24](https://github.com/eliottcassidy2000/math/blob/c995952de78bb6e3f994a4e51d73847544b75a79/research/heraclitus-septenary39-invariant-minimum-negative-mass.md).
- **Scale 24: exactly 8 negative rows, with 23 minimizers.** All subtract the unique 8-row orbit of 1367452. Thus the simple-scale gap at 24 can be repaired by removing the smallest possible orbit from a positive union. The positive part uses 944 rows.

These are properties of fully Fano-invariant transport, not obstructions to the asymmetric width-39 problem.

## Replay

Take the [simple-scale replay](https://github.com/eliottcassidy2000/math/blob/d3547692d0e76bdc5527dc43902ee572bb50816f/research/septenary39-all-simple-fano-symmetric-lifts.md) through filling the left-subset table. Change the two fingerprint inputs from A to M (i.e. hash the actual 11-coordinate column, not its adjusted column). Replace everything after filling the table with the following. Enumerate all choices of negative whole orbits of weight at most 36; each moves the target above dD by its transport. Match against positive subsets disjoint from the negative orbits. Pruning a weight larger than the best already found cannot omit a minimizer. Fingerprints only filter candidates: all exposed equalities are checked on the 11 exact coordinates, whose equality classes partition all 1,225 constraints.

```js

const B=O.map((Q,i)=>i).filter(i=>O[i].length<=36), N=[];
function gen(j,cap,used){N.push(used);for(let l=j;l<B.length;l++){const i=B[l],w=O[i].length;if(w<=cap)gen(l+1,cap-w,[...used,i]);}}
gen(0,36,[]);
const got=[];
for(const scale of [4,24]) {
 const Q=N.map(ids=>{
   const t=D.map((a,k)=>scale*a+ids.reduce((s,j)=>s+M[j][k],0));
   const L=ids.filter(i=>i<23).reduce((s,i)=>s|1<<i,0),R=ids.filter(i=>i>=23).reduce((s,i)=>s|1<<(i-23),0);
   return {t,x:h(t,H1),y:h(t,H2),L,R,ids,w:ids.reduce((s,j)=>s+O[j].length,0),count:0,first:null};
 });
 let best=37;
 gray((r,x,y)=>{for(const q of Q)if(q.w<=best&&!(r&q.R)){
  const X=(q.x-x)|0,Y=(q.y-y)|0;
  for(let l=head[hash(X,Y)];l!==-1;l=next[l])if(!(l&q.L)&&xx[l]===X&&yy[l]===Y){
   const ids=[];for(let i=0;i<23;i++){if(l>>i&1)ids.push(i);if(r>>i&1)ids.push(i+23);}
   if(!q.t.every((a,k)=>a===ids.reduce((s,j)=>s+M[j][k],0)))continue;
   ++q.count;best=Math.min(best,q.w);if(!q.first)q.first=ids;
  }
 }},23);
 const names=a=>a.map(i=>perms[O[i][0]].join(""));
 got.push({scale,best,opts:Q.filter(q=>q.w===best&&q.count).map(q=>({neg:names(q.ids),count:q.count,first:names(q.first)}))});
}
const signature=got.map(a=>[a.scale,a.best,a.opts.map(b=>[b.neg,b.count])]);
if(JSON.stringify(signature)!=='[[4,36,[[["1234567","1367452"],2]]],[24,8,[[["1367452"],23]]]]')
 throw Error("minimum signed costs");
console.log(got);

```
