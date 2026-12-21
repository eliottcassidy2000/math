# A 29-witness lower bound for the 19 terminal startup guards

The [exact absolute guard frontier](https://github.com/eliottcassidy2000/math/blob/7607023b25b21456a2e64856bb44e6b882e9ac16/research/erdos-gilbreath-eight-span-terminal-absolute-and-hybrid-frontier.md) gives a 19-composite upper bound for the eighth bottom alone. In the spirit of [Hadamard's proof for all intermediate bottoms](https://github.com/eliottcassidy2000/math/blob/068d7c88e3c656a755998fbae00f9a8a8294b837/research/hadamard-gilbreath-absolute-thirty-disjoint-clique-certificate.md), here is a lower certificate of only **29 literal bad tapes, in six groups with disjoint labels**. It needs no search over candidate guard banks. Each tape ends at the actual eighth future prime and its eighth bottom exceeds one.

1. A complete pair graph on {27,33,35,39} needs three guards. The separate set {183,185,189,195} needs another: **4**.
2. A triangle of pair clauses on {9,15,21} and singleton {25} need **3**.
3. A triangle on {63,65,69} needs two. On the disjoint labels, the two pair clauses {91,105} and {95,105} have common label 105, but the additional clause {91,93,95} omits it. Those need two more: **4**.
4. The pair {49,55} needs one. In the remaining group, suppose only two labels hit {57,81}, {57,87}, {77,85}. One must be 57, and the other 77 or 85. With 77, the clause {75,81,85,87} is missed; with 85, {75,77,81,87} is missed. That remaining group needs three: **4**.
5. The pair {45,51} needs one. The four remaining clauses have empty common intersection and hence need at least two: **3**.
6. The clause {111,141,143} needs **1**.

These add to 19. Every clause listed in the proof is witnessed below by the complete composite set of a failing tape. Since the witness endpoint is pinned, the argument also proves the lower bound when the endpoint is only capped. The common budget stays 19, even though those two constraints have different collections of optimal banks.

## Direct check

```js
const G=[[4,[[33,35],[27,33],[27,35],[27,39],[33,39],[35,39],[183,185,189,195]]],[3,[[25],[9,15],[15,21],[9,21]]],[4,[[63,65],[65,69],[63,69],[91,105],[95,105],[91,93,95]]],[4,[[49,55],[57,81],[57,87],[77,85],[75,77,81,87],[75,81,85,87]]],[3,[[45,51],[115,117,119,121,123],[115,119,121,125,161],[117,121,123,125,161],[115,117,119,123,125,161]]],[1,[[111,141,143]]]];
const W=[[7,11,13,17,29,31,33,35,37],[23,27,29,31,33,37,41,43,59],[23,27,29,31,35,37,41,43,59],[23,27,29,31,37,39,41,43,59],[23,29,31,33,37,39,41,43,59],[23,29,31,35,37,39,41,43,59],[179,181,183,185,189,191,195,197,227],[11,13,17,19,23,25,29,31,41],[3,5,7,9,11,13,15,17,29],[5,7,11,13,15,17,19,21,31],[7,9,11,13,17,19,21,23,37],[31,37,41,43,59,61,63,65,67],[37,41,43,47,61,65,67,69,71],[37,41,43,59,61,63,67,69,71],[83,89,91,97,101,103,105,107,127],[83,89,95,97,101,103,105,107,127],[89,91,93,95,97,101,103,107,131],[23,31,41,43,47,49,53,55,59],[47,53,57,59,71,73,79,81,83],[53,57,59,61,67,71,73,87,89],[59,61,67,73,77,79,83,85,97],[53,59,61,75,77,81,83,87,89],[71,73,75,79,81,83,85,87,107],[31,37,41,43,45,47,51,53,67],[113,115,117,119,121,123,149,157,163],[113,115,119,121,125,127,157,161,163],[113,117,121,123,125,127,157,161,163],[113,115,117,119,123,125,127,161,163],[103,107,109,111,137,139,141,143,149]];
const prime=x=>x>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,i)=>i+2).every(p=>x%p);
const P=Array.from({length:297},(_,i)=>i+3).filter(prime),E=[[]];
function fold(d,x){return [x,...d.map(y=>x=Math.abs(x-y))];}
for(let i=1;i<P.length;i++)E.push(fold(E[i-1],(P[i]-P[i-1])/2));
const all=new Set();let count=0,need=0;
for(const [b,L] of G){
 const V=[...new Set(L.flat())];
 if(V.some(x=>all.has(x)))throw Error("overlapping groups");
 V.forEach(x=>all.add(x));need+=b;
 for(const a of L){
   const [p,...X]=W[count++],i=P.indexOf(p);
   if(i<0||i>44||X.length!==8||X.at(-1)!==P[i+8]||
      X.some((x,j)=>x<=(j?X[j-1]:p)||x%2===0)||
      X.filter(x=>!prime(x)).join()!==a.join())throw Error("ill-formed witness");
   let d=E[i],old=p;
   for(const x of X){d=fold(d,(x-old)/2);old=x;}
   if(d.at(-1)<=1)throw Error("terminal was safe");
 }
}
if(count!==29||need!==19)throw Error("certificate totals");
```

This lower certificate concerns terminal safety in the finite eight-gap startup. It does not lower-bound, or exhibit failure of, the actual prime sequence.

## Why pinning the endpoint changes 240 optima to 360

The exact optima from the [guard census](https://github.com/eliottcassidy2000/math/blob/7607023b25b21456a2e64856bb44e6b882e9ac16/research/erdos-gilbreath-eight-span-terminal-absolute-and-hybrid-frontier.md) factor into the same eight fixed guards and **four independent choices**:

* Always use 25, 57, 65, 69, 85, 91, 105, 111.
* Make one of the 15 seven-site choices in the following table. Join the two fixed columns of its row to one displayed alternative in the last column.
* Choose one of 75 and 77.
* Choose one pair: {115,123} or {121,161}. **Only when the eighth endpoint is pinned**, {115,125} is a third possibility.
* Choose one of 183, 185, 189, 195.

| Choose both | Choose all three | Add one pair |
|---|---|---|
| 9,15 | 27,35,39 | {49,51} |
| 9,21 | 27,33,35 | {45,49}, {49,51}, {51,55} |
| 9,21 | 27,33,39 | {45,49}, {49,51} |
| 15,21 | 27,33,35 | {45,49}, {49,51}, {51,55} |
| 15,21 | 27,33,39 | {45,49}, {49,51} |
| 15,21 | 33,35,39 | {45,49}, {51,55} |
| 15,21 | 27,35,39 | {45,49}, {49,51} |

To verify the product, take the unions and check each against every composite subset in the linked literal-fold replay (before or after removing supersets). All 240 and 360 unions pass in their respective models. They are visibly different and of minimum size 19 by the six-group certificate. The already verified census totals equal these product sizes, so there are no missing optimal banks. In this precise sense endpoint pinning changes just one register, from two choices to three, rather than relaxing any of the other three registers or reducing the cost.
