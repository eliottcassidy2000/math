# Exactly eighteen rows fit nine two-witness cuts

This extends the [15–18-pair crown budgets](https://github.com/eliottcassidy2000/math/blob/32fdc907bae51d0907f18702e948ec450ce571b1/research/gilbreath-crown-fifteen-through-eighteen-sharp-prime-budgets.md). In the disjoint-tile compiler, a row is a subset of the cut coordinates. The condition for two directed witnesses is |A\\B|≥2 and |B\\A|≥2 for each pair. **A nine-coordinate bank has maximum size 18. For 19 through 31 matched pairs the exact budget is ten primes.**

## Small and large weights

Weights 0 and 1 cannot occur when there are multiple words, nor can their complements. For a pinned weight-two row, every other row avoids its support. Restricted to seven coordinates, the other words have pairwise Hamming distance at least four, hence there are at most eight. Indeed for M words of length l, the sum of distances is at most lM²/4, whereas distance at least four forces it to be at least 2M(M−1). So the bank has at most nine rows.

For a pinned weight-three row, every other row intersects it in zero or one coordinate. There are four intersection patterns. Inside each pattern the distance four lies in the six outside coordinates; the same count gives at most four words in each pattern. With the pinned row this is at most 17. Complementing handles a pinned weight six or seven. The only possible route to nineteen rows is thus to mix weights four and five, or stay at a single middle weight.

## Exact middle-weight closure

Make the graph of the nine-bit words of weight four or five, joining precisely the pairs with both directed differences at least two. A coordinate permutation pins any chosen minimum-weight word to the initial segment of its length, leaving only two cases. The replay recursively grows cliques in the neighborhood of the pinned word. A greedy proper coloring of each remaining induced subgraph gives an admissible upper bound: no extension can use two vertices of one color. In reverse color order, the color of a candidate bounds the number of additional choices once all later candidates have been dropped. The two pinned cases together visit exactly 153,109 nodes and yield maximum 18.

At ten coordinates, the following 31 weight-five masks have pairwise intersection at most three (and therefore every directed difference has size at least two):

    31,964,930,913,842,865,812,790,713,677,666,752,604,614,595,555,466,412,395,372,345,488,327,307,227,213,206,185,182,122,109

The two lengths suffice because restriction to fewer rows preserves the property, and any bank of length less than nine can be padded to nine without changing differences. No claim is made that 31 is the absolute ten-coordinate capacity. The bound concerns the disjoint-tile compiler, not arbitrary wheel constructions or actual prime gaps.

This follows the [binary seam archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/binary-seam-syndrome-decoder.md) in separating available coordinates from verifiably distinct marked observations: for equal weights two directed witnesses are exactly Hamming distance four; for mixed weights retain both directed readings rather than just their sum.

```js
function solve(n,lo,hi){
const wt=new Uint8Array(1<<n);for(let i=1;i<wt.length;i++)wt[i]=wt[i>>1]+(i&1);
const v=Array.from(wt.keys()).filter(x=>lo<=wt[x]&&wt[x]<=hi);
const adj=v.map(x=>v.reduce((z,y,i)=>wt[x&~y]>=2&&wt[y&~x]>=2?z|(1n<<BigInt(i)):z,0n));
const idx=b=>b.toString(2).length-1;
let best=[],nodes=0;
function ex(P,S){
 nodes++;
 const order=[],C=[];
 for(let j=1;P;j++){
   let Q=P;
   while(Q){const b=Q&-Q,i=idx(b);order.push(i);C.push(j);P^=b;Q&=~(adj[i]|b);}
 }
 let p=order.reduce((a,i)=>a|1n<<BigInt(i),0n);
 for(let j=order.length-1;j>=0;j--){
   if(S.length+C[j]<=best.length)return;
   const i=order[j];S.push(i);
   const q=p&adj[i];if(q)ex(q,S);else if(S.length>best.length)best=S.slice();
   S.pop();p^=1n<<BigInt(i);
 }
}
for(let k=lo;k<=hi;k++){
 const i=v.indexOf((1<<k)-1);
 const mask=v.reduce((z,y,j)=>wt[y]>=k?z|1n<<BigInt(j):z,0n);
 ex(adj[i]&mask,[i]);
}
return [best.map(i=>v[i]),nodes];
}
const [bank,nodes]=solve(9,4,5);
if(bank.length!==18||nodes!==153109)throw Error(JSON.stringify({bank,nodes}));
const ten=[31,964,930,913,842,865,812,790,713,677,666,752,604,614,595,555,466,412,395,372,345,488,327,307,227,213,206,185,182,122,109];
const wt=x=>x.toString(2).replace(/0/g,"").length;
if(new Set(ten).size!==31||ten.some(x=>x>=1024||wt(x)!==5||ten.some(y=>x!==y&&wt(x&~y)<2)))throw Error("bank");
```
