# Fifteen fixed two-edge XORs handle a wrong return and an erasure

For the 10 Hamilton paths on the 25-site square-sum graph, query the XOR of at most two distinct named edge-presence bits. Each physical edge may be touched at most twice, and the queries are all distinct. One wrong returned bit and one known erasure require distance four, not distance three. **Exactly 15 fixed queries suffice and are necessary.** The same bank is optimal for three known erasures. The model is corruption of the returned answers, not corruption of an underlying edge label before the queries.

## Lower bound

The [prior fan-out census](https://github.com/eliottcassidy2000/abstract-structures/blob/b037dee98a935cf73d8a27e28827465b0afcdb9a/abstract-concepts/first25-square-sum-local-xor-physical-edge-fanout.md) identifies eight pairs of paths differing on just two physical edges. For a pair differing on {a,b}, only a query touching exactly one of a,b can distinguish it. At fan-out two there are at most four such queries. Achieving distance four forces both edges to be touched twice, and never together. The union of the eight pairs has 15 physical edges. So at least 30 physical touches are compulsory, and at most two are available per query. The lower bound is therefore 15.

## Matching upper bound

Put the 15 forced edge names on the following auxiliary cycle and query XOR on every consecutive pair, closing the cycle:

    2-14, 3-13, 1-3, 3-6, 4-5, 1-8, 3-22, 7-9, 6-10, 4-12, 13-23, 5-11, 2-7, 11-14, 12-13

The cycle order is a wiring of physical edge bits, not a vertex cycle in the square-sum graph. The distance for a pair of paths is the number of cut edges of this wiring that leave their differing coordinates. Among the 45 pairs the exact distance histogram is 4:14, 6:10, 8:14, 10:4, 12:3.

## Adaptive impossibility beyond this fault envelope

The [earlier adaptive result](./heraclitus-first25-adaptive-physical-edge-touch-budgets.md) gave sharp individual budgets for one erasure and one wrong bit. With cap two, choose any physical distance-two pair. On a common adversarial branch there can be at most four answers where the two true responses disagree. If the allowed error and erasure budgets satisfy 2e+s≥4, erase the first s disagreements as needed, and split the remaining disagreements between the two hypotheses to spend at most e lies on each. This works regardless of feedback, as every disagreement must touch one of the same two edges. Thus 2e+s≤3 is the exact **feasibility** envelope at cap two, completed by the same cycle bank, but this does not assert that 15 **adaptive** queries are necessary.

## Independent replay

```js
const A=Array.from({length:26},()=>[]), E=[];
for(let b=2;b<=25;b++)for(let a=1;a<b;a++)
 if(Number.isInteger(Math.sqrt(a+b))){
   const j=E.length;E.push(a+"-"+b);A[a].push([b,j]);A[b].push([a,j]);
 }
const P=[];
function dfs(x,V,M,n){
 if(n===25){P.push(M);return;}
 for(const [y,j] of A[x])if(!(V&(1<<y)))
   dfs(y,V|(1<<y),M|(1n<<BigInt(j)),n+1);
}
dfs(18,1<<18,0n,1); // 18 is a degree-one vertex
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const cyc=["2-14","3-13","1-3","3-6","4-5","1-8","3-22","7-9","6-10","4-12","13-23","5-11","2-7","11-14","12-13"].map(s=>E.indexOf(s));
const Q=cyc.map((a,i)=>(1n<<BigInt(a))|(1n<<BigInt(cyc[(i+1)%cyc.length])));
let forced=0n, pairs=0, h={};
for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){
 const D=P[i]^P[j];
 if(pc(D)===2){pairs++;forced|=D;}
 const k=Q.filter(q=>pc(q&D)===1).length;h[k]=(h[k]??0)+1;
}
if(P.length!==10||pairs!==8||pc(forced)!==15||
 cyc.some(i=>!(forced&(1n<<BigInt(i))))||
 new Set(cyc).size!==15||
 JSON.stringify(h)!==JSON.stringify({4:14,6:10,8:14,10:4,12:3}))
 throw Error("joint fault certificate");
```
