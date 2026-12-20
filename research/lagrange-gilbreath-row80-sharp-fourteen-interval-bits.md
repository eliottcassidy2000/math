# Fourteen interval bits are necessary and sufficient at Gilbreath row 80

**FINITE-EXACT.** On the first 262,144 half-gaps from 3, use the standard bands and parities and the full odd wheel through 47. To certify the **actual exact integer row 80**, fourteen yes/no interval subtotal queries modulo 3 suffice. Thirteen do not suffice even with adaptive exact interval totals. No extra prime tests, exact gap reports or endpoint are supplied. In contrast the [raw instrument needs 23 reads](https://github.com/eliottcassidy2000/math/blob/7b6a9c5b8febd6dab446687de0372ace531ddcf0/research/heraclitus-gilbreath-wheel47-exact-read-deadline-and-erasure-staircase.md).

## Upper bound: signed endpoints

Keep the independent groups of legal excursions in the [wheel frontier replay](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md). Let the shift at cut j be the candidate subtotal minus the true subtotal on [0,j), divided by 2. The bands make this an integer. Across **all** options in each relevant group, all fourteen selected negative cuts have shifts in {0,−1}, and the eleven positive cuts have shifts in {0,1}. Every local choice still changing row 80 moves at least one named cut. An interval between opposite signs agrees with the true residue modulo 3 only when both cuts are unchanged. Every named cut is used by pairing the negatives with the positives cyclically. The pair at 225965 and the pair at 225970 catch the [eight-gap obstruction](https://github.com/eliottcassidy2000/math/blob/8894203d7b67ef97c74e0b7241e99ce5c4c77160/research/hadamard-gilbreath-wheel47-higher-order-obstruction-lifetimes.md); its large raw support is not a large interval budget.

Zero-based half-open intervals and their expected residues:
```
[31554,104065) : 1
[99445,104077) : 1
[100985,126171) : 1
[104073,149687) : 1
[141332,157674) : 1
[149679,161445) : 1
[152542,163628) : 1
[161438,225278) : 1
[189715,225965) : 1
[202317,225970) : 1
[224659,235563) : 1
[104065,235564) : 2
[104077,235590) : 2
[126171,256419) : 2
```

## Lower bound: each same-sign packet must reach a neutral cut

The replay identifies fourteen bad packets. Their cut supports are pairwise disjoint, and every nonzero shift in their supports is −1. Every nonempty union of these packets is legal and bad: inside a group this is explicitly verified (at most two packets in any one group); between groups it follows from the independent frontier factorization and absence of cancellation across groups. Thus any subset can assign its packet-cut shifts to −1, leaving all other shifts zero.

Take the interval queries along the honest answer path of a candidate algorithm. Collapse all cuts outside the fourteen packets to a single neutral vertex, and each packet's support to its own vertex. Every exact interval sum checks equality of the signed shifts at its endpoints. If any connected component misses the neutral vertex, turn on all its packets. That legal bad tape answers every interval exactly as the reference, including under feedback. So the fifteen-vertex graph must be connected; at least fourteen interval edges are needed. A disjoint witness count alone would only give seven.

## Replay

Run the pinned frontier note's JS with `if(lastLife>112)late.push` replaced by `if(lastLife>0)late.push`, then replace everything below `const v=certify(...)` by the following, retaining that call. The record must contain all 110,284 nonempty options, not only the bad ones; otherwise the one-sided upper-bound labels may be false.

```js
const neg=[31554,99445,100985,104073,141332,149679,152542,161438,189715,202317,224659,235564,235590,256419],pos=[104065,104077,126171,149687,157674,161445,163628,225278,225965,225970,235563];
const W=[[751,[31553,31554]],[2423,[99444,99445]],[2456,[100984,100985]],[2532,[104072,104073]],[3449,[141331,141332]],[3667,[149678,149679]],[3740,[152541,152542,152547,152548]],[3972,[161437,161438]],[4652,[189714,189715]],[4946,[202316,202317]],[5491,[224658,224659]],[5732,[235563,235564]],[5732,[235589,235590]],[6239,[256418,256419]]];
const groups=new Map();
for(const [g,t,E] of v.late){if(!groups.has(g))groups.set(g,[]);groups.get(g).push([t,E]);}
const H=(E,j)=>E.reduce((s,i)=>s+(i<j?v.d[i]/2:0),0);
const uniqueCuts=new Set();
for(const [g,EE] of groups){
 const w=W.filter(q=>q[0]===g).map(q=>q[1]);
 for(let b=1;b<(1<<w.length);b++){
   const E=w.filter((_,i)=>(b>>i)&1).flat().sort((a,b)=>a-b);
   if(!EE.some(([t,F])=>t>80&&String(F)===String(E)))throw Error("packet combination");
 }
 for(const E of w)for(let j=E[0]+1;j<=E.at(-1);j++){
   const k=H(E,j);
   if(k&&((k!==-1)||uniqueCuts.has(j)))throw Error("packet cut sign or overlap");
   if(k)uniqueCuts.add(j);
 }
 for(const [t,E] of EE){
   if(neg.some(j=>![0,-1].includes(H(E,j)))||pos.some(j=>![0,1].includes(H(E,j))))
      throw Error("wrong side");
   if(t>80&&![...neg,...pos].some(j=>H(E,j)!==0))throw Error("unhit bad option");
 }
}
const expected=[[31554,104065,1],[99445,104077,1],[100985,126171,1],[104073,149687,1],[141332,157674,1],[149679,161445,1],[152542,163628,1],[161438,225278,1],[189715,225965,1],[202317,225970,1],[224659,235563,1],[104065,235564,2],[104077,235590,2],[126171,256419,2]];
const results=neg.map((a,k)=>[a,pos[k%pos.length]].sort((x,y)=>x-y))
   .map(([a,b])=>[a,b,(p[b+1]-p[a+1])/2%3]);
if(v.late.length!==110284||W.length!==14||String(results)!==String(expected))throw Error("bank");
```
