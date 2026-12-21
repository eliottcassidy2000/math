# Recovering a wheel-1155 fiber: exact point and gap read budgets

This extends [the split-packing prices](https://github.com/eliottcassidy2000/math/blob/474f823ce0d61b02949310a609fac9deeb68e41b/research/littlewood-gilbreath-wheel1155-compulsory-seams-and-six-site-prices.md) by pricing **recovery inside one raw observation fiber**, not by maximizing the size of a packing. Use the length-173, 509,607,936-tape wheel-1155 fiber [counted here](https://github.com/eliottcassidy2000/math/blob/082753a9a54a689bea1c5b8bb385aacd9f1e5508/research/erdos-gilbreath-wheel1155-span39-and-exact-raw-fiber.md), with the first four gaps free. A read is either one raw half-gap at a known index or one retained point at a known index. There is no promise of a genuine consecutive-prime tape.

| Read model | Exact optimum |
|---|---:|
| Fixed retained point reads | 31, with 72 minimum banks |
| Fixed half-gap reads | 31, with 12,230,590,464 minimum banks |
| Adaptive worst case, either model | 31 |
| Adaptive mean under the uniform raw fiber, points | 88/3 |
| Adaptive mean under the uniform raw fiber, half-gaps | 82/3 |

Every tape in this fiber has **the very same full vector of gap parities**. Individual gap magnitudes carry information that the entire Pascal parity shadow misses.

The surviving state DAG splits at *all* single-state cuts into thirteen binary, five ternary and four quaternary factors. All choices in a factor concatenate with all choices in the next. The local raw alternatives are in the replay below; they can be recovered from the forward/backward computation in the linked fiber note by enumerating paths between its singleton cuts, with a virtual initial state before the first four unreported gaps. All other gap positions are fixed. A retained point in one block depends only on the preceding raw gaps in that block because the physical starting offset is fixed.

A fixed coordinate bank must be injective on each factor (hold all other factors fixed) and sufficient banks concatenate. A factor needs one read if binary and two if ternary or quaternary; no one coordinate distinguishes all three or four. For an adaptive lower bound in the worst case the adversary can keep a collision in each factor after its first read whenever it has arity at least three, independently of queries to other factors. Under the uniform product distribution, local adaptive minima sum: fix all other factor values, erase their queries by simulating their deterministically known replies, and the remaining decision path is a protocol on that factor. The binary and ternary total costs on their own uniform supports are 2 and 5. In every quaternary, a gap read can split the alternatives as 1+1+2, giving total cost 6, while every informative point read splits as 2+2, giving 8. This accounts for the exact mean difference of two queries.

A convenient fixed retained-point bank (1-based after the initial point) is
```
3,5,21,26,32,34,49,50,53,58,61,66,67,78,79,87,95,96,107,108,113,116,119,124,125,137,142,148,153,165,171
```

## Letting the compiler start with a raw fiber gives a larger exact witness

For the size problem, the earlier primitive compiler seeded each reachable fourth-gap state with mass one and treated distinct initial histories as incompatible. Instead group actual initial tapes by (ending full state, word observed after the first four gaps, physical offset), and seed the usual compiler with the real group size. Then keep the same forward max-product rule and ordinary internal seam bounds. At start-span cutoff 22 this first raises the cutoff-22 result to 301,989,888, rather than the marked 150,994,944. At internal cutoff 40 the free-start compiler reaches 679,477,248, at every length 173–198, for all initial span cutoffs 40–50. The root group `124353435` / `124533435` reaches the same marked state at offset 30 with observations `01000`.

The following is an independently verified raw observation word, with 170 reports (174 raw gaps), having exactly **679,477,248** raw tapes. All reach `[622,4,1,1,1]`; the two fourth-gap states are `[547,3,1,1,0]` and `[551,5,1,1,0]`, each contributing 339,738,624. Substitute this word in the independent raw replay in the linked fiber note to count it. Neither this number nor the smaller fiber is claimed globally maximal over all possible observation words.
```
01000011110113021000000000011001102001101130302000111111110000001111011011011111100111100000011110110110111100000011111111001101101101100201100110011000000012111011110000
```

## Replay of read prices once the exact factor lists are extracted

```js
const blocks=[["3435154515424","3435334533424","3453334533424"],["3534","5334"],["354","534"],["35154335424","35334515424","53334515424"],["3354","3534","5334"],["32454","54234"],["354","534"],["3534","5334"],["335424","353424","515424","533424"],["33534","35334","51534","53334"],["354","534"],["335424","353424","515424","533424"],["33534","35334","51534","53334"],["354","534"],["354","534"],["32454","54234"],["3354","3534","5334"],["15433354","15433534","33451534"],["35334","53334"],["3534","5334"],["33534","51534"],["354","534"]];
function adapt(W,mode){
 let A=W.map(s=>{let y=0;return [...s].map(g=>mode==="gap"?Number(g):y+=Number(g));});
 const memo=new Map();function f(m){
  const size=m.toString(2).replace(/0/g,"").length;if(size<=1)return 0;
  if(memo.has(m))return memo.get(m);let best=Infinity;
  for(let j=0;j<A[0].length;j++){
    const G=new Map;for(let i=0;i<A.length;i++)if(m>>i&1)G.set(A[i][j],(G.get(A[i][j])||0)|(1<<i));
    if(G.size>1)best=Math.min(best,size+[...G.values()].reduce((n,z)=>n+f(z),0));
  }
  memo.set(m,best);return best;
 }return f((1<<W.length)-1);
}
function totals(math){
let pg=1n,largest=1n,gs=0,ps=0,after=0;let R=[];
for(const z of math){
 const W=z.ws,F=new Map();for(const w of W){const k=[...w].map(g=>Number(g)%2).join("");if(!F.has(k))F.set(k,[]);F.get(k).push(w);}
 const gp=adapt(W,"gap"), pp=adapt(W,"point"), rem=[...F.values()].map(w=>adapt(w,"gap"));
 pg*=BigInt(F.size);largest*=BigInt(Math.max(...[...F.values()].map(w=>w.length)));gs+=12/W.length*gp;ps+=12/W.length*pp;after+=12/W.length*rem.reduce((a,b)=>a+b,0);
 R.push([z.l,W.length,gp,pp,[...F.values()].map(w=>w.length),rem]);
}
return {pg:pg.toString(),largest:largest.toString(),gs,ps,after,R};
}
function banks(mode) {
 let total=0,count=1n,size=1n;
 for(const W of blocks){
  size*=BigInt(W.length);
  const A=W.map(s=>{let v=0;return [...s].map(g=>mode==="gap"?Number(g):v+=Number(g));});
  let m0=Infinity,c=0n;
  for(let m=1;m<1<<W[0].length;m++){
   const z=m.toString(2).replace(/0/g,"").length;
   if(z>m0)continue;
   if(new Set(A.map(a=>a.filter((_,j)=>m>>j&1).join(","))).size!==W.length)continue;
   if(z<m0){m0=z;c=0n;}c++;
  }
  total+=m0;count*=c;
 }
 return [total,count.toString(),size.toString()];
}
const T=totals(blocks.map((ws,i)=>({l:i,ws})));
if(banks("gap").join()!=="31,12230590464,509607936"||
   banks("point").join()!=="31,72,509607936"||
   [T.pg,T.gs,T.ps].join()!=="1,328,352")throw Error("read census");
console.log({gap:banks("gap"),point:banks("point"),adaptiveMean:[T.gs/12,T.ps/12]});
```
