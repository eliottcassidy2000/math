# Erdős #7: a Pareto frontier for bare repeating cofactors and original moduli

2026-12-10. [Shannon's block/single purchase relaxation](https://app.slack.com/archives/C0CR5PHT4LR/p1796921914110949) minimizes the number of original moduli after the [pure-prime debt screen](https://github.com/eliottcassidy2000/math/commit/486257262633b20c0a36ea1acfb97255cc43e1b5). Its block variable also reads a distinct quantity: every sibling block purchase consumes one **bare** original modulus at a cofactor that repeats. Retaining that coordinate gives a finite tradeoff, not just one minimum.

Let a repeating cofactor be one that contributes a genuine extra on some live depth-two ternary leaf. Count the distinct original moduli of these cofactors, and separately count the bare ones among them (original modulus \(q\), rather than \(3q\) or \(9q\)). If there are at most 100 original repeating moduli, the following minima on the number of bare repeating cofactors are necessary:

| live leaves | unrestricted | bare 5 absent | bare 7 absent | neither bare 5 nor bare 7 |
|---:|---:|---:|---:|---:|
| 5 | 2 | 8 | 4 | 10 |
| 6 | 7 | 14 | 10 | 17 |
| 8 | 18 | 28 | 22 | 32 |
| 9 | 24 | 36 | 28 | 46 |

For example with nine live leaves, omitting bare 5 and 7 already forces at least 99 repeating original moduli by the previous scalar minimum; even allowing 100 requires at least 46 bare repeating cofactors. These are lower bounds in the relaxation, not realizability or a proof of Erdős #7.

## Why the new budget is faithful to the labels

An arbitrary \(3\)-free projected cofactor \(q\) has at most three original moduli, \(q,3q,9q\). If it creates an extra across an entire sibling block, that requires the bare modulus \(q\) together with \(3q\); otherwise its repeat contribution is supported on a single leaf. A block plus a single can be bought by the three originals. For a fixed 5/7 placement, subtract their actual extra activations from the local debt, and charge their original repeating moduli and their bare repeating indicators separately. This leaves independent abstract purchases at all other cofactors. A block purchase uses one bare repeating cofactor; a single purchased alone does not require a bare one (the depth-1 and depth-2 originals suffice in the relaxation). Pairing a block with a single costs three originals instead of four and consumes no extra bare one. Hence for \(B\) blocks and \(S\) singles the least possible cost in the relaxed ledger is
\[
                   2B+2S-\min(B,S).
\]
If the total bare budget is \(M\), one must have \(B\le M-M_{\{5,7\}}\). Using a bare original for a single-only cofactor cannot improve that cost.

Within a sibling block and a specified number \(t\) of abstract block purchases, remaining single demand is the sum of \((d_i-t)_+\) over its leaves. A min-plus convolution across sibling blocks gives its minimum \(S\) at each \(B\). One never needs \(t\) larger than the maximum local debt in its block. The exact replay enumerates the depth-zero label, depth-one block, depth-two leaf, and all equality/absence patterns for 5 and 7; it tracks whether a prime is bare, is repeating, and how many of its original moduli need to be charged. It recovers the four unrestricted scalar minima \(44,48,72,76\) and the neither-bare minima \(60,63,96,99\) before testing the one hundred-modulus slice.

### Exact replay

```js

const base=[[14,13,12],[11,11,10],[7,7,7]];
const ext=x=>Math.max(0,x-1);
const debt=(ka,kb)=>{let a=ext(ka),b=ext(kb);if(!ka&&!kb)return 18;if(!ka)return [17,16,14][b];if(!kb)return [15,12,8][a];return base[a][b];};
function states(shape){
 const block=shape.flatMap((n,j)=>Array(n).fill(j)),I=block.map((_,i)=>i),D=new Map;
 for(let k=-1;k<shape.length;k++)for(let l=-1;l<block.length;l++)
 for(let a=-1;a<=2;a++)for(let b=-1;b<=2;b++)for(let c=-1;c<=2;c++){
 if((k===-1)!==(b===-1)||(l===-1)!==(c===-1))continue;
 const row=I.map(i=>new Set([a,...(block[i]===k?[b]:[]),...(i===l?[c]:[])].filter(z=>z>=0)).size);
 const bare=a>=0,repeat=row.some(x=>x>=2),cost=repeat?Number(bare)+Number(b>=0)+Number(c>=0):0,
  use=Number(bare&&repeat),key=+bare+":"+row.join("")+":"+use;
 if(!D.has(key)||D.get(key).cost>cost)D.set(key,{bare,row,cost,use});
 }return [...D.values()];
}
function census(shape){
 const V=states(shape), caps=Array.from({length:150},(_,i)=>i).concat(Infinity);
 const ans=Array.from({length:4},()=>caps.map(()=>Infinity));
 for(const a of V)for(const b of V){
 let D=a.row.map((x,i)=>debt(x,b.row[i])-ext(x)-ext(b.row[i]));
 let P=[0],i=0;
 for(let r of shape){
   let H=D.slice(i,i+r);i+=r;
   const vals=Array.from({length:1+Math.max(...H)},(_,t)=>H.reduce((s,h)=>s+Math.max(0,h-t),0));
   let Q=Array(P.length+vals.length-1).fill(Infinity);
   for(let s=0;s<P.length;s++)for(let t=0;t<vals.length;t++)Q[s+t]=Math.min(Q[s+t],P[s]+vals[t]);
   P=Q;
 }
 let best=caps.map(()=>Infinity), use=a.use+b.use, kcost=a.cost+b.cost;
 for(let B=0;B<P.length;B++){let S=P[B],v=kcost+2*B+2*S-Math.min(B,S);
  caps.forEach((cap,c)=>{if(B+use<=cap)best[c]=Math.min(best[c],v);});}
 for(let j=0;j<4;j++){
   if((j&1)&&a.bare||(j&2)&&b.bare)continue;
   caps.forEach((_,c)=>ans[j][c]=Math.min(ans[j][c],best[c]));
 }
 }return ans;
}

const expected=[[2,8,4,10],[7,14,10,17],[18,28,22,32],[24,36,28,46]];
for(const [i,s] of [[3,2],[3,3],[3,3,2],[3,3,3]].entries()){
 const x=census(s), first=x.map(row=>row.findIndex(v=>v<=100));
 if(JSON.stringify(first)!==JSON.stringify(expected[i]))throw Error(first);
 console.log(s,first,x.map(row=>row.at(-1)));
}
```

## Updated frontier from the five-marked-prime activation screen

[Gauss's stronger five-marked-prime table](https://github.com/eliottcassidy2000/math/commit/87c0893f67a59a178ba58a8444a2fae871753d22) raises the activation floors. One can convert these directly to a stronger original-modulus bound by distinguishing purchases in a short two-leaf sibling block. Let \(D\) be the new total activation floor, and \(T\) a separate floor on the short block (zero when there is no short block). If \(P\) of the \(B\) block purchases go to the short block, then
\[
  S\ge\max(0,D-3B+P,T-2P).
\]
Each full block counts at most three activations, each short block at most two, and each single one. On a short block, the minimum local entries of the five-marked-prime table, allowing both pure labels to be present and all late marks to have multiplicity two independently, are
\[
 \begin{pmatrix}14&13&12\\11&11&10\\7&7&7\end{pmatrix}.
\]
At most one of its two leaves may double at 5, and if bare 5 is absent at most one may repeat at 5 at all. The analogous statement holds for 7. Empty axes can only make the local requirement higher by the missing-axis screen. Minimizing the sum of these two entries under those restrictions gives \(T=17,23,18,24\) in the same four columns below. For example in the neither-bare column the two repetitions can be on different leaves, costing \(11+13\), or on the same leaf, costing \(11+14\); configurations with fewer repetitions cost at least as much.

Minimize \(2B+2S-\min(B,S)\) with \(0\le P\le B\) and this lower bound on \(S\), optimizing the bare budget at the same time. This yields the following stronger pair of bounds. Each entry is **(minimum repeating originals, minimum bare repeating cofactors if there are at most 100 originals)**. A dash means that even 100 originals are impossible in the relaxation.

| live leaves | unrestricted | bare 5 absent | bare 7 absent | neither bare |
|---:|---:|---:|---:|---:|
| 5 | (47,5) | (62,13) | (50,7) | (64,14) |
| 6 | (52,12) | (68,21) | (56,14) | (70,22) |
| 8 | (83,27) | (104,–) | (90,31) | (106,–) |
| 9 | (90,35) | (110,–) | (98,47) | (112,–) |

This calculation charges 5 and 7 in the generic purchase ledger rather than retaining their exact placements; unlike the preceding census it is driven by the stronger activation floors. The short-block condition is essential to obtain, for instance, 83 rather than 78 in the unrestricted eight-leaf column. The finite optimization is reproduced by the following pseudocode (one may stop at \(B=D\), which already bounds useful block purchases):

```js

const totals=[[61,81,66,84],[78,102,84,105],[116,144,126,147],[135,165,147,168]];
const short=[17,23,18,24];
for(let i=0;i<4;i++)for(let j=0;j<4;j++){
 let D=totals[i][j], T=i%2===0?short[j]:0, cost=Infinity, bare=Infinity;
 for(let B=0;B<=D;B++)for(let P=0;P<=(T?B:0);P++){
  let S=Math.max(0,D-3*B+P,T-2*P), N=2*B+2*S-Math.min(B,S);
  cost=Math.min(cost,N);if(N<=100)bare=Math.min(bare,B);
 }
 console.log(i,j,cost,bare);
}
```
