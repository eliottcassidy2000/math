# Darby’s two-flank obstruction is a shift graph, with an exact finite word budget

2026-12-12. This refines [the two-complete-flank obstruction](https://github.com/eliottcassidy2000/math/blob/b0d50bb079d65afe67f88d8436e433534e783e72/research/erdos592-darby-both-flanks-palette-obstruction.md). Only the explicit symmetric-flank triangle family on the abstract marked-word host is considered. In particular, our matching finite-budget coloring need not color any other triangle family.

## Exact cutoff

Write $E(s,k)=(u^k,u^s t u^s,u^k)$ for the three interior marked runs, and identify it with the ordered pair $(s,s+k)$. In the existing schedule with $0\le q<p<r$ and $k=r-p$, the long edge has type $(p,r)$, and both short edges have type $(q,p)$. These types must get different colors, and that is the *only* restriction from this triangle. Counting in the word gives $2k+4p$ unmarked positions, thirteen box positions and two triangle positions, for length $2$p+r$+15$. Thus a length budget $L$ imposes exactly the shift conflicts
$
(q,p)\sim(p,r)\quad(0\le q<p<r,\ p+r\le M),\qquad M=\lfloor(L-15)/2\rfloor .
$

For $L\ge21$, put $s=\lfloor(M-1)/2\rfloor$. **Exactly $\lceil\log_2$s+2$\rceil$ colors are necessary and sufficient** for these conflicts. For $L<21$ there is not yet a conflict. Equivalently the first budget that defeats any palette with $b\ge1$ colors is **$2^{b+2}+13$**: budgets 21, 29, 45, 77, 141 for $b=1,2,3,4,5$.

*Lower bound.* Labels $0,\ldots,s+1$ give the complete shift graph on $s+2$ ordered labels, since the largest possible sum $p+r$ is $2s+1\le M$. For a proper coloring, let $A_i$ be the set of colors on pairs $(i,j)$ with $j>i$ in this subgraph. For $i<j$, the color on $(i,j)$ belongs to $A_i\setminus A_j$, including when $A_j=\varnothing$. These sets distinguish all $s+2$ labels using $b$ bits. This is the classical [shift-graph lower bound](https://workshop.tcs.uj.edu.pl/posets2011/archive/attachements/Papers/105-CPC-WTTandPW.pdf).

*Upper bound.* Set $f(i)=\min(i,s+1)$. Any conflict has $p\le s$ so $f(q)<f$p$<f(r)$. Color a pair by the most significant differing binary digit of its two clipped labels; color equal clipped labels arbitrarily, since those pairs do not participate in any conflict. For three strictly increasing labels, the same digit cannot be the highest change twice: at that digit the middle label would have to be both 1 and 0. This proves sufficiency on the entire budget graph, including pairs extending beyond the complete subgraph.

## Matrix and recursive readings

The conflict graph is the symmetrized directed line graph of the transitive tournament on the ordered labels, with a threshold on the last two labels of each directed two-step path. At a middle label $p$, the nonreflexive conflicts are one rectangular all-ones block: $p$ choices on the incoming side and $M-2p$ on the outgoing side. Each conflict has a unique seam. The exact number is (sum_{p=1}^{s}p$M-2p$): at $M=2j$ it is $j(j-1)(j+1)/3$; at $M=2j+1$ it is $j(j+1)(2j+1)/6$. This counts conflicts, not distinct colors or ordinary tournament isomorphism classes. The binary coloring is also recursive: divide the clipped label interval at its highest binary split, use a new color on crossing pairs, and reuse the lower colors on both child intervals. Distinct layer counts alone would not encode the seam incidences.

The first two-color obstruction is a literal pentagon on five labels, with pair vertices $01,12,23,34,13$ in cyclic order. Every conflict in this pentagon has $p+r\le7$; no shorter budget can force an odd cycle because the two-color construction still applies. At three labels the only conflict in the complete shift graph is $01\sim12$. The 3-to-5 transition here is from one seam to an odd cycle in the graph of pair types, not an identification with a Moore graph.

The sharp bound is for the displayed schedules, not for all possible completions of the three interior runs. Shorter realizations of the same conflicts, or new conflicts, may exist outside this family. The exact remaining transfer question is which of the shift-graph seams survive Darby’s actual ordinal-prefix constraints.

## Replay

```js
const assert=(x)=>{if(!x)throw Error("check failed")};
const B=(x,n,t="u")=>Array.from({length:n},()=>[x,t]);
const E=(s,k)=>["u".repeat(k),"u".repeat(s)+"t"+"u".repeat(s),"u".repeat(k)].join("|");
function word(p,q,k){
  const d=p-q,a=(n,t)=>B("A",n,t),b=(n,t)=>B("B",n,t),c=()=>B("C",1,"b");
  return [...a(1,"b"),...b(1,"b"),...a(k),...b(1,"b"),
    ...c(),...b(d),...c(),...b(q),...b(1,"t"),...b(q),...c(),...b(d),...c(),
    ...a(d),...c(),...a(q),...a(1,"t"),...a(q),...c(),...a(d),...c(),
    ...b(1,"b"),...a(k),...b(1,"b"),...a(1,"b")];
}
function read(w,a,b){
  const v=[];
  for(const [x,t] of w)if(x===a||x===b){
    if(v.at(-1)?.[0]!==x)v.push([x,""]);
    v.at(-1)[1]+=t;
  }
  assert(v.map(z=>z[0]).join("")===(a+b).repeat(4)+a);
  for(const j of [0,1,3,5,7,8])assert(v[j][1].includes("b"));
  return [v[2][1],v[4][1],v[6][1]].join("|");
}
let words=0,graphs=0;
for(let r=2;r<=32;r++)for(let p=1;p<r;p++)for(let q=0;q<p;q++){
  const w=word(p,q,r-p);
  assert(w.length===2*(p+r)+15);
  assert(read(w,"A","B")===E(p,r-p)&&read(w,"A","C")===E(q,p-q)&&read(w,"B","C")===E(q,p-q));
  words++;
}
for(let M=3;M<=128;M++){
  const s=Math.floor((M-1)/2),k=Math.floor(M/2), f=i=>Math.min(i,s+1);
  const color=(i,j)=>Math.floor(Math.log2(f(i)^f(j)));
  const C=Math.ceil(Math.log2(s+2));
  let n=0;
  for(let p=1;p<=s;p++)for(let r=p+1;r<=M-p;r++)for(let q=0;q<p;q++){
    const x=color(q,p),y=color(p,r);
    assert(x>=0&&x<C&&y>=0&&y<C&&x!==y);
    n++;
  }
  assert(2*s+1<=M);
  assert(n===(M%2?k*(k+1)*(2*k+1)/6:k*(k-1)*(k+1)/3));
  graphs++;
}
console.log({words,graphs});
```
