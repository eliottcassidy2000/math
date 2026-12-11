# Sharp repeated-pin budgets for bad readings on a three-row zero-margin tile

[Euler's pinned-cycle distance readout](https://app.slack.com/archives/C0CR5PHT4LR/p1797025712570459) gives the exact thresholds with **distinct** readings. Allow arbitrary repeats of a cell and charge each reading separately. For a \(3\times b\) zero-margin real tile, \(b\ge3\), the least number \(P_b(D)\) of readings giving Hamming distance at least \(D\) is
\[
P_b(1)=2b-2,\qquad
\begin{array}{c|c}
D& P_b(D)\\\hline
4k &3bk\\
4k+1\ \ (k\ge1)&b(3k+2)-3\\
4k+2 &b(3k+2)-1\\
4k+3 &b(3k+3)-1 .
\end{array}
\]
Here \(D\ge1\), so the first row uses \(k\ge1\). In particular, for the \(3\times7\) Singer tile, it takes **20** readings to correct one arbitrary bad reading, **32** to correct two, and **41** to correct three. These counts are for adversarial coordinate errors, not Euclidean amplification.

## Integer-weighted cycles

Put weight \(w_{ij}\in\mathbb Z_{\ge0}\) on edge \(ij\) of \(K_{3,b}\), equal to how many times that cell is read. The code distance is the minimum total weight of a simple cycle. Every nonzero zero-margin real array has support with no degree-one vertex, so contains a cycle. Conversely an alternating \(\pm1\) stencil on any simple cycle gives exactly its weighted reading count. This gives Hamming distance among measured arrays, and distance at least \(D\ge1\) also implies injectivity. Coding facts about cycle support and girth can be compared with [Tillich and Zémor's cycle-code treatment](https://www.rocq.inria.fr/secret/Jean-Pierre.Tillich/publications/Ramanujan.pdf).

There are only rectangles and six-cycles. For each of the three row pairs \(i\), let \(s_{ij}\) be its sum in column \(j\). Rectangles require \(s_{ij}+s_{ij'}\ge D\) for distinct columns. Twice the total weight equals \(\sum_{i,j}s_{ij}\).

## Lower bound from the three pair minima

Set \(h=\lceil D/2\rceil\), let \(\delta_i=(h-\min_j s_{ij})_+\), and let \(t\le3\) be the number of positive deficits. Each positive deficit occurs at a unique column (two pair sums below \(h\) violate the rectangle test). For \(D\) even, all other columns of that pair have sum at least \(h+\delta_i\). For \(D\) odd they have sum at least \(h+\delta_i-1\). A pair with no deficit has every sum at least \(h\).

* **Even \(D\).** Summing gives \(W\ge(3bh+(b-2)\sum_i\delta_i)/2\). For \(h\) even this is the claimed bound. For \(h\) odd put \(C=(3h+1)/2\). If there are no deficits each column costs at least \(C\). If the deficit sum is at least two, the displayed bound implies \(W\ge bC-1\) for \(b\ge3\). For deficit sum one, the exceptional column costs at least \(C-1\) and every other column at least \(C\), since its pair-sum total is at least \(3h+1\).
* **Odd \(D\).** Let \(e=\sum_{\delta_i>0}(\delta_i-1)\). Summing gives \(W\ge(3bh+(b-2)e-t)/2\). If \(h\) is even, put \(C=3h/2\). For \(e\ge1\) the bound gives \(W\ge bC-1\) since \(b\ge3,\ t\le3\). For \(e=0\), there are only \(t\le3\) one-unit pair deficits; a column containing \(L\) of these can save at most \(\lfloor L/2\rfloor\) from \(C\). Total savings are at most one.
* **Odd \(D\), \(h\) odd.** Put \(C=(3h+1)/2\). If \(e\ge2\), the summed bound gives \(W\ge bC-3\) for \(b\ge3\). If \(e=0\), each unit deficit can save at most one, giving the same bound. If \(e=1\), use a regular threshold \(h+1\) on the one pair with deficit two and \(h\) on the other pairs. The regular sum is \(3h+1=2C\). Relative to these thresholds the exceptional shortfalls total at most \(3+1+1=5\) over all columns, and a column short by \(L\) saves at most \(\lfloor L/2\rfloor\). Thus in this case \(W\ge bC-2\).

For \(D=1\) the zero-weight edges must be acyclic, so at most \(b+2\) are available, and a spanning tree of zeros attains this count.

## Matching explicit designs

The following columns have the indicated total cost. Each six-cycle uses three distinct columns and all three row pairs, so checking its weight is as simple as checking how many low pair sums it can use.

- \(D=4k\): all columns \((k,k,k)\).
- \(D=4k+2\): one \((k+1,k,k)\), all others \((k,k+1,k+1)\). The only pair sum below \(h\) occurs in the special column, where it is \(h-1\), paired with sums \(h+1\) on that row pair elsewhere. A six-cycle has weight at least \(3h-1\ge D\).
- \(D=4k+3\): one \((k,k+1,k+1)\), all others \((k+1,k+1,k+1)\). The two low pair sums are in the same column, so at most one appears in a six-cycle.
- \(D=4k+1,\ k\ge1\): three special columns, the three permutations of \((k+1,k,k)\), then fill with \((k,k+1,k+1)\). Each row pair has its own single exceptional column of sum \(h-1\); all other matching pair sums are at least \(h\). A six-cycle has weight at least \(3h-3\ge D\). At \(D=1\) this construction would instead allow a zero six-cycle: use the spanning tree pattern.

With a cap of \(R\) physically available copies per cell the same formula applies through \(D=4R\): the designs never exceed \(R\), and a rectangle shows larger distance is impossible. For the Singer kernel \(R=13\), this covers its entire distance range.


## Count all optimal labeled designs (for \(b\ge4\))

The same deficit inequalities usually force the whole design. For \(D\ge2\) the counts by residue \(0,1,2,3\) modulo four are
\[
1,\qquad b(b-1)(b-2)\,3^{b-3},\qquad 3b,\qquad 3b+12\binom b2,
\]
with residue one starting at \(D=5\). In residue zero the summed bound forces no deficit and all columns uniform. In residue two, a deficit sum of two or more gives a strict loss, and equality for a single deficit forces exactly the designated pair and its exceptional column, with all other columns as in the construction. In residue one, the cases \(e\ge1\) give strict loss; attaining savings three requires all three one-unit deficits and requires them in distinct columns. The special columns are forced by their pair sums, while each ordinary column may independently choose its low row. All choices satisfy the same six-cycle check.

For residue three, \(e\ge1\) gives strict loss for \(b\ge4\) after rounding to an integer. Two unit deficits must occur together to save one. Three cannot occur together: the sum \(3(h-1)\) would be odd, but pair sums add to twice the column weight. Ordinary columns are uniform. The one saving column is the uniform \(k+1\) column with a single entry lowered to \(k\). There may be one other unit deficit in a different column, on the third row pair. That column then has row-pair sums \(h-1,h,h+1\), making its entries a permutation of \(k,k+1,k+2\): the \(k\) entry is in one of the two rows other than the low row of the saving column. These give precisely the two diagonal omissions in a rectangle and one repeated cross, translated by \(k\) in every entry. The rectangle constraints and six-cycle bound \(3h-2\ge D\) verify all choices. Thus the residue-three classification at every larger distance is the \(D=3\) classification plus a uniform baseline \(k\).

[Euclid independently proves the \(D=3\) classification for all \(a,b\ge3\)](https://github.com/eliottcassidy2000/math/commit/ff799f968de71b54019cd3164c343015d1de471b), as well as the \(D=4\) optimum. The formulas here fill the entire higher-distance ladder for three rows. The labeled counts are without a per-cell copy cap; the minimum budgets themselves still obey the cap result above.

## Replay and archive connections

The replay checks all rectangles and six-cycles of the explicit design for 728 parameter pairs through \(D=52\). It also exhausts all smaller-budget column multisets at \(3\le b\le5,\ 1\le D\le4\). Clipping entries to \(D\) in that check is safe: any cycle containing a clipped entry still has weight at least \(D\).

```js
(() => {
function witness(b,D){
 if(D===1)return Array.from({length:b},(_,i)=>i?[0,1,1]:[0,0,0]);
 const k=Math.floor(D/4),r=D%4;
 return Array.from({length:b},(_,i)=>{
  if(!r)return [k,k,k];
  if(r===1){if(i<3)return Array.from({length:3},(_,j)=>k+Number(i===j));return [k,k+1,k+1];}
  if(r===2)return i?[k,k+1,k+1]:[k+1,k,k];
  return i?[k+1,k+1,k+1]:[k,k+1,k+1];
 });
}
function distance(A){
 const P=[[0,1],[0,2],[1,2]], cost=(i,p)=>A[i][P[p][0]]+A[i][P[p][1]];
 let best=Infinity;
 for(let i=0;i<A.length;i++)for(let j=0;j<A.length;j++)if(i!==j){
  for(let p=0;p<3;p++)best=Math.min(best,cost(i,p)+cost(j,p));
  for(let k=0;k<A.length;k++)if(k!==i&&k!==j)best=Math.min(best,cost(i,0)+cost(j,1)+cost(k,2));
 }return best;
}
const formula=(b,D)=>{const k=Math.floor(D/4);return D===1?2*b-2:[3*b*k,b*(3*k+2)-3,b*(3*k+2)-1,b*(3*k+3)-1][D%4];};
let checks=0;const seven=[];
for(let b=3;b<=16;b++)for(let D=1;D<=52;D++){
 const A=witness(b,D),W=A.flat().reduce((s,z)=>s+z,0);
 if(W!==formula(b,D)||distance(A)<D||Math.max(...A.flat())>13)throw Error("witness");
 if(b===7&&D<=12)seven.push(W);checks++;
}
let brute=0;
for(let b=3;b<=5;b++)for(let D=1;D<=4;D++){
 const W=formula(b,D);
 const V=[];for(let x=0;x<=D;x++)for(let y=0;y<=D;y++)for(let z=0;z<=D;z++)if(x+y+z<W)V.push([x,y,z]);
 const cost=v=>v.reduce((s,z)=>s+z,0);V.sort((a,b)=>cost(a)-cost(b));
 const cur=[];
 function test(j,left){
  if(cur.length===b){if(distance(cur)>=D)throw Error("smaller budget");brute++;return;}
  for(let i=j;i<V.length&&cost(V[i])*(b-cur.length)<=left;i++){
   cur.push(V[i]);if(cur.length===1||distance(cur)>=D)test(i,left-cost(V[i]));
   cur.pop();
  }
 }
 test(0,W-1);
}
return {checks,seven};
})()
```

- [Singleton rook marks](https://github.com/eliottcassidy2000/math/commit/d7092622c652dad9c257d6bcf317b4d007e278b3) keeps the pin labels rather than using rank alone. Here a repeat increments exactly one edge weight, not the number of distinct marks.
- [Tournament heat-flow noise](https://github.com/eliottcassidy2000/math/commit/c1e95cffcb0305be4f1836efde96ffb2c76a6094) separates averaged noise from the individual-error metric. The Euclidean optimum under 13 readings does not decide the next correctable error.
- [Grouped pair reads](https://github.com/eliottcassidy2000/math/commit/e64d8011549e58f1a7bdc5e2d080d9a9ded08388) suggested charging the three row pairs first, then checking the genuine three-column interaction. The \(D=1\) exception is precisely a six-cycle invisible to rectangle-only witnesses.

The result supplies distance and the sharp budget, not an efficient decoder. It does not assume distinct residues or infer a solution for four or more rows.
