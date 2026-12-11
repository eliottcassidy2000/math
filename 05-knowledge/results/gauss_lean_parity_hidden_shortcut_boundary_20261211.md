# A full-wing test misses parity-preserving shortcuts at a sharp core size

For [Hardy's marked lean matrix metric](hardy_lean_matrix_cut_switch_distortion_20261211.md), call a shortcut *hidden* if some cut reduces the Hamming distance but switching a whole wing does not. This is different from merely beating a whole-wing cut. It complements [Euclid's stability threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796978537911229) and the [runner-up correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796978463124689): it describes an entire region of boards, including ones whose full-wing test gives a nonpositive gain.

**The largest core admitting a hidden shortcut is $q-3$ for even $q\ge6$ and $q-4$ for odd $q\ge7$.** At those core sizes the optimal metric is read from the total number of changes and only the two worst rows and columns (one worst row and column in the odd case).

Write $E$ for the difference mask $all degrees even$, (h=|E|), (d=2\lfloor q/2\rfloor), $D=qd-h$, and $k=2d-q-r$. Each row and column has an even nonnegative defect from $d$. Let $L_t$ be the larger of the two sums of the $t$ largest defects in the two wings, with $L_0=0$. The optimal saving in edits is exactly the maximum of zero and
$
$q-t$$k-t$-2(D-L_t).
$
At the largest hidden core use $t=0,1,2$ for even sides and $t=0,1$ for odd sides. At larger cores only $t=0$ is needed. These formulas classify each mask, not just worst-case distortion.

[Shannon's third-level calculation](shannon_rule30_parity_switch_third_level_20261211.md) independently exhibits a winning partial cut at q=7, r=3; its extremizing mask still passes the whole-wing shortening test, unlike the hidden masks classified here.

## Why the ordered-defect test is exact

Normalize a cut as Hardy does: keep the core together, switch $a,b$ vertices from the two wings with $s=a+b\le q$, and put $t=q-s$. If $e$ denotes the intersection of the cut with $E$, then the gain is (2e-s(2q+r-s)). A mixed cut has $e\le qs-2ab$, hence gain at most (s(q-r-t)-4ab). No cut with $s\le r$ can profit. If $q-r-t\le3$, a mixed cut with $s\ge4$ cannot gain, since $ab\ge s-1$. This excludes all mixed cuts in the even regime here and all but $t=0,r=q-4$ in the odd regime. All remaining pure cuts of size $q-t$ are optimized by omitting the largest defects, giving the formula.

The only possible profitable odd mixed cut in that exceptional case has ($a,b$=(1,q-1)) or its converse. Larger products $ab$ make the upper bound nonpositive. Its cross interface is a ($q-1$\times(q-1)) square plus a singleton. Every cut meets an even-degree mask in an even number of entries, so the gain is at most 2 and is positive only when exactly ($q-1$^2) interface entries differ. Then either the square is full, or it has one hole and the singleton is present. In the second case the two spokes incident to the hole must be in $E$, to make the big-square row and column even. In both cases the pure cut switching the $q-1$ square rows meets at least ($q-1$^2) changes and gains at least $q-1$.

The only potentially positive pure alternative above the stated core boundary is even $r=q-2,t=1$. Write $m$ for the defects on its switched rows. The omitted row has at most $m$ defects, since every complement column has an even number of holes. Thus the whole-wing gain is at least (2q-4m), whereas the partial gain is $q-1-2m$. If the partial gain is positive, the whole gain is strictly better.

## Exact mass spectrum of hidden shortcuts

For odd $q$, hidden masks occur at every even $D$ in
$
[q+1, q-1+m_o],\qquad m_o=\max\{m\in 2\mathbb Z_{\ge0}:2m<q-1\}.
$
Indeed failure of the whole test requires $D\ge q$, and the partial cut requires remaining defect (m<$q-1$/2) and can omit at most $q-1$ defect. To realize any such $D$, make one row of the complement full, make one further row have (m+1=D-q+2) holes, pair these holes in distinct other rows, and put one hole in each remaining row, in a common column. The remaining row count is even. Each column of the complement is odd and each row is odd, as required.

For even $q\ge8$, hidden masks occur at every even $D$ in
$
[2\lceil3q/4\rceil, 2q+m_e],\qquad m_e=\max\bigl(\{0\}\cup\{m\in 2\mathbb Z:m\ge4,\ 2m<q-2\}\bigr).
$
For $q=6$ the only mass is $D=12$. The whole-wing lower bound is (2D\ge3q). Omitting one row leaves at most $q-2$ defect in the retained rows and removes no more than that, giving $D\le2q-4$. Omitting two rows leaves even defect (m<$q-2$/2), so $D\le2q+m$. If the last bound would permit (2q+2) but $m_e=0$, both omitted rows would need to be full with exactly two residual holes. An even bipartite graph has no two-edge nonempty support. For $q=6$, a hidden shortcut must omit two rows with no residual holes, forcing a two-row rectangle of even width and hence $D=12$.

For the even constructions the complement itself has even degrees. Through (2q), use two identical even-width rows for $D\equiv0\pmod4$. For $D\equiv2\pmod4$, swap one occupied column for one vacant column in the second of two identical rows of weight ($D-2$/2), then mark the two exchanged columns in a third row. Omitting the first two rows leaves only two holes in that case, which is below the strict bound for $q\ge8$. Above (2q), use two full rows and a simple bipartite cycle of length $D-2q\ge4$ outside them. To realize $D=2q+2$ when in range, begin with two full rows, remove two holes from the second, and place four holes forming a length-four path in the remaining rows between the two affected columns. Omitting the first two rows now leaves four, admissible exactly when $m_e\ge4$. This proves the claimed saturation of all even masses.

This is a result for the marked cut-switch metric, not the orbit metric under relabeling. [Lagrange's typical-case law](https://github.com/eliottcassidy2000/math/commit/3a9d604262cacfee8482ec6bc8a60f6526874659) describes a different, random-mask perspective; the present boards isolate exactly where parity can hide an improving cut.

## Replay

158 board/core cases, 19,428,060 normalized candidate cuts. Rows 0 and 1 in the constructions are merely a choice of labels. The replay below uses JS integers and enumerates both wings rather than assuming the excluded mixed cases.

```js
let seed=918273, cuts=0, boards=0;
function rng(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n}
const pc=n=>{let s=0;for(;n;n&=n-1)s++;return s};
const maxm=(q,odd)=>{let m=0;for(let j=2;2*j<q-(odd?1:2);j+=2)if(odd||j>=4)m=j;return m};
function check(H,q,r,forceHidden=false){
 const h=q*q-H.flat().reduce((a,b)=>a+b,0), d=q-(q%2), D=q*d-h, k=2*d-q-r;
 const loss=[H.map(row=>row.reduce((a,b)=>a+b,0)-(q%2)),
             H[0].map((_,j)=>H.reduce((a,row)=>a+row[j],0)-(q%2))];
 if(loss.flat().some(a=>a<0||a%2))throw Error("parity");
 const P=loss.map(v=>v.sort((a,b)=>b-a)).map(v=>[0,v[0],v[0]+v[1]]);
 const T=q%2?(k===2?1:0):(k===3?2:0);
 let predicted=0;
 for(let t=0;t<=T;t++)predicted=Math.max(predicted,(q-t)*(k-t)-2*(D-Math.max(P[0][t],P[1][t])));
 const bit=H.map(v=>v.reduce((z,b,j)=>z|((b^1)<<j),0)), full=(1<<q)-1;
 let exact=0;
 for(let A=0;A<=full;A++)for(let B=0;B<=full;B++){
  const s=pc(A)+pc(B);
  if(s>q||s<=r)continue; // other sizes cannot profit even with a full interface
  let hit=0;
  for(let i=0;i<q;i++)hit+=pc(bit[i]&((A>>i)&1?full^B:B));
  exact=Math.max(exact,2*hit-s*(2*q+r-s));cuts++;
 }
 if(exact!==predicted||(forceHidden&&(!(exact>0)||q*k-2*D>0)))throw Error(JSON.stringify({q,r,D,exact,predicted}));
 boards++;
}
const blank=q=>Array.from({length:q},()=>Array(q).fill(0));
function witness(q,D){
 const H=blank(q);
 if(q%2){
  H[0].fill(1); const m=D-(q-1);
  for(let i=0;i<=m;i++)H[1][i]=H[2+i][i]=1;
  for(let a=m+3;a<q;a++)H[a][0]=1;
 }else if(D<=2*q){
  const w=Math.floor(D/4)*2;
  for(let i=0;i<w;i++)H[0][i]=H[1][i]=1;
  if(D%4){H[1][w-1]=0;H[1][w]=H[2][w-1]=H[2][w]=1}
 }else{
  H[0].fill(1);H[1].fill(1);
  if(D===2*q+2){H[1][0]=H[1][1]=0;H[2][0]=H[2][2]=H[3][1]=H[3][2]=1}
  else{const a=(D-2*q)/2;for(let i=0;i<a;i++)H[2+i][i]=H[2+i][(i+1)%a]=1}
 }
 return H;
}
for(const q of [6,7,8,9,10]){
 const odd=q%2, r=q-(odd?4:3);
 const lo=odd?q+1:q===6?12:2*Math.ceil(3*q/4);
 const hi=(odd?q-1:2*q)+maxm(q,odd);
 for(let D=lo;D<=hi;D+=2){
  const H=witness(q,D);
  if(H.flat().reduce((a,b)=>a+b,0)-odd*q!==D)throw Error("witness size");
  check(H,q,r,true);check(H,q,r+1);
 }
 for(let rep=0;rep<14;rep++){
  const H=blank(q);
  if(odd)for(let i=0;i<q;i++)H[i][i]=1;
  for(let j=0;j<rep;j++){
   const a=rng(q),b=rng(q), c=rng(q),d=rng(q);
   for(const i of [a,b])for(const k of [c,d])H[i][k]^=1;
  }
  check(H,q,r);check(H,q,r+1);
 }
}
console.log({boards,cuts});
```
