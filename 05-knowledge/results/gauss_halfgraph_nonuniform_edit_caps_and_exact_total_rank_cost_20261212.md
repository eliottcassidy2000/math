# Exact nonuniform edit budgets for the tournament half-graph

2026-12-12. Extension of [Shannon's fixed-budget staircase theorem](https://github.com/eliottcassidy2000/math/blob/1d5ef359aa7d61aea2c96c27a310583f89cd5f63/05-knowledge/results/shannon_erdos592_ultrafilter_wing_halfgraph_exact_rigidity_20261212.md). This measures repairs on the actual staircase that a noncommuting pair of wing limits would force. It does not identify such wings on Darby's host or decide Erdős #592.

## The exact row-cap law

Let row i of a rectangular matrix be the nonzero scalar c_i times the indicator of columns from a_i through m, with positions numbered 0 through m−1. The threshold a_i=m is the zero row. Let row i permit d_i arbitrary entry changes, where d_i is a nonnegative integer. Then, **over every field**, minimum rank equals the maximum number of pairwise disjoint intervals among [a_i−d_i,a_i+d_i] that do not contain the free terminal mark m. Equivalently, discard the intervals containing m, then greedily stab the others at the earliest available right end. The resulting rank can be attained by a staircase with rescaled rows, not just an arbitrary matrix.

For the upper bound, an anchor at threshold t costs a row exactly |a_i−t| changes; all rows using a common anchor are multiples of one step row. The terminal anchor is free in rank. Greedy stabbing is optimal: when a new point is needed, the interval triggering it is disjoint from all previous triggering intervals, in increasing order of right endpoint.

For the lower bound, take any such pairwise disjoint family and suppose a nonzero linear combination of its repaired rows vanishes. Drop rows with zero coefficients, and order the rest by threshold. In the original combination, each consecutive run of columns between selected thresholds has constant value, and the last run reaches the terminal mark. At a selected threshold the value jumps by its row coefficient times c_i, which is nonzero. Thus every selected threshold touches a nonzero run. An internal nonzero run has length strictly greater than the sum of the budgets at its two ends, by disjointness; a nonzero terminal run has length strictly greater than the budget at its start. Summing disjoint nonzero runs therefore gives support strictly larger than the total budget of the rows in the combination. Replacement entries cannot cancel that much support. The repaired rows are independent.

## Weighted total changes: exact in spite of the indivisible columns

Give column j any real weight w_j≥0, and charge w_j for changing one of its entries. Let x(a) be the sum of the weights of columns strictly before a, and P=x(m). The same independence proof works with **real** intervals [x(a_i)−e_i,x(a_i)+e_i] for any repaired matrix whose row i spent e_i: it simply counts support by weight. Thus if rank≤r, there are r real anchors, plus P, whose distances to the row threshold positions are at most the respective e_i. Clamp centers to [0,P] if needed. This lower-bounds the total spend by the one-dimensional r-median cost with a free terminal center:
```
min  Σ_i min(|x(a_i)−P|, min_{1≤j≤r}|x(a_i)−t_j|).
```
This lower bound is attained: assign each row to a nearest anchor, and move each nonterminal anchor to a median of its assigned threshold positions. This does not increase the cost, and the new centers are available step rows. This works equally with additional nonnegative weights on complete rows by using weighted medians.

The real-interval argument should not be mistaken for an exact discrete step-anchor fit for *weighted individual* row budgets. For column weights (2,3,2,1), take two unit step rows with thresholds 0,3 and budgets 3,4 respectively. Changing the middle entry in the left row and the two weight-2 entries in the right row gives both rows (1,0,1,1) and rank one. No single step row fits both budgets: their real intervals meet only at weighted coordinate 3, absent from the prefix sums (0,2,5,7,8); neither row can use the terminal. Total-cost minimization differs because a median moves the center without needing to preserve individual caps. Nor can the separate row and column interval laws be combined by taking a maximum: for the 2×2 staircase, row caps (1,0) and column caps (0,1) each allow rank one separately, but together allow only the off-diagonal entry (0,1) to change, leaving rank two.

## Closed form for the n×n staircase

To reach rank at most r, with ordinary Hamming costs, the exact minimum total is
```
n−r = (2r+1)a + b,   0≤b<2r+1,   0≤r≤n
cost = (2r+1)a(a+1)/2 + (a+1)b .
```
Indeed nearest-center regions can be contiguous, with r free median blocks followed by the terminal block. A median block of size k costs floor(k²/4), and the terminal block of size s costs s(s+1)/2. The marginal costs are 0,1,1,2,2,… for each median block and 1,2,3,… for the terminal block. Taking the n smallest marginals respects every block's prefix order and is optimal. At fixed r and n→∞, the cost is n²/(4r+2)+O(n). In particular, replacing a staircase by bounded rank is impossible even with an overall o(n²) edit budget that can be concentrated arbitrarily. This is stronger than requiring uniformly bounded edits at every row.

## Exact replay

F₂/F₃: 775 independent brute-force cap profiles, plus 273 weighted or closed-form budget controls.

```js
function assert(p){if(!p)throw Error("failed")}
function rank(M,p,n) {
 const a=M.map(r=>r.slice());let k=0;
 for(let j=0;j<n;j++){
  let i=a.findIndex((r,h)=>h>=k&&r[j]);if(i<0)continue;[a[i],a[k]]=[a[k],a[i]];
  for(i=k+1;i<a.length;i++){let u=a[k][j],v=a[i][j];if(v)for(let h=j;h<n;h++)a[i][h]=(p*p+u*a[i][h]-v*a[k][h])%p;}
  k++;
 } return k;
}
function words(p,n){return Array.from({length:p**n},(_,s)=>Array.from({length:n},(_,j)=>Math.floor(s/p**j)%p));}
function stab(n,d){
 let t=-Infinity,k=0;
 for(const [l,r] of d.map((x,i)=>[i-x,i+x]).filter(e=>e[1]<n).sort((a,b)=>a[1]-b[1]))if(t<l){t=r;k++;}
 return k;
}
const wt=(r,v,w)=>v.reduce((s,x,j)=>s+(x!==r[j]?w[j]:0),0);
function quant(w,a,r){
 const x=[0];for(const j of w)x.push(x.at(-1)+j);
 let best=Infinity;
 for(let m=0;m<2**w.length;m++){
  const c=x.slice(0,-1).filter((_,j)=>(m>>j)&1);if(c.length>r)continue;c.push(x.at(-1));
  best=Math.min(best,a.reduce((s,k)=>s+Math.min(...c.map(y=>Math.abs(x[k]-y))),0));
 } return best;
}
let cap=0,total=0;
for(const [n,p] of [[1,2],[2,2],[3,2],[4,2],[1,3],[2,3],[3,3]]){
 const a=Array.from({length:n},(_,i)=>i);
 const h=a.map(i=>a.map(j=>j>=i?1+i%(p-1):0));
 const one=a.map(()=>1), vv=words(p,n), limits=n===4||n===3&&p===3?0:1;
 for(const d of words(n+1,n)){
  const opts=h.map((v,i)=>vv.filter(u=>wt(v,u,one)<=d[i]));
  let best=n;
  function go(b){if(best===0)return;if(b.length===n){best=Math.min(best,rank(b,p,n));return;}for(const r of opts[b.length])go(b.concat([r]));}
  go([]);assert(best===stab(n,d));cap++;
 }
 for(const w of limits?words(3,n):[one]){
  const best=Array(n+1).fill(Infinity);
  function go(b,c){if(b.length===n){const z=rank(b,p,n);best[z]=Math.min(best[z],c);return;}for(const v of vv)go(b.concat([v]),c+wt(h[b.length],v,w));}
  go([],0);for(let r=0;r<=n;r++){if(r)best[r]=Math.min(best[r],best[r-1]);assert(best[r]===quant(w,a,r));total++;}
 }
}
for(let n=1;n<=12;n++)for(let r=0;r<=n;r++){
 const a=Math.floor((n-r)/(2*r+1)),b=(n-r)%(2*r+1);
 assert(quant(Array(n).fill(1),Array.from({length:n},(_,i)=>i),r)===(2*r+1)*a*(a+1)/2+(a+1)*b);total++;
}
console.log({cap,total});
```
