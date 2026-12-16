# Exact compressed Hall checks for omitted crosses at any cell capacity

The [capacity-two #600 relaxation](https://github.com/eliottcassidy2000/math/blob/15155e2ad1a04c7550c43b0c524cd58d4a841ff2/research/erdos600-omitted-cross-capacity-two-shared-quota-law.md) extends to any capacity t. In the case of distinct omitted columns as well as distinct omitted rows, all exponentially many Hall subsets collapse to three inequalities. For repeated omitted columns, only subsets with sizes t+1 through 2t need a multi-column calculation.

Take an n×m board with links each omitting one row and one column. The omitted rows are distinct, and each link requests q_i distinct eligible cells; each cell can supply at most t links, 1≤t≤n. For a chosen subset of k links, let l_c count those active at column c. Its column capacity is exactly
[
f(l_c)=(n-l_c)\min(t,l_c)+l_c\min(t,\max(0,l_c-1)).
]
Indeed exactly l_c cells lie on the distinct omitted rows of the active links; all other cells have the full l_c link incidences. The usual integral network with source-to-link capacity q_i, unit link-to-cell arcs and cell-to-sink capacity t gives the condition Σ_J q_i≤Σ_c f(l_c) for every subset J. By placing all links on one fixed side and minimizing over each cell in the cut, no separate choice of overlap is made.

## Three tests when the omitted columns are distinct

Let q_[i] be the decreasing list, and drop the middle test if fewer than t+1 links exist. The exact conditions are
[
\max_i q_i\le(n-1)(m-1),\qquad
\sum_{i=1}^{t+1}q_{[i]}\le tnm-t(t+1),\qquad
\sum_iq_i\le tnm.
]
For k≤t no cell can saturate prematurely, so singleton tests suffice. At k=t+1, precisely k columns have only t active links, shaving t slots from each. At k≥t+2 every column has at least t+1 active links, so the capacity is tnm. All three tests matter: at t=2 on square boards with distinct omissions, use n=3 with quotas (5,0,0) to fail just the singleton test, n=4 with quotas (9,9,9) to fail just the middle test, and n=5 with quotas (11,11,11,11,11) to fail just the total test.

## Repeated columns: bounded middle and one-column tail

In the middle range t<k≤2t, group the links by omitted column and sort quotas within each group. If j links are taken from group c, its best contribution to excess quota is its top-j prefix sum minus f(k−j). The maximum over subsets of size k is the ordinary max-plus convolution of these profiles at total k. This computes the exact violation without enumerating labeled subsets.

When k≥2t+1, an unsaturated column needs at least k−t omissions. Two such columns would need more than k available omitted-column marks, so at most one column matters. For each column c and e=0,…,t, check the subset consisting of all links omitting c and the e largest quotas outside c whenever it has size ≥2t+1. Adding the inside links leaves the critical column capacity f(e) unchanged and all other columns saturated. Its bill is therefore (m−1)tn+f(e). The total test covers subsets with no critical column.

This transfers the shared-witness check in the opposite direction: the single Pell exponent in the [landing-4 veto](https://github.com/eliottcassidy2000/math/blob/b0abb134152ce96237c17d9e1d5d8243ecb52f37/research/collatz-length75-candidate-shared-parity-veto-at-5-and-31.md) corresponds here to a single active-link subset. The formulas solve the exterior quota relaxation, not the geometric link-filling problem in Erdős #600.

## Replay

```js
const sum=a=>a.reduce((s,x)=>s+x,0), desc=a=>a.slice().sort((a,b)=>b-a);
function law(n,m,t,c,q){
 const groups=Array.from({length:m},()=>[]);
 c.forEach((x,i)=>groups[x].push(q[i]));for(let j=0;j<m;j++)groups[j]=desc(groups[j]);
 const f=l=>(n-l)*Math.min(t,l)+l*Math.min(t,Math.max(0,l-1));
 if(q.some(z=>z>(n-1)*(m-1))||sum(q)>t*n*m)return false;
 if(new Set(c).size===c.length)return c.length<=t||sum(desc(q).slice(0,t+1))<=t*n*m-t*(t+1);
 for(let k=t+1;k<=Math.min(2*t,q.length);k++){
  let d=[0];
  for(const G of groups){const next=Array(k+1).fill(-Infinity);
   for(let b=0;b<d.length;b++){let p=0;for(let j=0;j<=Math.min(G.length,k-b);j++){
     next[b+j]=Math.max(next[b+j],d[b]+p-f(k-j));p+=G[j]??0;
   }}d=next;
  }if(d[k]>0)return false;
 }
 for(let j=0;j<m;j++){
  const G=groups[j],O=desc(q.filter((_,i)=>c[i]!==j));
  for(let e=0;e<=Math.min(t,O.length);e++){
    if(G.length+e<2*t+1)continue;
    if(sum(G)+sum(O.slice(0,e))>(m-1)*t*n+f(e))return false;
  }
 }
 return true;
}
function direct(n,m,t,c,q){
 for(let S=1;S<1<<q.length;S++){
  let demand=0,cap=0;
  for(let i=0;i<q.length;i++)if(S>>i&1)demand+=q[i];
  for(let r=0;r<n;r++)for(let j=0;j<m;j++){
   let k=0;for(let i=0;i<q.length;i++)if((S>>i&1)&&i!==r&&j!==c[i])k++;
   cap+=Math.min(t,k);
  }if(demand>cap)return false;
 }
 return true;
}
let x=911,checks=0;
function rnd(d){x=(1664525*x+1013904223)>>>0;return (x>>>9)%d;}
for(let n=2;n<=8;n++)for(let m=2;m<=7;m++)for(let t=1;t<=n;t++)for(let rep=0;rep<90;rep++){
 const k=1+rnd(n),c=Array.from({length:k},(_,i)=>rep%2&&k<=m?i:rnd(m)),q=Array.from({length:k},()=>rnd((n-1)*(m-1)+2));
 if(law(n,m,t,c,q)!==direct(n,m,t,c,q))throw Error(JSON.stringify({n,m,t,c,q}));checks++;
}
console.log({checks});
```
