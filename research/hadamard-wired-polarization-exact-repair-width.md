# Exact simultaneous repair width in the marked polarization trap

This extends [the single-cycle trap](https://github.com/eliottcassidy2000/abstract-structures/blob/9ce9d94dcd878662289fb8fda09a05a0ab0284b2/research/riemann-wired-polarization-cycle-descent-traps.md). This is a formal wired arithmetic tensor model, not a reconstruction of a VOA or of an absolute shtuka.

Fix a prime p, integers k>r≥1, and m=p^r. Take two legs of margins m and p^k, and m+1 names of margins (1,...,1,p^k), with complete wiring. A state is a subset S of the named unit columns filled on the first leg; the first leg has a=m−|S| units from the large column. A move of width B means the net feasible change is a sum of at most B ordinary integral simple-cycle moves (joint execution need not stay in the loss sublevel when serialized).

## Theorem
Subtract the minimum possible p-adic valuation. The loss at S is 0 for a=0 and k−v_p(a) otherwise.
For 0≤L≤k, the sublevel of loss ≤L consists of entire layers a that are multiples of p^(k−L), including a=0. Its width-B components are:
- One component if B≥p^(k−L).
- One component for each allowed layer otherwise (including the possibility of just one layer).

Consequently the least possible maximum loss on a width-B path from S=∅ to the optimum is k−min(r, floor(log_p B)), for any integer B≥1. The excess over the starting loss is max(0,r−floor(log_p B)). An immediately improving move requires m simultaneous cycles, and no path using smaller batches can attain the optimum without increasing loss first. In particular for p=2,r=2,k=3, batches of widths 1,2,3,4 have exact excess barriers 2,1,1,0.

## Proof
The product of the two row multinomials is m! times binom(p^k,a): unit-column factorials are 1, and the large column has pair of entries (a,p^k−a). The binomial valuation is k−v_p(a) for 0<a<p^k because binom(p^k,a)=(p^k/a)binom(p^k−1,a−1) and the last factor has valuation zero (all top digits are p−1). This also identifies the unique optimum.

A simple cycle in two-row wiring is a square using two columns. Any nonzero square move touching a unit column changes its occupancy by one, so |a'−a|≤B for a batch of B moves. Each fixed-a layer is connected by single-square swaps of a filled unit label with an empty one. Adjacent permitted layers at distance d=p^(k−L) can be joined by simultaneously executing d square transfers between distinct unit columns and the large column. The square moves share the large column but the endpoint is feasible. If B<d no move can connect distinct layers. For a path starting at a=m one also needs L≥k−r; the least such L for which B≥p^(k−L) is k−min(r,floor(log_p B)). For B<m a nonzero change from a=m leaves an a strictly between zero and m, with v_p(a)<r, hence larger loss. Exchange of unit labels cannot start at the empty subset.

Interpretation: p-adic resolution gives exactly the coordination width needed to move a marked integral chart without a temporary loss increase. A register a encodes the sublevel connectivity exactly; it does not discard the named states, since a layer carries its full Johnson-graph set of label swaps. This model does not assert that arbitrary wired instances have such a layer structure.

## Replay
Checks 1,384 individual valuations and 9,560 exact sublevel profiles at p=2,3,5,7. The minimax calculation runs on the layer graph, justified by the square-swap argument above.

```js
function vp(x,p){let v=0;while(x%p===0){x/=p;++v}return v}
function fval(x,p){let a=0;while(x){x=Math.floor(x/p);a+=x}return a}
let tests=0, profiles=0;
for(const p of [2,3,5,7])for(let r=1;p**r<=81;r++)for(let k=r+1;k<=r+4;k++){
 const m=p**r,N=p**k;
 const cost=a=>fval(N,p)-fval(a,p)-fval(N-a,p);
 for(let a=0;a<=m;a++){if(cost(a)!==(a===0?0:k-vp(a,p)))throw Error("valuation");tests++}
 for(let B=1;B<=m;B++){
  const seen=Array(m+1).fill(Infinity);seen[m]=cost(m);
  const vis=Array(m+1).fill(false);
  for(let i=0;i<=m;i++){
   let a=-1;for(let j=0;j<=m;j++)if(!vis[j]&&(a<0||seen[j]<seen[a]))a=j;
   vis[a]=true;for(let b=Math.max(0,a-B);b<=Math.min(m,a+B);b++)
    seen[b]=Math.min(seen[b],Math.max(seen[a],cost(b)));
  }
  let s=0;while(p**(s+1)<=B)s++;
  const expected=B>=m?k-r:k-s;
  if(seen[0]!==expected)throw Error("barrier");
  for(let L=0;L<=k;L++){
   const allowed=Array.from({length:m+1},(_,a)=>a).filter(a=>cost(a)<=L);
   const parts=allowed.reduce((z,a,i)=>z+ +(i===0 || a-allowed[i-1]>B),0);
   if(parts!==(B>=p**(k-L)?1:allowed.length))throw Error("components");profiles++;
  }
 }
}
console.log({tests,profiles});
```
