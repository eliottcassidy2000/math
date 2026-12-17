# Exact unequal-price adaptive decision for a four-coset seam

The [mixed-fault seam theorem](https://github.com/eliottcassidy2000/math/blob/59262a3b33a88de659623487e286e754965289b6/research/lonely-runner-four-coset-mixed-fault-exact-all-budgets.md) prices every cell equally in the adaptive problem and treats unequal prices for fixed banks. Unequal prices for adaptive queries admit a different exact compiler and lower bound, which coincide on the following actual decision board. We allow rereads and e wrong replies, no erasures.

## Weighted tree compiler

At each node with remaining lie allowance r, repeat its query until a value has r+1 occurrences. This certifies the value; if k remaining replies disagreed with it, pass r−k onward. Along a particular true root-to-leaf path with prices c_1,…,c_d, the exact worst cost of this wrapper is

    (e+1) sum_i c_i + e max(0, max_i(c_i − sum_{j>i} c_j)).

For a batch with k lies, its own extra charge is k c_i, but the reserve drops by k at all later batches. Hence all lies optimally go in one batch with largest positive excess, or none are spent. This cost really occurs: put the lies before that batch's last truthful reply. The formula is for the wrapper's true path, not a lower bound for arbitrary error correction.

## Matching weighted lower bound from disjoint supports

For disjoint nonzero witness supports against the zero transcript, let the cheapest prices be c_1,…,c_d, sorted decreasingly. Every adaptive strategy pays at least

    max_i ((e+1) sum_{j≤i} c_j + e c_i).

Indeed on the all-zero path each support needs e+1 queries. Order those milestones by completion. At the i-th milestone, the adversary either keeps zero (e=0) or flips the reply to that support witness's value and follows that witness thereafter. The witness used exactly e lies before the flip, and the zero explanation has used just one. Distinguishing now requires e additional reads of that support, costing at least e c_i. Other probes do not distinguish those two explanations. Before the flip all earlier milestones have already incurred their lower costs. Among orders, decreasing prices minimize the maximum: for adjacent a≥b and previous prefix sum S, the swapped order (b,a) has second milestone cost (e+1)(S+a+b)+e a, which is no smaller than either cost for the order (a,b). This lower bound equals the wrapper cost for that sorted list.

## Physical four-coset example

Assign the four disjoint witness supports {00,22}, {01,23}, {11,33}, {03,12} prices 5,3,2,1 respectively (each cell in a support has that price). Price 02 and 13 at one. The [explicit clean decision tree](https://github.com/eliottcassidy2000/math/blob/b14a5298c6064b0ed5106bb61d9cbcb84e436f8a/research/lonely-runner-four-coset-seam-adaptive-four-probes.md) has its longest price path (5,3,2,1), with shorter paths (5,1) and (5,3). The weighted wrapper gives a worst cost of **12e+11**, and the zero-witness lower bound attains it. The fixed decision bank costs **13(2e+1)** for the same prices. Thus a single wrong reply costs 23 adaptively instead of 39 fixed. The exact-count task is not asserted to have the same adaptive optimum: the replay gives 15e+11 through e=7 for the best wrapper that may select its next clean split as a function of remaining reserve, not necessarily for unconstrained noisy policies.

The arithmetic feature is the amortized reserve along the *named* path: the price of a lost reply is not its own cell cost if acknowledging that loss removes reserve elsewhere. This is a finite probe result for the seam and does not clear a Lonely Runner gate.

## Exact finite replay

```js
const P=[];for(let a=0;a<4;a++)for(let b=a;b<4;b++)P.push([a,b]);
function count(a){
 const w=Array(4).fill(0);
 function dfs(i){
  if(i===8)return 1;
  const j=i>>1,l=j>>1,r=2+(j&1);let z=0;
  for(let x=0;x<4;x++){
   const s=1<<x,t=1<<((x+a[i])%4);
   if((w[l]&s)||(w[r]&t))continue;
   w[l]^=s;w[r]^=t;z+=dfs(i+1);w[l]^=s;w[r]^=t;
  }
  return z;
 }
 return dfs(0);
}

const A=[];for(const a of P)for(const b of P)for(const c of P)A.push(P.map(d=>count([...a,...b,...c,...d])));
const cost=[5,3,1,1,2,1,1,5,3,2];
function opt(A,E){let v=[...new Map(A.map(a=>[a.join(),a])).values()],memo=new Map();
 function F(s,e){if(!(s&(s-1)))return 0;const key=s+':'+e;if(memo.has(key))return memo.get(key);let best=Infinity;
 for(let j=0;j<10;j++){const fibers=new Map();
 for(let i=0;i<v.length;i++)if(s>>i&1)fibers.set(v[i][j],(fibers.get(v[i][j])??0)|(1<<i));
 if(fibers.size===1)continue;
 let c=0;for(let s2 of fibers.values())for(let k=0;k<=e;k++)c=Math.max(c,(e+1+k)*cost[j]+F(s2,e-k));
 best=Math.min(best,c);}memo.set(key,best);return best;
 }return F((1<<v.length)-1,E);}
for(let e=0;e<=7;e++)console.log(e,opt(A.map(r=>r.map(x=>+!!x)),e),opt(A,e));
```
