# Minimum total ordered small-prime reads on the two width-83 prefix cuts

Keep the settings of the [minimum-bank calculation](https://github.com/eliottcassidy2000/math/blob/664f66ec1fcf17194e71a4fe31e8764e40bf0b6d/research/hardy-collatz-width83-prefix-67-65-minimum-small-prime-bank.md): dyadic endpoint guard, four late primes, final odd count 54, and the small-prime menu 5–499. When evaluating an ordered bank, stop reading a suffix as soon as one prime rejects it. Minimizing **total small-prime calls**, even permitting more primes than the minimum-cardinality bank, gives:

| Population | Rows | Minimum total calls | A minimizing order |
|---|---:|---:|---|
| First prefix, 67 | 225 | 409 | 107, 17, 163, 11, 19, 5, 7, 43 |
| Second prefix, 65 | 408 | 816 | 163, 11, 19, 17, 31, 107, 193, 7, 131, 73, 433, 5 |
| Both, same order | 633 | 1,273 | 107, 17, 163, 11, 19, 5, 31, 7, 193, 131, 73, 433, 43 |

Knowing the branch and ordering separately saves exactly 48 small-prime calls against a common order. The 13-prime shared bank can be used for either separately optimal order; only the ordering and the point at which no rows remain change. This is a count of leaf checks, not a timing measurement, a count of DFS visits, or a claim about arbitrary label-dependent strategies. The 67/65 prefix cuts and the (32,32) square pair remain unchanged.

## Exact lower bound and replay

At a live set R, a chosen prime costs |R| and removes its rejection mask intersected with R. Dominated masks can be discarded even for this objective: replacing a mask by a superset at the same point can only decrease all later live counts. Given the current R, sort all possible individual cover sizes in decreasing order. Summing the residual sizes as if these covers were disjoint is a lower bound on the remaining cost, since after j steps the union cannot exceed the j largest individual sizes. Start with the stated feasible orders as incumbents. Exhaustively branch on nondominated current masks; revisit a live set only if the already paid cost is smaller. This proves global optimality in the menu, not only optimal permutation of a specific bank.

Append after the [minimum-bank replay](https://github.com/eliottcassidy2000/math/blob/664f66ec1fcf17194e71a4fe31e8764e40bf0b6d/research/hardy-collatz-width83-prefix-67-65-minimum-small-prime-bank.md). It uses that replay's arrays a and b and its prime list.

```js
const pop=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};
function opt(Cs,n,seed){
 const full=(1n<<BigInt(n))-1n;
 let left=full,best=0;
 for(const p of seed){best+=pop(left);left&=~Cs[primes.indexOf(p)];}
 if(left)throw Error("incumbent is not a cover");
 const C=Cs.flatMap((c,i)=>c&&!Cs.some((d,j)=>j!==i&&(c|d)===d&&(c!==d||j<i))?[c]:[]);
 const mem=new Map();
 function go(R,acc){
  if(!R){best=Math.min(best,acc);return;}
  if((mem.get(R)??Infinity)<=acc)return;mem.set(R,acc);
  let rem=pop(R),val=acc+rem;if(val>=best)return;
  const G=C.map(c=>c&R).filter(Boolean).map(c=>[c,pop(c)]).sort((a,b)=>b[1]-a[1]);
  let bound=val,remain=rem;
  for(const [,k] of G){remain-=k;if(remain<=0)break;bound+=remain;}
  if(bound>=best)return;
  for(let j=0;j<G.length;j++){
   const [c,k]=G[j];if(val+rem-k>=best)break;
   if(G.slice(0,j).some(([d])=>(c|d)===d))continue;
   go(R^c,val);
  }
 }
 go(full,0);return best;
}
const out=[
 opt(...a,[107,17,163,11,19,5,7,43]),
 opt(...b,[163,11,19,17,31,107,193,7,131,73,433,5]),
 opt(a[0].map((x,i)=>x|(b[0][i]<<BigInt(a[1]))),a[1]+b[1], [107,17,163,11,19,5,31,7,193,131,73,433,43]),
];
if(out.join()!=="409,816,1273")throw Error(out);
```
