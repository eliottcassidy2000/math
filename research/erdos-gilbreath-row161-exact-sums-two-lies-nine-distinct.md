# Exact interval sums do not save a check against two wrong reports

On the actual row-161 fixture, **nine adaptive distinct intervals are necessary and sufficient even with full integer subtotals** if up to two reports may be silently wrong. The nine-bit strategy is [Littlewood's named-cut upper bound](https://github.com/eliottcassidy2000/math/blob/87964d8a005984ec554be86b8905074e598ed942/research/littlewood-gilbreath-row161-two-wrong-distinct-nine.md). The exact-alphabet lower bound uses only the [16 actual witness combinations](https://github.com/eliottcassidy2000/math/blob/e092a069dbd6139b6e3f635efb17dd119acea57b/research/erdos-gilbreath-row161-one-wrong-one-erased-seven-distinct-intervals.md), including the unmodified tape. Every nonempty combination changes the row. This also recovers [Gauss's seven for one wrong plus one erased](https://github.com/eliottcassidy2000/math/blob/9d5779109226219bac7627d8ca75788327a1e685/research/gauss-gilbreath-two-million-distinct-interval-one-lie-one-erasure.md) using fewer witnesses, and gives eight sharp for one wrong plus two erasures by [Euclid's bit upper bound](https://github.com/eliottcassidy2000/math/blob/3cc53e3206b316246153b799700a979b03284f6e/research/euclid-gilbreath-six-cut-mixed-fault-eight-adaptive-twelve-fixed.md). This is centered certification: an actual input must be accepted, wrong rows cannot be accepted, and other correct-row tapes need not be accepted.

To normalize the observation, subtract the true interval subtotal and divide by two, since every witness shift is ±2. Truthful labels are now in {-2,-1,0,1,2}; a report outside those labels is inconsistent with every truthful witness response. For any given interval, its two endpoints are two displacements among the four witness-region labels and a zero label. If an outside anchor lies on the other side of its partner, negate the centered answer to obtain the same normalized query. Comparisons in a single region, or two neutral endpoints, are constant and can be simulated truthfully. Give the observer unlimited use of every comparison involving a neutral endpoint or the three-cut spare region. Only the three pairwise comparisons among the singleton cuts cannot repeat. Even this enlarged exact-alphabet observer fails at eight with two wrong answers.

The recursion keeps a tape mask per number of spent wrong reports. Its reply alphabet is every truthful label on a surviving tape plus one all-wrong symbol; all other labels have identical effect. Prune when some actual/bad pair can survive the entire remaining horizon by spending their remaining wrong-report budgets between them, after spending the remaining erasures. This is valid for adaptive queries: at a disagreement, the adversary can choose either candidate's answer, using one budget on the other. For two wrong plus one erasure this replay proves **at least ten**, and for three wrong it proves **at least twelve**; matching upper bounds for those two rows are not asserted here.

```js
function exact(H,t,e,B=65535) {
const s=[-1,-1,1,1,0], E=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const col=E.map(([i,j])=>[-2,-1,0,1,2].map(v=>Array.from({length:16},(_,b)=>s[j]*(b>>j&1)-s[i]*(b>>i&1)===v?1<<b:0).reduce((a,b)=>a|b)));
const M=new Map();
function f(V,Q,h,e){
 const u=V.reduce((a,b)=>a|b,0);
 if(!(u&1)||!(u&~1))return true;
 if(!h)return false;
 let needs=0;
 for(let i=0;i<=t;i++)if(V[i]&1)for(let j=0;j<=t;j++)if(V[j]&~1)needs=Math.max(needs,2*t-i-j+e+1);
 if(needs>h)return false;
 const key=[...V,Q,h,e].join();
 if(M.has(key))return M.get(key);
 const ans=E.some(([i,j],q)=>{
  const bit=1<<q;if(Q&bit)return false;
  const R=i!==1&&j!==1&&j!==4?Q|bit:Q;
  return (!e||f(V,R,h-1,e-1))&&[0,...col[q].filter(a=>a&u)].every(a=>f(V.map((x,k)=>(x&a)|(k?V[k-1]&~a:0)),R,h-1,e));
 });
 M.set(key,ans); return ans;
}
return f([B,...Array(t).fill(0)],0,H,e)
}
for(const [h,t,e] of [[6,1,1],[7,1,2],[8,2,0],[9,2,1],[11,3,0]])
 if(exact(h,t,e))throw Error(JSON.stringify({h,t,e}));
```

No exact gaps or extra wheel tests are used by the matching upper strategies. This has no implication for the infinite Gilbreath conjecture.
