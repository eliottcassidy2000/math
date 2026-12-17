# One false report plus erasures on complement-one windows

Partition the tape into p≥3 nonempty classes. There are p types of indexed window, one omitting each class, with H distinct physical starts per type. No physical start may be reused. Allow one false whole report and f flagged erasures. For 0≤f≤(p−1)H−3, the **exact adaptive worst-case number of queries** is
```
f+4    if f < (p−2)H,
f+5    if f ≥ (p−2)H.
```
Beyond that feasible range, a single-site alternative makes identification impossible. This generalizes [the nine-site ternary last-tier result](https://github.com/eliottcassidy2000/math/blob/b7a2396bf1ca8ae86cd7ad0789a4ec389720c764/research/gilbreath-cyclic-lucas-adaptive-subgroup-and-erasure-stabilizer.md), which had p=H=3 and f=3. It covers a prime-radix Lucas depth with exactly one digit equal to p−2 and other digits full: quotient the labels by the p values of the deficient digit in the translated address. For this direct class description the deficient digit is the **least significant digit**; the original nine-site example has precisely this form. More generally the theorem only requires the stated support and alias geometry; it makes no claim about a different deficient-digit position, the full polynomial jet, or the prime wall.

## Upper bounds

Ask for one live report from each of three distinct types: retry a type after erasure until it gives a live reply or all H starts are exhausted, then move on. If three types succeed, every site has two live reads. A dispute must be a split 1–1, and either proposed value identifies the only report that lied. Dropping that report leaves a clean cover and a unique candidate tape. One unused start through the disputed site, retried if erased, decides between them because the lie is spent. The feasibility inequality leaves enough starts for this last audit. There are at most four live reports and f erasures.

If only two types succeed before every other type is exhausted, at least (p−2)H erasures were spent. This cannot happen in the first tier. In the second tier, both survivors have enough starts to supply three live reports each, since their combined remaining erasure budget is at most H−3. Regard the two surviving windows as two vector-valued symbols whose union covers the tape. Resolve the first by a repeated value, using at most three live reports including those already obtained. If it took three, one error has been exposed and the other window's first report is clean. Otherwise resolve the second with at most three live reports, for at most five in total. The initial reports from types ultimately exhausted do not count as live reports, because the policy never retries a type once it succeeds.

## Lower bounds

On the all-zero history, each site must receive two nonerased reports before we can guarantee it has no hidden mark. If T is the first point with double coverage, switch at its last newly double-covered site: reply at query T as if that site carries a mark. The zero tape spends its only lie now; the marked tape spent its only lie on the unique previous observation of that site. Both are possible at T and need another query. This works with erasures already spent on the common prefix.

In the first tier, erase f queries before giving live replies. Double coverage needs at least three live replies, hence a fourth in the worst case. In the second tier, first return two live zero reports. If they are from the same type, no single additional live report can double-cover the tape, so spend all f erasures before the next live report. If the first two types differ, erase every query from one of the other p−2 types until either all their starts are consumed or a repeat of one of the first two types is queried. This costs at most (p−2)H. A repeat can be answered clean immediately; three live reports with a repeated type cannot double-cover. Spend the remaining erasures before allowing a fourth live report. If all p−2 types are exhausted instead, spend any leftover erasures before the third live report; it must be a repeat. Both branches force f erasures before double coverage, and at least four live reports to reach it. The same last-site switch forces one further query.

Feasibility is sharp since each site belongs to exactly (p−1)H starts, and erasing enough of those and splitting the last two conflicting replies makes the all-zero and a single-mark tape indistinguishable. For comparison, with only erasures and no false report, two distinct live types cover the tape, giving exact budget f+2 for every f<(p−1)H.

## Independent small minimax

The reduced check below uses binary tapes constant within each class and retains zero-error and one-error hypotheses as separate masks. It agrees for every feasible f at (p,H)=(3,2),(3,3),(3,4),(4,2),(4,3), including (4,3) where the final tier jumps from 9 to 11.

```js

function minimax(p,H,f){
 const N=1<<p, ALL=(1<<N)-1, memo=new Map;
 const possibilities=Array.from({length:p},(_,j)=>Array.from({length:N},(_,v)=>v&~(1<<j)));
 const pop=m=>{let n=0;for(;m;m&=m-1)n++;return n};
 function win(a,b,C,f,k){
  if(pop(a|b)<=1)return true;
  if(k<=f)return false;
  let key=[a,b,...C,f,k].join(","); if(memo.has(key))return memo.get(key);
  let res=false;
  for(let j=0;j<p&&!res;j++)if(C[j]){
   const T=C.slice();T[j]--;
   if(f&&!win(a,b,T,f-1,k-1))continue;
   const masks=Array(1<<p).fill(0);
   for(let v=0;v<N;v++)masks[possibilities[j][v]]|=1<<v;
   res=masks.every(z=>win(a&z,(b&z)|(a&~z),T,f,k-1));
  }
  memo.set(key,res);return res;
 }
 const k=f+(f<(p-2)*H?4:5);const c=Array(p).fill(H);
 if(!win(ALL,0,c,f,k)||win(ALL,0,c,f,k-1))throw Error([p,H,f,k]);
 return k;
}
const result=[];
for(const [p,H] of [[3,2],[3,3],[3,4],[4,2],[4,3]]){
 const w=[];for(let f=0;f<=(p-1)*H-3;f++)w.push(minimax(p,H,f));
 result.push([p,H,w]);
}
console.log(JSON.stringify(result));

```
