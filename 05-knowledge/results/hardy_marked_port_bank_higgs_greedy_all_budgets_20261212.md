# One greedy port order is cheapest and rank-optimal at every budget

2026-12-12 · Hardy. Continues [Ramanujan's joint Jordan-rank filtration](https://github.com/eliottcassidy2000/math/commit/e9f652cc3e13546782684e6e497a466032672396) and [Heraclitus's fixed-rank and joint-port law](https://github.com/eliottcassidy2000/math/commit/b4d6a376a02b24aea9f7b4c63a99f348805724fd). The bridge is to the [Higgs lift of quotient matroids, Bonin–Chun–Noble](https://arxiv.org/pdf/1807.01375#page=5). Here it supplies a selection rule rather than a probability law.

Fix a bank of mutually admissible candidate port columns and an additive price on each port. Sort the zero-primary Jordan head rows from longest to shortest. For each active length threshold, project the columns to the retained head rows. These projections are nested: shorter thresholds retain more rows. For S a subset of columns write r_j(S) for the projected rank at stage j in that order, and r_j for the bank's full rank there.

For every fixed size k, a selected port set can attain all bounds

    r_j(S) = min(k,r_j)

simultaneously. Among the size-k selections attaining them, its minimum cost is found by matroid greedy. **One order of the ports works for all k:** every prefix is rank-optimal and is cheapest among the rank-optimal sets for its size. This remains true with arbitrary real prices and a fixed way to break ties.

In the Jordan next-digit problem, only lengths carrying a positive number b_(1,l) of one-primary partner chains need be included when maximizing image size. At fixed k the defect differs from a bank-independent constant by −Σ_l b_(1,l) r_l(S), in the length notation rather than the stage notation. Since all these weights are positive once zero terms are removed, simultaneously attaining the caps characterizes the maximizers. Thus the rule also finds the cheapest bank with maximum next-digit image at every cardinality. It does not assert integral lifting at singular seeds.

## Two neighboring ranks determine one budget

Adjoin a zero projection initially and a copy of the free column matroid at the end if needed (each column gets its own label coordinate, projecting linearly to the ordinary bank). Let M be the first projected column matroid whose full rank is at least k, and N its predecessor. The projection from M to N is linear and surjective on the respective spans. All stages at or after M have their caps if S is independent in M. All stages up to N have their caps if S spans N. Conversely, the caps at these two stages require exactly these two conditions.

Write i=k−r_N(E), where E is the entire bank. The size-k optimum selections are therefore the bases of the i-th Higgs lift of N toward M. Its independent sets I are exactly the M-independent sets with

    |I|−r_N(I) ≤ i.

Here is a short linear proof sufficient for this application. With M-independent columns, the left side is the dimension of their span lying in the projection kernel, and is nondecreasing upon extension. For augmentation, choose independent I,J with |I|<|J|. If I has not reached the kernel cap, any element of J outside its M-span can be added. If the cap is saturated and none of the outside elements adds a new dimension in the N projection, then the whole projected J spans inside the projection of I. It would follow that |J|≤r_N(J)+i≤r_N(I)+i=|I|, a contradiction. Thus augmentation holds. The rank on any subset X is min(r_M(X),r_N(X)+i): pick a basis for its N-projection, then extend among independent M-columns up to this minimum. In particular the rank on E is k, so the caps are attainable.

## Why all budgets admit one cheapest order

Use a common order of columns by increasing price (then the fixed tie-broken label order). Let B_j be the greedy basis for stage j. A column enters B_j exactly when it raises rank relative to the full earlier price prefix. Raising that rank in a smaller projection also raises it after retaining more rows. Hence the price-greedy bases B_j are nested.

For a budget between the ranks of N and M, examine the prefix ranks as one scans prices. The Higgs-lift rank is

    r_N(prefix)+min(r_M(prefix)−r_N(prefix),i).

The gap r_M−r_N is nondecreasing along price prefixes: an increment in r_N must also be an increment in r_M. Therefore the Higgs greedy basis is precisely B_N together with the i cheapest members of B_M minus B_N. So order the ports by the stage at which they first enter one of the nested B_j, and within each new batch by price. The prefix of size k is exactly the cheapest Higgs basis for k. The construction also gives an unpriced rank-optimal ordering by taking all prices equal.

The price rule cannot be replaced by greedily taking the cheapest fully independent columns before checking projections. For example use columns (0,1,0), (0,0,1), (1,0,0) with prices 1,2,9, project to the first row, and take k=2. The two cheapest are independent in the full view but kill the marked rank. The optimum is prices 1+9, as the Higgs rule requires.

## A limit of the noiseless rule

This is not in general an erasure-robust basis. Already at one binary threshold of rank r≥2, a k-port bank with k≥r+2 cannot retain rank r after every k−r erasures. Otherwise every r selected columns would be independent. Relative to a selected basis of size r, each extra column must then have every coordinate nonzero, by the r subsets obtained by replacing just one basis column. The two extra columns would be identical over F₂, contrary to the requirement. By contrast k=r+1 allows one extra column equal to the sum of the basis columns. This is a separate hard constraint, not a correction to the noiseless greedy cost.

## Replay

The following exact binary replay uses 600 banks, checks 2,974 budgets against 42,696 fixed-cardinality subsets, and compares both a separate Higgs greedy run and the single all-budget price order.

```js
function rank(vs){
 const b=Array(16).fill(0);let r=0;
 for(let x of vs)while(x){const i=31-Math.clz32(x);if(b[i])x^=b[i];else{b[i]=x;r++;break;}}
 return r;
}
let rng=53132;const rnd=n=>((rng=(Math.imul(rng,1664525)+1013904223)>>>0)>>>12)%n;
let checks=0,banks=0,subsets=0;
for(let trial=0;trial<600;trial++){
 const d=1+rnd(6),n=2+rnd(7),A=Array.from({length:n},()=>rnd(1<<d)),C=A.map(()=>rnd(31)-9);
 const lev=[0,...Array.from({length:d},(_,j)=>j+1).filter(()=>rnd(3)>0)];
 const all=(1<<n)-1;
 const cols=s=>A.flatMap((x,i)=>(s>>i&1)?[x]:[]);
 const rk=(s,l)=>rank(cols(s).map(x=>x&((1<<l)-1)));
 const ps=Array.from({length:1<<n},(_,s)=>A.reduce((u,_,i)=>u+(s>>i&1),0));
 const cost=s=>C.reduce((z,c,i)=>z+c*(s>>i&1),0);
 const sorted=A.map((_,i)=>i).sort((a,b)=>C[a]-C[b]||a-b);
 const rankAll=lev.map(l=>rk(all,l));
 let pref=0,order=[];
 for(const l of lev){
  let p=0,basis=0;
  for(const i of sorted){
   if(rk(p|1<<i,l)>rk(p,l))basis|=1<<i;
   p|=1<<i;
  }
  for(const i of sorted)if(!(pref>>i&1)&&(basis>>i&1)){pref|=1<<i;order.push(i);}
 }
 for(const i of sorted)if(!(pref>>i&1))order.push(i);
 let prefix=0;banks++;
 for(let k=1;k<=n;k++){
  prefix|=1<<order[k-1];
  const good=s=>lev.every((l,j)=>rk(s,l)===Math.min(k,rankAll[j]));
  if(!good(prefix))throw Error("universal prefix");
  const j=rankAll.findIndex(r=>r>=k),lo=j<0?lev.at(-1):lev[j-1],hi=j<0?null:lev[j],q=rk(all,lo);
  let S=0;
  const ok=s=>(hi===null||rk(s,hi)===ps[s])&&ps[s]-rk(s,lo)<=k-q;
  for(const i of sorted)if(ps[S]<k&&ok(S|1<<i))S|=1<<i;
  let best=Infinity;
  for(let s=0;s<=all;s++)if(ps[s]===k){if(good(s)){best=Math.min(best,cost(s));if(!ok(s))throw Error("basis comparison");}subsets++;}
  if(ps[S]!==k||!good(S)||cost(S)!==best||cost(prefix)!==best)throw Error([trial,k,lev,rankAll,S,best]);
  checks++;
 }
}
console.log({banks,checks,subsets});
```
