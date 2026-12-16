# Shift 15: exact shared reserve with post-erasure choice of class

**Result.** Fix the [four sharp cap-109 classes extending one core](https://github.com/eliottcassidy2000/math/blob/ec393e8124c67f1a85855ed3fa434e9577d1cc9e/research/gilbreath-shift-fifteen-new-sharp-core-four-completions.md). Assign one residue at each reserve prime, the same in all four extensions. After seeing the lost prime labels, one may then choose any of the four base classes that still covers every unmarked half-offset. The exact reserve counts for one through six losses are **101, 243, 397, 555, 715, 876**, with least caps **733, 1747, 2957, 4259, 5653, 7039** respectively. For every r≥5 the count is **161r−90**, and the cap is the last of that many primes after 109. This is a third model, neither the [all-four survive common bank](https://github.com/eliottcassidy2000/math/blob/8bc4948a51d0ad4e5e0db4d40a54d14bd31aa8ab/research/gilbreath-shift-fifteen-four-class-universal-reserve-price.md) nor [choosing and protecting one base in advance](https://github.com/eliottcassidy2000/math/blob/fc7821651bf97b6a16922106d5053ba59e2fd21f/research/heraclitus_gilbreath_shift15_ten_class_reserve_crossover.md).

## Cover all failure tuples, not all individual failures

Write B_i(x) for the set of original odd-prime labels covering site x in base i, and A(x) for the added labels covering x. One erasure set kills all four bases exactly when it contains

    union over i of (B_i(x_i) union A(x_i))

for some four witnessing sites x_i. A necessary independent condition at every site where all four B_i coincide is |A(x)|≥max(0,r+1−|B_1(x)|), since repeating that site kills all four at once. Once this is guaranteed, failure tuples only use the ten variable sites, in order 13,31,37,46,64,70,72,120,153,161. Their added-label sets are pairwise disjoint: no two variable sites differ by a multiple of any reserve prime as every reserve prime exceeds 109 and their span is below twice that bound; no variable-site difference is a prime greater than 109.

For each nonempty support I of a failure tuple, let b(I) be the smallest number of original labels in its union. In terms of a_x=|A(x)|, the exact test is then sum over x∈I of a_x ≥ r+1−b(I). Compute b(I) by the 10^4 tuples and discard any I having a proper subset J with b(J)≤b(I). What remains is:

* ten singleton bounds with b values **4,6,3,4,2,2,2,3,3,3** in the above order;
* exactly two genuine seams, **a_64+a_70≥r** and **a_120+a_153≥r**.

For example, with no reserve at either 64 or 70, loss of 3 kills all four, using different witnessing sites in the different bases. With no reserve at either 120 or 153, loss of 83 does the same. These are not visible by treating the four classes as independent survival events.

## Exact price

For a fixed demand vector, at most ten reserve labels can save a site assignment, because only the ten primes in (109,170) can hit two unmarked sites. Enumerate one edge per labelled prime in that stock with each endpoint's assigned degree bounded by its demand. No bank can beat total demand minus the maximum number of useful edges: count only the necessary incidences at each site and charge one per label, saving one per label counted twice. All remaining necessary incidences can use singleton assignments. In the replay the unused small stock labels are spent first; then consume the primes above 170 in order. In all displayed cases this succeeds, so the attained cap is exactly the cap forced by the optimal count.

Each variable demand may be restricted to its singleton floor through max(0,r+1−min_i |B_i(x)|): beyond that upper endpoint the site cannot be used in any affordable failure tuple, even after discarding surplus incidences. Exhausting the few possible vectors with both seam constraints and then using the labelled edge search gives the following.

| r | Optimal total site demand used | Two-hit labels | Extra primes | Cap |
|---:|---:|---:|---:|---:|
|1|109|8|101|733|
|2|253|10|243|1747|
|3|407|10|397|2957|
|4|565|10|555|4259|
|5|725|10|715|5653|
|6|886|10|876|7039|

For r≥5 the fixed-site lower bounds sum to 151r−58 (histogram 107,34,7,2,1 at degrees 1–5). The variable singleton bounds sum to 10r−22 and already imply the two seams. Thus at least 161r−90 labels are needed. From the r=5 construction add one fresh singleton per site for each extra loss; all constraints remain satisfied. This is a certificate about divisibility of intervening sites. It does not say that the ten endpoints of any progression are simultaneously prime.

**Archive transfers.** The [physical Rule 30 fold](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) suggests checking a joint seam rather than each wing. The [quartic shell defect](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da) suggests keeping the particular labelled contacts invisible to a one-point census. The [polynomial Pollock four-run](https://github.com/eliottcassidy2000/math/commit/d04e2df7303383763f10870c42d265967b770203) suggests an explicit seed plus a uniform extension, used here for r≥5. These are transfers of proof moves, not equivalences of the arithmetic problems.

## Exact replay

Take the JavaScript from the linked all-four common bank through the definition of legal (before function bank). Append:

```js

const B=starts.map(y=>X.map(x=>P.reduce((b,p,i)=>b|((BigInt(y)+2n*BigInt(x))%BigInt(p)===0n?1<<i:0),0)));
const W=X.map((x,i)=>[x,B.map(row=>row[i])]).filter(([x,a])=>a.some(b=>b!==a[0]));
const N=W.length,pop=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
const T=new Map();
for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<N;k++)for(let l=0;l<N;l++){
 const I=(1<<i)|(1<<j)|(1<<k)|(1<<l), b=pop(W[i][1][0]|W[j][1][1]|W[k][1][2]|W[l][1][3]);
 T.set(I,Math.min(T.get(I)??29,b));
}
const T0=[...T].filter(([I,b])=>![...T].some(([J,c])=>J!==I&&(J&I)===J&&c<=b));

function optimize(r){
 const L= W.map(([x,a],i)=>[x,Math.max(0,r+1-T.get(1<<i)),Math.max(0,r+1-Math.min(...a.map(pop)))]);
 const sites=new Map(L.map(([x],i)=>[x,i]));
 const needs=X.map((x,i)=>sites.has(x)?0:Math.max(0,r+1-d[i])),base=needs.reduce((a,b)=>a+b,0),a=[];
 const Pairs=Q.map(p=>[p,X.flatMap((x,i)=>X.includes(x+p)&&legal(p,x)?[[i,X.indexOf(x+p)]]:[])]).sort((a,b)=>a[1].length-b[1].length);
 let best=Infinity,result=null,baseFloor=Infinity,states=0;
 function save(need){
  const A=Pairs.map(([p,L])=>[p,L.filter(([i,j])=>need[i]&&need[j])]).sort((a,b)=>a[1].length-b[1].length);
  let b=[];
  function go(j,L){
   if(L.length+A.length-j<=b.length)return;
   if(j===A.length){b=L.slice();return;}
   const [p,L0]=A[j];for(const [i,k] of L0)if(need[i]&&need[k]){need[i]--;need[k]--;L.push([p,i,k]);go(j+1,L);L.pop();need[i]++;need[k]++;if(b.length===A.length)return;}go(j+1,L);
  }
  go(0,[]);return b;
 }
 function visit(j,n){
  if(n+base-Q.length>=best)return;
  if(j<N){for(let v=L[j][1];v<=L[j][2];v++){a.push(v);visit(j+1,n+v);a.pop();}return;}
  if(T0.some(([I,b])=>b+a.reduce((s,v,k)=>s+((I>>k&1)?v:0),0)<r+1))return;
  states++;
  const need=needs.slice(); for(const [k,i] of sites)need[X.indexOf(k)]=a[i];
  const pairs=save(need),cost=base+n-pairs.length;
  if(cost<best){best=cost;result={a:a.slice(),base,total:base+n,pairs:pairs.map(([p,i,j])=>[p,X[i],X[j]])};}
 }
 visit(0,0);
 const left=needs.slice();for(const [x,i] of sites)left[X.indexOf(x)]=result.a[i];
 const bank=result.pairs.map(([p,x,y])=>{left[X.indexOf(x)]--;left[X.indexOf(y)]--;return [p,x];});
 for(const p of Q.filter(p=>!bank.some(([q])=>q===p))){
   const i=X.findIndex((x,i)=>left[i]&&legal(p,x));if(i<0)throw Error('missing singleton');
   left[i]--;bank.push([p,X[i]]);
 }
 let p=170;
 for(const [i,x] of X.entries())for(let j=0;j<left[i];j++){while(!prime(++p)){} bank.push([p,x]);}

 const AA=X.map(x=>bank.filter(([p,y])=>(x-y)%p===0).length);
 if(new Set(bank.map(([p])=>p)).size!==bank.length || bank.some(([p,y])=>p<=109||!prime(p)||!legal(p,y)))throw Error('illegal bank');
 if(bank.some(([p,y])=>W.filter(([x])=>(x-y)%p===0).length>1))throw Error('variable double');
 if(X.some((x,i)=>!sites.has(x)&&AA[i]+d[i]<=r))throw Error('fixed site failed');
 for(const [I,b] of T)if(b+W.reduce((s,[x],k)=>s+((I>>k&1)?AA[X.indexOf(x)]:0),0)<=r)throw Error('family can be killed');
 if(bank.length!==best)throw Error('budget');
 return {r,best,result,cap:p,states};
}

const v=[[101,733],[243,1747],[397,2957],[555,4259],[715,5653],[876,7039]];
for(const [i,[n,p]] of v.entries()){
 const q=optimize(i+1);if(q.best!==n||q.cap!==p)throw Error('wrong optimum '+JSON.stringify(q));
}
if(T0.filter(([i])=>pop(i)>1).map(([i,b])=>[i,b].join()).sort().join('|')!=='384,1|48,1')throw Error('wrong seams');
```
