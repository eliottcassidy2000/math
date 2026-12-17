# Exact routing tradeoffs on the fixed 14-prime width-83 bank

Keep the [same 336 suffixes and 14 prime masks](https://github.com/eliottcassidy2000/math/blob/3ebbf36459c92d7fb8da0797166d146e227232a2/research/collatz-width83-dyadic-only-72-70-sharp-fixed-prime-banks.md). A route is one fixed permutation of the bank, stopped at the first veto. It may depend on a specified label of the suffix, but it cannot inspect the actual Pell residue. This extends the [parity and one-threshold routing comparison](https://github.com/eliottcassidy2000/math/blob/b9728ba483d8c53d7e27d9ae5b7a1b1d658e53a0/research/collatz-14-prime-audit-parity-and-threshold-ordered-cost.md).

| Maximum routes | Odd count only | Branch and odd count |
|---:|---:|---:|
| 1 | 1079 | 1079 |
| 2 | 848 | 845 |
| 3 | 822 | 812 |
| 4 | 804 | 784 |
| 5 | 804 | 775 |
| 6 | 804 | 768 |
| 7 or more | 804 | 764 |

Consequences: **848** is optimal even for an arbitrary one-bit function of the count, not only threshold functions. There are two optimizing count partitions, singling out either 53 or \(\{53,57\}\) from the other counts. The three-route count optimum is uniquely \(\{53,57\}\mid\{54,56\}\mid\{55\}\) at 822. The best three contiguous count intervals take 824. If both the branch and count are known, four order choices suffice for **784**. Write \(A,B\) for the two branches. The unique four-route atomic partition is
\[
 \{A53,B53\}\mid\{A54,B55\}\mid\{A55,B56\}\mid\{A56,A57,B54\}.
\]
Its component costs are 405, 173, 61, and 145. Count 57 need not have its own order to reach the full count-only optimum.

## Charge the route lookups as well

A binary routing tree may ask any yes/no question about the allowed labels. Charge \(\lambda\) for each route-bit read by one suffix, and one unit per prime verdict. The lower convex frontiers below are coordinates (total bit reads, total prime tests) over the entire corpus:

- Count only: \((0,1079),(336,848),(527,804)\). The price breakpoints in increasing order are \(44/191,11/16\).
- Branch and count: \((0,1079),(336,845),(561,784),(597,778),(636,773),(828,764)\). Breakpoints are \(3/64,5/39,1/6,61/225,39/56\). At a breakpoint the adjacent choices tie.

For example the 784 plan asks first whether the count is 53. That lets 192 suffixes stop routing after one bit. Among the other 144, separate the 63 members of \(\{A54,B55\}\) by a second bit, and ask a third bit only on the remaining 81. The total is \(336+144+81=561\). There is no need to charge every suffix two bits just because four routes are used. This cost model charges looking up a label, not the original computation that maintains branch and count.

## Exact optimality

Treat each nonempty label class as an atom. On any union \(X\), \(C(X)\) is the optimal one-order cost by the linked prime-subset recurrence. Every \(k\)-route classifier partitions the atoms. In the DP, choose its part containing the least remaining atom, add that part's \(C\), and recurse on the complement with \(k-1\) routes. The least-atom condition counts each unlabeled partition once. Splitting a class of identical available labels is not permitted.

For the price frontier, the leaf at \(X\) contributes \((0,C(X))\). A split \(X=L\sqcup R\) combines two child points with one further bit per row in \(X\). Dominated points can be discarded at once since the two coordinates add independently. The lower convex hull gives the optimum for nonnegative prices. Neither recurrence changes a prime mask or improves the Collatz exclusion itself.

## Replay

After the linked `census`, `order`, and `rowSets`, append:

```js
function route(c,f,B,M,key){
 const K=[...new Set(c.R.map(key))].sort(),n=K.length,F=(1<<n)-1,C=new Array(F+1),ord=new Array(F+1);
 const at=c.R.map(key).map(x=>1<<K.indexOf(x));
 for(let x=1;x<=F;x++){let ans=f(at.flatMap((y,i)=>x&y?[i]:[]),M,B);C[x]=ans[0];ord[x]=ans[1];}C[0]=0;
 const best=Array.from({length:n+1},()=>new Int32Array(F+1).fill(100000)),count=Array.from({length:n+1},()=>new Uint32Array(F+1)),pick=Array.from({length:n+1},()=>new Int32Array(F+1));
 best[0][0]=0;count[0][0]=1;
 for(let k=1;k<=n;k++)for(let x=1;x<=F;x++){
  const a=x&-x;
  for(let y=x;y;y=(y-1)&x)if(y&a){
    const v=C[y]+best[k-1][x^y];if(v<best[k][x]){best[k][x]=v;count[k][x]=count[k-1][x^y];pick[k][x]=y;}else if(v===best[k][x])count[k][x]+=count[k-1][x^y];
  }
 }
 const explain=(k,x)=>{let out=[];while(k){let y=pick[k--][x];out.push([K.filter((_,i)=>y&(1<<i)),C[y],ord[y]]);x^=y;}return out;};
 return Array.from({length:n},(_,i)=>[i+1,best[i+1][F],count[i+1][F],explain(i+1,F)]);
}
function pareto(c,order,B,M,key){
 const K=[...new Set(c.R.map(key))].sort(),n=K.length,F=(1<<n)-1,D=new Array(F+1);
 const atoms=c.R.map(key).map(x=>1<<K.indexOf(x));D[0]=[];
 for(let x=1;x<=F;x++){
  const a=x&-x,ids=atoms.flatMap((y,i)=>x&y?[i]:[]),w=ids.length;
  const cost=order(ids,M,B)[0], d=new Map([[0,[0,cost,K.filter((_,i)=>x>>i&1)]]]);
  for(let y=(x-1)&x;y;y=(y-1)&x)if(y&a)for(const l of D[y])for(const r of D[x^y]){
   const t=w+l[0]+r[0],v=l[1]+r[1];if(!d.has(t)||d.get(t)[1]>v)d.set(t,[t,v,[l[2],r[2]]]);
  }
  let z=Infinity;D[x]=[...d.values()].sort((a,b)=>a[0]-b[0]).filter(x=>x[1]<z&&(z=x[1],true));
 }
 const points=D[F], hull=[];
 for(const j of points){while(hull.length>1){const b=hull.at(-1),a=hull.at(-2);if((a[1]-b[1])*(j[0]-b[0])>(b[1]-j[1])*(b[0]-a[0]))break;hull.pop()}hull.push(j);}
 return {points,hull};
}
const bank=[7,29,31,127,769,2017,2377,2521,3583,4801,5119,51199,52609,131071];
const summary=x=>x.map(y=>y.slice(0,3)), hull=x=>x.hull.map(y=>y.slice(0,2));
const a=r=>r[2],b=r=>r[0]+":"+r[2];
const z=[summary(route(census,order,bank,rowSets,a)),summary(route(census,order,bank,rowSets,b)),hull(pareto(census,order,bank,rowSets,a)),hull(pareto(census,order,bank,rowSets,b))];
if(JSON.stringify(z)!=="[[[1,1079,1],[2,848,2],[3,822,1],[4,804,1],[5,804,1]],[[1,1079,1],[2,845,2],[3,812,1],[4,784,1],[5,775,1],[6,768,1],[7,764,2],[8,764,4],[9,764,1]],[[0,1079],[336,848],[527,804]],[[0,1079],[336,845],[561,784],[597,778],[636,773],[828,764]]]")throw Error(JSON.stringify(z));
```
