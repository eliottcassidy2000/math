# Three lies on the Petersen slab: exact adaptive budgets

The [two-lie physical-edge model](gauss-petersen-slab-two-lies-and-full-fixed-profile.md) asks membership in a named pair of coordinates among six; each pair query has three distinct physical edges, and no physical edge may be reread. The signed version also has an unknown global complement of the truthful answers. With at most **three wrong replies**, the exact budgets are:

| Target | Fixed (prior) | Adaptive |
|---|---:|---:|
| Hidden coordinate | 14 | 12 |
| Hidden coordinate and global sign | 15 | 13 |

Both lower budgets pass the initial sphere bound (1392≤2048 and 3588≤4096 respectively). They fail the exact restricted-query recursion, not the unrestricted transcript count.

Here is a standalone replay. A[j] is the set of hypotheses with exactly j inconsistencies. Each option subtracts one physical copy and updates the four disjoint classes; acceptance needs both children to pass. A state at depth d must have weight at most 2^d, because its hypotheses require disjoint continuations for all remaining lie patterns of sizes at most 3−j. Early stops can be padded with unused edges: at most 13 of the 45 edges are queried. The weight test is a lower bound, not a sufficiency criterion. No symmetry or heuristic pruning is needed. To extract a decision tree retain the first successful option at each reached state.

```js
const E = [];
for (let i=0;i<6;i++) for (let j=i+1;j<6;j++) E.push((1<<i)|(1<<j));
const pc=Array.from({length:4096},(_,n)=>n.toString(2).replaceAll("0","").length);
const W=(d,e)=>1+(e>=1?d:0)+(e>=2?d*(d-1)/2:0)+(e>=3?d*(d-1)*(d-2)/6:0);
function verify(signed,D){
  const F=signed?4095:63, P=E.map(p=>signed?p|((63^p)<<6):p);
  const B=P.map((_,i)=>4**i), bad=new Set();
  const weight=(A,d)=>A.reduce((v,x,j)=>v+pc[x]*W(d,3-j),0);
  function win(stock,A,d){
    if(pc[A[0]|A[1]|A[2]|A[3]]<=1)return true;
    if(!d||weight(A,d)>2**d)return false;
    const key=[stock,...A,d].join();
    if(bad.has(key))return false;
    const options=[];
    for(let i=0;i<15;i++)if(Math.floor(stock/B[i])%4){
      const p=P[i],n=F^p;
      const a=A.map((v,j)=>(v&p)|(j?A[j-1]&n:0));
      const b=A.map((v,j)=>(v&n)|(j?A[j-1]&p:0));
      const x=weight(a,d-1),y=weight(b,d-1);
      if(Math.max(x,y)<=2**(d-1))options.push([Math.max(x,y),i,x>y?a:b,x>y?b:a]);
    }
    options.sort((x,y)=>x[0]-y[0]);
    for(const [,i,a,b] of options)
      if(win(stock-B[i],a,d-1)&&win(stock-B[i],b,d-1))return true;
    bad.add(key);
    return false;
  }
  return win(4**15-1,[F,0,0,0],D);
}
for(const [s,d] of [[false,12],[true,13]])
  if(verify(s,d-1)||!verify(s,d))throw Error("certificate failed");
```

This certifies the named physical-edge model, not the nine relative gauge reads or any claim on prime adjacency.
