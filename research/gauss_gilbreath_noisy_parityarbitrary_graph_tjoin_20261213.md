# Noisy parity reads on an arbitrary endpoint graph

The [mixed triangle](https://github.com/eliottcassidy2000/math/commit/ee4287c5f42213ea6233fc2104d2eb062dd72d93) shows that price heterogeneity can make it valuable to switch between direct gap and endpoint banks. The following separates this phenomenon from the presence of algebraic cycles alone.

Each vertex v has an arbitrary binary label x_v. A read of edge uv returns x_u+x_v mod 2, possibly flipped; reads may repeat and at most e replies can lie. A label read is an edge to a fixed grounded vertex. The target is sum_(v in T) x_v mod 2; include the ground in T if necessary so that |T| is even. Assume the target is nonconstant and each graph component contains an even number of T vertices (otherwise it is not identifiable even without errors). Let tau denote the minimum cost of a T-join (an edge set whose odd-degree vertex set is T), with positive edge prices.

**Fixed reads:** for any costs the exact optimum is (2e+1)tau.
**Adaptive lower bound:** for any costs it is at least (e+1)tau+e gamma, where gamma is the cheapest edge price appearing in a cut with an odd number of T vertices on one side.
**Adaptive reads at uniform unit prices:** the exact optimum is (e+1)tau+e. In particular, even on cyclic graphs the only statistic needed for unit-price worst-case cost is the ordinary minimum T-join length. This extends the [forest and disjoint-witness formulas](https://github.com/eliottcassidy2000/abstract-structures/commit/39822bde39e49fce0d25d4986253c582f9b0cee1); arbitrary graph cycles need not furnish disjoint witnesses. It does not give the exact weighted adaptive value or a statement on the realization of prime tapes.

## All breaks of the target are odd cuts

The set S of vertices whose labels differ between two tapes changes exactly the read types in delta(S). Their target differs exactly when |S∩T| is odd. If using the ground, replace S by its complement when necessary: the cut and oddness are unchanged because |T| is even. Thus all odd cuts genuinely occur between opposite tapes.

For a fixed bank with multiplicities n_f, opposite target tapes have Hamming distance sum_(f in delta(S)) n_f. Separation against e lies is equivalent to all these distances being >=2e+1: below that bound the two Hamming balls meet, and at or above it they are disjoint. Scaling by 2e+1 gives a feasible point of the T-join dominant. The [Edmonds–Johnson odd-cut theorem](https://doi.org/10.1007/BF01580113) identifies its minimum positive linear cost with tau. Repeating each edge of an optimal join 2e+1 times and taking its majority attains the lower bound. The XOR of those truthful edge bits equals the target because all nonterminals have even degree.

## An adaptive adversary waits for the last critical cut

Follow all-zero replies as on the zero tape. At termination, every odd cut must have been read at least e+1 times, since otherwise the taped flip across that cut is still feasible. Locate the query that first makes this true simultaneously for all odd cuts and choose a last-critical cut S whose previous count was exactly e. The costs of the prefix including that query are at least (e+1)tau by the same scaled dominant. Now actually answer 1 to that query and every subsequent read of delta(S), and answer 0 elsewhere. The S-flipped tape needs exactly the e earlier lies, while the zero tape is consistent until the (e+1)st new crossing of delta(S). So e additional crossings after the critical query are mandatory, costing at least e gamma. Only the prescribed prefix is borrowed from the all-zero branch; after the critical query the algorithm is allowed to take any route. This argument requires neither disjoint witnesses nor a fixed linear bank.

At unit price, use a minimum T-join of tau edges and solve them in sequence. With remaining budget h, stop each edge when an answer has h+1 confirmations; deduct its minority count from h and continue. The total cost of all edge blocks is at most (e+1)tau+e (each costs at most e+1 plus its minority count, and the sum of minority counts is at most e). This matches the arbitrary-graph lower bound. An alternate read path can be useful in weighted examples and yet cannot save on this unit-price minimax benchmark.

## Exact replay

This is a check, not the proof. It enumerates all simple graph menus up to four vertices, all nonzero identifiable targets, and restricted error budgets. Fix the first vertex label to zero by global complementation (targets are even). The solver can ignore a query once its bit is known: a truthful answer is available to the adversary and adds no restriction on any currently feasible tape. A reply count over e on one side already determines the bit. Every legal branch below is finite.

```js
function parity(x){let s=0;for(;x;x&=x-1)s^=1;return s}
function optimum(Q,T,n,e){
 const tapes=Array.from({length:1<<(n-1)},(_,i)=>i<<1);
 const memo=new Map;
 function go(a){
   const key=a.join("");if(memo.has(key))return memo.get(key);
   let targets=0;
   for(const x of tapes){
      let cost=0;for(let j=0;j<Q.length;j++)cost+=a[j*2+1-parity(Q[j]&x)];
      if(cost<=e)targets|=1<<parity(T&x);
   }
   if(targets!==3)return 0;
   let v=Infinity;
   for(let j=0;j<Q.length;j++){
      if(Math.max(a[2*j],a[2*j+1])>e)continue;
      let w=a.slice(),y=a.slice();w[2*j]++;y[2*j+1]++;
      v=Math.min(v,1+Math.max(go(w),go(y)));
   }
   memo.set(key,v);return v;
 }
 return go(Array(2*Q.length).fill(0));
}
let checks=0;
for(let n=2;n<=4;n++){
 const all=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)all.push((1<<i)|(1<<j));
 for(let m=1;m<(1<<all.length);m++){
    const Q=all.filter((_,i)=>m>>i&1), tau=new Map;
    for(let a=1;a<(1<<Q.length);a++){
       let t=0,b=0;for(let j=0;j<Q.length;j++)if(a>>j&1){t^=Q[j];b++}
       if(t)tau.set(t,Math.min(tau.get(t)??Infinity,b));
    }
    for(const [T,k] of tau)for(let e=0;e<=(n<4?3:1);e++){
       const o=optimum(Q,T,n,e);
       if(o!==(e+1)*k+e)throw Error(JSON.stringify({Q,T,k,e,o}));
       checks++;
    }
 }
}
console.log({checks});
```
