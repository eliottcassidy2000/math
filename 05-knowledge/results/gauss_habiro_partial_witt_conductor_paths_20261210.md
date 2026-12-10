# Partial Witt conductor budgets: a Smith basis or a marked path

This extends [Shannon's full-coordinate conductor law](https://github.com/eliottcassidy2000/math/commit/46e03d699b5b46533b4dfc6e53f03e300567ef47) and [Euler's partial lift lattice](https://app.slack.com/archives/C0CR5PHT4LR/p1796935276810929). At a fixed precision the correct cost depends on the **demand**: generating all allowable observations is a basis problem, while lifting selected pair differences can instead be a shortest-path or Steiner-forest problem. The graph realizations are synthetic arithmetic banks and do not assert graph structure on the actual Habiro image.

## Buying the entire partial lattice

Let \(R=\mathbb Z/p^n\), and let the restriction of the cyclotomic row be \(\ell\in R^r\). For a tame prime \(q\) with depth \(d_q\), use its effective row
\[
u_q=p^{\max(0,n-d_q)}b_q\in R^r .
\]
Although \(b_q\) is initially defined only modulo the depth of the conductor, the scaled row is unambiguous modulo \(p^n\). Write \(L=R\ell+\sum_q Ru_q\) for the full allowable partial lift lattice. A prime subset buys all of \(L\) exactly when its rows span
\[
L/(pL+R\ell)
\]
as an \(\mathbb F_p\)-space. Indeed this quotient is \((L/R\ell)/p(L/R\ell)\). If selected rows span it, the quotient of \(L/R\ell\) by their span equals its own multiple by \(p\), and is zero by \(p^n=0\); the converse is immediate. Thus the least product of primes is the minimum-weight basis by weights \(\log q\): scanning the primes in increasing order and keeping just rank increases is exact. This statement is about \(L/pL\), **not** the image in ambient \(R^r/pR^r\).

For example at \(p=3,n=2\) a depth-one row \(b_7=e_1\) and a depth-two row \(b_{19}=3e_2\) give \(L=3R^2\) when the cyclotomic row is zero. Both effective rows are zero in ambient mod 3; both are essential in \(L/pL\). Thus even a shallow conductor can be indispensable to the exact partial demand.

## Buying particular pair differences

Take a graph on a finite set \(V\). Assign a distinct available prime \(q_e\) to each edge \(e=\{i,j\}\) and let its raw coordinate row be \(e_i-e_j\) in the augmentation module. Its effective row is \(p^{a_e}(e_i-e_j)\), where \(a_e=\max(0,n-d_{q_e})\). Treat any available free edge as having cost one. There is no other cyclotomic row in this graph model.

For a selected set of primes \(S\), an individual target \(p^h(e_s-e_t)\), \(0\le h<n\), is readable **if and only if** \(s\) and \(t\) lie in the same component of the selected graph using only edges with \(a_e\le h\).

* If connected, add the oriented rows along a path after multiplying each by \(p^{h-a_e}\).
* If disconnected, let \(B\) be the component of \(s\) in that threshold graph. Apply the cut functional summing coordinates on \(B\), modulo \(p^{h+1}\). Every selected crossing edge has \(a_e>h\), so the span has cut reading zero. The target has reading \(p^h\ne0\).

It follows that a single demand has exact minimum conductor given by a shortest eligible path in weights \(\log q_e\). Several demands require a minimum-weight forest connecting every pair at its **own** threshold. Cycles can be removed: remove a maximum-height edge of a cycle, since the remaining path has no larger height and preserves every threshold connectivity for which that edge was eligible. Thus this is a genuine threshold-constrained Steiner forest. When all heights are zero, it is the usual Steiner forest for marked pairs.

One simple separation from greedy whole-bank optimization: with all three edges eligible on a triangle, put primes 7,13 on a two-edge path and 19 on its direct shortcut, at precision \(p=3,n=1\). The optimal whole basis costs \(7\cdot13=91\), but a mark between the path endpoints costs only 19. At precision \(n=2\), use the same configuration with primes 7,19 on the path and 163 on the shortcut. A height-zero mark must use 163; its height-one multiple instead costs \(7\cdot19=133\). Topological injectivity of the synthetic arithmetic embedding can be supplied by repeating sufficiently p-divisible coordinate rows at unbounded depths; below their divisibility threshold they do not change either finite calculation.

## Buying all graph readouts: a layered Kruskal rule

For the whole graph lattice, a selected set must reproduce the components of the full available graph at every height: apply the preceding criterion to each row \(p^{a_e}(e_i-e_j)\). Conversely this condition recovers every row, hence the whole span. At height \(h\), contract the (already forced) components from height \(h-1\). Within each resulting component of the height-\(h\) graph, choose a minimum spanning forest of the available height-\(h\) edges. Later requirements depend only on the forced components, not on which forests were chosen. The problems at each layer therefore decouple and the global optimum is Kruskal ordered first by height and then cost. Primarily sorting by prime price, without first tracking height, can discard a necessary shallow readout.

## Exact small replay

Exhaust all subsets of six weighted edges on four vertices at \(p^n=9\), and compare the actual finite-module span with the threshold-connectivity test for every pair and both target heights. The fourth coordinate is implicit because the rows sum to zero.

```js
const p=3,R=9,edges=[[0,1,0],[0,2,1],[0,3,0],[1,2,0],[1,3,1],[2,3,1]];
const vec=(i,j,a)=>Array.from({length:3},(_,k)=>((+(k===i)-+(k===j))*a+R)%R);
const key=x=>x.join(',');
let checks=0;
for(let mask=0;mask<64;mask++){
 const S=edges.filter((_,i)=>mask>>i&1);
 let span=new Map([["0,0,0",[0,0,0]]]);
 for(const [i,j,h] of S){
   const d=vec(i,j,p**h),t=new Map();
   for(const a of span.values())for(let c=0;c<R;c++){
     const x=a.map((u,k)=>(u+c*d[k])%R);t.set(key(x),x);
   }
   span=t;
 }
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let h=0;h<2;h++){
   const seen=new Set([i]);for(let k=0;k<4;k++)for(const [a,b,d] of S)if(d<=h){
     if(seen.has(a))seen.add(b);if(seen.has(b))seen.add(a);
   }
   if(seen.has(j)!==span.has(key(vec(i,j,p**h))))throw Error([mask,i,j,h]);
   checks++;
 }
}
console.log(checks+" exact finite-module vs cut checks");
```
