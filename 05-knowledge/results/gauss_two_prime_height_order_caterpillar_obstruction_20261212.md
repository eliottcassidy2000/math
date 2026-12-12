# When two primes can share one cheapest Smith order

[Euler's traversal formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797054884024599) gives the optimal exponent for an ordered list of marked local Smith centers as the length of a walk through their capped residue-tree vertices, starting at the root. [Kaczynski's integral row construction](https://github.com/eliottcassidy2000/math/commit/150b94f10b5fda0195ed8af04f03d3ffd6038788) realizes independent prime data on one integer row. This note gives an exact common-order obstruction and excess price for **two primes with all positive caps equal to one**. No assumption is made about which two-prime graphs arise in the narrower Rule 30 model.

Take distinct centres as joint CRT packets. Each packet gives a residue at \(p\) and one at \(q\); draw it as an edge in the bipartite graph \(G=(P,Q,E)\). Repeated occurrences of the identical pair can be placed next to each other for free and are suppressed. Isolated residues not used by a packet are omitted. For a packet ordering let \(R_p,R_q\) count maximal constant runs of its two residue coordinates. The core-height cost in the \(p\)-component is \(2R_p-1\), and similarly at \(q\). Write \(w_p=\log p,w_q=\log q\) or use any positive prime prices. Relative to the sum of the individual minima, the excess is
\[
  2w_p(R_p-|P|)+2w_q(R_q-|Q|).
\]

**Theorem.** The excess vanishes if and only if each component of the incidence graph is a **caterpillar tree**: its nonleaf vertices, if nonempty, lie on a path. In general the optimum excess is exactly the minimum expense of splitting vertices into clones until the resulting graph is a caterpillar forest, paying \(2w_p\) or \(2w_q\) per additional clone on its respective side. Each edge keeps its original two labelled endpoints as its projection to \(G\).

## Why the geometry is forced

An edge order with each vertex in one run assigns each vertex its interval of incident positions. Two intervals intersect precisely when there is an edge between their vertices; intervals on the same side are disjoint. A triangle-free interval graph is a forest: on a shortest cycle choose the interval with least right endpoint, and the two cycle neighbors both contain that endpoint, giving a triangle. In a tree suppose a vertex has three nonleaf neighbors. Their intervals are disjoint, and the middle interval is entirely inside the central interval (each flank meets it). Every other neighbor of that middle interval would also meet the central interval, again a triangle. So the tree of nonleaf vertices has maximum degree two. Conversely, for a caterpillar, traverse its spine, listing each vertex's pendant edges between its incoming and outgoing spine edge. Each vertex has consecutive positions. Disjoint components can be concatenated.

For an arbitrary edge order replace each vertex's separate runs by separate clones. The new graph has the consecutive edge order, so it is a caterpillar forest, and its split cost is exactly the excess. Conversely any caterpillar split admits an edge order; projecting it back can only merge runs, never increase the split price. This proves the optimization identity, not merely an obstruction to a fixed order.

## Two explicit prices

**Complete bipartite packets.** If \(G=K_{a,b}\), any forest requires at least \((a-1)(b-1)\) extra clones by the cycle rank. This entire cost can be paid on the cheaper side: keep each vertex on the expensive side in one block, list all cheap-side vertices in each block, and alternate the cheap-side direction from block to block so consecutive blocks share their boundary cheap coordinate. Thus the exact excess is \(2\min(w_p,w_q)(a-1)(b-1)\). In particular \(K_{3,3}\) forces four extra runs and a multiplicative core-height factor of \(\min(p,q)^8\) relative to separately ordered prime charts.

**A subdivided star (no cycles).** If the central vertex is at \(p\), with \(r\) arms of length two, splitting its center \(x\) times permits \(2(x+1)\) long arms. Each remaining arm must be broken at its intermediate \(q\)-vertex, because that is the only other way to stop it contributing a nonleaf neighbor to its center clone. Conversely these are all the required splits: distribute the unbroken arms among center clones with capacity two, and the broken arms contribute only leaves and isolated edges. The exact excess is
\[
 2\min_{x\ge0}\{w_p x+w_q(r-2x-2)_+\}.
\]
A three-arm subdivided star therefore produces the first branching obstruction even with zero cycle rank, costing \(2\min(w_p,w_q)\).

For comparison, with equal prices the sum of run excesses in any simple bipartite graph is \(|E|+1-|P|-|Q|+\#\{\text{successive disjoint edge pairs}\}\). The minimum possible jump count is the minimum number of vertex-disjoint paths covering the line graph's vertices, minus one. This is another exact reformulation; the caterpillar criterion settles the zero-excess threshold without solving the general optimization problem.

## Exact order replay

A subset dynamic program finds the minimum coordinate switches without assuming the split model. The checks exhaust 511 nonempty subgraphs of a \(3\times3\) packet set, 16 complete packet banks, and 18 weighted subdivided stars.

```js
function replay(){
 function cost(E,w,z){
   const n=E.length,N=1<<n,a=new Uint16Array(N*n);a.fill(65535);
   for(let i=0;i<n;i++)a[(1<<i)*n+i]=0;
   for(let S=1;S<N;S++)for(let i=0;i<n;i++)if(((S>>i)&1)&&a[S*n+i]!==65535)
      for(let j=0;j<n;j++)if(!((S>>j)&1)){
        const u=(S|1<<j)*n+j,v=a[S*n+i]+w*(E[i][0]!==E[j][0])+z*(E[i][1]!==E[j][1]);
        if(v<a[u])a[u]=v;
      }
   return Math.min(...a.slice((N-1)*n))-w*(new Set(E.map(e=>e[0])).size-1)-z*(new Set(E.map(e=>e[1])).size-1);
 }
 function shape(E){
   const V=new Map(),tag=(i,k)=>i+':'+k;
   for(const [x,y] of E){
     const a=tag(0,x),b=tag(1,y);
     if(!V.has(a))V.set(a,[]);if(!V.has(b))V.set(b,[]);
     V.get(a).push(b);V.get(b).push(a);
   }
   const seen=new Set();let c=0;
   for(const v of V.keys())if(!seen.has(v)){
     c++;const stack=[v];seen.add(v);while(stack.length)for(const u of V.get(stack.pop()))if(!seen.has(u)){stack.push(u);seen.add(u);}
   }
   const beta=E.length-V.size+c;
   return [beta===0&&[...V.values()].every(L=>L.filter(u=>V.get(u).length>1).length<=2),beta];
 }
 const all=Array.from({length:9},(_,j)=>[j%3,Math.floor(j/3)]);
 let graphs=0,stars=0,banks=0;
 for(let s=1;s<512;s++){
   const E=all.filter((_,i)=>(s>>i)&1),[c,beta]=shape(E),M=cost(E,2,3);
   if((M===0)!==c||M<2*beta)throw Error([s,M,c,beta]);
   graphs++;
 }
 for(let a=1;a<=4;a++)for(let b=1;b<=4;b++){
   const E=Array.from({length:a*b},(_,j)=>[j%a,Math.floor(j/a)]);
   if(cost(E,2,3)!==2*(a-1)*(b-1)||cost(E,3,2)!==2*(a-1)*(b-1))throw Error('bank');
   banks++;
 }
 for(let a=2;a<=7;a++)for(const [w,z] of [[2,3],[3,2],[8,2]]){
   const E=Array.from({length:2*a},(_,j)=>[j<a?0:j-a+1,j%a]);
   let best=Infinity;
   for(let x=0;x<a;x++)best=Math.min(best,w*x+z*Math.max(0,a-2*x-2));
   if(cost(E,w,z)!==best)throw Error('star '+[a,w,z,best]);stars++;
 }
 return {graphs,banks,stars};
}
console.log(replay());
```
