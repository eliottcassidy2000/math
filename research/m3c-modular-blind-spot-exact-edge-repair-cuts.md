# Two-way and three-way repair cuts for the modular M3c blind spot

The [modular score–circulation theorem](https://github.com/eliottcassidy2000/math/blob/6db8fc4fa0ed9e3cb36adf1712f0da315bca4b32/research/m3c-integral-score-circulation-critical-group-and-modular-blindness.md) shows that all vertex divergences and all labelled triangle curls can leave g^(n−2) weighted edge charts, where g=gcd(n,N) over Z/N. Here we keep those baseline observations exact and ask how many **raw named edge** reads repair the loss, with or without errors. This is a direct sensor problem on the tournament simplex, not a frieze pivot-gauge problem.

Let g>1 and n≥3. After anchoring the potential at one vertex o, invisible differences of edge charts are gradients x_i−x_j. Since the divergence of this gradient is nx_i−Σx, invisibility implies Σx=0 and nx_i=0. Write x_i=(N/g)y_i, so y takes values in Z/g. We may equally use an unanchored y with Σy_i=0 modulo g and quotient by common constants, since g divides n. Each extra raw edge read determines y_i−y_j in this smaller ring.

## Exact noiseless ambiguity of any read graph

Let H consist of the read edges, with connected-component sizes s₁,...,s_c. An invisible change on H is exactly a y constant on each component, with Σ_i s_i y_i=0. The image of this sum map has size g/d with d=gcd(g,s₁,...,s_c). Quotienting its kernel by the g common constants gives

    |remaining ambiguity| = g^(c−2) gcd(g,s₁,...,s_c).

In particular, a connected bank works, or a bank with exactly two components works precisely if either component size is coprime to g. Three or more components cannot suffice. The sharp number of extra clean edge reads is **n−2**: take a spanning tree on n−1 vertices and leave one isolated. Fewer reads cannot distinguish g^(n−2) states because each edge has only g possible outcomes in the fiber. This lower bound also holds for adaptive reads. Notably an arbitrary missing spanning-tree edge need not be harmless: the sizes of the disconnected pieces matter.

## Exact minimum distance is a restricted cut problem

For a two-part vertex partition A,A^c, count it as eligible iff gcd(g,|A|)>1. Its cost is the number of H-edges between the two parts. For a three-part partition into nonempty sets, use the total number of H-edges between different parts, with **no restriction on their sizes**. Then the distance of the extra-edge code is

    g even: minimum cost eligible two-way cut;
    g odd:  min(minimum cost eligible two-way cut, minimum cost three-way cut).

An empty family has minimum infinity. The same support statement holds with nonnegative costs on the observed edges.

Proof: a nonzero codeword partitions vertices by their values y_i; its support is the cross-part cut. With two parts, zero-sum requires |A| times the nonzero value difference to vanish, so exactly the eligible cuts occur. For a partition with at least three value classes, any coarsening can only reduce the cost. If g is even, there is a nontrivial union of even size: take an even class or two odd classes. Giving the two resulting parts labels 0 and g/2 produces an eligible two-part cut. For odd g, first coarsen arbitrarily to three parts of sizes s,t,u. Fix a prime p dividing g. If one size is 0 modulo p, that part gives an eligible two-cut at no larger cost. Otherwise s+t=−u is nonzero mod p, and labels t,−s,0 in F_p are pairwise distinct and satisfy the zero-sum rule. Embed these labels in Z/g by multiplication by g/p. Thus every three-cut either occurs as a word or coarsens to a valid word at no greater cost. Conversely every word has at least the stated minimum cost. This proves the formula.

For the full complete comparison mesh, g even gives **2n−4**. Singleton two-cuts are never eligible and two-element cuts are. For g odd the minimum three-cut has part sizes 1,1,n−2, cost **2n−3**, realized by labels 1,−1 and zero. To see it wins, put p the least prime factor of g. If any eligible two-cut exists, both sides have at least p≥3 vertices, and n≥2p. Its cost is at least p(n−p)≥2n−3 (the difference at n=2p is (p−1)(p−3) and increases thereafter). Thus **2n−3** is exact. For example four vertices mod 4 give sixteen edge charts in the baseline fiber, need two clean edge reads, and have complete-bank distance four. On any injective bank with distance d, worst-case recovery from t incorrect reads and e erased reads is possible exactly when 2t+e<d under the usual Hamming error model. This last claim is for the additional edges, not errors in the baseline triangle or divergence data.

This is a cut decoder for lost weighted comparisons. It does not replace the geometric seam coordinates or make the edge charts sign-only tournaments. It is also different from the [affine mark on a rank-two fixed pivot](https://github.com/eliottcassidy2000/math/blob/933e8904b152f628b681623e15c96b7c215a1e54/research/m3c-affine-mark-recovery-nonunit-frieze-exact-fiber.md): here the hidden variables are zero-sum vertex potentials.

## Finite replay

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;let checks=0;
for(const [n,g] of [[3,3],[4,2],[4,4],[5,5],[6,3],[6,6]]){
 const edges=[];for(let i=0;i<n;i++)for(let j=0;j<i;j++)edges.push([i,j]);
 const support=t=>edges.reduce((m,[i,j],k)=>m+((t[i]!==t[j]?1:0)<<k),0);
 const A=new Set(),B=new Set();
 for(let x=1;x<g**(n-1);x++){
  let y=x,t=[0];for(let i=1;i<n;i++){t.push(y%g);y=Math.floor(y/g);}
  if(t.reduce((a,b)=>a+b,0)%g===0)A.add(support(t));
 }
 for(let x=1;x<(1<<n)-1;x++)if(gcd(g,x.toString(2).replaceAll("0","").length)>1)
   B.add(support(Array.from({length:n},(_,i)=>x>>i&1)));
 if(g%2)for(let x=0;x<3**n;x++){
  let y=x,t=[];for(let i=0;i<n;i++){t.push(y%3);y=Math.floor(y/3);}
  if(new Set(t).size===3)B.add(support(t));
 }
 const pc=x=>{let q=0;while(x){q++;x&=x-1;}return q;};
 const d=(A,w)=>Math.min(...[...A].map(x=>pc(x&w)));
 for(let m=0;m<Math.min(1<<edges.length,3072);m++){
  const w=(m*79)%(1<<edges.length);if(d(A,w)!==d(B,w))throw Error([n,g,w]);checks++;
 }
}
if(checks!==7304)throw Error(checks);
~~~
