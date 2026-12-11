# Erdős #52: product growth from a small boundary of prime support

**PROVED in the structured sectors below; FINITE-EXACT checks included.** [Erdős #52](https://conjectures.io/problems/erdos52-erdos-52) asks for near-quadratic sum or product growth for arbitrary integer sets. This note gets that growth from the **product alone** when squarefree prime supports have small boundary on a common tree. There is no restriction on the number or size of prime factors and no prescribed small p-adic prefix occupancy. It is a different hypothesis from [the published few-prime-factor theorem](https://arxiv.org/abs/2305.04038) or the local exponent-splitting estimates.

## 1. A weighted tree bound

Let \(A\) be a finite set of positive squarefree integers. Place the finitely many primes occurring in \(A\) at vertices of a fixed connected graph, and add a distinguished vertex \(\ast\) whose label is always zero. Orient edges once. For \(a\in A\), put \(f_a(p)=1_{p\mid a}\), \(f_a(\ast)=0\), and let \(b(a)\) be the number of edges across which \(f_a\) changes. Then
\[
                       |AA|\ \ge\ \left(\sum_{a\in A}2^{-b(a)}\right)^2.          \tag{1}
\]
In fact, write \(\bar b=|A|^{-1}\sum b(a)\). Jensen gives \(|AA|\ge |A|^2 4^{-\bar b}\). In particular \(\bar b=o(\log |A|)\) suffices for near-quadratic product growth.

**Proof.** Write \(\partial f\) for the vector of signed edge differences. At each edge independently choose a fair sign. Keep \(a\) if each of its nonzero differences has the chosen sign, forming a random set \(B\). Then \(\mathbb E|B|=\sum 2^{-b(a)}\).

Fix a product \(P=ab\). Its exponent vector \(g=f_a+f_b\), with \(g(\ast)=0\), is known. A kept pair cannot have opposite nonzero gradients on an edge. Consequently, at each edge where \(\partial g=0\), both gradients are zero; at an edge where \(\partial g\) is \(+1\) or \(-1\), there are two ordered allocations to the summands; and an edge with total \(+2\) or \(-2\) has just one. If \(\partial g\) has \(s_1\) entries of magnitude one and \(s_2\) of magnitude two, there are at most \(2^{s_1}\) compatible ordered pairs. This count overestimates harmlessly by ignoring cycle consistency: a gradient, together with the anchor, determines its vertex vector uniquely. Every compatible ordered pair survives with probability exactly \(2^{-s_1-s_2}\), since the signs on these edges are prescribed. So each product contributes expected multiplicity at most \(2^{-s_2}\le1\). Summing gives \(|AA|\ge\mathbb E|B|^2\ge(\mathbb E|B|)^2\).

There is also an exact geometric refinement before restricting back to \(A\). Let \(U=\{p:v_p(P)=1\}\). Inside \(U\), a compatible pair must assign all vertices of each connected component to the same summand, or an edge would have opposite gradients. Vertices outside \(U\) are fixed in both summands. Thus over all squarefree pairs on the same primes the number of compatible ordered representations is exactly \(2^{c(U)}\), where \(c(U)\) counts the components of the graph induced by \(U\). Since \(s_1=|\partial U|\), their total expected multiplicity is \(2^{c(U)-|\partial U|-s_2}\). The anchor ensures every component meets at least one cut edge.

**Choosing the graph.** For the mean-bound version, attach to each pair of prime vertices the normalized Hamming distance between its two incidence columns across \(A\), and use the all-zero incidence column for \(\ast\). The total weight of a chosen graph equals \(\bar b\). A minimum spanning tree therefore minimizes the mean-bound cost among connected observation graphs. Identical incidence columns cost zero to join, so a large bank of perfectly co-occurring primes does not itself incur a loss. This criterion can be evaluated on the columns without manipulating the sizes of the integers.

**Runs on a prime ordering.** Put the primes on a path, with zero-labelled endpoints (one is the anchor, and the other has prescribed label zero). If every support has at most \(k\) intervals in this same ordering, then \(b(a)\le2k\), hence \(|AA|\ge |A|^2/16^k\). When \(k=o(\log |A|)\) this settles the near-quadratic estimate in that family, even if each interval is arbitrarily long. Exponential dependence on \(k\) is necessary in some form: all squarefree divisors of a product of \(2k\) different primes have at most \(k\) runs, \(|A|=4^k\), and \(|AA|=9^k\).

## 2. Single intervals improve to a constant \(1/8\)

Assume every prime support is one nonempty interval in a common ordering. Represent it as a half-open interval \([l,r)\) of prime indices. Two disjoint intervals *touch* when an end equals the other's start. The graph of touching pairs on the \(n\) intervals is triangle-free: three pairwise disjoint intervals arranged left to right cannot have their first and third touch. By Mantel's bound, at least \(\binom n2-\lfloor n^2/4\rfloor\) distinct unordered pairs do not touch.

For a non-touching pair, the union and intersection (read from the product) determine the pair up to at most two unordered possibilities. If there is a gap the component intervals are prescribed. If the intersection is nonempty, the union and intersection give the two starts and the two ends, and there are at most two ways to pair them. Touching pairs have empty intersection but contiguous union, so their products do not mix with these cases. Diagonal pairs give \(n\) separate products, each with a unique unordered squarefree split. Hence
\[
             |AA|\ \ge\ n+\frac{\binom n2-\lfloor n^2/4\rfloor}{2}\ \ge\ n^2/8.
\]
An empty support (the value 1) may be discarded if present; the same asymptotic constant follows. No optimality is claimed for the constant.

## 3. Larger exponents and local split alphabets

The sign filter also works for non-squarefree \(A\). Give \(a\) its integer valuation vector \(f_a\) and let \(b\) bound the number of nonzero jumps in \(\partial f_a\). At each edge, for each sign separately, form the alphabet of observed magnitudes with zero adjoined. Suppose every nonzero sum in each such alphabet has at most \(M\) ordered representations within the alphabet, with \(M\ge2\). Then
\[
                              |AA|\ge |A|^2/M^{2b}.                                \tag{2}
\]
Indeed a product with \(s\le2b\) nonzero jumps admits at most \(M^s\) compatible ordered pairs. Its expected multiplicity is at most \((M/2)^s\le(M/2)^{2b}\), whereas the expected total kept pair count is at least \(|A|^2/2^{2b}\). For bounded jump magnitude \(L\ge1\), one can take \(M=L+1\). Sparse jumps with arbitrary huge sizes can instead have \(M=2\) if their magnitudes plus zero have at most two ordered representations per nonzero sum. This is a bound on the **difference of neighboring valuations**, not on their individual heights or prime support sizes.

The boundary hypothesis is substantive. A family whose prime-incidence columns are well separated in every tree need not have small cut cost. For such inputs this proof does not replace the additive side of the sum-product problem.

## 4. Exact replay

Run the following with Node.js. It checks (1) on all nonempty support subfamilies on one to four prime vertices across 33 recursively labelled trees anchored at zero, for 1,574,403 comparisons. Separately it checks all 32,767 nonempty families of intervals on five primes; 30,720 observed non-touching product fibers (counted across families) have two unordered splits and none has more. Products are encoded by carry-free ternary valuation vectors.

```js
const vec=(x,m,base)=>{let r=0;for(let j=0;j<m;j++)r+=(x>>j&1)*base**j;return r};
let trees=0,families=0,singleRuns=0,largeFibers=0;
function eachTree(m,f){
  const parent=[];
  function visit(i){
    if(i===m){f(parent);return;}
    for(let j=-1;j<i;j++){parent[i]=j;visit(i+1);}
  }
  visit(0);
}
for(let m=1;m<=4;m++)eachTree(m,parent=>{
  trees++;
  const N=1<<m,R=Array.from({length:N},(_,x)=>vec(x,m,3));
  const w=R.map((_,x)=>2**(m-parent.filter((p,j)=>(x>>j&1)!==(p<0?0:x>>p&1)).length));
  for(let mask=1;mask<1<<N;mask++){
    const A=R.map((_,x)=>x).filter(x=>mask>>x&1), sums=new Set();
    for(const x of A)for(const y of A)sums.add(R[x]+R[y]);
    const W=A.reduce((s,x)=>s+w[x],0);
    if(sums.size*4**m<W*W)throw Error("tree bound");
    families++;
  }
});
const m=5, I=[];
for(let a=0;a<m;a++)for(let b=a+1;b<=m;b++)I.push([a,b,vec((1<<b)-(1<<a),m,3)]);
for(let f=1;f<1<<I.length;f++){
  const L=I.filter((_,j)=>f>>j&1),seen=new Map();
  for(let i=0;i<L.length;i++)for(let j=i;j<L.length;j++){
    const [a,b,x]=L[i],[c,d,y]=L[j];
    if(b===c||d===a)continue;
    const k=x+y,z=(seen.get(k)||0)+1;
    if(z>2)throw Error("non-touching product has three splits");
    seen.set(k,z);
  }
  if(8*seen.size<L.length**2)throw Error("single-run bound");
  largeFibers+=Array.from(seen.values()).filter(v=>v===2).length;
  singleRuns++;
}
console.log({trees,families,singleRuns,largeFibers});
```
