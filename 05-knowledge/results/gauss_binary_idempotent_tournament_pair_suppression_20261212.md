# Which inner tournaments suppress the mixed odd-triple probe?

In [Hadamard's sharp repair example](https://github.com/eliottcassidy2000/math/commit/278e1603f97cfc77f51cad5827c432c3a671cd3e), replacing a carousel's slots by Paley(7) removes the entire two-plus-one triple channel modulo two. This is exactly a binary idempotence condition. Its parity-relaxed carriers are classified by complementary maximal totally singular spaces, with an exact count and a mod-eight obstruction. Integer regularity is stricter: order 9 passes the quadratic-form test and has 17,280 labelled parity carriers, but **none is regular**.

## What the mixed triple reads

Let the outer tournament \(R\) be regular of odd order \(a\), and replace each of its vertices by the same regular tournament \(U\) of odd order \(s=2m+1\). Write \(b(B)\) for the number of odd common-predecessor-minus-successor imbalances on triples of a regular tournament \(B\). A triple entirely inside one child has its original imbalance. For a triple in three different children, the contribution from other children is \(s\) times the base imbalance and the contributions from the three occupied children cancel: either there is no source or sink in their induced triangle, or one of each with equal local degree \(m\).

In a two-plus-one triple with the pair inside one child, the other unmarked children contribute equally to common predecessors and successors by regularity of \(R\). If the pair's child beats the other one, its contribution is the number \(c_{ij}\) of common predecessors inside the pair's child, and the other child subtracts \(m\). If it loses, the sign reverses and common successors replace predecessors, but regularity makes the two common-neighbor counts equal. Consequently, with \(P(U)=\#\{i<j:c_{ij}\not\equiv m\bmod2\}\), the exact count is
\[
 b(R[U])=a\,b(U)+s^3 b(R)+a(a-1)s\,P(U).
\]
This separates all three support patterns, and generalizes the formula for the [carousel inner factor](https://github.com/eliottcassidy2000/math/commit/57a3fb1ccd21e0d4382ce1d709125c48fa72b089).

## Binary idempotents and quadratic spaces

Write \(A\) for the zero-diagonal adjacency matrix over \(\mathbb F_2\). Relax integer regularity to \(A\mathbf1=(m\bmod2)\mathbf1\), hence every indegree also has that parity. Over \(\mathbb F_2\),
\[
 A+A^{\mathsf T}=I+J,\qquad
 AA^{\mathsf T}=A^2+A+mJ.
\]
Thus \(P(U)=0\) for an integer-regular \(U\) exactly if \(A^2=A\).

For the parity-relaxed class, set \(W=\mathbf1^\perp\) with its dot product and \(q(x)=|x|/2\bmod2\) for even-weight \(x\). This is a nondegenerate quadratic form with polar form the dot product (see [Wood, quadratic forms on even-weight codes](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/woodj.pdf#page=13)). The idempotent restricts on \(W\) to a projection \(P\) with \(P^{\mathsf T}=I+P\). The quadratic refinement \(q_P(x)=\langle x,Px\rangle\) has the same polar form as \(q\). For \(w_i=\mathbf1+e_i\), the zero adjacency diagonal gives \(q_P(w_i)=m=q(w_i)\) in \(\mathbb F_2\). As the \(w_i\) span \(W\), the two forms agree. Both image and kernel of \(P\) are then totally singular of dimension \(m\), since they are complementary isotropic subspaces.

Conversely an ordered complementary pair of totally singular \(m\)-spaces determines its projection \(P\); its adjoint is the complementary projection because the summands are isotropic and pair perfectly. Extend \(P\) by \(A\mathbf1=m\mathbf1\). Then \(A+A^{\mathsf T}=I+J\) and the same diagonal calculation gives zero diagonal. Thus it is exactly a labelled parity-regular idempotent tournament matrix. Converse exchanges the two singular spaces.

The sum \(\sum_{x\in W}(-1)^{q(x)}=\mathrm{Re}(1+i)^s\) is \(+2^m\) iff \(s\equiv1,7\bmod8\); these are exactly the split cases (in a hyperbolic plane the character sum is 2, and the anisotropic plane gives \(-2\)). For \(m\ge1\) in the split case the number of labelled matrices is
\[
 2^{1+m(m-1)/2}\prod_{j=1}^{m-1}(2^j+1).
\]
For the count, double-count nonzero singular vectors in maximal totally singular spaces. The number of such vectors is \((2^m-1)(2^{m-1}+1)\), and through each the space of remaining choices is the split space two dimensions lower. This gives \(2\prod_{j=1}^{m-1}(2^j+1)\) first summands. For a fixed first summand, write any complement as a graph relative to one chosen totally singular complement. Its graph map has an alternating matrix (symmetric with zero diagonal in characteristic two), giving \(2^{m(m-1)/2}\) choices. The singleton case has one matrix.

## Why the first even-degree split case is not regular

For \(s=9\), integer regularity gives degree 4. Any two out-neighborhoods are distinct (one contains the beaten vertex, the other does not), so an even common-out count is either 0 or 2. Each row sums to 12 common-out incidences over the other vertices, hence there are exactly two zero intersections per vertex. Let \(H\) be their undirected adjacency matrix. Over the reals,
\[
 AA^{\mathsf T}=2(I+J-H).
\]
Positive semidefiniteness forces every eigenvalue of the 2-regular graph \(H\) on \(\mathbf1^\perp\) to be at most 1. If \(H\) is disconnected it has a second eigenvalue 2; if connected it is \(C_9\) and has eigenvalue \(2\cos(2\pi/9)>1\). Both are impossible.

For comparison Paley(7) has \(m=3,c_{ij}=1\) everywhere, so it is an actual regular carrier. Its seven in-neighborhoods and seven out-neighborhoods are 14 distinct triples: duplicates of one type contradict common-neighbor count 1, and equality between an in- and an out-neighborhood would force the two corresponding out-neighborhoods to be disjoint. Thus \(b(U)=14\); with outer carousel \(b(R)=0\), giving \(b(R[U])=14a=2n\) as in the sharp example. In contiguous block order an ordinary carousel differs in seven internal and six boundary edges per block, giving a concrete \(13a\) upper repair. The \(98a(a-1)\) diamonds formed by an internal triangle plus an outside vertex give a \(7a\) lower repair: any internal arc meets at most \(14(a-1)\) of these diamonds, and any cross arc at most 12. These constants are not claimed to be exact.

## Exact checks at orders 3, 5, 7, 9 (Node.js)

Enumerate the doubly even subspaces directly, then the ordered complementary pairs. The check distinguishes the parity-relaxed and actual integer-regular counts.

~~~js

const pc=x=>{let i=0;for(;x;x&=x-1)i++;return i;},dot=(x,y)=>pc(x&y)&1;
function census(n){
 const m=(n-1)>>1,one=(1<<n)-1;
 const domain=Array.from({length:one},(_,i)=>i+1).filter(x=>pc(x)%4===0);
 let spaces=[[0]];
 for(let d=0;d<m;d++){
   const dict=new Map();
   for(const U of spaces)for(const v of domain)if(!U.includes(v)&&U.every(u=>!dot(u,v))){
    const X=U.concat(U.map(u=>u^v)).sort((a,b)=>a-b);dict.set(String(X),X);
   }
   spaces=[...dict.values()];
 }
 let count=0,reg=0,example;
 for(const U of spaces)for(const V of spaces)if(!U.slice(1).some(x=>V.includes(x))){
  count++; const set=new Set(V),rows=Array(n).fill(0);
  for(let j=0;j<n;j++){
    const w=one^(1<<j),u=U.find(x=>set.has(w^x)); if(u===undefined)throw Error("no decomposition");
    const y=u^((m&1)?one:0);
    for(let i=0;i<n;i++)if(y>>i&1)rows[i]|=1<<j;
  }
  if(rows.every(row=>pc(row)===m)){reg++;example??=rows;}
 }
 return {n,L:spaces.length,count,reg,example};
}

for(const [n,L,count,reg] of [[3,0,0,0],[5,0,0,0],[7,30,240,240],[9,270,17280,0]]){
 const r=census(n);
 if(r.L!==L||r.count!==count||r.reg!==reg)throw Error("census");
 console.log(r);
}
~~~
