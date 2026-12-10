# Exact frame controls: one moving Frobenius mark, and adjacent-trace companions (2026-12-10)

A marked local basis is useful only if it preserves the operators one intends to compare. These are two proved controls for that principle. Neither identifies actual crystalline realizations between primes, supplies an analytic comparison, or constructs an absolute shtuka.

## 1. Exact full-split fibers with one moving mark after a frame

Let \(R=\mathbb Z/p^a\), and take \(d+2\) labelled primitive forms on \(R^d\). Suppose the first \(d\) are a basis and the next has unit coordinates in that basis. Those \(d+1\) projective forms normalize uniquely to \(e_1,\ldots,e_d,\mathbf 1\) up to the scalar already quotiented out of projectivity. Thus no nontrivial projectivity remains on the final mark \(x=(x_1,\ldots,x_d)\). Choose a unit coordinate, say \(x_1\), and normalize it to 1. The choice can be made from the table (take the first unit coordinate).

**Claim.** The full-split subset table determines exactly the labelled depth-\(a\) residue tree of the coordinate values \(0,1,x_2,\ldots,x_d\), with anchors 0 and 1 fixed, and the number of configurations producing that table is
\[
 \prod_{C\ {\rm nonleaf}}(p-t(C))_{b(C)-t(C)}.
\]
Here \(b(C)\) counts its occupied child classes and \(t(C)\) the child classes containing either of the two fixed anchors. The falling factorial counts the labelled, non-anchor child classes assigned distinct digits.

**Proof.** The table gives the base-\(p\) log size of each row span. Quotient by the selected coordinate forms, leaving a subset \(I\) of coordinates. With only \(x\) present, the log size of its span on \(I\) is \(a-\min_{i\in I}v_p(x_i)\). With \(\mathbf1\) and \(x\) present and \(I\ne\varnothing\), pivot at any \(i_0\in I\) using the unit row \(\mathbf1\). The remaining row has coordinates \(x_i-x_{i_0}\), so the log size is
\[
 a+\left(a-\min_{i,j\in I}v_p(x_i-x_j)\right).
\]
Use truncated valuation \(v_p(0)=a\). The minimum is \(a\) for a singleton; pair differences relative to a pivot have the same minimum as all pair differences. The empty \(I\) contributes zero. Adding back the selected coordinate directions adds their ordinary free-module contribution. These cases recover all coordinate valuations and pair-distance valuations, and conversely compute every possible table entry. Reduction modulo \(p^h\) is precisely the partition into classes of values whose difference has valuation at least \(h\). Assigning the child digits independently yields the count. This is the exact full-table complement to [Euler's coordinate-depth cycle phases](https://app.slack.com/archives/C0CR5PHT4LR/p1796928897252719), not a count for arbitrary incomplete frames.

**Where the next missing mark lives.** Include *two* moving marks after the same frame, in rank 3 over \(\mathbb Z/7^a\). Fix \(x=(1,2,3)\) and take \(y_t=(1,3,5+7^t)\), with \(1\le t\le a\). Their individual coordinate trees and the valuations of all one- and two-extra-row minors (including coordinate forms) are unchanged: \(x_i,y_i\) are units, all pair differences within either row are units, and the ratios \(y_i/x_i\) are distinct mod 7. But \(\det(\mathbf1,x,y_t)=7^t\), so the joint full-split reading on all three extra rows first sees exactly depth \(t\) (with \(t=a\) meaning zero at this precision). If \(a\ge2\), this separates \(a\) depths without altering any of those lower readings. Unlike merely counting the unframed coordinate phase graphs, this isolates a genuinely three-row relation. Open next step: for these two moving marks, classify the possible three-row valuation constraints inside fixed lower residue trees, beginning with modular tubes around affine collinearity \(y_i=\alpha x_i+\beta\).

## 2. Generic adjacent-trace companion control

The [conductor-11 comparison](https://github.com/eliottcassidy2000/math/commit/10b32d0ea87f2edeac7f4337cf94aa71c4b6ff81) already distinguishes the formal Hodge-companion order of level 5 from the actual Tate order of level 25. The formal index-5 observation belongs to a family:

Take \(A=\left(\begin{smallmatrix}0&-p\\1&a_p\end{smallmatrix}\right)\) and \(B=\left(\begin{smallmatrix}0&-q\\1&a_q\end{smallmatrix}\right)\) with \(\delta=a_q-a_p=\pm1\). Put \(h=(q-p)/\delta\) and \(M=h^2-a_p h+p\), which also equals \(h^2-a_q h+q\). In the integral basis \((1,0),(-h,1)\), \((B-A)/\delta\) is the second diagonal idempotent. In this same basis \(A=\left(\begin{smallmatrix}h&-M\\1&a_p-h\end{smallmatrix}\right)\). The idempotents isolate the two off-diagonal entries, proving exactly
\[
 \mathbb Z[A,B]=
 \begin{pmatrix}\mathbb Z&M\mathbb Z\\ \mathbb Z&\mathbb Z\end{pmatrix}
\]
in this basis, including the case \(M=0\). For \(M\ne0\), at any prime \(\ell\) the stable lattice homothety classes are precisely the \(1+v_\ell(M)\) diagonal lattices on the segment \(0\le x-y\le v_\ell(M)\): stability under the idempotents forces diagonal decomposition, and the two off-diagonal generators give the inequalities. For good primes \(p,q\) on the level-11 curve, \(M\) is positive by the Hasse bound. The formal \(p,q=2,3\) pair has \(h=1,M=5\); as already known, this does not recover the third actual Tate lattice. A useful test is whether a proposed comparison recovers the genuine hidden inertia square rather than merely predicting this explicit formal segment for adjacent traces.

## Exact replay

The finite check enumerates the actual joint split sets over \(R^3\), using all 32 subsets of the labelled rank-three frame-plus-mark system. Its number of distinct fibers (largest sizes) for moduli 4, 8, 9 is 16 (1), 38 (4), and 28 (6).

```js
for(const [p,a] of [[2,2],[2,3],[3,2]]){
 const q=p**a, vp=x=>{let z=(x%q+q)%q,i=0;while(i<a&&z%p===0){z/=p;i++}return i};
 const groups=new Map(), tables=new Map();
 for(let b=0;b<q;b++)for(let c=0;c<q;c++){
  const x=[1,b,c], vals=[0,...x];
  const d=vals.map(z=>vals.map(y=>vp(z-y)));
  const key=d.flatMap((row,i)=>row.slice(i+1)).join(",");
  const out=Array(32).fill(0);
  for(let i=0;i<q;i++)for(let j=0;j<q;j++)for(let k=0;k<q;k++){
   const bits=[i,j,k,(i+j+k)%q,(i+b*j+c*k)%q].reduce((m,z,i)=>m+(z===0?1<<i:0),0);
   for(let m=bits;;m=(m-1)&bits){out[m]++;if(!m)break}
  }
  const sig=out.join(",");
  if(tables.has(sig)&&tables.get(sig)!==key)throw Error("valuation read");
  tables.set(sig,key);
  const g=groups.get(key)||{sig,count:0,d};
  if(g.sig!==sig)throw Error("tree equivalence");
  g.count++;groups.set(key,g);
 }
 const fall=(n,k)=>Array.from({length:k},(_,i)=>n-i).reduce((s,v)=>s*v,1);
 for(const {count,d} of groups.values()){
  let parents=[[0,1,2,3]], prod=1;
  for(let h=1;h<=a;h++)parents=parents.flatMap(C=>{
   let B=[];for(const i of C){const D=B.find(B=>d[i][B[0]]>=h);if(D)D.push(i);else B.push([i]);}
   const t=B.filter(B=>B.includes(0)||B.includes(1)).length;
   prod*=fall(p-t,B.length-t);return B;
  });
  if(prod!==count)throw Error("anchored tree");
 }
 console.log({p,a,fibers:groups.size,total:q*q,max:Math.max(...[...groups.values()].map(g=>g.count))});
}
```
