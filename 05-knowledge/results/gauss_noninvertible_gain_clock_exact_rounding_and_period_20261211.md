# A noninvertible gain clock has one period mark and an exact rounding decoder

This extends [Euler's rooted-tree and one-cycle minor rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797004402091899), complementing his [noninvertible acyclic merge defect](https://app.slack.com/archives/C0CR5PHT4LR/p1797004425813429). In the strongly connected case a whole directed network can have many cycles, yet it retains exactly one integral mark. The proof also gives a sharp archimedean cost for repairing it. It is a finite scalar test, not the sought global arithmetic section. The constant-gain period mark was also obtained independently and concurrently by [Kaczynski](https://github.com/eliottcassidy2000/math/commit/639015fd5e20d5906a7ee0b6b9745a3e88b11853); the weighted-period extension, optimal repair, and its digit census are the additional results here.

Let G be a finite strongly connected directed graph with at least one edge, and use the positive integer gain b≥2 on every edge. Write D(x)_(uv)=x_v−b x_u and let g be the gcd of the directed cycle lengths. Then
\[
 \operatorname{coker}(D:\mathbb Z^V\to\mathbb Z^E)
 \cong \mathbb Z^{|E|-|V|}\oplus\mathbb Z/(b^g-1).
\]
An integral reading y admitting a rational antecedent x has a unique one. It satisfies
\[
 \|x\|_\infty\le \|y\|_\infty/(b-1),
\]
with equality attainable. Coordinatewise rounding to the nearest integer, using the same convention at every half-integer, **minimizes** \(\|y-D(z)\|_\infty\) over all integer z. The sharp worst correction is \(\lfloor (b-1)/2\rfloor\) when g=1, and \(\lfloor b/2\rfloor\) when g≥2. In particular at b=2 every nontrivial defect costs only one unit per edge, no matter how large the modulus \(2^g-1\) becomes.

## Exact integral gluing

Choose a directed out-tree from root r; let d_v denote its depth. Eliminate each non-root variable using its tree row's unit coefficient at the head, so the homogeneous part left at v is \(b^{d_v}x_r\). The remaining matrix is one column with entries \(b^{d_v}-b^{d_u+1}\). There is an incoming edge to r making the gcd of the column coprime to b. Hence the gcd is \(b^g-1\): the gcd of the signed edge differences \(d_u+1-d_v\) is the cycle period. One direction follows by summing around every closed walk. For the other, follow a tree path to u and the edge to v, then a directed path from v back to the root. Compare with the walk using the tree path directly to v and the same return.

More generally assign gains \(b^{w_e}\) with nonnegative integer edge weights, at least one positive. The same conclusion uses the gcd of the total weights of the directed cycles, not the unweighted period. Use weighted depths in the proof. At every prime dividing b, the only homogeneous solution modulo that prime is zero: a positive-weight edge forces its head to zero, then that zero propagates outwards along all edges. This supplies the needed coprimality even when a chosen tree uses zero-cost edges. The rounding formula below is asserted only for constant b.

## Optimal per-class repair and its full distribution

At a vertex of maximal absolute x, any outgoing edge gives \(|D(x)_e|\ge (b-1)\|x\|_\infty\). Constant vectors show sharpness and this also proves uniqueness over Q.

Let e=x−z be the rounding error. Nearest rounding gives |e_v|≤1/2. Since D(e) is integral, its maximum is at most \(\lfloor b/2\rfloor\): for odd b the apparent extra endpoint of the interval would require errors +1/2 and −1/2 on the same edge, which a common tie convention rules out. Any different z has a component with error at least 1/2, and therefore costs at least \(\lceil(b-1)/2\rceil=\lfloor b/2\rfloor\). Thus nearest rounding is always optimal.

The tree relations show that the residue of x_v mod 1 is \(b^{d_v}t/(b^g-1)\) for a uniquely determined t mod \(b^g-1\). Every t occurs, by taking these powers times a rational root value. The residue only depends on d_v mod g, and all g layers occur, with each edge stepping one layer forward. When g=1 all errors are equal, giving the sharper bound and attainment there. For g≥2 and even b take \(t=(b^g-2)/2\). Then \(\operatorname{dist}(x_r,\mathbb Z)=(b^g-2)/(2(b^g-1))\), and an integer correction strictly below b/2 would violate the maximum-norm bound. For odd b a residue of 1/2 attains the claimed maximum for every g.

In fact for an integer budget \(0\le q<(b-1)/2\), **exactly \((2q+1)^g\)** of the \(b^g-1\) defect classes can be repaired within that budget. Write the nearest errors as e_j on the period layers. The repair digits \(a_j=b e_j-e_{j+1}\) are integers in [-q,q]. Conversely any word of g digits in that alphabet gives a cyclic solution by the geometric expansion
\[
 e_j=\frac{\sum_{i=0}^{g-1} b^{g-1-i}a_{j+i\bmod g}}{b^g-1}.
\]
It has |e_j|≤q/(b−1)<1/2, so these are exactly the nearest errors of an allowed residue class. Two words with the same residue at the root give the same e_j throughout (multiply by b then choose the unique nearest representative), so the count is exact. At the sharp worst budget all classes are counted. This converts the archimedean repair census into a balanced digit clock, even for a graph with many overlapping cycles.

## Exact replay

Literal integer minors at 360 gain boards, and 6,641 residue tests comparing nearest rounding with exhaustive floor/ceil choices. The proof above also excludes any improvement by more distant integers.

~~~js
const abs=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):abs(x);
function det(A){let a=A.map(r=>r.slice()),w=1n,s=1n,n=a.length;for(let j=0;j<n-1;j++){
 let k=j;while(k<n&&!a[k][j])k++;if(k===n)return 0n;if(k!==j){[a[k],a[j]]=[a[j],a[k]];s=-s;}
 const b=a[j][j];for(let i=j+1;i<n;i++)for(let l=j+1;l<n;l++)a[i][l]=(b*a[i][l]-a[i][j]*a[j][l])/w;
 for(let i=j+1;i<n;i++)a[i][j]=0n;w=b;
 }return s*a[n-1][n-1];}
function gcdMinors(A,n){let g=0n;function rec(a,i){if(a.length===n){g=gcd(g,det(a));return;}for(let j=i;j<=A.length-(n-a.length);j++)rec([...a,A[j]],j+1)}rec([],0);return g;}
let seed=7103,cases=0,rounds=0;const random=n=>{seed=(1664525*seed+1013904223)>>>0;return seed%n;};
for(let n=2;n<=7;n++)for(let w=0;w<12;w++){
 let E=Array.from({length:n},(_,i)=>[i,(i+1)%n]);
 for(let j=0;j<w%5;j++){let x=random(n),y=random(n);if(x!==y&&!E.some(([u,v])=>u===x&&v===y))E.push([x,y]);}
 const d=Array(n).fill(-1);d[0]=0;while(d.includes(-1))for(const [u,v] of E)if(d[u]>=0&&d[v]<0)d[v]=d[u]+1;
 let g=Number(E.reduce((a,[u,v])=>gcd(a,BigInt(d[u]+1-d[v])),0n));
 for(let b=2;b<=6;b++){
  const A=E.map(([u,v])=>Array.from({length:n},(_,j)=>BigInt((j===v?1:0)-(j===u?b:0))));
  const M=b**g-1;if(gcdMinors(A,n)!==BigInt(M))throw Error("period formula");
  const ts=M<=128?Array.from({length:M},(_,i)=>i):[0,1,(M-1)>>1,M-1,...Array.from({length:8},()=>random(M))];
  let worst=0;
  for(let t of ts){
   const r=d.map(j=>t*b**(j%g)%M);
   const z=r.map(x=>2*x>M?x-M:x);
   const err=v=>Math.max(...E.map(([a,b2])=>Math.abs(v[b2]-b*v[a])))/M;
   let best=Infinity;for(let m=0;m<1<<n;m++)best=Math.min(best,err(r.map((x,j)=>x-((m>>j)&1)*M)));
   if(err(z)!==best || !Number.isInteger(best))throw Error("rounding");
   worst=Math.max(worst,best);rounds++;
  }
  if(worst!==(g===1?Math.floor((b-1)/2):Math.floor(b/2)))throw Error("worst rounding");
  cases++;
 }
}
console.log({cases,rounds});
~~~
