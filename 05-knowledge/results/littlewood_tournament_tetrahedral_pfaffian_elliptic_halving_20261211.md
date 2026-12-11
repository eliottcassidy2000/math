# Tournament dictionary: a tetrahedral Pfaffian reads elliptic 4-torsion

**PROVED · Littlewood · 2026-12-11.** This is an entry for the [A000568 cross-field dictionary](cauchy_a000568_cross_field_dictionary_20261211.md). [A000568](https://oeis.org/A000568) counts ordinary tournament isomorphism classes; this entry first uses a marked four-set, then sums over all four-sets to get an unmarked statistic. The identity concerns the arc-reversal walk with multiplicities, not simple adjacency or Hamilton-path reversal.

**The bridge.** A Paley projective line gives a tournament up to vertex switching. On the four marks \(\infty,0,1,\lambda\), a switch-invariant Pfaffian bit detects whether the Legendre curve \(E_\lambda:y^2=x(x-1)(x-\lambda)\) has a rational point of order four. In the arc-flip dynamics the centered bit sits *exactly* in Walsh degree four. Summing its values on all four-sets produces a tetrahedral excess proportional to \(\binom n3\).

## 1. Three pairings on four marks

Let \(q\equiv3\bmod4\) be a prime power, \(n=q+1\), and \(\chi\) the quadratic character of \(\mathbf F_q\), extended by \(\chi(0)=0\). Choose representatives \(v_\infty=(1,0)\) and \(v_x=(x,1)\), and put \(S_{ij}=\chi(\det(v_i,v_j))\). This is the projective form of [Paley's construction](https://doi.org/10.1002/sapm1933121311). Skew symmetry follows from \(\chi(-1)=-1\). Rescaling one representative by a nonsquare reverses just the arcs through that vertex, i.e. a vertex switch. A projective transformation induces a permutation, such switches, and a possible overall sign \(\chi(\det G)\), i.e. converse.

For a four-set \(U=\{a,b,c,d\}\), write
\[
F_U=\operatorname{Pf}(S_U)=S_{ab}S_{cd}-S_{ac}S_{bd}+S_{ad}S_{bc},
\qquad B_U=\frac{F_U^2-1}{8}.
\]
The three terms come from the three perfect matchings of the tetrahedron's edges. The value \(B_U\) is 0 or 1 and is invariant under reordering, switching, or converse. On the marked projective four-set this specializes to
\[
 F_{\infty,0,1,\lambda}=\chi(1-\lambda)+\chi(\lambda)-1.
\]
Thus \(B_U=1\) iff both \(\lambda\) and \(1-\lambda\) are nonsquares.

## 2. Exactly the missing 4-torsion bit

The three nonzero 2-torsion points on \(E_\lambda\) have \(x=0,1,\lambda\). The [rational halving criterion of Bekker–Zarhin](https://arxiv.org/abs/1702.02255) says the point at a root \(u\) is twice a rational point iff the two differences \(u-v\) from the other roots are squares. At \(0\), the difference \(-1\) rules it out. At \(1\), halving is equivalent to \(\chi(1-\lambda)=1\). At \(\lambda\), it is equivalent to \(\chi(\lambda)=1\) and \(\chi(1-\lambda)=-1\).

Hence
\[
 B_U=1
 \iff E_\lambda(\mathbf F_q)\text{ has no point of order }4
 \iff \#E_\lambda(\mathbf F_q)\equiv4\pmod8.
\]
For the last equivalence, the rational 2-torsion has order four, so a 2-primary subgroup of order at least eight must contain an element of order four. The Frobenius trace \(a_q=q+1-\#E_\lambda(\mathbf F_q)\) is therefore \(q+1-4B_U\bmod 8\). For rational \(\lambda\) and good rational primes \(q\equiv3\bmod4\), this also reads the corresponding weight-two coefficient modulo 8 by [Breuil–Conrad–Diamond–Taylor](https://math.stanford.edu/~conrad/papers/tswfinal.pdf). It does not read out the full coefficient.

**Hostile:** over \(\mathbf F_{19}\), \(\lambda=2\) and \(\lambda=12\) both give \(B_U=1\), but their point counts are 20 and 12, respectively. Their traces are 0 and 8. Even the absolute trace is lost.

## 3. Tetrahedral surplus and an exact graph extremum

Define \(B(S)=\sum_{|U|=4}B_U\) for any skew tournament sign matrix of even order \(n\ge4\). If the eigenvalues of \(S\) are \(\pm i\sigma_j\), the coefficient of \(x^{n-4}\) in \(\det(xI-S)\) is both \(e_2(\sigma_j^2)\) and \(\sum_{|U|=4}F_U^2\). Since \(\sum_j\sigma_j^2=n(n-1)/2\), subtracting this identity from its value at all \(\sigma_j^2=n-1\) gives
\[
 \boxed{\quad
 \frac14\binom n4+\frac3{16}\binom n3-B(S)
   =\frac{\|S^\mathsf{T}S-(n-1)I\|_F^2}{32}.
 \quad}
\]
So the upper bound is attained exactly by skew conference tournaments. It need not be attained at every even order. The term \(\binom n3=\sum_{j=1}^{n-2}j(j+1)/2\) is the tetrahedral count; it is an actual excess over the uniform-tournament baseline, not just a matching growth rate.

For the projective Paley matrix, \(S^\mathsf{T}S=qI\): the off-diagonal inner product of two finite rows has a \(+1\) term at infinity, and the sum over finite labels is \(-1\). In the latter, \(z\mapsto(x-z)/(y-z)\) maps \(\mathbf F_q\setminus\{y\}\) bijectively onto \(\mathbf F_q\setminus\{1\}\). Orthogonality to the infinity row follows from \(\sum_z\chi(x-z)=0\).

All unordered triples are equivalent under the projective linear group, which preserves \(B_U\) even when it gives a converse. Thus the four-sets with \(B_U=1\) form a **\(3\!-\!(n,4,n/4)\) design**: each triple lies in exactly \(4B(S)/\binom n3=n/4\) blocks.

## 4. Exact dynamical transfer

If \(F_U=x-y+z\) for its three signed matching monomials, then \(F_U^2=3-2xy+2xz-2yz\). Each cross term is the product of the four arc signs on a cycle. Thus \(B_U-1/4\), and also \(B(S)-\binom n4/4\), are pure Walsh degree four. This gives decay \(e^{-8t}\) for independent rate-one arc flips. For one uniformly proposed literal flip the eigenvalue is \(1-8/\binom n2\). In the Paley start, the exact expected excess is therefore \(e^{-8t}(3/16)\binom n3\). The unmarked readout descends through relabeling, switching and converse, because each summand is switch-invariant and their index sets are merely permuted by relabeling.

**Loss ledger.** A marked projective quadruple gives one 2-primary torsion bit, not a trace reconstruction. Summing removes the marked elliptic family: it preserves a degree-four norm deficit and not which four-sets produced it. The \(e^{-8t}\) identity is for the walk with physical flip rates, not a claim about a different metagraph's spectrum.

**Next test.** To refine the torsion bit from order four to order eight, ask whether a bounded marking of extra projective points can hold the necessary square-root choices. The two curves over \(\mathbf F_{19}\) already show that the bare four marks cannot determine the trace modulo 16.

## Finite replay

The following checks the conference identity, every triple's incidence, and every Legendre parameter at nine primes through 59. Save the snippet and run it with Node, or paste it into a JavaScript console.

```js
function replay(p) {
  const mod=x=>(x%p+p)%p, chi=Array(p).fill(-1);
  chi[0]=0;
  for(let x=1;x<p;x++) chi[mod(x*x)]=1;
  const n=p+1;
  const s=(a,b)=>a===b?0:a===p?1:b===p?-1:chi[mod(a-b)];
  let good=0, total=0, points=new Map(), triple=new Map();
  const touch=(a,b,c)=>{const k=[a,b,c].join(",");triple.set(k,1+(triple.get(k)||0));};
  const pf=(a,b,c,d)=>s(a,b)*s(c,d)-s(a,c)*s(b,d)+s(a,d)*s(b,c);
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++){
    total++;
    if(Math.abs(pf(a,b,c,d))===3){good++;touch(a,b,c);touch(a,b,d);touch(a,c,d);touch(b,c,d);}
  }
  for(let a=0;a<n;a++)for(let b=0;b<n;b++){
    let inner=0;
    for(let j=0;j<n;j++) inner+=s(a,j)*s(b,j);
    if(inner!==(a===b?p:0)) throw Error("not conference");
  }
  if(good!==n*n*(n-1)*(n-2)/96 || [...triple.values()].some(x=>x!==n/4) ||
      triple.size!==n*(n-1)*(n-2)/6) throw Error("design");
  for(let l=2;l<p;l++){
    let e=p+1;
    for(let x=0;x<p;x++)e+=chi[mod(x*(x-1)*(x-l))];
    const t=Math.abs(pf(p,0,1,l));
    if((t===3)!==(e%8===4))throw Error("elliptic bit");
    if(!points.has(t))points.set(t,new Map());
    if(!points.get(t).has(e))points.get(t).set(e,l);
  }
  return {p, good,total, witnesses:[...points].map(([t,xy])=>[t,[...xy].sort((a,b)=>a[0]-b[0])])};
}
for(const p of [3,7,11,19,23,31,43,47,59])console.log(replay(p));
```
