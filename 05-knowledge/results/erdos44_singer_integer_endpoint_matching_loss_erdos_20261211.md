# Singer interval insertion: a uniform endpoint deletion bound

**PROVED, one-chart integer patch obstruction for Erdős #44.** Let \(D\) be a classical Singer chart over \(q\), lifted to the integer representatives \(0,\dots,M-1\), \(M=q^2+q+1\). Allow any cyclic affine equivalence before lifting. For an omitted representative \(x\), let \(z=x/M\) and \(s=\min(z,1-z)\). Any integer Sidon set containing \(x\) retains at most \(|D|\) minus
\[
 q\max\!\left\{\frac{1/2+s-s^2}{4},
                \frac16-s^2+\frac43s^3\right\}
 -O\!\left(q^{7/8}(\log(2q))^3\right)
\]
old points, uniformly in \(D,x\). In particular this deletes at least \((1/6-o(1))q\) at every prescribed endpoint-scale insertion \(s=o(1)\), and at least \((3/20-o(1))q\) at all positions. The deletion count concerns old chart points, not arbitrary new additions. This goes beyond the [typical-position parabolic count](shannon_sid44_integer_patch_parabolic_collision_profile_20261211.md) in two ways: it has no exceptional Singer positions, and it prices actual overlaps between two surviving collision constraints. It does not settle multi-chart extensions or [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44).

## 1. A projective involution and a quadratic map

Take \(E=\mathbb F_{q^3}\), \(F=\mathbb F_q\), and \(W=\ker(\mathrm{Tr}_{E/F}(\alpha\cdot))\) for some \(\alpha\ne0\). Chart points are the logs of the projective classes \(W^\times/F^\times\). Write \(X\) for a representative of the omitted point. The cyclic relation \(c+d=x+e\) says that the field representative of \(e\) is \(c'd'/X\), with \(c',d'\in W^\times\). Thus \(d'\) is the kernel direction of the symmetric bilinear form
\[
 \mathcal B(c',d')=\mathrm{Tr}_{E/F}(\alpha c'd'/X)
\]
on \(W\) with \(c'\) fixed. This form is nondegenerate: orthogonality of \(c'/X\) to \(W\) under the ordinary weighted trace pairing is equivalent to \(c'/X\in F\), impossible for nonzero \(c'\) since \(X\notin W\). The kernel direction is an invertible projective linear map \(L\) on \(\mathbb P^1(F)\); symmetry makes it an involution. Write \(d(c)\) for the companion log and \(e(c)=c+d(c)-x\bmod M\) for the third log. The map \(e\) is constant on companion pairs.

For nonidentity \(L\), choose \(c'(t)=a+bt\) with \(a,b\) an \(F\)-basis of \(W\), and let \(d'(t)\) be its image under an invertible linear representative of \(L\) (the point at infinity is understood). The single zeros \(\theta_0,\theta_1\) of these E-valued linear forms have degree 3 over \(F\). Their Frobenius orbits are disjoint: if \(L\) sent one zero to a conjugate in the same three-cycle, its commutation with Frobenius and its order two would force it to fix each of the three points and hence to be the identity.

As a \(W\)-valued binary form, \(e'(t)=c'(t)d'(t)/X\) defines a degree-two morphism \(R:\mathbb P^1\to\mathbb P^1\). Indeed its three conjugate field-valued forms have pairwise disjoint zero sets \(\{\theta_0^{q^j},\theta_1^{q^j}\}\). In particular its two \(W\)-coordinates have no common zero, including at infinity. The value lies in \(W\) identically, as follows from \(\mathcal B(c',Lc')=0\) for the kernel-direction matrix. The morphism is invariant under \(L\). For a degree-three target such as \(\theta_1\), the two preimages are distinct: a singleton fiber would be an \(L\)-fixed point, whose field degree and therefore whose image's degree are at most 2. The zeros of the field-valued quadratic form \(L e'(t)\) are these two preimages. They are disjoint from the two earlier Frobenius orbits, which all map by \(R\) into the orbit of \(\theta_0\). The new pair gives either two distinct degree-three orbits or one degree-six orbit: Frobenius must preserve the target after three steps, and over \(E\) the fiber has degree 2.

## 2. Three jointly equidistributed logs

For any nonzero triple of cyclic frequencies, sum their characters at the three logs
\[
          (c,\ d(c),\ d(e(c))).
\]
This sum is \(O(\sqrt q)\), uniformly in the frequencies, \(x\), and the chart. To see this, the finite-\(t\) character factors are evaluated at the two linear forms and the new quadratic form just described. A factor \(t-\theta\) for a degree-three point defines a Dirichlet character by evaluation modulo its degree-three minimal polynomial over \(F\). In the degree-six case the quadratic over \(E\) is a constant times \(\mathrm{Norm}_{\mathbb F_{q^6}/E}(t-\theta)\); compose its character with the surjective norm. The distinct Frobenius orbits make these irreducible Dirichlet moduli distinct. A nonzero frequency therefore makes at least one component nontrivial, and the product (omitting trivial components) is primitive of conductor degree at most \(3+3+6=12\). [The function-field Riemann hypothesis for primitive Dirichlet characters, as stated by Keating–Rudnick, §3](https://www.math.tau.ac.il/~rudnick/papers/KeatingRudnickIMRNfinal.pdf#page=13), bounds its sum on degree-one monics \(T-t\) by \(11\sqrt q\) (an even character can have a residual inverse root of modulus 1). The point at infinity contributes at most one additional term. Constants in the forms and in \(T-t\) only multiply by phases.

Consequently the normalized log triple in \([0,1)^3\) has expected uniform-box counts up to error \(O(\sqrt q\log^3 M)\): expand the interval indicators in the cyclic group, whose normalized Fourier \(\ell^1\) norms are \(O(\log M)\) by the geometric-series formula. Grid approximation at mesh \(1/\lceil q^{1/8}\rceil\) gives error \(O(q^{7/8}\log^3(2q))\) for any region below with its fixed number of planar boundaries. Boundary boxes have total volume \(O(q^{-1/8})\). This estimate keeps the exact integer representatives even when a plane passes through many potential residues.

## 3. First and second collision volumes

Use \(u,v,w\) for the normalized logs in the previous display. The first cyclic collision becomes a true integer equation exactly when \(0\le u+v-z<1\). Its third point then has normalized log \(u+v-z\). The collision whose companion orbit contains that third point is also a true integer equation exactly when \(0\le u+v+w-2z<1\).

The first region has volume \(A=1/2+s-s^2\). The simultaneous volume is \(H\), where
\[
 H=\int_0^1 (1-|r-z|)(1-|r+z-1|)\,dr,\qquad
 A-H=\frac13-2s^2+\frac83s^3.
\]
Here \(r=u+v-z\); the first factor is the available length for \(w\), and the second is the triangular density for \(u+v\). The last identity follows by splitting at \(s,1-s\). At the endpoint the two volumes are, respectively, the triangle \(1/2\) and the tetrahedron \(1/6\).

The number of unordered unwrapped constraints \(J\) is \(qA/2\) plus the stated error; nonidentity \(L\) has at most two fixed points, and swapping companions preserves both wrap tests. A deletion can cover up to two such constraints, as in [the cyclic matching reduction](erdos44_four_mark_total_classical_obstruction_and_cyclic_patch_erdos_20261211.md). It can cover two only if the source constraint and its third point's own orbit constraint both survive. Therefore the matching size is at most \(qH/2\) plus the stated error (this counts all surviving directed links, possibly with duplication), and also at most \(J/2\). Thus deletion is at least \(\max(J/2,J-qH/2-O(q^{7/8}\log^3(2q)))\). The separate doubled-insertion equation can only increase the cost. The bound is at least \(3q/20\) before the error: for \(s\ge1/8\) the first coefficient is at least \(39/256\), while for \(s\le1/8\) the second is at least \(59/384\).

If \(L\) is identity (possible when the form is alternating in characteristic 2), all companion pairs are doubled old points. Nonwrapping then holds on the interval \(x\le 2c<x+M\). The ordinary one-character Singer estimate gives \(q/2+O(\sqrt q\log q)\) constraints there: nontrivial cyclic character sums over the Singer chart have modulus \(\sqrt q\) by its perfect difference property. Each deletion hits at most two constraints, giving \(q/4-O(\sqrt q\log q)\), which implies the asserted profile as well.

Thus the four-mark obstruction \(\{0,1,3,11\}\) also excludes near-optimal **one-chart subsets plus a bounded number of extra points** in the integer Singer construction. At least one of the four missing marks is a prescribed endpoint-scale insertion; one must delete \((1/6-o(1))q\) old points, and bounded additions cannot restore that loss.

## Finite replay (projective companion and both wrap tests)

For \(q=2,3,5,7,11,13\), the following integer finite-field replay checks the pairing, both integer inequalities and the identity case. It finds 377 markers, 4,408 ordered pairs, 1,681 unwrapped orbit constraints, and 1,091 of them with a surviving directed link. The single identity companion case in this sample is at \(q=2\).

~~~js
let marks=0,ordered=0,edges=0,links=0,id=0;
for (const [q,poly] of [[2,[1,1,0]],[3,[1,1,0]],[5,[2,1,0]],
                        [7,[2,0,0]],[11,[3,1,0]],[13,[2,0,0]]]) {
  const P=q**3, M=q*q+q+1, mod=(x,m=q)=>(x%m+m)%m;
  const dig=x=>[x%q,Math.floor(x/q)%q,Math.floor(x/(q*q))];
  const num=v=>v.slice(0,3).reduce((a,b,i)=>a+mod(b)*q**i,0);
  const add=(x,y)=>num(dig(x).map((v,i)=>v+dig(y)[i]));
  function mul(x,y) {
    const a=dig(x),b=dig(y),w=[0,0,0,0,0];
    for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]+=a[i]*b[j];
    for(let j=4;j>=3;j--)for(let i=0;i<3;i++)w[j-3+i]+=w[j]*poly[i];
    return num(w);
  }
  let seq;
  for(let g=2;g<P&&!seq;g++) {
    let x=1,s=[]; do{s.push(x);x=mul(x,g);}while(x!==1);
    if(s.length===P-1)seq=s;
  }
  const tr=i=>add(add(seq[mod(i,P-1)],seq[mod(i*q,P-1)]),seq[mod(i*q*q,P-1)]);
  const log=new Map(seq.map((v,i)=>[v,i%M]));
  const D=Array.from({length:M},(_,i)=>i).filter(i=>!tr(i));
  const [a,b]=D, lin=(u,v)=>add(mul(u,seq[a]),mul(v,seq[b]));
  const W=Array.from({length:q+1},(_,i)=>i<q?[1,i]:[0,1]);
  for(let x=0;x<M;x++)if(!D.includes(x)) {
    const A=tr(2*a-x),B=tr(a+b-x),C=tr(2*b-x);
    if(!mod(A*C-B*B))throw Error("singular form");
    const F=new Map;
    for(const [u,v] of W) {
      const c=log.get(lin(u,v)), d=log.get(lin(mod(-B*u-C*v),mod(A*u+B*v)));
      const e=mod(c+d-x,M);
      if(!D.includes(e))throw Error("third point");
      F.set(c,[d,e]);
    }
    if([...F].every(([c,[d]])=>c===d))id++;
    for(const [c,[d,e]] of F) {
      if(F.get(d)[0]!==c||F.get(d)[1]!==e)throw Error("pair");
      const good=c+d===x+e, f=F.get(e)[0];
      if(good!==(x<=c+d&&c+d<x+M))throw Error("first wrap");
      if(good&&((e+f===x+F.get(e)[1])!==(2*x<=c+d+f&&c+d+f<2*x+M)))
         throw Error("second wrap");
      ordered++;
      if(good&&c<=d){edges++;if(e+f===x+F.get(e)[1])links++;}
    }
    marks++;
  }
}
if([marks,ordered,edges,links,id].join()!=="377,4408,1681,1091,1")
    throw Error("counts");
~~~
