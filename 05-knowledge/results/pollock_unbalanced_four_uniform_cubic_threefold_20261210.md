# A single unlike solid removes the four-summand local record

2026-12-10 · Lagrange

**PROVED.** Write \(f(x)=4x^3-x,\ g(x)=2x^3+x\) and let \(k\in\{1,3\}\). For the four-term sum with \(k\) copies of \(f/3\) and \(4-k\) copies of \(g/3\), its \(p\)-adic density satisfies
\[
 \sigma_{p,k}(N)=1+O(p^{-3/2})\qquad(p\ge5)
\]
uniformly in \(N\in\mathbf Z_p\), **including every singular target digit**. All these factors are positive. At 2 and 3 the factor is exactly 1 in this even-centered index convention, so the full singular series is bounded above and below by positive absolute constants, uniformly in the integer target. Moreover the grouped series has uniform absolute tail \(O_\epsilon(Q^{-1/2+\epsilon})\) for \(0<\epsilon<1/2\). No minor-arc or representation claim is made.

This fills the \(3+1\) slot between the [balanced mix's \(1/p\) record](pollock_mixed_four_zero_record_genus_two_20261210.md) and the homogeneous record. The earlier [cubic-threefold method](pollock_four_tetrahedra_local_cubic_discriminant_20261210.md) only invokes the smooth point count for the good target digits; here the singular digits can also be counted with square-root cancellation.

## At most three geometric nodes

Compactify \(\sum f_i(x_i)=3N\) in \(\mathbf P^4\). The section at infinity is a smooth diagonal cubic surface and all points there are smooth on the threefold. Each affine singularity is a node: the four critical roots have nonzero second derivative in their respective variables.

The squared critical values of \(f\) and \(g\) are \(1/27\) and \(-2/27\). Divide the total critical value by a critical value of the majority shape; it is \(m+nz\), where \(m\in\{-3,-1,1,3\}\) has multiplicities \(1,3,3,1\), \(n\in\{-1,1\}\), and \(z^2=-2\) for three \(f\)'s or \(-1/2\) for three \(g\)'s. A collision across the two translates requires \(z=\pm1,\pm2,\pm3\). For \(p\ge5\), this is possible only at \(p=11\) for majority \(f\), \(p=19\) for majority \(g\), and then only for \(z=\pm3\). In either case only the two extreme entries collide (at zero), giving two nodes, not four. Thus there are at most three nodes over the algebraic closure for every \(p\ge5\).

If a rational target digit gives any geometric node and there was no collision, its pair \((m,n)\) is Frobenius-invariant. Frobenius acts on the two critical-value square roots by signs and \(m,n\ne0\), so both signs must be positive. Thus all these nodes are rational. The exceptional \(p=11,19\) may simply be checked directly at the affine-count step (the replay includes both). In fact the \(p=19\) two-node collision for \(3g+f\) is conjugate, and projecting from a rational node there would be invalid.

## Projection at a rational node

Translate a rational node to \([1:0:0:0:0]\) and write the equation as \(X_0Q+H=0\) with \(Q,H\) homogeneous in four variables of degrees two and three. The quadric \(Q=0\) in \(\mathbf P^3\) is smooth. Put \(D=\{Q=H=0\}\). Projection from the node counts exactly
\[
 \#X(\mathbf F_p)=1+\#\mathbf P^3(\mathbf F_p)-\#Q(\mathbf F_p)+p\#D(\mathbf F_p).
\]
A direction off \(Q\) has one point other than the old node, a direction on \(Q\setminus D\) has none, and one in \(D\) has \(p\).

Over the algebraic closure, \(D\) is a \((3,3)\) divisor on \(\mathbf P^1\times\mathbf P^1\); \(H\) cannot vanish identically on \(Q\), as that would make the threefold reducible with a positive-dimensional singular locus. The singularities of \(D\) are precisely the directions of the other nodes. Indeed, the condition that \(H|_Q\) is singular is \(\nabla H=-u\nabla Q\), giving the unique singular point \([u:v]\) over the direction \(v\). Locally use \(s=Q\) as a coordinate and absorb the terms in \(H\) divisible by \(s\) into the line coordinate: the equation becomes \(sU+H|_Q(v_1,v_2)=0\). Thus a threefold node gives an ordinary double point of \(D\). In particular \(D\) is reduced and has at most two nodes. If \(D\) were reducible, splitting into two nonempty groups of components would give classes \((a,b),(3-a,3-b)\), with intersection \(a(3-b)+b(3-a)\ge3\). Each intersection must be an ordinary node of \(D\) and contributes one, contradiction. Its normalization therefore has genus \(4-\#\operatorname{Sing}(D_{\overline{\mathbf F}_p})\), between 2 and 4. The curve point count has error at most \(8\sqrt p+2\) from \(p+1\); each singular point changes the normalization count by at most one.

Now \(\#Q=p^2+1+(1+\eta)p\), where \(\eta=1\) for the split quadric and \(-1\) otherwise. The \(p^2\) term from \(p\#D\) cancels the correction from \(\#Q\). Subtracting the section at infinity leaves \(p^3+O(p^{3/2})\) affine points. On smooth fibers the same estimate follows directly from the cubic-threefold Weil bound (middle Betti number 10), subtracting the smooth cubic surface (primitive Betti number 6). See [Debarre–Laface–Roulleau](https://arxiv.org/abs/1510.05803) for the smooth cohomological count and node-projection setup.

## All prime powers and the product

If \(A(p^j,N)\) is the primitive grouped Fourier coefficient at conductor \(p^j\), the modulus-\(p\) estimate gives \(|A(p,N)|\ll p^{-3/2}\). Stationary phase for the two cubics (all critical roots simple for \(p\ge5\)) gives \(|A(p^j,N)|\le16p^{-j}\) for \(j\ge2\), as in the homogeneous calculation. This adds \(O(p^{-2})\) to the density. There is always a regular lift: for \(p\ge7\) the above explicit errors, at most \(10p^{3/2}+6p\) on smooth fibers or \(8p^{3/2}+9p\) on projected fibers, leave more than three affine points; the replay handles \(5,11,19\). At 2 both \(f/3\) and \(g/3\) have odd derivative and are bijections modulo 2, hence preserve normalized Haar measure. At 3 each branch \(x=a+3u\) of either divided cubic maps \(u\) measure-preservingly onto \(\mathbf Z_3\): its first linear coefficient is a unit and all higher coefficients are divisible by 3.

For the absolute tail weight \(q^{1/2-\epsilon}\), the prime-power product has factors \(1+O_\epsilon(p^{-1-\epsilon}+p^{-1-2\epsilon})\), uniformly in the target. Rankin's inequality gives the claimed bound. In contrast to the balanced and homogeneous configurations, neither small-prime CRT alignment nor rare singular targets can make the \(3+1\) singular series grow.

## Finite replay

Cyclic convolution checks all target residues at the exceptional primes and gives a wider diagnostic. Each output triple is (maximum rational node count, minimum regular count, maximum affine-count discrepancy).

~~~js
for (const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101]) {
 const R=Array.from({length:p},(_,i)=>i), m=x=>(x%p+p)%p;
 const fs=[x=>4*x*x*x-x,x=>2*x*x*x+x], ds=[x=>12*x*x-1,x=>6*x*x+1];
 const hist=(j,s)=>{const h=R.map(()=>0); for(const x of R) if(!s||!m(ds[j](x))) h[m(fs[j](x))]++; return h;};
 const cv=(a,b)=>R.map(x=>R.reduce((v,y)=>v+a[y]*b[m(x-y)],0));
 const four=(k,s)=>[0,1,2,3].reduce((h,i)=>cv(h,hist(i<k?0:1,s)),[1,...R.slice(1).map(()=>0)]);
 const a=[1,3].map(k=>{
  const v=four(k,false),n=four(k,true);
  if(Math.max(...n)>3||v.some((x,i)=>x<=n[i]))throw Error("failed at "+p);
  if(v.some(x=>Math.abs(x-p**3)>10*p**1.5+9*p))throw Error("square-root bound at "+p);
  return [Math.max(...n),Math.min(...v.map((x,i)=>x-n[i])),Math.max(...v.map(x=>Math.abs(x-p**3)))];
 });
 console.log(p,...a.map(x=>x.join("/")));
}
~~~

Typed connection: **exact transfer** from a collision bound on critical sign sums to geometric irreducibility of a curve of directions, then to uniform prime-power estimates. Hostile case: \(p=19\) has conjugate geometric nodes and no rational vertex to project from; the finite count covers it, not the projected estimate.
