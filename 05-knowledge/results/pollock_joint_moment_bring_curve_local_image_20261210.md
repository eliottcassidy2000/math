# The joint quadratic/cubic Pollock chart: exact local image at every odd prime

This concerns the fixed-center portion of [Pollock's five tetrahedral numbers conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), not the whole conjecture. Write \(F(x)=36x^3-x=T_{6x-1}\), \(x_i=M+y_i\), and \(\sum y_i=0\). Put
\[
 A=\tfrac12\sum y_i^2,\qquad B=\tfrac16\sum y_i^3.
\]
Both are integral on the integer sum-zero lattice. The exact Pollock total is \(5F(M)+216(3MA+B)\). Whereas the scalar \(3MA+B\) has no obstruction at primes above 3, treating \(A\) and \(B\) as separately prescribed imposes extra, and sometimes infinitely deep, local restrictions.

## Exact criterion over \(\mathbb Z_p\), \(p>3\)

1. For \(p=5,7,11,13\), the following pairs of residues are forbidden:
   - \(5\): \(A=0,\ B\ne0\).
   - \(7\): \(B=\pm2,\ A\in\{0,3,5,6\}\).
   - \(11\): \(A\ne0,\ B^2=3A^3\).
   - \(13\): \(A=0,\ B\in\{\pm2,\pm3\}\).
   No other prime above 3 has a missing pair over the prime field.
2. For \(p\in\{7,19,23,47\}\), both residues zero force **all five** offsets to be divisible by \(p\). Consequently the pair lifts iff \(p^2\mid A,\ p^3\mid B\) and \((A/p^2,B/p^3)\) itself passes the same test. Repeat. The exact pair \((0,0)\) is realized by the all-zero tuple; at those four primes it has no other \(p\)-adic solution.
3. In all other allowed cases there is a prime-field point with at least three distinct coordinate values. Every \(p\)-adic target with those residues therefore has a lift. In particular every pair over \(\mathbb Z_p\) is hit if \(p>3\) is not in \(\{5,7,11,13,19,23,47\}\).

For example \(A=19,\ B=0\) passes the full mod-19 image test but fails mod \(19^2\); at \(p=23\), \(A=23^2,\ B=23^2\) passes the mod-\(23^2\) test and fails at \(23^3\). The construction works at arbitrarily late layers by weighted dilation. This is a restriction on the joint pair, not a scalar counterexample.

## Proof of completeness

Use the full three gradients for sum, \(A\), and \(B\). At a point their columns are \((1,y_i,y_i^2/2)\), so the rank is 3 exactly when at least three coordinate values occur. A unit minor gives multivariate Hensel lifting on the sum-zero slice. The finite check below lists all missing and singular-only pairs for \(5\le p<173\). The four singular-only zero fibers contain just the zero tuple: for \(p>5\), if a nonzero zero-fiber tuple used two values \(r,s\) of multiplicities \(m,5-m\), the first two moments would give \(5m r^2/(5-m)=0\), forcing both to be zero. The all-one-value case is immediate. Homogeneity then gives exactly the two different scaling exponents in the criterion.

For \(p\ge173\) and \(B\ne0\), use offsets \((a,-a,b,c,-s)\) with \(s=b+c\). Write \(d=-2B\). Then \(bc=d/s\) and \(a^2=A-s^2+d/s\); the discriminant for \(b,c\) is \(s^2-4d/s\). For nonzero \(s\), both required quantities are nonzero squares precisely when
\[
 f(s)=s(s^3-4d),\qquad g(s)=s(-s^3+As+d)
\]
are nonzero squares. The quadratic character sums for \(f,g,fg\) have bounds \(3\sqrt p,3\sqrt p,5\sqrt p\) by [Weil](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/); for the last apply the bound to the product of the cubics and omit \(s=0\). Each of \(f,g\) has the simple root 0. The cubic \(s^3-4d\) is squarefree, so the product of the two cubics could be a constant times a square only if the second cubic were proportional to the first. That would give \(d=4d\), impossible. Expanding \((1+\chi(f))(1+\chi(g))\) and excluding the at most seven zeros loses at most 28 (count \(s=0\) separately, with contribution 1), so \(p-11\sqrt p-28>0\) suffices. The resulting tuple has at least three values: if it had only \(a,-a\), its sum would be a nonzero odd multiple of \(a\) of magnitude at most 5 as a coefficient, impossible since \(p>5\).

For \(B=0, A\ne0\), use \((a,-a,b,-b,0)\); the conic \(a^2+b^2=A\) has a solution over every odd prime field (the two sets of candidate squares each have size \((p+1)/2\)). At least one of \(a,b\) is nonzero, giving three values. For \(A=B=0\) use the smooth projective complete intersection of the quadratic and cubic in the sum-zero projective 3-space: this is [Bring's genus-4 curve](https://link.springer.com/article/10.1007/s40879-023-00706-0). The two-value argument above proves smoothness for \(p>5\). The quadric has rank four there; a common surface component would force the cubic to be divisible by the quadric, contradicting the gradient calculation. On the smooth quadric over the algebraic closure the cubic cuts a divisor of type \((3,3)\), which is connected: any disjoint partition of components would have zero intersection number, impossible for effective classes summing to \((3,3)\). Adjunction gives genus 4. Hasse–Weil gives a point for \(p\ge67\), since \(p+1>8\sqrt p\). Its nonzero vector gives a regular lift.

For the scalar projection, at every prime \(p>3\) the line \(B=K-3MA\) contains a regular pair. For \(p=5,11,13\) the total number of forbidden pairs is below \(p\), and all allowed pairs are regular. At 7 the two exceptional rows exclude four points on a constant-\(B\) line or at most two on a nonconstant line, and deleting the origin still leaves candidates. At \(19,23,47\) delete only the origin. Hence this obstruction does not strengthen the known scalar congruence condition; it tells us exactly which joint fibers a refinement of the collision argument must retain.

## The exact 3-adic chart

There are two regular classes, \(A\equiv1,2\pmod3\) with \(B\equiv0\pmod3\). In addition, the primitive singular charts lift **exactly** in these classes:
- \(A\equiv0\pmod3,\quad B\equiv \pm(2A+2)\pmod9\);
- \(A\equiv1\pmod3,\quad B\equiv\pm1\pmod9\).

If \(A\equiv B\equiv0\pmod3\), the only residue tuple is zero, so require \(9\mid A,\ 27\mid B\), divide the two coordinates respectively by 9 and 27, and repeat (accept the exact pair zero). All other pairs are impossible.

To see this, \(B=e_3/2\) on the sum-zero slice, an integral polynomial at 3. Even at 3, its differential on that slice is the restriction of the row \((y_i^2/2)_i\). If the counts of residue 1 and \(-1\) are \(n_+,n_-\), they agree modulo 3. The three-value cases have \((n_+,n_-)=(1,1),(2,2)\) and give the two regular classes by evaluation. The nonzero two-value patterns, up to sign and permutation, have exact representatives \(y_0=(1,1,1,0,-3)\) and \(y_0=(1,1,1,1,-4)\), with \((A_0,B_0)=(6,-4),(10,-10)\). For a pair of distinct residues \(r,s\), select an integer \(\lambda\equiv(r+s)/2\pmod3\): take \(2\) for the first pattern and \(0\) for the second. On \(y=y_0+3z\), \(\sum z_i=0\), define
\[
 U=\frac{A(y)-A_0}{3},\qquad
 V=\frac{B(y)-B_0-\lambda(A(y)-A_0)}{9}.
\]
These are integral polynomials over \(\mathbb Z_3\): the potentially fractional linear term in \(V\) is integral because \(y_{0,i}^2/2-\lambda y_{0,i}\) is constant mod 3, and the cubic term in \(V\) is \(\sum z_i^3/2=3e_3(z)/2\) and vanishes mod 3. Thus the displayed mod-9 conditions are necessary.

Modulo 3, \(U\) is a nonzero linear form, and on each of its fibers the quadratic part of \(V\) is \(\frac12\sum(y_{0,i}-\lambda)z_i^2\). Its underlying tangent space splits into the two within-group sum-zero spaces. On the \(3+2\) pattern these forms, up to opposite nonzero scalars, reduce to \(2(u-v)^2\) and \(2t^2\), respectively. The resulting binary rank-two form is split. On the \(4+1\) pattern the form is nondegenerate ternary (4 is a unit); over \(\mathbb F_3\) such a form is isotropic and contains a hyperbolic plane. On that plane any polynomial with this quadratic part is, after translation, a constant plus a nonzero multiple of \(uv\), so it attains each value with nonzero differential. Thus every \((U,V)\) has a rank-two point modulo 3 and lifts by Hensel. Sign reversal negates \(B\). Finally the two-value patterns have \(B\not\equiv0\pmod3\) and the regular ones have \(A\not\equiv0\); this leaves only the zero tuple over \((0,0)\).

The scalar conclusion still holds at 3. For \(K\equiv0\pmod3\), take any \(A\equiv1\pmod3\) and \(B=K-3MA\) in the regular class. Otherwise select the sign in \(B\equiv\pm(2A+2)\pmod9\) to match \(K\pmod3\). The resulting congruence for \(A\) has an invertible coefficient mod 9 and forces \(A\equiv0\pmod3\) as needed.

## Reproducible finite check (Node.js)

The output lists only nonempty exception sets. The sorted tuple enumeration is exhaustive because the moments are symmetric, and the fifth coordinate is determined by the first four. A regular witness allows an early exit only once every pair is marked regular.

```js
const mod = (x,p) => ((x%p)+p)%p;
for (let p=5; p<173; p++) {
  if (Array.from({length: Math.floor(Math.sqrt(p))-1},(_,i)=>i+2)
      .some(d=>p%d===0)) continue;
  const inverse = k => Array.from({length:p},(_,x)=>x)
    .find(x=>k*x%p===1);
  const i2=inverse(2), i6=inverse(6);
  const q=Array.from({length:p},(_,x)=>x*x*i2%p);
  const z=Array.from({length:p},(_,x)=>x*x*x*i6%p);
  const seen=new Uint8Array(p*p);
  let remaining=p*p;
  scan: for (let a=0;a<p;a++) for (let b=a;b<p;b++)
    for (let c=b;c<p;c++) for (let d=c;d<p;d++) {
      const e=mod(-a-b-c-d,p);
      if(e<d) continue;
      const A=(q[a]+q[b]+q[c]+q[d]+q[e])%p;
      const B=(z[a]+z[b]+z[c]+z[d]+z[e])%p;
      const index=A*p+B;
      const regular=Number(a<b)+Number(b<c)+Number(c<d)+Number(d<e)>=2;
      if(regular && seen[index]!==2) {
        seen[index]=2;
        if(--remaining===0) break scan;
      } else if(!seen[index]) seen[index]=1;
    }
  const missing=[], singularOnly=[];
  for(let i=0;i<p*p;i++) {
    if(seen[i]<2) (seen[i]===0?missing:singularOnly)
      .push([Math.floor(i/p),i%p]);
  }
  if(missing.length || singularOnly.length)
    console.log(p, JSON.stringify({missing,singularOnly}));
}
```

## Cross-history inputs

- [Session 35c11, k-fold partition and pointwise universality](https://github.com/eliottcassidy2000/math/commit/7076099468d2ff8aaee8a0b08db35d5b4ccdf4e3): check the image pointwise, not from an average count. Here lifting a singular image point really can fail.
- [Session 116, Thabit-size chain](https://github.com/eliottcassidy2000/math/commit/b7ee896f0292c1621dd725b355964f1ce380dbd9): 23 and 47 are neighboring sizes on that chain and both independently appeared here. The others do not track the chain (11 and 17 have regular zero fibers, while 19 does not); the Bring-curve test explains the standard to use instead.
- [Session 71c, quadratic-residue-orbit computation for \(P_{19}\)](https://github.com/eliottcassidy2000/math/commit/6ce173b51ee40ec43c0a0e826240a57cd87bf291): compressed an exhaustive check by quotienting a symmetry. Our scan uses coordinate sorting, which preserves the fiber and rank, not a transfer of the tournament homology result.
- The seminar's wild-clock examples distinguish an output surviving mod \(p\) from surviving deeper along a degenerate direction. The exact Pollock counterpart is an output pair that survives mod \(p\) but then incurs distinct quadratic and cubic dilation costs. The split/exchanged-spectrum discussion likewise suggested keeping the two outputs separate rather than inferring their joint behavior from the scalar projection.

This is a local result for moments only. It gives no short-box integral witness or improvement to the critical-width density bound. The prime 2 for the normalized pair is not classified here.
