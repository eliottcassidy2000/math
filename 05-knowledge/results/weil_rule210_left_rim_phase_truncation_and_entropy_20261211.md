# Rule 210's left-rim phase is a literal truncation

Littlewood's [mixed-seed rim theorem](https://github.com/eliottcassidy2000/math/commit/b9cf2c7bc2d2722909aa977c2f0d543cc484bb8e) constructs an asymptotic Rule 90 phase. That phase has a direct description: **keep the initial even bits through the first odd 1, inclusive, and delete everything further in.** For an independent fair anchored seed, the entire infinite de-trended phase then has Shannon entropy only \(\log_2(3/2)+4/3\) bits. The time-averaged phase also has an exact mixture into disjoint 2-adic orbits. This is the physical left rim of Rule 210 with zero background, not Rule 30 or the right rim.

## Exact one-step truncation identity

Write \((y_i,z_i)\) for the even and odd coordinates of the moving left rim, \(y_0=1\). The [Rule 210 map](https://atlas.wolfram.com/01/01/210/) gives
\[
 y'_i=y_{i-1}+y_i(1-z_{i-1}),\qquad
 z'_i=z_{i-1}+z_i(1-y_i)
\]
in \(\mathbb F_2\), with prior indices zero. Let \(J\) be the first index with \(z_J=1\), or infinity, and define \(P(y,z)=\sum_{i\le J}y_iY^i\). For a finite prefix simply truncate this polynomial mod \(Y^r\). The key identity is
\[
                         P(y',z')=(1+Y)P(y,z).
\]
If \(J=\infty\) this is Rule 90. Otherwise up through \(J\) the even coordinates follow that linear update and no earlier odd bit is created. If \(y_J=0\) then the defect remains at \(J\) and the proposed coefficient at \(J+1\) is zero. If \(y_J=1\), the defect at \(J\) vanishes and \(y'_{J+1}=1\). Whenever the new odd bit vanishes at \(J+1\) despite the old odd predecessor being one, the old pair there must be \((0,1)\). The same condition continues until the first new defect; at each subsequent index the even output is zero, since its old predecessor pair was \((0,1)\). If the cancellation chain reaches the far end, all those tail coefficients are still zero. This proves the identity in every finite prefix, hence on the full rim. Since \(P\) equals the even word on the parity sector, Littlewood's finite settling theorem identifies this \(P\) with the de-trended phase.

## Exact fair-seed law

For independent fair bits except \(y_0=1\), \(J\) has mass \(2^{-j-1}\) and is independent of the even word. The full phase is almost surely a polynomial. Given an anchored polynomial \(p\) of degree \(L\) (including the constant \(1\), degree 0), its probability is
\[
 \Pr(P=p)=\sum_{j\ge L}2^{-j-1}2^{-j}=\frac23\,4^{-L}.
\]
For the prefixes of length \(r\) the probability of any particular anchored word of degree \(L<r\) is \(\tfrac23\,4^{-L}+\tfrac13\,4^{-(r-1)}\), because all \(J\ge r-1\) look the same at that resolution. Summing over words yields \(\Pr(L\ge k)=\tfrac23\,2^{-k}\) for \(k\ge1\). Thus \(\mathbb EL=2/3\) and
\[
 H(P)=\log_2(3/2)+2\mathbb EL=\log_2(3/2)+4/3.
\]
The entropy of successive anchored phase prefixes increases to this finite constant. This concerns phase information, not the unrelated expected number of update ticks before a long mixed prefix settles.

## Time averages: almost all mass is in one orbit, but not all

Write \(G=\{(1+Y)^\alpha:\alpha\in\mathbb Z_2\}\) in the units of \(\mathbb F_2[[Y]]\). At every finite depth the time multiplier \(1+Y\) cycles through its full finite image, so the Cesàro phase law starting from a polynomial \(p\) is Haar on \(pG\). This also describes the time-averaged physical even prefixes, because any fixed finite one eventually settles. For independent fair input, average those orbit laws using the distribution of \(p\).

Two anchored polynomials determine the same orbit exactly when their ratio is an integer power of \(1+Y\). In fact if \(f=(1+Y)^\alpha\) is rational, remove the first exponent bit by dividing by \(1+Y\) if that bit is one. The result is a formal square. A rational function that is a formal square in characteristic two has derivative zero and is in \(\mathbb F_2(Y^2)\), hence is itself the square of a rational function. Iterate: the integer valuation of \(f\) at \(Y+1\) agrees with \(\alpha\) modulo every power of 2, so \(\alpha\) is that integer. The converse is immediate. The orbit representatives are therefore the distinct polynomials \(q\) with \(q(0)=q(1)=1\), obtained by stripping every power of \(1+Y\). The exact weight of the orbit of degree-\(d\) representative \(q\) is
\[
 \sum_{j\ge0}\frac23\,4^{-(d+j)}=\frac89\,4^{-d}.
\]
In particular the orbit of the single seed carries **\(8/9\)** of the fair mixed-seed time average. The other orbits cannot be merged by time shifts.

Archive draws: the [Pollock decoder](https://github.com/eliottcassidy2000/math/commit/77765db) separates the admitted prefix from subsequent free bits; the [Rule 30 inverse-rim finite closure](https://github.com/eliottcassidy2000/math/commit/09ac46ef98c377ed3ccc08aeb514955bad56f989) suggested demanding a one-step exact law instead of counting finite settling times; the [Rule 30 Haar cocycle](https://github.com/eliottcassidy2000/math/commit/81a666db) suggested asking which 2-adic orbit the de-trended phase actually occupies. The truncation covariance was checked on 699,050 anchored prefixes, and exact masses on all 1,023 phase words through ten pairs.

~~~js

function trunc(x,r){let y=0;for(let j=0;j<r;j++){y|=(x>>(2*j)&1)<<j;if(x>>(2*j+1)&1)break;}return y;}
let checked=0,atoms=0;
for(let r=1;r<=10;r++){
 const c=new Uint32Array(1<<r),m=(1<<(2*r))-1;
 for(let x=1;x<=m;x+=2){let y=trunc(x,r),q=((x<<2)^(x&~(x<<1)))&m;
  if(trunc(q,r)!==((y^y<<1)&((1<<r)-1)))throw Error("covariance");
  c[y]++;checked++;
 }
 for(let y=1;y<1<<r;y+=2){const L=31-Math.clz32(y);
  if(3*c[y]!==2*(1<<(2*r-1-2*L))+2)throw Error("phase mass");atoms++;
 }
}
console.log({checked,atoms});
~~~
