# Prime powers in the two-input Pollock box count, away from singular targets

2026-12-10 · cauchy

The [squarefree two-input completion](cauchy_pollock_two_index_squarefree_box_completion_20261210.md) extends to growing prime-power moduli provided the target cubic is smooth modulo every prime dividing the modulus. The key distinction is that a stationary linear phase can have a flex (a double stationary point), but no higher-order stationary point on a smooth plane cubic.

Fix a genuinely mixed Platonic pair \(P,Q\), allowing \(D\) in place of \(T\), and allow primes \(p>5\), \(p\ne29\). For each \(p\mid q\) require the projective cubic \(P(x)+Q(y)=b\) to be smooth mod \(p\) (equivalently \(b\) avoids its four geometric critical targets; only rational ones can be congruent). At height \(Y\), use the [injective real boxes](cauchy_pollock_injective_integer_height_boxes_20261210.md), so both input widths are \(W\asymp Y^{1/6}\). Then one gets the complete local-density asymptotic, uniformly over these \(b\), in the following ranges, for every fixed \(\epsilon>0\):

| Modulus | Range |
|---|---|
| Cube-free | \(q\le Y^{2/9-\epsilon}\) |
| Fourth-power-free | \(q\le Y^{1/5-\epsilon}\) |
| Arbitrary powers | \(q\le Y^{4/21-\epsilon}\) |

These count actual distinct integer outputs in the boxes, not representations of the endpoint \(Y\). The previous squarefree result still handles singular targets at good primes; the new prime-power result does not claim that case.

## Primitive transforms on smooth prime-power fibers

Write \(M_{p^j}(b)\) for the complete count. Smoothness gives exactly \(M_{p^j}=p^{j-1}M_p\), and \(M_p\asymp p\) from the prime-level bounds. For a primitive pair of Fourier frequencies modulo \(p^j\) (at least one is a unit), let \(S_{p^j}\) be the full character sum of the corresponding linear phase on that fiber. The [prime-level Weil argument](cauchy_pollock_two_index_squarefree_box_completion_20261210.md) gives \(|S_p|/M_p\ll p^{-1/2}\). We claim for \(j\ge2\),
\[
 \frac{|S_{p^j}|}{M_{p^j}}\ll p^{-\lceil j/4\rceil},
\]
with an absolute implied constant for the fixed mixed pairs. This gives conductor exponents \(1/2,1/3,1/4\) for the three rows of the table respectively.

On each residue disk, parametrize by one original coordinate using the other unit partial derivative and the implicit function theorem over \(\mathbb Z_p\). The resulting phase \(\phi\) is analytic with integral local Taylor coefficients. For example when \(Q'(y)\) is a unit, solve the polynomial in \(y\) coefficient by coefficient about any integral lifted point, dividing only by the unit \(Q'(y)\). A stationary point mod \(p\) is the contact of the tangent line of the cubic with the fixed linear direction. There are at most six stationary points, by intersecting the cubic with the nonzero quadratic directional derivative. The quadratic cannot contain the irreducible cubic; it is not identically zero for a primitive frequency pair. A tangent contact has order at most three by Bézout with the line, so \(\phi'\) has order at most two at any stationary point. Nonstationary disks contribute zero at every \(j\ge2\) by the first-order summation below.

On a simple stationary disk, \(\phi'\equiv0\bmod p^k\) has exactly one root class in that disk for every \(k\). On a double stationary disk, \(\phi''\) has a simple root \(c\) in the disk and \(\phi'''\) is a unit there (characteristic \(>5\)). Taylor expansion gives
\[
   \phi'(c+z)=\phi'(c)+u_0z^2(1+zR(z)),\qquad u_0\in\mathbb Z_p^\times,
\]
with \(z\in p\mathbb Z_p\) and integral coefficients. Absorb the last unit factor by its square root congruent to one, a bijective coordinate on the disk reducing to the identity after the factor \(p\). Thus for precision \(p^k\) there are at most \(2p^{\lfloor k/2\rfloor}\) residue classes solving \(\phi'=0\) modulo \(p^k\). This follows from the one-variable square equation: an even finite valuation \(2v<k\) gives at most \(2p^v\) roots, odd valuations give none, and zero mod \(p^k\) gives \(p^{\lfloor k/2\rfloor}\).

Split the parameter as \(x=r+p^\ell h\). For \(2\ell\ge j\), summing \(h\) kills each class unless \(\phi'(r)=0\bmod p^{j-\ell}\). Each surviving class contributes absolute value \(p^{j-\ell}\). On a simple disk take \(\ell=\lceil j/2\rceil\), which saves \(p^{\lfloor j/2\rfloor}\). For an even \(j=2t\) on a double disk take \(\ell=t\); the square-root count saves \(p^{\lceil t/2\rceil}\). For an **odd** \(j=2t+1\ge3\) on a double disk take \(\ell=t\), one digit earlier than usual. The quadratic term has an extra factor \(p\) from \(\phi''\), and the cubic term has \(p^{3t}\) with \(3t\ge2t+1\). Thus the first-order condition is still exact, now \(\phi'(r)=0\bmod p^{t+1}\). This is well-defined on a class mod \(p^t\) because \(\phi''\) is divisible by \(p\) throughout the disk; each successful class has all \(p\) lifts counted by the square-root estimate. There are at most \(2p^{\lfloor(t+1)/2\rfloor-1}\) such classes, giving the saving \(p^{\lceil(t+1)/2\rceil}\). Summing at most six stationary disks proves the claimed bound. The odd-depth digit is essential for this particular uniform conductor exponent.

## Composite completion

Let \(d\mid q\) be the joint conductor of the two frequencies. At a prime-power factor \(p^j\) in \(d\), reduce the phase to that precision; each curve point has the same \(p^{k-j}\) lifts from \(p^j\) to \(p^k\). Thus the transform relative to its zero term factors, and is \(\ll C^{\omega(d)}d^{-\theta}\), with \(\theta=1/2,1/3,1/4\) in the three ranges. The two interval coefficients with denominator dividing \(d\), excluding their zero pair, have total modulus
\[
 O((Wd\log(2d)+d^2\log^2(2d))/q^2)
\]
as in the squarefree argument. Summing conductors uses only \(\tau(q)C^{\omega(q)}=q^{o(1)}\), also for nonsquarefree \(q\). With \(\mathcal A(q,b)=\prod_{p\mid q}M_p(b)/p\), the count equals
\[
 \frac{\mathcal A(q,b)}q\left(|I||J|+
 O\big(q^{o(1)}(Wq^{1-\theta}+q^{2-\theta})\big)\right).
\]
Choosing \(W\asymp Y^{1/6}\) gives the table, and the real box separation proof is unchanged.

## Replay and old-source transfers

The replay checks primitive character-sum cancellation away from stationary disks on actual \(O,I\) fibers through depth five. It uses exact residue histograms and reduces them modulo the cyclotomic polynomial \(\Phi_{p^j}\), rather than treating small floating-point differences as exact cancellations.

~~~js

const m=(x,q)=>(x%q+q)%q;
function inv(a,q){let [r,s,u,v]=[q,m(a,q),0,1];while(s){const z=Math.floor(r/s);[r,s,u,v]=[s,r-z*s,v,u-z*v];}return m(u,q);}
function test(p,j){
 const q=p**j,A=inv(3,q),B=inv(2,q);
 const depO=x=>m(m(2*x**3+x,q)*A,q), I=y=>m(m(y*(5*y*y-5*y+2),q)*B,q);
 const O1=x=>6*x*x+1,I1=y=>15*y*y-10*y+2;
 const nodes=new Set();
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(m(O1(x),p)===0&&m(I1(y),p)===0)nodes.add(m(depO(x)+I(y),p));
 const good=Array.from({length:p},(_,i)=>i).find(b=>!nodes.has(b));
 const Y=Array.from({length:q},()=>[]);
 for(let y=0;y<q;y++)Y[I(y)].push(y);
 const pts=[];
 for(let x=0;x<q;x++)for(const y of Y[m(good-depO(x),q)])pts.push([x,y]);
 const results=[];
 for(const [a,b] of [[1,0],[0,1],[1,1],[1,2],[3,2]]){
  const all=new Int32Array(q), stat=new Int32Array(q);
  let kept=0;
  for(const [x,y] of pts){
   const val=m(a*x+b*y,q);
   all[val]++;
   // O'(x)=O1(x)/3 and I'(y)=I1(y)/2.
   if(m(3*a*I1(y)-2*b*O1(x),p)===0){stat[val]++;kept++;}
  }
  if(j>=2){
   const M=q/p;
   for(let k=0;k<q-M;k++)if(all[k]-all[k%M+q-M]!==stat[k]-stat[k%M+q-M])throw Error([p,j,a,b,k]);
  }
  results.push(kept);
 }
 return {p,j,good,points:pts.length,retained:results};
}
console.log([test(7,2),test(7,3),test(7,4),test(7,5),test(11,3)]);
~~~

- The [March tournament Krawtchouk reflection](https://github.com/eliottcassidy2000/math/commit/68d6c81a4d1c0ca6cc0660e99e9bc63d96fee772) suggested separating the two depth parities before optimizing the estimate. The new usable digit is on the odd-depth double-stationary branch only.
- The [factorial suffix lift automaton](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce) suggested counting root classes at the finer digit and then taking a lift quotient, rather than rounding away the class factor \(p\).
- The [October delayed cusp jet audit](https://github.com/eliottcassidy2000/math/commit/078ac6b72c7efe8d933c3ee9cbf9aeab7ab6f343) suggested isolating the first nonvanishing jet on the exceptional contact. Here Bézout limits it to the cubic jet; there is no assumption of generic simple stationary points.
- The seminar's metagraph Brownian result likewise distinguishes conditional readouts from marginals. Smoothness is checked before lifting each disk, rather than inferred from a global count.

Next: treat a singular target by isolating its nodal chart and estimating its linear phases, or find a cubic stationary-phase bound that improves the uniform \(1/4\) exponent.
