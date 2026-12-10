# Mixed binary Pollock: the degree-three obstruction at parameter infinity

There is a sharp divide between the four genuinely different Platonic cubic shapes (cube, tetrahedral/dodecahedral, octahedral, icosahedral). All their pair sums cover every integer modulus, yet a mixed pair of different shapes has **period and index three over \(\mathbb Q(t)\)**. It has no rational section, already for the Laurent-series valuation at \(t=\infty\). The same boundary divisor that proves this changes the order of the regularized local-density Euler product by exactly one, relative to the tetrahedral diagonal.

Write \(T,O,I,D\) as in the [all-moduli theorem](https://github.com/eliottcassidy2000/math/commit/14dedcbf7aece9f7c1c33f93d6210c6f356c886f), and use the [uniform binary local counts](https://github.com/eliottcassidy2000/math/commit/652f60a3c452f48d878a0db886bd00140956e704) at the exceptional primes. As \(D(m)=T(3m-2)\), the shapes are \(T,O,I\) and the cube \(U(x)=x^3\). We count \(T,D\) as the same shape for these algebraic statements, not for integer representation counts.

## 1. The boundary divisor is a complete test over constant extensions

Let \(A,B\ne0\) be the leading coefficients of the pair, and let \(C_t\) be the projective closure of \(F(x)+G(y)=t\). Its boundary at \(Z=0\) has three geometric points, parametrized by the roots of \(w^3=-B/A\). Since \(-1\) is a cube, the boundary has a rational point exactly when \(B/A\) is a cube.

For every characteristic-zero field \(k\) containing the coefficients,
\[
 C_t\bigl(k((1/t))\bigr)\ne\varnothing
 \quad\Longleftrightarrow\quad B/A\in k^{\times3}.
\]
One direction uses a point at infinity. Otherwise, put \(u=1/t\). Integral affine coordinates cannot produce \(u^{-1}\). If a coordinate has a pole and the largest pole order is \(m>0\), the terms of order \(-3m\) cannot cancel: if both have that pole order, cancellation would give \(-B/A\) as a cube of leading coefficients in \(k\). All lower polynomial terms have smaller pole orders. The valuation of the sum is thus \(-3m\), not \(-1\).

There are no singular points at infinity for nonzero leading coefficients. In the affine chart the critical points of the two polynomials can only yield finitely many \(t\), so the generic curve is smooth of genus one. Its degree-three hyperplane divisor implies period dividing three and index dividing three: the period is the order of its class as a torsor under its Jacobian, and the index is the gcd of the degrees of its closed points. A nontrivial torsor has no point and has period greater than one, so both are exactly three in the noncube case. Over a constant extension \(k(t)\) they drop to one exactly when the ratio becomes a cube.

Here the leading coefficients are \(1/6,2/3,5/2,9/2\), respectively. The nontrivial boundary fields, by pair, are
\[
 TO:\ \mathbb Q(\sqrt[3]{2}),\qquad
 TI:\ \mathbb Q(\sqrt[3]{15}),\qquad
 OI:\ \mathbb Q(\sqrt[3]{30}).
\]
Indeed the ratios are \(4,15,15/4\); \(\sqrt[3]4\) generates the same field as \(\sqrt[3]2\), and \((15/4)8=30\). The additional cube pairs \(TU,OU,IU\) have fields \(\mathbb Q(\sqrt[3]6),\mathbb Q(\sqrt[3]{12}),\mathbb Q(\sqrt[3]{20})\), from the ratios \(6,3/2,2/5\) (for the last one invert and multiply by 8). Replacing \(T\) by \(D\) does not change the fields or the obstruction. The obstruction concerns the generic parameter, not an individual specialization. In fact for all pairs except cube/cube every positive integer specialization is everywhere locally soluble: the noncube pair theorem and [its cube-mixed extension](https://github.com/eliottcassidy2000/math/commit/35b0cdb196cbf8c54410c7430b28028cf4445eb2) supply finite-prime points by lifting, and an odd-degree real polynomial takes every real value.

## 2. The central order is \(1-r\), not \(2-r\), for different shapes

For this section exclude cube/cube. Fix a positive integer \(n\) and write \(J_n=\operatorname{Jac}(C_n)\). The critical values described in the local-density note show that at characteristic zero only 0 or \(8/27\) can be rational singular targets with two noncube inputs; a cube has only the relative critical value 0, so with one cube the critical targets are irrational. Hence \(C_n\) is smooth. At every good prime, let \(r_p\) be the number of points of the boundary over \(\mathbb F_p\). The Frobenius trace on \(H^1\) of this smooth projective genus-one curve is \(a_p(J_n)\), without needing to choose a rational origin. Subtracting the boundary points gives the binary local density
\[
 \delta_p(n)=1-\frac{a_p(J_n)+(r_p-1)}p.
\]
Let \(\rho\) be the permutation representation on the three boundary points minus its trivial summand. Thus \(\operatorname{tr}(\rho(\operatorname{Frob}_p))=r_p-1\). In the same-shape case \(\rho=\mathbf1\oplus\chi_{-3}\); in the different-shape case \(L(s,\rho)=\zeta_K(s)/\zeta(s)\) for the cubic field \(K\) above, since the full permutation Euler factor is the splitting-type Euler factor of \(\zeta_K\).

For the deformation used in the [tetrahedral calculation](https://github.com/eliottcassidy2000/math/commit/abe3dc79c92cc5df6aa601841102328da26865bf), we obtain
\[
 \mathcal P_n(s):=\prod_p\big(1+(\delta_p(n)-1)p^{1-s}\big)
 =\frac{G_n(s)}{L(J_n,s)\,L(s,\rho)\,\zeta(2s-1)},
 \quad G_n(1)>0.
\]
To see the analytic range of \(G_n\), write \(U=p^{-s}\) and compare the good Euler factor with
\[
 (1-a_p U+pU^2)\det(1-\rho(\operatorname{Frob}_p)U)(1-pU^2).
\]
Its linear term is the required one, and the two \(pU^2\) terms cancel. The error is \(O(p^{1/2}|U|^2+p^{3/2}|U|^3+p^2|U|^4)\), by Hasse and bounded boundary eigenvalues. The ratios converge locally normally on \(\Re s>5/6\); the reciprocal factors used in the ratio have no zeros there by their local root bounds. At excluded primes include the actual local factors; all comparison factors at 1 are positive, and all \(\delta_p(n)>0\) by smooth coverage. The existence of the finite-prime limit for cube mixed with a noncube also follows directly: no point of the exact fiber in \(\mathbb Z_p^2\) has both partial derivatives zero. On sufficiently small balls around its points, one coordinate gives a scaled Haar bijection onto an output ball by Hensel, uniformly for values of the second coordinate in its own small ball. Compactness covers the exact fiber by finitely many disjoint such product balls and excludes congruence solutions outside them at all sufficiently deep levels. Each ball's normalized contribution is then constant. This proves \(G_n(1)>0\). Modularity of the rational elliptic Jacobian continues its \(L\)-function. The boundary quotient has a finite positive value at 1 for different shapes, by the simple positive zeta residues; for the same shape it has one pole. Thus, writing \(r=\operatorname{ord}_{s=1}L(J_n,s)\),
\[
 \operatorname{ord}_{s=1}\mathcal P_n(s)=
 \begin{cases}
 2-r & \text{same shape},\\
 1-r & \text{different shapes}.
 \end{cases}
\]
This is an order of a continued deformation, not a claim of ordinary convergence at the center, a calculation of the Jacobian's rank, or a global existence theorem for integer representations.

## 3. The three boundary splitting laws cannot behave independently

Over \(k=\mathbb Q(\zeta_3)\) the cube classes of 2 and 15 are independent: valuations at primes above 2 and 5 detect the two exponents independently. Indeed both rational primes are unramified in \(k\), and the relevant valuations are 1. The joint Kummer extension has group \(\mathbb F_3^2\), and over \(\mathbb Q\) complex conjugation acts by negation, using real choices of the two radicals. The three boundary fields detect the three forms \(a,b,a+b\); the fourth direction \(b-a\) is the unused cubic field \(\mathbb Q(\sqrt[3]{60})\), since \(15/2\) and 60 differ by a rational cube.

If \(p\equiv2\bmod3\), all three boundary counts are 1. For \(p\equiv1\bmod3\), each count is 3 exactly when its corresponding form vanishes on the Frobenius translation \((a,b)\), and is 0 otherwise. On this latter congruence class, 1 of the 9 translations annihilates all three forms, 6 annihilate exactly one, and 2 annihilate none. Annihilating exactly two is impossible. The [Chebotarev density theorem](https://kskedlaya.org/cft/sec_zeta.html) therefore gives the following unconditional densities:
 
| Joint boundary counts \((r_{TO},r_{TI},r_{OI})\) | Prime density |
|---|---:|
| \((1,1,1)\) | \(1/2\) |
| \((3,3,3)\) | \(1/18\) |
| each of \((3,0,0),(0,3,0),(0,0,3)\) | \(1/9\) |
| \((0,0,0)\) | \(1/9\) |

There is also a four-field zeta identity. Let \(M=\mathbb Q(\sqrt[3]2,\sqrt[3]{15})\), the degree-nine field fixed by conjugation. Its nine embeddings form a translation grid; on Fourier characters the trivial character is the constant summand and the other eight are four pairs interchanged by negation. Each pair is the standard two-dimensional representation for one of the four cubic fields \(K_j\). Equivalently, the permutation character of the grid is \(1+\sum_{j=1}^4(\operatorname{Perm}(K_j)-1)\). Artin formalism gives
\[
 \prod_{d\in\{2,15,30,60\}}\zeta_{\mathbb Q(\sqrt[3]d)}(s)
 =\zeta(s)^3\zeta_M(s).
\]
So a fourth cubic field completes the boundary factors to one nine-point permutation law. The recent [conductor-board defect census](https://github.com/eliottcassidy2000/math/commit/b00be1246643082ca5f80c0932b2238b9a164d4a) suggested checking which defects disappear over extensions; the split [29-adic band](https://github.com/eliottcassidy2000/math/commit/5840542d28062e455ce10b6c29c287ad72daa2b8) suggests keeping distinct the boundary obstruction in the parameter and extra mass inside particular residue fibers.

## 4. Adding the cube gives a four-mark, three-color law

The new class \(6\) is independent of \(4\) and \(15\) over \(k\): use the valuations above \(5,3,2\) in that order (above 3 the valuation of 3 is 2, still invertible modulo 3). Thus the joint Kummer group of all shapes over \(k\) is \(\mathbb F_3^3\). For \(p\equiv1\bmod3\) the four leading coefficients, normalized by the tetrahedral one, have cubic-residue colors \(0,a,b,c\), with \((a,b,c)\) uniform. A pair has three boundary points exactly when its two colors agree, so the boundary-tripling edges are a disjoint union of cliques. There must be at least one such pair because four marks use only three colors. The conditional census is:

| Color class sizes | Pairs with three boundary points | Conditional density |
|---|---:|---:|
| \(2,1,1\) | 1 | \(12/27\) |
| \(2,2\) | 2 | \(6/27\) |
| \(3,1\) | 3 | \(8/27\) |
| \(4\) | 6 | \(1/27\) |

For \(p\equiv2\bmod3\) every pair has one boundary point. Multiplying the displayed probabilities by \(1/2\) gives their unconditional prime densities; patterns of four or five tripling edges are impossible. The sample census checks this constraint as well as the four-field identity.

### Replay: outside 2, 3, 5, all primes below 10,000

The check compares the fixed-point count of the grid to that of the four cubic boundaries and records the three-field joint count. The character identity, not the prime range of the check, proves the zeta identity.

```js
const counts = {}, colors = {};
const primes = [];
for(let p=2;p<10000;p++){
 if(primes.some(q=>q*q<=p && p%q===0))continue;
 primes.push(p);if([2,3,5].includes(p))continue;
 const cubes=new Map();
 for(let x=0;x<p;x++){const c=(x*x%p)*x%p;cubes.set(c,(cubes.get(c)||0)+1);}
 const r=[2,15,30].map(d=>cubes.get(d%p)||0);
 const b=[2,15,30,60].map(d=>cubes.get(d%p)||0);
 if(p%3===2 && r.some(x=>x!==1))throw p;
 if(p%3===1 && r.filter(x=>x===3).length===2)throw p;
 const grid=(cubes.get(2%p)||0)*(cubes.get(15%p)||0);
 if(b.reduce((a,x)=>a+x-1,1)!==grid)throw ["degree nine",p];
 if(p%3===1){
  const e=[4,15,6,30,12,20].filter(d=>cubes.has(d%p)).length;
  if(![1,2,3,6].includes(e))throw ["four-mark law",p,e];
  colors[e]=(colors[e]||0)+1;
 }
 const key=r.join(",");counts[key]=(counts[key]||0)+1;
}
console.log({counts,colors});
```
