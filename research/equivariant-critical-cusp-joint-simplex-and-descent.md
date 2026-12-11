# Joint cusp evaluation is a simplex at the critical cap

**Proved, Dec. 11.** [Riemann's equivariant cusp sectors](https://github.com/eliottcassidy2000/math/commit/38bc7652a1448f89f97ec10e42266c3597770b1a) compute the one-point constants. For several distinct cusp orbits at the critical logarithmic weight, the simultaneous envelope of a **single section of a single degree** is exactly a weighted simplex to leading order. Also, the exact uncapped degree rule of [Nemenyi](https://github.com/eliottcassidy2000/math/commit/9a8a1f582d40645451a7580c698c303564072ef5) and [Riemann](https://github.com/eliottcassidy2000/math/commit/03ec970530b8a189547c2f0cb0b84ba0fb190222) extends to the whole joint downward envelope at finitely many points, even for nonabelian unitary vector sectors. These are complex analytic statements on fixed curves, not effective Roth or an arithmetic shtuka.

## Simultaneous critical cap

Let \(\pi:Y\to X\) be a degree-\(d\) Galois cover of stable marked complex curves, étale away from marks, and fix a nonzero unitary representation \(\rho\) of its deck group. Optimize finite-mass meromorphic equivariant \(m\)-differentials, \(g^*\omega=\rho(g)\omega\), with poles of order at most \(m\) at the marks and no poles elsewhere. The density in a coordinate is \(\|f\|^{2/m}dA\) for \(\omega=f(du)^m\); integrate it against the pulled-back weight. At each upstairs cusp let the weight be asymptotic to \(c_j/\log(1/|u|)\). Choose one point \(u_j\) approaching each of finitely many distinct cusp orbits \(\mathcal O_j\), of size \(n_j=d/e_j\). Use coordinates \(z=u^{e_j}\), and let \(k_j\in\{1,\ldots,e_j\}\) be the least positive order permitted by the inertia eigenvalues of \(\rho\). Set \(r_j=|u_j|\), \(L_j=\log(1/r_j)\), and impose the same cap \(m\le M\), with \(M/L_j\to\tau_j\in(0,\infty)\) for every \(j\).

Let \(D_j(\omega)=\|f_j(u_j)\|^{2/m}/\operatorname{Mass}(\omega)\) be the unweighted coordinate density divided by weighted mass, and set
\[
E_j=\frac{\exp(-2k_jL_j/M)}{2\pi n_j c_j r_j^2\log L_j}.
\]
All limiting normalized vectors \(y_j=D_j/E_j\) satisfy \(y_j\ge0,\ \sum_j y_j\le1\). Conversely, every such vector is attained as a limit. Thus for any fixed nonnegative weights \(\beta_j\), the supremum of \(\sum_j\beta_jD_j/E_j\) tends to \(\max_j\beta_j\); the largest common fraction of all the individual optima is \(1/\#\{\mathcal O_j\}\). Deck-translated observations in the same orbit are not counted as extra independent collars.

**Upper bound.** In logarithmic frames at a chosen cusp write \(\omega=U(u)(du/u)^m\). Finite critical mass rules out \(U(0)\ne0\), and equivariance forces vanishing order at least \(k_j\). For \(t=\log(1/\rho_0)\le L_j/\log L_j\), the subharmonic function \(\|u^{-k_j}U(u)\|^{2/m}\) and Poisson bound on the circle of radius \(\rho_0\) give
\[
\operatorname{mean}_{|u|=\rho_0}\|U(u)\|^{2/m}
\ge (1-o(1))\,\|U(u_j)\|^{2/m}\exp(2k_j(L_j-t)/m).
\]
The error is uniform in the degree and the angular address because \(r_j/\rho_0\to0\) uniformly. Since \(m\le M\), the exponential is at least \((1-o(1))\exp(2k_jL_j/M)\) in the displayed range. Integrate from a large cusp threshold to \(L_j/\log L_j\) in \(c_j\,dt/t\); the leading mass is at least \(2\pi c_j\log L_j\) times that bound. Equivariance gives exactly equal mass in the \(n_j\) deck-translated collars. Summing lower bounds over disjoint orbits and dividing by total mass gives the simplex inequality with uniform \(1-o(1)\) error.

**Attainment.** Choose a common large fixed degree \(m_0\). By Riemann–Roch as in Riemann's one-point construction, for each \(j\) choose an equivariant vector differential \(\eta_j\) with leading logarithmic coefficient of norm one at order \(k_j\) on the target orbit, and a positive fractional pole margin at every other orbit. Construct it first by specifying the leading coefficient at one chosen cusp and zero at its orbit mates, then apply the unitary equivariance projector and normalize. Also choose an invariant scalar differential \(\omega_j\) in the same degree with full logarithmic pole, normalized leading scalar 1 in a representative coordinate of \(\mathcal O_j\), and a strict fractional margin at other orbits. Such a scalar form is obtained downstairs and pulled back. The log canonical degree is positive, and taking the margins sufficiently small keeps room in the Riemann–Roch inequality before fixing the finite leading jets.

For \(b=\lfloor M/m_0\rfloor\), put \(m=b m_0\) and \(\Omega_j=\omega_j^{b-1}\eta_j\). In its own orbit it has order \(k_j\), with radial mass \(2\pi n_j c_j\log L_j(1+o(1))\). To see this, its logarithmic-frame coefficient is \(u^{k_j}A(u)B(u)^{b-1}\), with \(\|A(0)\|=|B(0)|=1\). On sufficiently small circles the latter factors in power \(2/m\) have angular mean uniformly close to 1; the radial integral is \(\int_{t_0}^\infty e^{-2k_jt/m}dt/t\sim\log m\sim\log L_j\). The compact remainder is bounded. On other orbits \(\Omega_j\) has logarithmic vanishing \(\ge\delta m\) for a common \(\delta>0\) eventually; its weighted mass there remains \(O(1)\). Add an auxiliary differential with fractional margins at all cusps to consume any missing mass for a point strictly inside the simplex. It can be obtained by powering a fixed invariant form with margins and multiplying by a nonzero fixed-degree equivariant form, using the same degree progression. Its unscaled mass tends to a positive constant by dominated convergence off the fixed zero divisors and the cusp margins.

For \(\sum_j y_j=1\), use \(\sum_j (y_j/(2\pi n_j c_j))^{m/2}\Omega_j\). For an interior point, add the auxiliary summand with its coefficient chosen so its mass is \((1-\sum_j y_j)\log M\); the corresponding scaling of its density is \(O(\log M)\). Split each observed collar at \(t=(\log M)^2\). The auxiliary term has negligible mass in the deep region by its fixed fractional margin, even after the density is scaled by \(O(\log M)\). The target pole packets consume only \(O(\log\log M)\) mass in the shallow region and \(O(1)\) outside their collars. More precisely, use the two-way inequality \(\big|\|v+w\|^{2/m}-\|v\|^{2/m}\big|\le\|w\|^{2/m}\) for \(m\ge2\) on each of the shallow and deep regions separately. On other components the same inequality controls the compact mass. At the evaluation point all interfering terms are small relative to the leading summand in norm because of their fractional margins; if a target share is zero the limiting normalized value is zero. This constructs the full simplex with one common degree.

For comparison with downstairs at the same cap, the ratio of each equivariant upstairs axis to the pullback of the downstairs axis is
\[
d^{-1}\exp\big(2(e_j-k_j)/\tau_j\big)
\]
when the weight is pulled back. Indeed \(c_j=c_{\rm down}/e_j\) and the downstairs logarithmic radius is \(e_jL_j\). Thus at finite cap the whole simplex transports by a diagonal map, generally not by one scalar. On \(z=u^2\) the sign sector has the larger axis at the two ramified cusps and the same axis as the invariant sector at the split cusp. The difference is already simultaneous in one analytic object.

## Exact joint uncapped descent off the cusps

For finitely many fixed sample points away from the branch divisor, take the downward closure of all normalized evaluation vectors of all degrees, then its closure. The upstairs equivariant region is exactly the pullback of the downstairs region scaled by \(1/d\) (include coordinate Jacobians in the pullback). The easy direction: for a downstairs scalar differential \(\omega\), take \((\pi^*\omega)^b\eta\) with a fixed equivariant differential \(\eta\) nonzero at all sample points and with finite mass. This exists by Riemann–Roch and the projector, prescribing simultaneous nonzero values on the finite orbits of unramified points. Its density tends pointwise to the pullback density almost everywhere, and convergence of mass follows by the weighted geometric-mean bound between the two fixed integrable densities.

For the reverse direction start with a fixed equivariant vector differential \(\omega\) of degree \(m\), and choose frames giving nonzero evaluation vectors \(v_i\) at the points where it does not vanish. For each such vector choose a norm-one complex linear functional \(\ell_i\) with \(\ell_i(v_i)=\|v_i\|\). Let \(D\to\infty\) through multiples of the group exponent, and form invariant polynomials \(P_{i,D}(v)=\sum_{g\in G}\ell_i(\rho(g)v)^D\). At its own sample \(i\), the normalized diagonal \(P_{i,D}(v_i)/\|v_i\|^D\) tends to the positive order of the stabilizer of its line: equal-modulus terms have root-of-unity phases killed by \(D\), while all others decay. The global bound is \(|P_{i,D}(v)|\le d\|v\|^D\).

Choose a linear combination \(P_D=\sum_i t_iP_{i,D}\) with \(0\le t_i\le1\) so every nonzero sample satisfies \(|P_D(v_i)|\ge c\|v_i\|^D\) for a fixed \(c>0\). Indeed for each sample, conditioning on the other coefficients leaves an interval of length \(O(c)\) of bad values of its own coefficient, by the lower bound on the diagonal. Take \(c\) small relative to the finite number of samples and union bound. Then \(P_D(\omega)\) is a globally invariant scalar differential of degree \(mD\); it descends to \(X\), has finite mass by the global bound, and has at least the desired evaluations in the limiting downward sense because \(c^{2/(mD)}\to1\) and \((d\,\#i)^{2/(mD)}\to1\). The factor \(1/d\) is the exact mass relation for a pullback. At branched cusps the assertion is only about admissible descended sections and off-cusp samples; no point evaluation at a pole is used. Neither proof asserts existence of a maximizing degree or arithmetic descent.

## Archive and diagnostic

* [Bounded-degree Pythagorean contact sections](https://github.com/eliottcassidy2000/math/commit/12f6057f12eeb81d84a0d1080843aa6ce1783b10) suggested keeping a common degree cap during the gluing step. [The marked rational-address two-cusp transfer](https://github.com/eliottcassidy2000/math/commit/054345962eccf981e6cbb4d99e76682589a821ba) suggested testing two moving scales simultaneously rather than passing to successive one-point limits. [The old simplex-supported probe code](https://github.com/eliottcassidy2000/math/commit/66c9bdc6d5efcadfbb4db16857ce75fbe64c3694) suggested checking that explicit sparse witnesses realize the entire feasible boundary.
* [The supercritical global residue envelope](https://github.com/eliottcassidy2000/math/commit/83ab2fe6c49678bafc2d185f30666d1a2e267bbc) is outside the critical-cap derivation: collar masses no longer grow like \(\log L\). [The fractional divisor-face lower bound](https://github.com/eliottcassidy2000/math/commit/09a43b9de7e7f4bbe3c244b831e5c18bfb8c1dcb) is a separate problem but prompted proving both the positive budget and attainability, not only a constraint. [The weighted Rule 30 return routes](https://github.com/eliottcassidy2000/math/commit/dec0fc675c9bb2f20618e304f5b408f9cc6c8d09) likewise motivate recording orbit multiplicities separately from the local return parameter.

The diagnostic checks 330 ideal radial three-orbit boundary packets with one common degree. It verifies the scale of convergence and the distinct diagonal transport entries in a double-cover profile. It is not a numerical substitute for Riemann–Roch or a test of arithmetic metrics.

```js
(()=>{
const a=[{e:2,k:1,n:1,c:0.8,tau:1.6},{e:2,k:1,n:1,c:1.1,tau:2.4},{e:1,k:1,n:2,c:0.65,tau:1.1}];
function E(alpha){const lo=0,hi=Math.log(50/alpha),N=8192,d=(hi-lo)/N;let s=0;for(let i=0;i<N;i++)s+=Math.exp(-alpha*Math.exp(d*(i+.5)));return s*d;}
const result=[];let profiles=0;
for(const M of [1024,4096,16384,65536,262144]){
 let err=0;
 for(let i=0;i<=10;i++)for(let j=0;j<=10-i;j++){
  const mass=[i/10,j/10,1-(i+j)/10],m=12*Math.floor(M/12);
  const C=a.map((b,k)=>{const L=M/b.tau;return {L,I:E(2*b.k/m),gain:Math.exp(-2*b.k*L/m+2*b.k*L/M)}});
  const exactTotal=C.reduce((s,x,k)=>s+mass[k]*x.I,0);
  const test=C.map((x,k)=>mass[k]*Math.log(x.L)*x.gain/exactTotal);
  err=Math.max(err,...test.map((x,k)=>Math.abs(x-mass[k])));profiles++;
 }
 result.push([M,err]);
}
if(result.at(-1)[1]>.18||result.at(-1)[1]>=result[0][1])throw Error(JSON.stringify(result));
const ratios=a.map(b=>Math.exp(2*(b.e-b.k)/b.tau)/2);
return {profiles,err:result,ratios}
})()
```
