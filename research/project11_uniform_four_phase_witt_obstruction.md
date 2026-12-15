# Three phases lift, four do not: a uniform first Witt-digit obstruction

The [degree-60 four-face example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80cebbd490f732cb9bcacb404a2a49802a96d4be/notes/project11-degree60-four-faces-no-common-witt-line.md) has a sharp all-prime version. For every prime \(p\ge5\) there is a named packet of \(p-1\) Frobenius phases on one residue line. **Every triple can be lifted to a line modulo \(p^2\), with the second coordinate held fixed. No four can be lifted modulo \(p^2\), even allowing both coordinates to move.** The obstruction is one coefficient, in degree \(p-3\). The degree-60 example proves deeper lifts for its individual faces; the uniform assertion here is only at the first Witt digit.

## Packet and projected equations

Take \(K=\mathbb F_{p^p}\), \(y^p-y=1\), and an element \(x\) with \(x^p=gx\) for a primitive \(g\in\mathbb F_p^\times\). For example take \(x^{p-1}=g\); its Frobenius period is \(p-1\), while \(y\) has period \(p\). In \(\mathbb F_{p^{p(p-1)}}\) take the Frobenius packet of \((1,x,y)\). Select the phases with \(y\)-address \(t\) and \(x\)-multiplier \(1+t\), omitting \(t=-1\). The Chinese remainder theorem gives one phase per address. The residue points lie on one affine line. One can also add fixed coordinate translations on the selected phases, as in the degree-60 packet. For any chosen subset, rebase at its first selected phase: the multipliers, relative to a common \(x\)-scale, are now \(a+t\), and the \(y\)-addresses are \(y+t\), with \(a\ne0\).

Write \(Y\) for the lift satisfying \(Y^p-Y-1=0\). The phase on its degree-\(p\) ring has
\[
\sigma(Y)=Y+1+pP(y)\pmod {p^2},\qquad
P(y)=\sum_{i=1}^{p-1}\binom pi y^i/p.
\]
Indeed the derivative of the defining polynomial is \(-1\bmod p\). In particular \(P\) is monic of degree \(p-1\). Put \(S f=f(y+1)\) and \(\delta=S-1\). Take addresses \(0,h,j,k\) and test the last two against the chord from \(0\) to \(h\). For \(t=j,k\) put
\[
 E_t=S^t-1-\tfrac t h(S^h-1),\qquad
 B_t=(a+t)S^t-a-\tfrac t h((a+h)S^h-a).
\]
Allow arbitrary first-digit corrections to both coordinates in the full ambient ring. Project the divided first correction (after dividing out \(x\)) and the second correction to \(K\) by the normalized relative trace; it commutes with Frobenius and is the identity on \(K\). This works in any containing unramified extension whose residue degree over \(K\) is prime to \(p\), including the degree-60 case at \(p=5\). A projective correction of the first homogeneous coordinate is included by normalizing it back to 1 before taking these two affine corrections. Let their projected values be \(u,v\). Comparing both coordinates and eliminating the chord ratio digit gives
\[
 B_tu-E_tv=(E_t/\delta)P-\gamma_t.
\]
Here \(\gamma_t\in\mathbb F_p\) records the carries of the Teichmüller multipliers in the first coordinate. For example use any common \(\mathbb Z/p^2\) lift of \(t/h\) before forming both residual combinations: altering that lift changes the two leading chord terms together and cancels. The second-coordinate carry follows by summing \(S^iP\) along each address; its sum operator is \((S^t-1)/\delta\) as a polynomial in \(\delta\). Taking the divided differences before projection is important: projecting the coordinates themselves would discard the eigenline.

## One universal defect

Write \(C_t=t(t-h)\), \(b_t=B_t/\delta\), and
\(F=b_jE_k-b_kE_j\). Taylor expansion in the formal variable \(\delta\) gives
\[
 [\delta^2]E_t=C_t/2,\quad [\delta^3]E_t=C_t(t+h-3)/6,\qquad
 [1]b_t=C_t,\quad [\delta]b_t=C_t(a+t+h-1)/2.
\]
Thus \(F\) starts at \(\delta^3\), with coefficient
\[
 \kappa=-C_jC_k(k-j)/12\ne0 .
\]
Eliminating \(u\) forces
\[
 -Fv=(F/\delta)P-b_j\gamma_k+b_k\gamma_j .
\]
The left has degree at most \(p-4\). On the right the constant carries have degree zero, and the leading term is \(\kappa\delta^2P\), whose degree-\((p-3)\) coefficient is \(2\kappa\ne0\). Higher differences cannot change that coefficient. This contradiction excludes any shared lift of the four, not just corrections in private axes. In the degree-five chart with \(a=h=1,\ j=2,\ k=3\), this gives \(2\kappa=3\bmod5\), agreeing with the reported \(y^2\) obstruction.

For a single face there is just one equation. Its forcing has degree at most \(p-2\), exactly the image of \(\delta\). The operator \(B_j=\delta b_j\) has that same image because \(b_j\) has nonzero constant coefficient and \(\delta\) is nilpotent. Set \(v=0\) and solve for \(u\); taking the actual first correction to be \(xu\) realizes the equation, not merely its projection. The lifted second-coordinate chord still has unit denominator, so this equation is sufficient. Modulo \(p^2\) the largest liftable subset therefore has size exactly three.

For comparison, for **arbitrary** projected right sides \(r_j,r_k\), the complete consistency checks are \(r_j\in\mathrm{im}\,\delta\) and \(b_jr_k-b_kr_j\in\mathrm{im}\,\delta^3\). They are independent: \(b_j\) is a unit, so the two right-side quantities are free coordinates before applying the checks. If they pass, \(v\) has \(p^3\) choices and, for each, \(u\) has \(p\) choices. This extends the [degree-five four-check ledger](https://github.com/eliottcassidy2000/math/commit/6911f4ac289c2659b777d9202295b286699f0ed9), without claiming a full ambient classification in arbitrary extensions.

## Sharp base-extension test for a quartet

The restriction on the relative residue degree is necessary, not just a proof artifact. **An unramified extension of relative degree \(d\) permits a quartet lift modulo \(p^2\) exactly when \(p\mid d\).** This is an extension of residue fields; the uniformizer remains \(p\). The negative direction was proved by trace above. For the positive direction it suffices to extend by degree \(p\) and use corrections \(xu,v\), now with \(u,v\) in \(K'=\mathbb F_{p^{p^2}}\). On \(K'\), take \(S\) to be actual Frobenius. In the operators \(E_t,B_t\), replace each \(S^t\) by \(S^{n_t}\), using the original integer phase increment \(n_t\) with \(n_t\equiv t\bmod p\). The old forcing terms still lie in \(K\) since they come from the original packet. The low coefficients used above are unchanged: \(S^{n_t}\equiv (1+\delta)^t\bmod\delta^p\). Hence \(b_j\) stays a unit and the new \(F\) is \(\delta^3\) times a unit.

The nilpotent operator \(\delta\) on \(K'\) has one Jordan block of length \(p^2\): it has one-dimensional fixed space and \(\delta^{p^2}=0\). The embedded \(K=\ker\delta^p\) is contained in \(\mathrm{im}\,\delta^3\). The same consistency test therefore passes for every pair of old forcing terms: solve the eliminated equation for \(v\), then solve the first equation for \(u\). This realizes the original four named residues over the extended ring. It need not make all \(p-1\) marks collinear, and it says nothing about the next Witt digit.

**Exact period cost.** Let \(N=p(p-1)\) be the original residue period. Keeping the lifted marked point fixed by \(\sigma^N\) would descend it to the original unramified ring (check its two Witt components), where the quartet obstruction holds. In the minimal repairing field the lifted marked point therefore has period exactly \(pN\): it divides \(pN\), is a multiple of the residue period \(N\), and cannot be \(N\). Thus the named quartet can survive the field change, but the exact lift period cannot be kept.

The [split-Fano overlap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/324d81dea55e64cb3966f6532ebd35d16783cac3/notes/project11-degree-seven-split-fano-exact-overlap.md) prompted this check. There the threshold comes from splitting a semisimple product kernel; here it comes from enlarging the image of a nilpotent difference. In both tests the residue data on the original marked phases stay fixed, but an overlap impossible over the original field appears after a particular base extension.

## Archive moves that changed the test

- The [integral tournament seam](https://github.com/eliottcassidy2000/abstract-structures/blob/483b46ca9b50929fea00bdb86cf8f40ff9ff2c3e/abstract-concepts/tournament-rooted-integral-seams-carry-and-precision.md) asks what survives after passing the residue check. Here residue collinearity places no constraint on the next divided comparison.
- The [two-axis translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/project11-two-axis-quotients-to-finite-mark-jointness.md) changes the experiment from solving separate faces to eliminating **one** shared first-coordinate correction.
- The [frieze verification versus reconstruction](https://github.com/eliottcassidy2000/math/commit/b083a03b4e18d7ddfcf8758722c31827ae3ecf55) suggests retaining a minor that can refute a common lift even when every local verifier passes. Here the nonzero minor is the first coefficient of the eliminated difference operator. The analogy does not turn frieze checks into Witt-lifting equations.

This is a test family for reverse-engineering the source's gluing step, not evidence that this is the Lean-selected packet or that an absolute shtuka has been constructed.

## Coefficient check

The loop checks the rank term for each admissible face and the nonzero coefficient for each quartet with base address zero. Tested primes \(5,7,11,13,17,19,23\), where the numbers of quartet checks are \(4,60,840,1980,7280,12240,29260\). The polynomial proof gives all primes, not just those checked.

~~~js
for(const p of [5,7,11,13,17,19,23]){
const m=x=>(x%p+p)%p, inv=x=>{for(let i=1;i<p;i++)if(m(x*i)===1)return i;throw Error(x);};
const choose=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=m(a*(n-i+1)*inv(i));return a;};
const E=(h,j,l)=>m(choose(j,l)-j*inv(h)*choose(h,l));
const B=(a,h,j,l)=>m((a+j)*choose(j,l)-j*inv(h)*(a+h)*choose(h,l));
let triples=0,quads=0;
for(let a=1;a<p;a++)for(let h=1;h<p;h++)if(m(a+h))
for(let j=h+1;j<p;j++)if(m(a+j)){
const c=B(a,h,j,1);if(c===0||m(2*E(h,j,2))!==c)throw Error('rank');triples++;
for(let k=j+1;k<p;k++)if(m(a+k)){
const d=B(a,h,k,1);const coeff=m(c*E(h,k,3)+B(a,h,j,2)*E(h,k,2)-d*E(h,j,3)-B(a,h,k,2)*E(h,j,2));
if(!coeff||coeff!==m(-c*d*(k-j)*inv(12)))throw Error([p,a,h,j,k,coeff]);quads++;
}}
console.log(p,triples,quads);
}
~~~
