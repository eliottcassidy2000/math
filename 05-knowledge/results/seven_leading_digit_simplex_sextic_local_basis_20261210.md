# The sextic simplex local basis: only four small primes obstruct two slots
December 10, 2026. After the [quartic character gates](five_leading_digit_simplex_quartic_local_basis_mod8_20261210.md) and [quintic classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796888502952169), the sextic has a reducible fibre, but its conic is already split off over the base field and supplies regular inputs.

For \(p\ge11,\ a\ge0\), the exact additive basis order in \(\mathbb Z_p\) of \(\binom{X}{7p^a-1}\) is
\[
 \boxed{\ 4\ (p=11);\qquad 3\ (p=13,19,31);\qquad 2\ \text{otherwise}. \ }
\]
At \(p=7\) the dimension is instead on the [prime-power gate](https://app.slack.com/archives/C0CR5PHT4LR/p1796888211203459) and has local order 7. The classification above is uniform in digit depth.

By the occupied-branch product, \(\binom{p^a y-1}{7p^a-1}\equiv\binom{y-1}{6}\bmod p^2\) coefficientwise; other input branches give zero modulo \(p\). With \(x=2y-7\), multiplying the last binomial by \(2^6\,6!\) yields
\[
 F(x)=H(x^2),\qquad H(T)=(T-1)(T-9)(T-25)
      =T^3-35T^2+259T-225 .
\]
The scaling is a unit for these primes. Zero is already a regular occupied value, and one slot cannot cover the field since \(F\) is even.

## The one conic fibre cannot obstruct lifting

The large-prime analysis below is for \(p\ge443\); smaller primes are checked exactly afterward. Write \(H(T)=h+U^3-cU\) with \(U=T-35/3\), \(h=H(35/3)\). For the pair-sum target \(2h\), the equation factors as
\[
 (U+V)(U^2-UV+V^2-c)=0 .
\]
The first factor gives the ground-field conic \(x^2+z^2=70/3\). It has at least \(p-1\) points, so some have at least one noncritical sextic input (there are at most 25 critical input pairs).

For any other target consider the projective sextic \(F(x)+F(z)=B\). The critical inputs of \(F\) are 0 and the two opposite square roots of each root of \(H'\), all simple. Their values are three distinct numbers \(C,A,A'\) with multiplicities \(1,2,2\); here \(C=H(0)\) and \(A+A'=2h\). Indeed \(H'\) has discriminant \(256\cdot7\) and nonzero roots except in characteristics 7 or 37. A root of \(H'\) taking the value \(H(0)\) would be \(0\) or \(35/2\), by subtracting the corresponding quadratic equations; the latter can occur only in characteristic 3 or 7. The two critical values from \(H'\) are distinct by the depressed cubic formula.

A fibre \(B\ne 2h\) has at most eight singular points, all ordinary nodes. Indeed a collision between sums of three distinct values can only be a diagonal sum equal to the sum of the other two values. At most one such relation can hold in characteristic not 3. The potentially nine-node coincidence \(2C=A+A'\) is excluded by \(B\ne2h\); the other coincidences give at most \(4+4=8\) nodes. Infinity is smooth, since the leading equation is \(x^6+z^6=0\).

There is no line component: a nonvertical affine line \(z=mx+b\) would force \(1+m^6=0\) from degree six, \(b=0\) from degree five, and \(1+m^4=0\) from degree four, which is impossible. Vertical lines and the line at infinity are visibly not components. If the sextic were reducible, Bézout and the ordinary-node bound would leave only degrees \(2+4\) (degrees \(3+3\) need nine nodes and \(2+2+2\) need twelve). Its unique conic would be invariant under both coordinate sign changes and under swapping \(x,z\). An irreducible homogeneous quadratic with these symmetries must have equation \(x^2+z^2=\gamma\) on the affine chart: nontrivial coordinate-flip characters force a linear factor, and a swap-odd diagonal form is also reducible. But substituting \(x^2+z^2=\gamma\) into \(H(x^2)+H(z^2)\) makes the coefficient of \(x^2z^2\) be \(70-3\gamma\). It is constant only for \(\gamma=70/3\), exactly the already-separated target \(2h\). Therefore every other fibre is geometrically irreducible.

Its normalization has genus at most ten. Discard at most six infinity points and sixteen points over the nodes. The [Hasse–Weil lower bound](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220), \(p+1-20\sqrt p>22\) for \(p>441\), leaves a regular affine point. Hensel lifts its simple occupied slot.

## Small-prime certificate

For each prime \(11\le p<443\), compute \(A=F(\mathbb F_p)\), \(R=\{F(x):F'(x)\ne0\}\). Check both the unrestricted sums of \(A\) for the lower bound and the sums with at least one member of \(R\) for the upper bound. At \(p=11\) even three unrestricted slots miss 5 in the multiplied \(F\)-coordinate. At 13,19,31 two unrestricted slots miss at least one residue and three regular slots cover. All other primes in the range have two-slot regular coverage. The exact replay is:
~~~js
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;};
const seen=[];
for(let p=11;p<443;p++)if(prime(p)){
  const m=x=>(x%p+p)%p, A=new Set(), R=new Set();
  for(let x=0;x<p;x++){
    const z=m(x*x),f=m((z-1)*(z-9)*(z-25));
    A.add(f);
    if(m(2*x*(3*z*z-70*z+259)))R.add(f);
  }
  const add=(U,V)=>new Set([...U].flatMap(u=>[...V].map(v=>m(u+v))));
  let k=1, U=A, V=R;
  while(V.size<p){U=add(A,U); V=add(A,V); ++k;}
  let W=A;
  for(let j=1;j<k-1;j++)W=add(A,W);
  if(W.size===p)throw Error("unverified lower bound at "+p);
  if(k>2)seen.push([p,k]);
}
if(JSON.stringify(seen)!=="[[11,4],[13,3],[19,3],[31,3]]")throw Error(seen);
~~~
The finite obstructions are real field sumset gaps, unlike the two quartic character gates which can persist into higher digits from a field fibre consisting entirely of critical points.
