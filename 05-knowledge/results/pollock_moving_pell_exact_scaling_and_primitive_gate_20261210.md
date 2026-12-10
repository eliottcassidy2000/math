# The moving Pell family is exactly a scaled primitive family

December 10, 2026. The [moving-slope construction](https://github.com/eliottcassidy2000/math/commit/9c6ca4f67f0550aab60e6757781edec799697f26) and its [full logarithmic improvement](https://github.com/eliottcassidy2000/math/commit/26a77b5185ded65fbca0d70b5d8c70d81119846a) produce triples of product \(m^3\) and sum \(3m+s\) on every positive offset-sum layer. In their stated integral-\(v\) family the gcd of the three legs is **exactly \(s\)**. In particular the logarithmic-gain construction is primitive in layer 1 and never primitive on layers \(s>1\). This is a limitation of the given parametrization, not a nonexistence result for other near-edge triples. The [primitive rigid-edge classification](https://github.com/eliottcassidy2000/math/commit/728adb7ffca143737970a946d4f717a4ea3f1166) concerns a different family.

Indeed in the moving Pell construction \(r=(3+2/j^2)/(4s)\), \(w=4s(3j^2+2)\), \(u=jwv\), and
\[
 z^2=2w^2 v^2+8s^2j(j^2+6)v+s^2.
\]
Thus \(s\mid z\). With \(w_1=w/s\), \(u_1=u/s\), \(z_1=z/s\), \(r_1=sr\), the divided equation is exactly the layer-1 equation, and \(z_1\) is odd because both nonconstant coefficients are even. Also \(u_1=4j(3j^2+2)v\) is even and \(t/s=r_1u_1^2\) is integral. Hence \(m/s=(t+u)/s\) and both \((u+s\pm z)/(2s)=(u_1+1\pm z_1)/2\) are integral. The legs are \(s\) times a layer-1 triple. Conversely multiplying any layer-1 triple of this family by \(s\) gives the same construction, since the divided equation and parity test are independent of \(s\). The Pell unit can therefore be calibrated at layer 1 first and then scaled, with no additional congruence cost for multiplying \(s\).

For **every** Pollock triple of offset sum \(s\), a common leg divisor \(g\) divides \(m\) because \(g^3\mid m^3\), and then divides \(s\) by the sum equation. Thus divisibility by \(s\) in the displayed family already proves \(g=s\). More generally, for odd \(p\) the exact valuation of \(g\) is
\[
 v_p(g)=\min\{v_p(m),v_p(u),v_p(s),v_p(z)\},
\]
using \(m-u,m+(u+s+z)/2,m+(u+s-z)/2\) in this coordinate chart. At 2 the exact test \(2^k\mid g\) is \(2^k\mid m,u\) and \(2^{k+1}\mid u+s+z,u+s-z\); division by 2 must be checked separately. So a search for primitive nonrigid triples on any fixed layer need track only the primes dividing \(s\), and must leave the scaled integral-\(v\) rail for \(s>1\). The square-root/logarithmic gap survives scaling since \(E(sm_1,s)=s^2 E(m_1,1)\).
