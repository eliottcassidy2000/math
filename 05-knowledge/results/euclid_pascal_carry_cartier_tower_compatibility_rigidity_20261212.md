# Compatible Cartier isometries at depths one and two force an affine map

[At each fixed depth](https://github.com/eliottcassidy2000/math/commit/ddbdb8f62599260bd69572b136ab316d4146b6af), all ordinary carry orders can be identified by a nonlinear formal change preserving the base-valued Cartier pairing. That conclusion does **not** descend to a compatible tower of such identifications. For ordinary centers c,c' over F_p, any depth-two identification whose restriction is also a depth-one marked Cartier isometry acts on the **original** normalization coordinate by y' -> alpha y, alpha in F_p^*. Consequently c' must equal c or −1−c, by the [affine classification](https://github.com/eliottcassidy2000/math/commit/ee8dd298cdd58a9125b474b09f4f874260e63fec). Reflection supplies a compatible isometry in either of the permitted cases. No separate all-depth construction is necessary to detect the obstruction: two levels suffice.

Use inclusions given by pth powers of the parameter, and the usual factorization of the depth-two top-digit functional as the depth-one functional composed with the relative second-stage top-digit functional. These are the compatibility requirements; the formal base isomorphism is allowed to change and is not assumed linear a priori.

## The one-step rule

In a purely inseparable degree-p step with parameter t, C_t is the coefficient read at t^(p−1). For a nonvanishing-derivative generator g, its top-digit functional is C_t(h (g')^(1−p)). Under t' -> f(t), the change of the coordinate read satisfies
\[
 C_t\big(f^*h\,(f')^{1-p}\big)=f^*(C_{t'} h).
\]
This follows directly from the [one-step Cartier identity](https://github.com/eliottcassidy2000/math/blob/78de362f7940245346df93eef2641f9648600f7a/05-knowledge/results/gauss_pascal_carry_conductor_cartier_duality_20261212.md) applied to f. It follows by nondegeneracy over the smaller field that an exact generator-digit isometry requires
\[
              (g_{c'}'(f(t)) f'(t))/g_c'(t)\in \mathbb F_p^\times .
\]
Indeed equality on every field element forces equality of the two derivative multipliers to their (1−p)-th powers.

## Divide the two derivative conditions

As in the fixed-depth result, let t be the square-root parameter of the normalized centered finite logarithm and y=psi_c(t). Put H_c(v)=(psi_c(v)−psi_c(v)^p)/v. The normalized first generator is t². The second, in its primitive variable t, is
\[
                t^{p(p-1)+2} H_c(t^p)^{p-1}.
\]
At depth two the first generator uses u=t^p; compatibility means the same series f carries u' to f(u), since its coefficients are in F_p.

The first-stage exact isometry gives f(t)f'(t)/t=alpha², where alpha=f'(0). The absolute depth-two read plus the depth-one read force the relative second-stage read to intertwine as well: apply absolute equality to a h for every a in the intermediate field. Base-linearity of the relative read and nondegeneracy of the depth-one pairing force equality of the relative reads on h. Apply the one-step derivative rule to the second generator and divide by the first derivative ratio. The remaining condition is
\[
 \left(\frac{f(t)^p H_{c'}(f(t)^p)}{t^p H_c(t^p)}\right)^{p-1}=1,
\]
since the leading inner ratio is alpha (as alpha^p=alpha). The series ring has no nonconstant (p−1)-st roots of unity. Taking the pth root now gives
\[
                 f(t)H_{c'}(f(t))=\alpha t H_c(t).
\]
By the definition of H this is
\[
 \psi_{c'}(f(t))-\psi_{c'}(f(t))^p
       =\alpha\{\psi_c(t)-\psi_c(t)^p\}.
\]
The Artin–Schreier difference is injective on t F_p[[t]] (any nonzero positive valuation is different from its p-fold multiple). Thus psi_{c'}(f(t))=alpha psi_c(t), which is precisely y' -> alpha y in the original normalization. In particular it induces only a linear rescaling on the original base at each depth.

This distinguishes two questions. Each finite marked order in isolation admits the nonlinear two-type collapse, but information reappears if the Cartier reads at nested levels must be honored by the **same** base change. These are equal-characteristic completed orders, not a global absolute shtuka.
