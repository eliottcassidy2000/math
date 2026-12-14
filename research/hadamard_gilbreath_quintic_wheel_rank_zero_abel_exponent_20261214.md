# The rank-zero Bring wheel has the exact Abel exponent -5/121

Start from the [regularized quintic wheel](https://github.com/eliottcassidy2000/math/blob/ba0bbb466e68c38acaa35b989cfe9d2d276d0321/research/hadamard_gilbreath_quintic_wheel_regularized_elliptic_euler_product_20261214.md) and [Gauss's marked 2-torsion interpretation](https://github.com/eliottcassidy2000/math/blob/cd07650a2fa5cded4b0a2be15a6e549b803f220e/research/gauss_gilbreath_quintic_wheel_bring_elliptic_trace_20261214.md). Here is a central-point statement for a continued **damped** product, not for sharp prime cutoffs.

At good primes put U_p(s)=1+(a_p+d_p)/(11 p^(1+s)) with the prior notation. The product U(s)=prod_p U_p(s) converges for real s>1/2. Matching the local logarithms with s retained gives the continued identity
```
U(s)^11 = G(s) L_good(E,1+s) L_good(V,1+s)
          * zeta_good(1+2s)^(5/11) / L_good(Sym^2 E,2+2s)^(6/11)
```
on compatible branches. The log of G is absolutely convergent and holomorphic near s=0 (indeed the tail on Re(s)>-1/6), by the same cancellation as before with the quadratic terms shifted by 2s. The factor at the pole is 1+2s, not 1+s: in the elliptic determinant p times p^(-2-2s) is p^(-1-2s).

**Identify the rank, not just the j-invariant.** For the quotient Y^2=X^3+25X^2+200X+400, substitute X=4x-8, Y=8y+4x+4. The minimal equation is y^2+xy+y=x^3-x-2, [LMFDB 50.a3 (50a1)](https://www.lmfdb.org/EllipticCurve/Q/50/a/3), of analytic rank zero, with L(E,1) about 0.713165. For an elementary nonzero check using the displayed conductor-50 newform and its positive root number, splitting the Mellin integral at 1/sqrt(50) gives L(E,1)=2 sum a_n q^n/n, q=exp(-2 pi/sqrt(50)). Use q in (0.40,0.42), the first seven coefficients (1,-1,1,1,0,-1,2), and |a_n|/n<=n for the tail; the resulting conservative lower bound is greater than 0.57.

The Artin term is nonzero at 1 by the usual Dedekind-zeta quotient for the standard S3 representation and the nontrivial Dirichlet L-values. The symmetric square factor is nonzero at arithmetic 2 by the Rankin–Selberg simple pole divided by zeta's simple pole. Omitting finitely many bad factors changes none of these orders. Thus the local branch positive for sufficiently small s>0 has
```
U(s) ~ C s^(-5/121),   C>0.
```
More generally an elliptic rank r contributes r/11 to this exponent. The literal undamped product through p<=X is not identified by this analytic continuation: its logarithmic coefficients are signed, so there is no nonnegative Tauberian inference. This gives a well-defined central-point exponent for the quintic wheel but not GRH or an undamped asymptotic.
