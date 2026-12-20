# The deep Ferrers tail has three cell-scale regimes

[Euclid's diffuse limit](https://github.com/eliottcassidy2000/abstract-structures/blob/f94f50e4723eb1302170d13f22a2ecbe91d423d2/abstract-concepts/gilbreath-ferrers-deep-jumps-diffuse-limit.md) averages over the mesh cells. Inside one cell, the same tail has an explicit transition from an atomic measure to that diffuse density.

Use phase mesh L=3^(-m), horizon delta=(3/8)^n, and let E_m(v) be the pointwise jump sum keeping only jumps off that phase mesh. Fix an interior continuity point v0 of Q, choose a mesh cell with left endpoint c_m tending to v0, and write v=c_m+Lx, 0≤x<1. Put q0=Q(v0)/8, ell=2/9, lambda=delta/L and rho=dQ/ell on the unit phase circle. The normalized error E_m(v)/[delta(3/8)^m] differs in L¹(dx), by o(1) as m,n tend to infinity with no rate restriction, from

    G_lambda(x) = (ell/lambda) sum_(j in Z) integral_(0,1)
                    1[r>0] (q0-r/(6 lambda))_+ rho(du),
                    r=j+u-x.

Consequently:

* If lambda→0, the profile measures converge weakly to 3 ell q0² rho, an atomic law.
* If lambda→lambda0 in (0,infinity), the limit is G_lambda0 in L¹. It is nonconstant and has every Fourier harmonic.
* If lambda→infinity, the profile converges in L¹ to the constant 3 ell q0²=Q(v0)²/96. The formula G_lambda itself approaches this constant uniformly with error O(1/lambda).

## Exact microscopic jump accounting

Inside each depth-m cell the off-mesh jumps of q(v)=Q(v)/8 have measure (ell/8)8^(-m) times the copy of rho on that cell. This is just the ternary digit recursion for Q. The [exact pointwise kernel](https://github.com/eliottcassidy2000/math/blob/e37d38105a6a18cdedbcee469916d82be6f11310/research/gauss-ferrers-exact-pointwise-jump-superposition.md) for a jump t>v can equally be written as its height integral:

    integral_(q_-(t))^(q_+(t)) (4/a(v)) [z-a(v)(t-v)/(3delta)]_+ dz.

Only t-v=O(delta) can contribute. Throughout those sites, q_±(t) approach q0 and a(v) approaches 1/2 uniformly by continuity at v0. The normalized integrand error after freezing them is bounded by o(1)/lambda times the periodically repeated rho mass in the window 0<r<C lambda. Integrating x over a period gives exactly C lambda for that repeated mass, including when lambda is very small. This proves the L¹ approximation without assuming scale separation.

The kernel on the circle is the periodization of the one-sided linear ramp with integral 3 ell q0². It becomes an approximate identity when lambda tends to zero. For a finite positive lambda, continuity in lambda is immediate in L¹ for the ramp. For large lambda, replacing the sum of lattice translates of that ramp by the line integral costs at most its total variation, O(1/lambda), uniformly in translation; integrating against rho gives the same estimate.

## No missing microscopic harmonics

At ternary depth d≥1, the jump weight in rho is (5/16)8^(-(d-1)) at each newly introduced grid point; there are 2·3^(d-1). For nonzero integer k put j=v_3(k). The sum of exponentials over depth d new points is the full depth-d grid sum minus the full depth-(d-1) sum. It is 2·3^(d-1) for d≤j, −3^j for d=j+1, and zero thereafter. Hence

    rho_hat(k) = 1 - (21/16)(3/8)^j,

which is nonzero for every k. The one-sided ramp likewise has no zero at nonzero frequencies: its Fourier integral is proportional to that of (S-r)·1[0<r<S], with S=6 lambda q0, whose sine component at nonzero angular frequency omega is (omega S−sin(omega S))/omega². Periodization leaves these integer-frequency values intact. Multiplication of the two coefficients proves the claim. This is a scale-resolved result for the synthetic Ferrers model only.
