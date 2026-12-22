# Large collision moments: the logarithmic migration law is a fractional Fourier guard problem

2026-12-22. Extension of [Cauchy's finite-block collision thresholds and Gaussian diameter limit](https://github.com/eliottcassidy2000/math/commit/f8f9f2a0a4bd43f90ba9c88544a408756cc71af0). No claim about the digits of pi follows without an independent pi-specific estimate.

Let S be a finite integer alphabet invariant under reflection x->D-x, with endpoints 0,D and gcd of differences 1. Write e_r=min ||p^{*r}||_2^2 over probabilities on S. Strict convexity of the Fourier integral (the integrand is |hat p|^(2r), and distinct finite polynomials differ a.e.) makes the minimizer unique; reflection symmetry therefore applies. For each interior reflected pair {a,D-a}, 0<a<=D/2, let eps_a be its total probability, including a singleton if a=D/2. Endpoints each have (1-sum eps_a)/2.

Define the nonnegative alias losses and linear variance costs
```
d_(k,a) = 1-cos(2*pi*k*a/D),  1<=k<D,
K_a = 2a(D-a)/D^2.
```
Then the first correction to Cauchy's limit is **exactly the finite linear program**
```
lim_(r->infty) (r/log r) [D sqrt(pi*r) e_r - 1]
 = C(S)
 = min sum_a K_a x_a
   subject to x_a>=0,  2 sum_a d_(k,a) x_a >= 1 for all 1<=k<D.
```
If the LP minimizer is unique, every r-fold energy optimizer has eps_a/(log r/r) converging to its corresponding coordinate. This describes the speed and direction of endpoint concentration, not only its limit. D=1 (no interior points) uses the empty LP, cost zero.

## Proof

The centered characteristic function is the real function
```
phi(theta)=(1-sum eps_a)cos(D theta/2)
              +sum_a eps_a cos((D-2a)theta/2).
```
Collision energy is (1/2pi) integral |phi(theta)|^(2r) on the circle. At eps=0 there are exactly D peaks theta_k=2pi k/D (with the periodic integrand interpreted on a circle). Its variance is V=D^2/4-sum_a a(D-a)eps_a. A fixed small neighborhood of zero has normalized contribution
```
D sqrt(pi*r) J_0 = D/(2 sqrt(V)) [1+O(1/r)]
 = 1+sum K_a eps_a + O((sum eps_a)^2+1/r).
```
The estimate is uniform as eps tends to zero: Taylor-expand log phi to degree four inside a shrinking neighborhood, use Gaussian domination on the rest. At epsilon=0 the binomial expansion gives the more precise correction -1/(8r), and the quartic coefficient is continuous in eps.

For eps=O(log r/r), near each nonzero theta_k the signed peak height is 1-sum d_(k,a)eps_a, its derivative is O(sum eps_a), and its curvature tends to -D^2/4. The shift of its maximum is O(sum eps_a), so the logarithm of its height to power 2r differs from -2r sum d_(k,a) eps_a by o(1), since r(sum eps)^2=o(1). Rescaling by sqrt(r) gives the normalized neighborhood contribution
```
D sqrt(pi*r) J_k=(1+o(1)) exp(-2r sum_a d_(k,a)eps_a).
```
For a direct uniform justification substitute theta=theta_k+t/sqrt(r); the mixed linear term is O(sqrt(r) sum eps)=o(1), and the quadratic term tends to -D^2 t^2/4 in the exponent. Domination follows by completing the local quadratic with its bounded negative curvature. The complement of these D neighborhoods is exponentially small, uniformly for small eps.

The LP is feasible because for every nonzero k at least one interior d_(k,a)>0, by gcd-one. Taking eps=x log r/r with any feasible x gives every nonzero peak O(1/r) and normalized total energy 1+(sum K x)log r/r+o(log r/r). This is the upper bound.

Conversely Cauchy's diameter-limit proof forces every minimizer to converge to the endpoint law. The upper bound just established and the zero-peak estimate imply sum eps=O(log r/r), since all K_a>0. Every other peak is nonnegative and must be O(log r/r) too. Thus any limit point of x_a=r eps_a/log r satisfies 2 sum d x>=1 (take logarithms, losing only O(log log r/log r)). Central-peak cost bounds the limiting normalized excess below by sum K x, hence by the LP optimum. Compactness and the upper bound prove equality and the stated optimizer convergence.

## Four-symbol alphabet {0,1,10,11}: exact second-order term

Here D=11, a=1, delta=1-cos(2pi/11), K=20/121. Only the two k=1,10 aliases have least loss delta. Strict convexity reduces the minimizer to one parameter eps. For eps=(log r+C)/(2delta r), normalized derivative at eps is
```
K - 4r delta exp(-2r delta eps)+o(1)
 = K - 4delta exp(-C)+o(1).
```
The derivative estimate follows by differentiating the same localized integrals: at zero the derivative factor 2r(phi_eps/phi) is asymptotic to 10r theta^2, giving K after Gaussian integration. At each least alias it is -2r delta(1+o(1)); others have higher delta and contribute o(1) to the derivative. Outside the neighborhoods the derivative is exponentially small. Bracket the unique optimizer using C=log(4delta/K)±eta for arbitrary fixed eta>0 and convexity. This gives the sharper asymptotics
```
eps_r = [log r + log(121 delta/5)+o(1)]/(2delta r),
11 sqrt(pi*r) e_r
 = 1 + [ (10/(121 delta))*(log r + log(121 delta/5)+1) - 1/8 ]/r
     + o(1/r).
```
The -1/8 comes from the central-binomial quartic correction noted above. Each pair of least aliases contributes 2 exp(-2r delta eps) ~ K/(2delta r); all other aliases are o(1/r). Numerically log(121 delta/5)=1.34590573765, constant correction 1.09629651577. At r=10000 direct Fourier quadrature gives eps~0.00332931918, compared to asymptotic 0.00332487592 (illustration only).

## Eight-symbol alphabet {0,1,10,11,100,101,110,111}: exact equal rare-mass split

D=111, three interior pairs a=1,10,11. All three optimal x coordinates are equal:
```
x=1/(2 sum_(a=1,10,11)(1-cos(2pi a/111)))
 = 1.448242800112...,
C(S)=(2(110+1010+1100)/111^2) x = .521889297337...
```
Active aliases k=1,10,11 and their negatives are a closed three-element orbit under multiplication modulo111 up to sign. Their coefficient rows permute the same three values. To establish feasibility of equal x, for each remaining k=1..55 enumerate the three least absolute residues of ka modulo111. The squared sum is at least 666 outside the marked triple, versus 222 there. The elementary bounds 8u^2 <= 1-cos(2pi u) <= 2pi^2 u^2 (|u|<=1/2) then show strict larger coefficient sum, since 8*666>2pi^2*222. Replay:
```js
const A=[1,10,11],D=111;
for(let k=1;k<=55;k++){
 let E=A.reduce((s,a)=>{let z=(k*a)%D;z=Math.min(z,D-z);return s+z*z},0);
 if([1,10,11].includes(k)?E!==222:E<666)throw Error("alias");
}
```
Dual certificate: let u,v,w be 2(1-cos(2pi a/111)) for a=1,10,11, and M=[[u,v,w],[v,w,u],[w,u,v]]. The three positive dual weights are M^(-1) K. For reproducible sign certification, u in (.00320330,.00320331), v in (.31195103,.31195104), w in (.37533761,.37533763), from the alternating cosine series with argument<=.63 (use terms through degree 12 and bound by the next term, 3.14159265358979<pi<3.14159265358980). The determinant lies in (-.082110,-.082107); the three Cramer numerators respectively in (-.038645,-.038641), (-.003746,-.003742), (-.000466,-.000463); these broad intervals follow by interval substitution in the six-term determinant. Thus dual weights are positive, complementary slackness certifies the equal-mass candidate, and nonsingularity makes it unique. The three interior pair masses migrate at the same rate despite their very different variance prices.

## Three old structural routes

- [3–5–15 heat-alias padding LP](https://github.com/eliottcassidy2000/math/blob/main/research/optimal-3515-padding-heat-near-alias-exponent.md): a fixed frequency bank with exponential losses becomes a finite allocation LP. Here the allocation itself tends to zero logarithmically and its price is variance.
- [Erdos #25 fractional guard width](https://github.com/eliottcassidy2000/math/blob/main/research/erdos25_one_board_growing_guard_width_fractional_lower_bound_20261214.md): fractional covering constraints on named obstructions, not just an average cost. In the present problem every alias must be bought down separately.
- [Joint Petersen seams and F=U+S matching chart](https://github.com/eliottcassidy2000/math/blob/main/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md): pair marks and simultaneous cuts matter beyond scalar covariance. The exact equal allocation at 111 comes from three paired alias constraints rather than variance maximization alone.

This sharpens the large-r side of the finite-block energy program. It does not bound the growing-block limit at a fixed r, or establish the needed pi-specific Fourier energy upper bound.
