# Local sign-band interpolation improves the sharp cubic upper error to O(r³/log r)

In the unrestricted critical signed carry model, let C_*=4 log(17)/(pi² log(81/64)). [Kaczynski's sharp constant](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) is correct; the recent [quantitative sign-slack proof](https://github.com/eliottcassidy2000/math/blob/122b212d673ed40d221488d0e17a0ea36748a84d/research/hadamard-principia-quantified-chebyshev-sign-slack.md) and our [parallel interpolation argument](https://github.com/eliottcassidy2000/math/blob/d983307ce68d1f43e1be5976140ce40a06b5d86f/research/fermat-principia-critical-carry-effective-sharp-cubic-rate.md) give a square-root logarithmic loss. One can improve it by interpolating from the **nearest sign-change band**, rather than from the first band all the way across the endpoint strip.

We prove

    L_min(r) <= C_*r³+O(r³/log r).

Together with Gauss/Erdős's newer quadratic lower-error theorem this gives a two-sided asymptotic error O(r³/log r), without claiming the upper error is optimal. The pinned phase remains outside the model.

## 1. Many slack bands, not just the first one

Let n=r+1 and 0<eta<1/4. Average the scaled Chebyshev sign profiles
u_t(x)=sign U_r(1−2x/t) for 0<=x<=t and 0 outside, t uniform in [1−eta,1].
The resulting u annihilates every polynomial of degree<r and is 1 for x<=(1−eta)x_1, x_1=(1−cos(pi/n))/2.

As in the earlier argument, let C=(32pi/eta)^2. On x>=C/n² the sign averaging (or zero extension near the right endpoint) gives 1−|u(x)|>=sqrt(eta)/24, whenever C/n² is sufficiently small.

In the rescaled coordinate v=n²x, put V_j=pi²j²/4 for j>=1. For each j=O(1/eta) define the band

    E_j = [(1−3eta/4)V_j, (1−eta/4)V_j],
    ell_j = eta V_j/2.

**Each such band has uniformly positive slack.** Fix v in E_j and let t_0=v/V_j∈[1−3eta/4,1−eta/4]. Put h_j=min(eta,1/j)/32. Both t-intervals [t_0−2h_j,t_0−h_j] and [t_0+h_j,t_0+2h_j] are inside [1−eta,1]. Their lifted angles n·2arcsin sqrt(v/(n²t)) lie on opposite sides of j pi, and on the respective adjacent sign lobes, for n sufficiently large. Indeed their limiting angles 2sqrt(v/t) equal j pi at t_0, are displaced by quantities between constant multiples of j h_j and at most pi/4 (from t∈[3/4,1] and h_j<=1/(32j)). The uniform angle error on all these intervals is O(j³/n²)=O(eta^(-3)/n²), negligible compared to min(j eta,1), if eta is of order 1/log n, which is the regime used below. Consequently 1−|u(v/n²)|>=2h_j/eta. If j<=J/eta for a fixed J, this is bounded below by an absolute positive constant sigma_J independent of r and eta.

For any v_0∈[0,C], choose j>=1 nearest sqrt(4v_0/((1−eta/2)pi²)), rounding to an integer and using j=1 if that nearest integer is zero. Then j<=J/eta for an absolute J and

    distance(v_0,E_j)+ell_j <= K_1(j+1).

To see this, the center of the band is (1−eta/2)V_j, whose distance to v_0 is O(j+1) by the nearest-root choice; the band width eta V_j/2 is O(j) since eta j<=J. Let R=max(1,K_1(j+1)) with K_1 sufficiently large, so all of v_0 and E_j lie in an interval of length <=R. Crucially, R is of order j, not the endpoint-strip length C of order eta^(-2).

## 2. Propagation from the local band

Normalize integral_0^1 |p|=1. For q(v)=p(v/n²)/n², the unweighted Legendre estimate and Markov iteration yield ||q||∞<=1 and |q^(k)|<=2^k on [0,n²]. If at least half the mass is outside [0,C], the exterior slack already pays sqrt(eta)/48. Otherwise choose v_0∈[0,C] with |q(v_0)|>=1/(2C).

Choose nearest band E_j as above and choose integer m with

    m+1 >= 24R + log_4(4C),

rounding upward. Divide the band into 2(m+1) equal intervals of length H=ell_j/[2(m+1)]. In each alternate interval pick an interpolation node at which |q|<=H^(-1) integral_Ej |q|. The nodes are separated by at least H|i−j|. Lagrange interpolation with derivative remainder therefore gives

    |q(v_0)| <= A * integral_Ej |q| + (2R)^(m+1)/(m+1)!,
    A=H^(-1)(2R/H)^m/m!.

The last term is <=4^(-m-1)<=1/(4C) using e<3. This formula also applies when interpolation order exceeds the degree (remainder zero); the interval stays inside [0,n²] for our eta regime. Hence integral_Ej |q|>=1/(4CA).

The key budget is

    log A = O(log(m/ell_j) + m (1+log^+(R/ell_j)))
          = O(log(1/eta) + (j+log(1/eta))(1+log^+(1/(eta j))))
          = O(1/eta).

For the last equality, j<=J/eta, j log^+(1/(eta j))<=1/(e eta), and log²(1/eta)=O(1/eta). All implicit constants are absolute once J is fixed. The proof uses m!=Omega((m/e)^m) and ell_j∼eta j², R=O(j+1). Thus the total weighted slack satisfies

    integral (1−|u|)|p| >= delta(eta) >= exp(−K_2/eta),      (1)

for sufficiently large n in the eta~constant/log n regime and an absolute K_2. The factor 1/(4C) and the fixed slack sigma_J are absorbed into K_2. This improves the preceding exp(−O(eta^(-2) log(1/eta))) estimate.

## 3. Critical integer carries at the improved rate

Use eta=K_3/log r with K_3 sufficiently large that (1) yields delta>=r^(−1/8). Set N=ceil(C_*r³(1+2eta)), keep the integral greedy ramp through zero, and smooth the free tail with width w=ceil(sqrt(r)). For large r, initial prefix fraction a=s/N<=(1−eta)x_1, and the exact zero moments of u give

    |integral_0^a p| <= (1−delta) integral_a^1 |p|,
    integral_a^1|p|>=delta,

for normalized p. This is the same support inequality as in the sharp leading-constant proof. Its uniform discretization and exterior geometric demand errors are O(1/r), the smoothing error is O(w/r), and the available support margin is >=delta²/2>=r^(−1/4)/2. The latter dominates the errors. Convex separation therefore gives one real moment-matching coefficient list of height (1−delta/2)b, and its averaged physical tail has digit cost <=(1−delta/2)(17+128/w)b. Since delta≫1/w, there is ample room for the exact quotient rounding, whose digit disturbance O(2^r) is exponentially smaller than b=17^r. Thus all required Hasse marks, digit bounds, and the integral prefix survive, and L_min(r)<=N+1.

The improvement is the local-band scale, not a new real-to-integer conversion. A genuinely different quantitative approach might improve O(1/log r) further. These arguments are for unrestricted signed carry words and do not resolve the pinned phase.
