# Positive-coefficient proof of an effective 4.27 simultaneous logarithm bound

2026-12-27. The symmetric rational kernel in [Sadeghi--Ma--Pasumarthi, December 2026 preprint](https://hexagonmath.org/pdf/2612.01142v1) is an effective version of the [Bouchelaghem--He--Li--Wu logarithm construction, JKMS 61 (2024), 293--307](https://doi.org/10.4134/JKMS.j230133). The contour *lower* estimate in the new preprint is not needed. A positive-coefficient substitution gives all consecutive determinant nonvanishing, without assuming any saddle approximation, finite determinant audit, or the sharper 4.235 homogeneous claim. Here is an independent elementary proof with an explicit slightly weaker constant:

**For every integer triple (u0,u1,u2) with H=max(|u1|,|u2|)>=2,**
 |u0+u1 ln2+u2 ln3| > exp(-45) H^(-4.27).
This gives an effective Collatz terminal/cycle exponent 5.27 instead of 14.3, allowing a much broader restricted-parity entropy program. It does not prove unrestricted Collatz.

## 1. Kernel, common coefficients and exact denominator clearance
For n>=1 set
 F_n(x)=[(x-28)(x-30)(x-35)^2(x-40)(x-42)]^n/[x(70-x)]^(2n+1).
With z=x(70-x), numerator=(1225-z)^n(1200-z)^n(1176-z)^n. Hence partial fractions have symmetric form
 F_n(x)=P_n(x)+sum_{l=1}^{2n+1} A_{n,l}(x^(-l)+(70-x)^(-l)),
where P_n(x) lies in Z[x], degree <=2n-2 (polynomial quotient in z). The coefficient A_{n,l} is [x^(2n+1-l)] x^(2n+1)F_n(x). Write A_n=A_{n,1}.
Let J_{1,n}=int_35^40 F_n(x)dx, J_{2,n}=int_35^42 F_n(x)dx. The logarithmic antiderivative and symmetry give
 J_{1,n}=A_n ln(4/3)+R_{1,n}, J_{2,n}=A_n ln(3/2)+R_{2,n},
with R rational, each integrating P_n and the l>=2 powers. At x=35 the power antiderivative differences vanish; the remaining denominators are l-1 and endpoint powers of 28,30,40,42.

The following two formal power-series substitutions verify the denominator claim directly, as suggested by the preprint's symmetric kernel:
 x=420w:
 x^(2n+1)F_n(x)=(420^(2n)/70) *
 [(1-15w)(1-14w)(1-12w)^2(2-21w)(1-10w)]^n/(1-6w)^(2n+1).
 x=280v:
 x^(2n+1)F_n(x)=(280^(2n)/(70*2^n)) *
 [(1-10v)(3-28v)(1-8v)^2(1-7v)(3-20v)]^n/(1-4v)^(2n+1).
All bracket power series have integer coefficients, so 70 A_{n,l}/420^(l-1) and 70*2^n A_{n,l}/280^(l-1) are integers. Since 28,30,42 divide420 and 40 divides280, the integrals have exact common multiplier
 D_n=lcm(1,...,2n), S_n=70*2^n D_n.
Then r_n=S_n A_n, p_{1,n}=-S_n R_{1,n}, p_{2,n}=-S_n R_{2,n} are integers. This step uses the literal integrals, not the paper's numerical estimates.

## 2. New positivity substitution replaces saddle lower bounds
Use y=(x-35)^2, v=y-1225. The residue A_n at x=0 converts via dx/dy=-1/(2 sqrt y) to
 A_n=(1/2)[v^(2n)] (1225+v)^(n-1/2)(1200+v)^n(1176+v)^n.
This identity follows by formal analytic change of variable near x=0, not a large circular contour. Now use w=v/(1225+v), equivalently v=1225w/(1-w), in the coefficient residue. All powers cancel to give the exact positive formula
 A_n=(1/70)[w^(2n)] (1-w)^(-1/2) G(w)^n,
 G(w)=(1200+25w)(1176+49w)/(1225(1-w)).
Every coefficient is positive. In particular [w^2]G=1225, so A_{n+1}>=1225 A_n>0. Evaluation at w=2/3 gives
 A_n <= sqrt(3)/70 * 8103^n,
since G(2/3)/(2/3)^2=8103 exactly. This proves both upper control and ample growth for the determinant, with no saddle phase analysis. It is stronger qualitatively than comparing delicate lower and upper contour masses.

## 3. Sign-alternating determinant and rigorous small errors
Put X_n=J_{1,n}>0, Y_n=(-1)^n(J_{2,n}-J_{1,n})>0. The x-integral on [35,40] corresponds to y in [0,25], and on [40,42] to y in [25,49]. In both, the absolute kernel is
 g(y)^n/(1225-y), g(y)=|y(y-25)(y-49)|/(1225-y)^2.
For every y in [0,49] we have g(y)<M=.003975. A finite rational interval upper bound is enough: for i=0,...,489999, set a=i/10000,b=(i+1)/10000 and bound each numerator factor by its larger absolute endpoint and the denominator from below by (1225-b)^2. All 490,000 upper comparisons to 3975/10^6 pass exactly; largest upper bound about .00397451370776 at i=106347. Reproducible integer test:
```
a=i; b=i+1
N=b*max(abs(a-250000),abs(b-250000))*max(abs(a-490000),abs(b-490000))
D=10000*(12250000-b)^2
assert 1000000*N < 3975*D
```
It follows that X_{n+1}<M X_n, Y_{n+1}<M Y_n, and both |J_{1,n}|,|J_{2,n}|<=7M^n/1176.

Consider the 3x3 matrix with rows (A_j,X_j,(-1)^j Y_j), j=n,n+1,n+2. Write S=X_n Y_{n+1}+X_{n+1}Y_n>0. Expanding along first column,
 (-1)^(n+1) det/S >= A_{n+2}-M A_{n+1}-M^2 A_n>0,
because the absolute middle cross term is <=M S and the first-row minor <=M^2 S. The last strict inequality follows immediately from A_{j+1}>=1225 A_j. Column operations with the two logarithm identities and row scaling show that the integer rows (r_j,p_{1,j},p_{2,j}) are independent at every n>=1. No exceptional n or determinant computation is required.

## 4. Explicit linear-form inequality
Let Lambda=u0+u1 ln2+u2 ln3=u0+v1 ln(4/3)+v2 ln(3/2), where v1=u1+u2,v2=u1+2u2 and |v1|+|v2|<=5H. The basis change has determinant1. For a chosen n, some j in {n,n+1,n+2} has nonzero integer N_j=r_j u0+p_{1,j}v1+p_{2,j}v2, hence
 1<=|N_j|<= r_j |Lambda| + S_j |v1 J_{1,j}+v2 J_{2,j}|.
The [Rosser--Schoenfeld 1962, Theorem 12](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf) gives ln D_j=psi(2j)<2.07766 j. Therefore
 S_j |v1 J1+v2 J2| <3H exp(-2.7569 j),
 r_j <2 exp(11.771 j).
Indeed beta0=-2.07766-ln(2M)>2.7569 and alpha0=2.07766+ln(16206)<11.771. These rational logarithm comparisons were checked with 256-bit outward intervals and 120 positive atanh terms (use ln16206=14ln2-ln(8192/8103), ln(2M)=-7ln2+ln(636/625)).
Choose n=ceil(ln(6H)/2.7569), so the error <1/2 for every j>=n. Then
 |Lambda|>1/(2r_j)> exp(-11.771(n+2))/4
 >= exp(-[ln4+3*11.771+(11.771/2.7569)ln6]) H^(-11.771/2.7569).
Since the ratio is <4.27 and bracket <45, the claimed explicit bound follows.

## 5. Application and scope
For first coefficient crossing k=ceil(beta*r), beta=log_2 3, Lambda=k ln2-r ln3>0. The prefix threshold C/(2^k-3^r)<=r/[3(exp Lambda-1)]<exp(45)k^4.27*r/3 <=2^70 r^5.27 (k<=2r). For any actual positive cycle of period q>=2, minimum v<exp(45) q^5.27/3 <2^65 q^5.27. Thus low-complexity actual descent arguments may use the explicit physical entropy ceiling 1/5.27≈.189753 instead of 1/14.3. It is no longer necessary to rely on an unspecified effective cutoff for the 2024 asymptotic exponent. The signed gap9 entropy is below this ceiling, but its exact finite-prefix proof still needs to be completed. The stronger 4.235 all-height estimate claimed elsewhere is not established here; the proof only uses 4.27 and constant exp(-45).

Archive crosswalk: [phase-36 renewal proof](https://github.com/eliottcassidy2000/math/commit/f2ee164316145f11939e5539c861e9bf6e750278) motivates the stronger effective exponent; [Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95) motivates preserving an independent integer triple; [Eisenstein specialization](https://github.com/eliottcassidy2000/math/commit/5a56516faeecab854bd09a72119b279c77ba1a10) and [formal carry height transport](https://github.com/eliottcassidy2000/math/commit/e23551b54af1408ebefdc654d23731284e2e267c) distinguish symbolic identities from effective numeric bounds.
