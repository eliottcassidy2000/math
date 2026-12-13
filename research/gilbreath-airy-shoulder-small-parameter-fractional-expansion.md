# The small-A Airy shoulder: oscillation, smooth terms, and exact fractional coefficients

Start at [Euclid's first-negative-lobe tail](https://github.com/eliottcassidy2000/abstract-structures/commit/6ff2bacc0dcc349b3112cdf3d506f1fb89b4e6fa), [the two-peak Gaussian register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/lucas-pair-two-peak-angle-and-value-phase.md), and [the shell coefficient norm](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/repeated-lucas-shells-fourier-rejection-rate.md). Euclid's tail concerns A→∞ in [Fermat's Airy scaling function](https://github.com/eliottcassidy2000/math/commit/3ec372cf21df6c4100ae47b08e8c6db64eca94c1). This note takes the **other** end, with many negative lobes in the dominant window.

For
```
L(A) = exp(−A³/3) integral over R of e^(Ay)|Ai(y)| dy,       A>0,
C = 2 Γ(3/4)/π^(3/2),
```
the first three fractional powers are exactly
```
L(A) = C A^(−3/4) [1 − (2/9)A³ + (334/13923)A⁶]
        + c₀+c₁A+c₂A²+c₃A³+c₄A⁴+c₅A⁵ + O(A⁶),        A↓0.
```
The c_j are finite real constants from the smooth part. In particular the first correction of fractional order is negative. Equivalently, to all orders the noninteger powers come from the asymptotic **modulus**, with exact phase oscillation contributing only smooth terms. This expands the limit function only; it does not allow A to vary with the word length in the original convergence theorem.

## Airy polar splitting and the smooth oscillatory part

On x≥1 write Ai(−x)=R(x) sin φ(x), Bi(−x)=R(x) cos φ(x). The real phase can be lifted continuously; the [Wronskian identity](https://dlmf.nist.gov/9.8.E14) gives φ'=1/(πR²). The [Airy product integral](https://dlmf.nist.gov/9.11.E4) gives
```
R(x)² = π^(−3/2) integral over t>0 of e^(−xt−t³/12) t^(−1/2) dt.
```
Expanding e^(−t³/12) under this Laplace integral, with remainder bounded by the next Taylor term for t≥0, gives the asymptotic series with bounded differentiated remainders. More explicitly,
```
R(x) = π^(−1/2) x^(−1/4) [1 − 5/(64x³) + 2285/(8192x⁶) + O(x^(−9))].
```
Each x derivative of the bracket remainder loses another power of x. This follows by differentiating under the integral before taking the square root; the leading normalized bracket is bounded away from zero. In particular 1/φ' and its derivatives have symbol orders −1/2,−3/2,… .

Now let g(u)=|sin u|−2/π. Its mean over a period is zero, so all successive periodic antiderivatives may be chosen bounded and of zero mean. In a Laplace derivative of order r, start with amplitude x^r R(x)e^(−Ax). Integrate by parts repeatedly via a bounded periodic primitive composed with φ and the derivative operator a↦−(a/φ')'. Each round changes the amplitude order by −3/2, uniformly for A≥0 near zero: every A derivative of the damping in the x calculation is bounded using (Ax)^j e^(−Ax)≤C_j. (Here r counts differentiation in A; the integration-by-parts steps are in x.) After enough rounds the remaining integral is uniformly absolutely integrable, with all lower-end boundary terms smooth in A. For A>0 the upper boundaries vanish. Therefore each A derivative of the integral of R(x)g(φ(x))e^(−Ax) has a continuous finite limit as A↓0. This oscillatory part extends smoothly from the right, even when its formal ordinary signed x-moments do not converge. The part on y≥−1 is smooth too by the usual positive-axis exponential decay of Ai. Simply applying an absolute bound to the difference from the leading Airy sine would not justify the smooth conclusion.

## Fractional coefficients and a reusable all-orders recipe

Let b_j be the coefficient of x^(−3j) in √(Σ d_j x^(−3j)), with
```
d_j = (−1)^j Γ(3j+1/2)/(√π·12^j·j!).
```
The cycle-average modulus is (2/π)R(x). For each modulus term x^(−1/4−3j), its Laplace transform on x≥1 has fractional term Γ(3/4−3j) A^(3j−3/4). For j=0 extend the lower limit to zero and subtract a smooth term. For j≥1, subtract the exponential's Taylor polynomial of order 3j−1, put v=Ax, and extend the resulting v integral down to zero. That integral is Γ(3/4−3j), by 3j integrations by parts; the small cutoff changes the result by O(A^(3j)). Alternatively this is the standard incomplete-gamma expansion. Increasing the number of retained modulus terms makes the residual amplitude integrable with any prescribed finite number of moments. Thus after extracting fractional terms the remaining terms have ordinary Taylor coefficients to arbitrarily high finite order, without any convergence claim for the formal series.

Divide the fractional part by C A^(−3/4). The formal series that remains is
```
exp(−A³/3) · sum over j≥0 of
    b_j Γ(3/4−3j)/Γ(3/4) · A^(3j).
```
For the A³ coefficient the modulus alone supplies **+1/9 after dividing by C**. With the normalization −1/3, the net relative coefficient is −2/9. At the next order rational convolution gives 334/13923. The two contributions must therefore be combined before reporting the small-A correction.

## Exact coefficient replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const Q=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return [a/g,b/g]};
const M=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),A=(x,y)=>Q(x[0]*y[1]+x[1]*y[0],x[1]*y[1]);
const G=[Q(1n)];
for(let i=1n;i<=6n;i++)G.push(M(G.at(-1),Q(4n,3n-4n*i)));
const b1=M(Q(1n,2n),Q(-5n,32n));
const b2=A(M(Q(1n,2n),Q(1155n,2048n)),M(Q(-1n,8n),M(Q(-5n,32n),Q(-5n,32n))));
const b=[Q(1n),b1,b2],E=[Q(1n),Q(-1n,3n),Q(1n,18n)];
const C=[];
for(let k=0;k<3;k++){let v=Q(0n);for(let j=0;j<=k;j++)v=A(v,M(E[k-j],M(b[j],G[3*j])));C.push(v.join("/"));}
if(C.join()!=="1/1,-2/9,334/13923")throw Error("fractional coefficients");
```
