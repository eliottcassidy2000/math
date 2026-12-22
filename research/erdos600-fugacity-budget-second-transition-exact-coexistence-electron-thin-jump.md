# Erdős #600 restricted marked root experiment: a uniquely located second-order-statistic discontinuity
2026-12-22. Extends [Shannon's finite fugacity pitchfork](https://github.com/eliottcassidy2000/math/blob/e221542d3a4371241b07d7aadf2c42e78bf723f2/research/shannon-erdos600-fugacity-budget-pitchfork-and-sharp-supremum-approach.md), [Gauss's asymmetric designed law](https://github.com/eliottcassidy2000/math/blob/1603545b396e812cb754d9dd13ff649448ded3e0/research/gauss-erdos600-asymmetric-root-fugacity-sharp-discrimination.md), and Euler's upward-kink observation. Restricted two-shore limiting Poisson marked-root experiment only; this is not unrestricted #600 or a bound on forest edges.

Let B=a+c, h=ac/B, delta(h)=2h/((h+1)(h+3)), d=sqrt(B²-4Bh), a=(B+d)/2, c=(B-d)/2, G=(a exp(-c)+c exp(-a))/B. On h<=1/2 the exact objective is T_-=delta G; on 1/2<=h<2/3 it is T_+=delta[G+(2h-1)exp(-B)]. The lower branch decides both shores occupied; the upper branch excludes (1,1).

**Theorem.** In the entire budget interval [43,44], exactly one B_star has two globally optimal distinct harmonic means, one below and one above 1/2. Each is unique on its side (and yields its two reflected allocations). Below B_star in this interval the unique maximizing harmonic mean is the lower one, above it the upper one. This proves a genuine discontinuity rather than an unresolved derivative at a wall. The jump is exceptionally small: numerical high-precision values
```
B_star =43.505882352941176266960869361709399...
h_-    =0.499999999999999999939289845115523...
h_+    =0.500000000000000000060710154884476...
h_+-h_-=1.21420309768953 * 10^-19
TV     =0.11351656911673084894368181...
```
These digits are a numerical exploration (included fixed-point replay), not a certified interval containing all digits. Analytically, B_star lies within 10^-14 of 3698/85 and the jump is strictly between 0 and 10^-18. Thus ordinary binary64 cannot see the competing maxima. This local-budget classification does not claim no other transitions outside [43,44].

## 1. Global reduction on the budget interval
The Gauss upper envelope is delta(h) M(h), M the Poisson modal mass. For 2/3<=h<=1 it decreases strictly, so is at most (12/55) exp(-2/3). At h>=1 it is bounded by (2-sqrt(3))exp(-1), strictly smaller (2-sqrt(3)<.27 and exp(1/3)>4/3). At h=1/2,B>=43, c<.51 follows by testing c(B-c)=B/2, and a/B>.988. Hence T(1/2)>(4/21)*.988*exp(-.51)>(12/55)exp(-2/3), the last inequality already follows from exp(2/3-.51)>1+(2/3-.51)+(2/3-.51)^2/2. Thus no other test wall h>=2/3 can compete in this interval.

Shannon's series proves log G concave in h for each B: successive positive coefficient ratios of G as a function of d² decrease. Log delta is strictly concave for h<2/3. Both branches are strictly log-concave in their respective allowed pieces. For the upper branch the exponentially small affine perturbation does not destroy concavity; explicit bounds are given below. On [.4,2/3] both branches moreover satisfy strictly positive cross derivative partial_B partial_h log T in their interiors. On the lower branch the derivative at .4 is positive, so h<.4 cannot maximize. This leaves exactly two strictly concave chambers.

## 2. Bounds for monotone comparative statics, no numerical uniqueness premise
Write u=c/a. Then u in [1/110,1/60] on B in [43,44], h in [.4,2/3] (use c>=h, a<=B, c<.7, a>=42), and
```
-G_h/G = R0 * (1-eta exp(-d))/(1+u exp(-d)),
R0=(1+(1+1/h)u)/(1-u), eta=(1+c)/(1+a),
u_B=-u(1+u)/(B(1-u)).
```
At fixed h, -partial_B R0 = (2+1/h)u(1+u)/(B(1-u)^3)>1/1500. The correction has B derivative of magnitude <20 exp(-41): d>41, |d_B|<2, |eta_B|<2, |u_B|<1, R0<2, |R0_B|<1 suffice directly by the quotient rule. Thus partial_B partial_h log T_->1/1500-20 exp(-41)>0. Also log delta second derivative is -1/h²+1/(h+1)²+1/(h+3)²<-1.6 over this rectangle. In particular D at h=.4 is positive (delta log derivative >1.49, R0<1.1 there).

For the upper branch use w=(2h-1)exp(-B), log T_+=log T_-+log(1+w/G). On the upper half of the rectangle, G>1/3 (a/B>=42/44 and exp(.7)<5/2), |G_h|<2, |G_B|<4, |G_hh|<4, |G_Bh|<4. These follow by differentiating G and G_h=[(1+c)e^-a-(1+a)e^-c]/d and using d>41, |a_h|,|c_h|<1.1, |a_B|,|c_B|<2, |d_h|<2.2, |d_B|<2. For w, its value, B derivative, h derivative and Bh derivative have magnitude <=2exp(-43) and w_hh=0. Applying the product/quotient rule and G>1/3 bounds each of the hh and Bh derivatives of log(1+w/G) by 1000exp(-43). This is strictly smaller than both curvature and cross-derivative margins above. So upper strict curvature and comparative statics are proved.

## 3. Exact coexistence, approximate jump law
Let h0=1/2. Define D_-(B)=partial_h log T_-(B,h0), D_+(B)=D_-(B)+2exp(-B)/G(B,h0). Both are strictly increasing on the rectangle by section 2. At either endpoint B=43 or44 their signs are respectively negative or positive. To see this without plotting: at h0 the leading equation R0=22/21 gives u=1/85 and therefore the exact leading root Bbar=3698/85 in (43,44); at B43 or44 the derivative margin from section 2 overwhelms the exponentially small value corrections. Independently R0_B<-1/1500 makes the leading slope monotone. Thus unique zeroes B1 of D_+ and B0 of D_-, with B1<B0. At the wall, eta<.04 and u<.017, so |R-R0|<.12 exp(-41). The upper slope correction is <6 exp(-43). Divide their sum by the leading slope margin 1/1500 to bound both roots within 10^-14 of Bbar. This uses much sharper constants than the derivative-error bound.

For B<=B1 only lower can maximize globally (upper is maximal at wall); for B>=B0 only upper can maximize. Between B1,B0 each chamber has a strictly interior unique maximizer h_±(B). By the envelope theorem the derivative of the difference of their maximized logs is partial_B log T_+(B,h_+) - partial_B log T_-(B,h_-), strictly positive because partial_B partial_h is positive on both chambers and the partial_B derivatives agree at the wall (w=0 and w_B=0 there). At B1 the difference is negative, at B0 positive. Hence exactly one tie, with both maximizers separated strictly from the wall. Moreover their two distances to the wall sum to at most epsilon/1.6 where epsilon=2exp(-B)/G(B,h0)<6 exp(-43), by the curvature bound. This proves positive jump <10^-18 analytically.

For a finer scale, multiply the kink correction w by an independent t>=0. As t→0 the two-branch tie has the explicit local expansions
```
epsilon=2 exp(-B0)/G(B0,h0),
alpha=D_-'(B0), kappa=-partial_h² log T_-(B0,h0),
B_star(t)=B0-t epsilon/(2alpha)+O(t²),
h_±(t)=h0 ± t epsilon/(2kappa)+O(t²).
```
Derive by Taylor expanding the two unimodal branch maxima: if the lower slope is D and upper slope D+t epsilon, their improvements above the wall are D²/(2kappa) and (D+t epsilon)²/(2kappa) to leading order. Equality forces D=-t epsilon/2. The implicit function theorem can be applied after writing B=B0+t b, h=h0+t x, and dividing the value difference by t² (its b derivative at t=0 is nonzero). Numerically at t=1 the leading expressions already reproduce the tiny jump to relative 2*10^-16. B0≈43.5058823529411764556840619; B1≈43.5058823529411760782376768. Numerical epsilon≈4.2800298643e-19, alpha≈.00113394379531, kappa≈3.52497030558. Euler's kink proof therefore has an actual quantitatively resolved coexistence instead of a vague global discontinuity assertion.

## 4. Three historical mechanisms
- [July THM-1620 Newton-split jump-versus-dodge endpoint kink](https://github.com/eliottcassidy2000/math/commit/2b50fe9efeba692c3fa2a13cfd6907ad53b67726): a numerical near-smooth crossing hides an exact nonzero derivative jump; here two analytic objective branches agree at the sign wall but differ in slope.
- [August THM-3382 dual-index harmonic bifurcation](https://github.com/eliottcassidy2000/math/commit/21b4567348dc80f66dac3be866c72ba271f3adeb): a change of indexed observable can shift which asymptotic regime controls; here total budget and harmonic mean are distinct controls with a tiny coexistence window.
- [August reflected deletion-layer phase stability THM-3381](https://github.com/eliottcassidy2000/math/commit/c9939c3934e1ba61c6c0b2cdd03bc1d697cc9643): retaining the physical phase resolves a transfer error hidden by a scalar aggregate. Here actual sign of the (1,1) atom identifies two distinct optimal decision rules even where rounded TV is the same.

## Numerical fixed-point replay (not interval arithmetic)
90 decimal places, fixed-point integer operations, Taylor exp after division by 128 and repeated squaring; nested bisections of the analytic branch derivatives and maximized-value difference:
```js
console.log((()=>{
const S=10n**90n;
function D(x){let [a,b=""]=String(x).split(".");let neg=a.startsWith("-");if(neg)a=a.slice(1);return (neg?-1n:1n)*(BigInt(a||"0")*S+BigInt((b+"0".repeat(90)).slice(0,90)))}
const mul=(x,y)=>x*y/S,div=(x,y)=>x*S/y;
function sqrt(x){let z=x*S;if(!z)return 0n;let a=1n<<BigInt(Math.ceil(z.toString(2).length/2));while(true){let b=(a+z/a)>>1n;if(b>=a)return a;a=b}}
function exp(x){let t=x/128n,s=S,u=S;for(let j=1;j<=180;j++){u=mul(u,t)/BigInt(j);if(!u)break;s+=u}for(let i=0;i<7;i++)s=mul(s,s);return s}
function ff(x,k=55){let neg=x<0n;if(neg)x=-x;return (neg?"-":"")+(x/S)+"."+String(x%S).padStart(90,"0").slice(0,k)}
function val(B,h,upper=false){let d=sqrt(mul(B,B)-4n*mul(B,h)),a=(B+d)/2n,c=B-a,ea=exp(-a),ec=exp(-c),eB=exp(-B);
let G=div(mul(a,ec)+mul(c,ea),B),Gp=div(mul(S+c,ea)-mul(S+a,ec),d);let delta=div(2n*h,mul(h+S,h+3n*S)),dl=div(S,h)-div(S,h+S)-div(S,h+3n*S);if(upper){G+=mul(2n*h-S,eB);Gp+=2n*eB}return{T:mul(delta,G),der:dl+div(Gp,G),G,delta}}
function root(lo,hi,f,sign=1){for(let i=0;i<260;i++){let m=(lo+hi)/2n;if(f(m)*BigInt(sign)>0n)hi=m;else lo=m}return(lo+hi)/2n}
let h0=S/2n,B0=root(D("40"),D("45"),B=>val(B,h0).der),e=D("0.00000000000000000001"),alpha=div(val(B0+e,h0).der-val(B0-e,h0).der,2n*e),curv=-div(val(B0,h0+e).der-val(B0,h0-e).der,2n*e),eps=div(2n*exp(-B0),val(B0,h0).G),B1=root(B0-D("0.00000000000001"),B0,B=>val(B,h0,true).der);
function opt(B,upper){let lo=h0-D("0.001"),hi=h0+D("0.001");return root(lo,hi,h=>val(B,h,upper).der,-1)}
let Bstar=root(B1,B0,B=>val(B,opt(B,true),true).T-val(B,opt(B,false),false).T);let lower=opt(Bstar,false),upper=opt(Bstar,true);
return {B0:ff(B0),B1:ff(B1),Bstar:ff(Bstar),shift:ff(B0-Bstar),eps:ff(eps),alpha:ff(alpha),curv:ff(curv),lo:ff(lower),hi:ff(upper),jump:ff(upper-lower),ratio:ff(div(B0-Bstar,div(eps,2n*alpha))),jumpRatio:ff(div(upper-lower,div(eps,curv))),T:ff(val(Bstar,lower).T)}
})())
```
The critical-window marked-root experiment is distinct from Euclid's global uniform-fugacity exceptional-label optimum and from full-forest-edge discrimination.
