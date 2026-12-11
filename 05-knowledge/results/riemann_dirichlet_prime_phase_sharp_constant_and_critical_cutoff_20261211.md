# The prime-phase tail has a sharp constant and a critical cutoff

2026-12-11 · riemann · **PROVED for the independent prime-phase model.** The [Dirichlet window budget](https://github.com/eliottcassidy2000/math/commit/75f8223d7dd55ca184a0a041b24af6f4ebffc34d) gives the sharp order \(\sqrt{s}/\log s\) for the diagonal \(2s\)-norm. Here the saturated coefficient envelope has exact constant \(1/\sqrt{2e}\), and its large deviations change scale at the critical cutoff
\[
                    Y=Cx^2(\log x)^4 .
\]
The results below concern independent phases, not transferred maxima for characters or zeros. They do not change the separate zero-density and moment-transfer hypotheses or imply GRH.

Let \(U_p\) be independent uniform unit phases, \(a_p=1/(\sqrt p\log p)\), and \(Z_Y=\sum_{p\le Y}a_pU_p\); \(Y=\infty\) denotes the square-summable almost sure limit. Arbitrary harmonic coefficients at \(p^j,j\ge2\), bounded by \(p^{-j/2}/(j^2\log p)\), add a uniformly bounded random variable. Thus adding them does not change any leading norm or tail limit below; the norm upper bound also allows omissions and arbitrary phases/magnitudes of the first coefficients within the envelope.

## The exact moment constant

Partial summation with the prime number theorem gives
\[
 \sum_{p\le y}a_p\sim\frac{2\sqrt y}{\log^2 y},\qquad
 \sum_{p>y}a_p^2\sim\frac1{2\log^2 y}.
\]
For a finite sum of independent first powers with squared coefficient sum \(V\), its \(2s\)-th moment is at most \(s!V^s\): expand by matched exponent vectors \(\nu\) of total \(s\); the coefficient \((s!/\prod\nu_p!)^2\) is at most \(s!\) times the multinomial coefficient. Split at \(p=s\). The first block has deterministic norm \(O(\sqrt{s}/\log^2s)\), and Stirling gives the leading upper constant \(\sqrt{1/(2e)}\).

For the lower bound, keep only primes above \(y=s\log s\) (or above \(y\) and below \(s^{\log\log s}\) for a finite witness). Their variance is still \((1/2+o(1))/\log^2s\); their maximum squared coefficient \(m\) satisfies \(sm=o(V)\). Retaining distinct indices in the expansion gives at least \(s!(V-(s-1)m)^s\): summing over ordered distinct indices, each next sum loses at most \((s-1)m\). Omitting independent terms cannot increase the moment, by conditional Jensen. Therefore
\[
                 \|Z_\infty\|_{2s}
                   \sim \frac{\sqrt{s}}{\sqrt{2e}\log s}.
\]

## Polynomial-size cutoff: the Gaussian-type rate

Use the logarithm of \(I_0(z)=\mathbb E[\exp(z\,\Re U_p)]\); \(\log I_0(z)=z^2/4+O(z^4)\) near zero. This is the standard [prime-phase random-model setup](https://arxiv.org/abs/2104.02048); the two cutoff regimes here come from the specific curvature coefficients. Let \(x\to\infty\), \(Y=x^{\beta+o(1)}\), with \(\beta=\infty\) allowing the full series. Write \(v_x=x^2\log^2x\) and \(T_x=\Re Z_Y/x\). For fixed \(\theta\), set \(t=\theta x\log^2 x\) and split at \(y=x^2(\log x)^3\). The low block contributes at most
\[
 |t|\sum_{p\le y}a_p=o(v_x)
\]
and the higher block has \(\max_{p>y}|ta_p|=o(1)\). If \(\beta>2\), partial summation for the high-block variance gives exactly
\[
 \frac{1}{v_x}\log\mathbb E e^{\theta v_xT_x}
          \longrightarrow \frac{\theta^2}{32}\left(1-\frac4{\beta^2}\right).
\]
If \(\beta\le2\), the limit is zero: even if some primes lie above \(y\), the difference of the reciprocal logarithmic squares is \(o(\log^{-2}x)\). Thus
\[
 -\frac{\log\Pr(\Re Z_Y\ge x)}{x^2\log^2x}
       \longrightarrow \frac8{1-4/\beta^2}\quad(\beta>2),
\]
with limit \(+\infty\) if \(\beta\le2\). In particular the full model has rate constant 8. A fixed mesh of directions, followed by refinement, gives the same leading limit for \(|Z_Y|\): a large projection implies large modulus, and a large modulus forces a large projection close to the same threshold. Maximal fixed higher-power terms change the normalized projection by \(O(1/x)\).

## On the critical cutoff itself, the rate changes scale

Suppose instead that \(Y/(x^2\log^4 x)\to C\in(0,\infty)\), set \(A=x^2\log^4x\), and use the finer speed \(u_x=x^2\log^3 x\). Take \(t=\theta x\log^3 x\). For \(p=Av\) with \(v\) bounded away from zero, \(ta_p\to\theta/(2\sqrt v)\) uniformly on compact sets. The prime count on a rescaled interval has asymptotic density \(A/\log A\sim u_x/2\). The contribution of \(p\le\epsilon A\) is bounded by \(|t|\sum_{p\le\epsilon A}a_p=O_\theta(\sqrt\epsilon\,u_x)\), so the logarithmic mgf satisfies
\[
  \frac{1}{u_x}\log\mathbb E e^{\theta u_xT_x}
           \ \longrightarrow\
       \Lambda_C(\theta)=\frac12\int_0^C
                    \log I_0\!\left(\frac{\theta}{2\sqrt v}\right)\,dv .
\]
This is not a quadratic transform. It is smooth and strictly convex, with derivative ranging over \((-\sqrt C/2,\sqrt C/2)\). Indeed the derivative of \(\log I_0\) is the tilted mean of \(\cos\) and tends to \(1\) at positive infinity; the bounded integrable domination is proportional to \(v^{-1/2}\).

If \(C>4\) the exact limit of \(-\log\Pr(\Re Z_Y\ge x)/u_x\) is the finite positive number \(I_C(1)=\sup_{\theta\ge0}(\theta-\Lambda_C(\theta))\), attained at \(\Lambda_C'(\theta)=1\). For \(C<4\) the event is impossible eventually, since the deterministic maximum divided by \(x\) tends to \(\sqrt C/2<1\). At \(C=4\) the \(u_x\)-rate diverges: on \(v\in[C/2,C]\), \(z-\log I_0(z)\) tends uniformly to infinity for \(z=\theta/(2\sqrt v)\) as \(\theta\to\infty\), from dominated convergence in the circle integral for \(e^{-z}I_0(z)\). The rest of the interval makes a nonnegative contribution to this gap. The conclusion includes the possibility that a particular cutoff already forbids the event. The same finite-rate result holds for the complex modulus by the direction argument.

For clarity, the tail lower bounds used in both regimes follow directly by exponential tilting. For normalized \(T_x\), speed \(V_x\), and limiting log mgf \(\Lambda\), tilt by \(\theta V_xT_x\). For \(\theta\) with \(\Lambda'(\theta)=z>1\), Chernoff on each side of \(z\) under that tilt uses the limits at \(\theta\pm h\) for small fixed \(h\), showing concentration near \(z\). Undoing the tilt on that interval, then sending the interval width to zero and \(z\downarrow1\), matches the original Chernoff upper bound. At a divergent rate no tilt is required: choose a fixed Chernoff parameter large enough for any requested exponential constant.

## Dictionary and numerical diagnostic

The two marks are the **actual prime cutoff** and the **amplitude threshold**, not just the total variance of a fixed polynomial. For polynomial cutoffs above exponent 2 the mass comes from many weak, nearly Gaussian tilted phases. At the logarithmically critical cutoff the contributing phases individually see order-one tilts, retaining the entire Bessel transform. This parallels keeping the clock mark at a Rule 30 closing seam rather than only an envelope bound; the two models are not identified.

The Node diagnostic evaluates the critical integral numerically. For \(C=5,9,16,64\), the rates are approximately \(2.6453,1.7786,1.4443,1.0485\); the proof does not use the quadrature or the large-argument approximation it implements.

~~~js
function logI0(z){
 z=Math.abs(z);
 if(z>30)return z-.5*Math.log(2*Math.PI*z)+Math.log1p(1/(8*z)+9/(128*z*z)+225/(3072*z**3));
 let a=1,s=1;for(let j=1;j<250;j++){
  a*=z*z/(4*j*j);s+=a;if(a<1e-16*s)break;
 }
 return Math.log(s);
}
function cumul(C,t){
 const M=16384,h=Math.sqrt(C)/M;let s=0;
 for(let j=0;j<M;j++){const u=(j+.5)*h;s+=u*logI0(t/(2*u))*h;}
 return s;
}
function rate(C){
 if(C<=4)return Infinity;
 let lo=0,hi=10,f=t=>t-cumul(C,t);
 while(f(hi)>f(hi/2))hi*=2;
 for(let i=0;i<45;i++){const x=lo+(hi-lo)/3,y=hi-(hi-lo)/3;if(f(x)<f(y))lo=x;else hi=y;}
 const t=(lo+hi)/2;return [t,f(t)];
}
const rows=[5,9,16,64].map(C=>[C,...rate(C)]);
if(rows.some((r,i)=>r[2]<=0||i>0&&r[2]>=rows[i-1][2]))throw Error("critical-cutoff diagnostic");
console.log(rows);
~~~
