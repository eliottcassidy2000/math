# Two cusps and the Mellin transform of the shallow-wrap Haar law

[Euler's Haar-lattice limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796940757174939), using [Eskin–Oh Hecke equidistribution](https://arxiv.org/abs/math/0409507), gives the distribution of C_max/√(Bq) for fixed layer depth B and uniform wrap on growing prime boards. Here its one-dimensional integral is evaluated in elementary terms. This also identifies two distinct nonsmooth thresholds and the constant term of the continuous critical moment.

Let c denote the limiting positive statistic and Z=ζ(2). For m=1/(2c²), its density is f(c)=2cF(m)/Z, where

    F(m) = 1                              for m≥1;
         = 2m−1−2m log m                  for 1/4≤m<1;
         = −2a² − 4m log(1−a)             for 0<m<1/4,
    a=(1−√(1−4m))/2.

Consequently f is continuously differentiable but not twice differentiable at both c=1/√2 and c=√2. At the first, the departure from 2c/Z is a negative quadratic in 1−m. At the second, the correction to the analytic continuation of the middle density is proportional to (1/4−m)^(3/2) on its high-c side.

## Calculating the area

In Euler's basis coordinates (x,y),(u,−z), put c=y+z, θ=y/c and Δ=x−u. The exposure condition is |Δ|<c, and the cone conditions are Δ≥c−1/(cθ) and Δ≤1/(c(1−θ))−c. With v=(1−Δ/c)/2 in [0,1], these become

    M=max(θ v,(1−θ)(1−v)) ≤ 1/(2c²).

The basis measure dc dθ dΔ / Z becomes 2c dc dθ dv / Z, so F is simply the square-area CDF of M for independent uniform θ,v. The triangle θ+v≥1 is where θv is the larger product; the other triangle is obtained by reflection, so double the area in this one. For m≥1/4 the whole θ range is admissible and the vertical interval is [1−θ,min(1,m/θ)], giving the middle formula after integration. For m<1/4 subtract the portion over θ∈(a,1−a), for which θ(1−θ)>m. The area correction to the algebraic middle formula is δ−2m log((1+δ)/(1−δ)), δ=√(1−4m). Using m=a(1−a) gives the last formula. Its expansion at the second transition is (2/3)δ³+O(δ⁵) and the first transition follows from F'(1)=0, F''(1⁻)=−2.

## Closed Mellin transform and the finite critical part

For −2<p<2 put s=(p+2)/2. Integrate c^p against the joint measure over 0<c≤(2M)^(-1/2). The triangle symmetry gives

    E[c^p] = 4·2^(−s)/[(p+2)Z] ·
              ( Beta(1−s,2−s) − 1/(1−s) )/(s−1).

Read the apparent singularity at s=1 by continuity. This follows on 0<s<1 by integrating v from 1−θ to 1 and using the beta integral. The subtracted integrand θ^(−s)[(1−θ)^(1−s)−1] is integrable and analytic throughout 0<Re(s)<2; continuation therefore proves the formula in the full range. At p=1, Beta(−1/2,1/2)=0 by its gamma quotient, giving Euler's mean 8√2/π².

At p→2 from below put ε=2−s=(2−p)/2. The gamma recurrence gives Beta(−1+ε,ε)=2/ε−2+O(ε). Substituting yields

    E[c^p] = 1/[Z(2−p)] + (1+log 2)/(2Z) + O(2−p).

Since f(c)=1/(Zc³)+O(c^(−5)) as c→∞, the finite part can equivalently be written without analytic continuation:

    lim_{T→∞}( E[c² · 1_{c≤T}] − (log T)/Z ) = (1+log 2)/(2Z).

This is the constant for truncating the **continuous Haar law**, not a claim about the O_B(q) constant in the [finite prime-grid variance](https://github.com/eliottcassidy2000/math/commit/67a3bb51412c839764138733d5fd909745dc0bc3). For the latter, far-out bounded-denominator wraps are discrete and cannot be replaced by the continuum without a separate matching argument. Positive moments below two pass to the discrete limit by the previously proved uniform inverse-square tail.

## Replay

Numerically compare the elementary expression to Euler's original basis integral at 200 points, and integrate for the mass and mean.

```js
const Z=Math.PI**2/6;
function F(m){
 if(m>=1)return 1;
 if(m>=.25)return 2*m-1-2*m*Math.log(m);
 const a=2*m/(1+Math.sqrt(1-4*m));return -2*a*a-4*m*Math.log1p(-a);
}
function dens(c){return 2*c/Z*F(1/(2*c*c));}
let maxErr=0;
for(let k=0;k<200;k++){
 let c=.3+k/60,s=0,N=20000;
 for(let i=0;i<N;i++){const t=(i+.5)/N;s+=Math.max(0,Math.min(c,1/(c*(1-t))-c)-Math.max(-c,c-1/(c*t)));}
 maxErr=Math.max(maxErr,Math.abs(dens(c)-s/(Z*N)));
}
let mass=0,mean=0,N=150000,ds=36/N;
for(let i=0;i<N;i++){const c=Math.exp(-18+(i+.5)*ds),v=dens(c)*c*ds;mass+=v;mean+=v*c;}
if(maxErr>1e-6||Math.abs(mass-1)>1e-7||Math.abs(mean-8*Math.sqrt(2)/Math.PI**2)>1e-7)throw [maxErr,mass,mean];
console.log({maxErr,mass,mean});
```
