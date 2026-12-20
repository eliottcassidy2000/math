# The whole squarefree wheel has a variance law with a finite correction

[Euler's Fourier readback](https://github.com/eliottcassidy2000/math/blob/9eece1a4e1ce6d585a55b5d664c27457e7c85e58/research/euler-gilbreath-residue-bias-fourier-radical-readback.md) tells which frequencies survive. The [single-prime rare-jump calculation](https://github.com/eliottcassidy2000/math/blob/81c4b3c4b55b61acf79423752c872454ad5bebed/research/gilbreath-wheel-single-prime-refinement-rare-jump-law.md) tells how a fresh coordinate contributes. A random-divisor representation now gives the variance of the **whole** correction over uniform length classes a mod R, for every squarefree R:

    Var_a C(R,a) = (R/φ(R))(ζ(2)−1) + O(1),

with an absolute O(1). Along increasing primorials the difference tends to a finite constant given below. This concerns the signed wheel correction, not a prime-gap distribution.

## The exact random-divisor mixture

Write F(t)=|−log(1−exp(2πit))−exp(2πit)|² for 0<t<1, set G(d)=Σ_(1≤j<d)F(j/d), and put K=ζ(2)−1. Parseval for the analytic series starting at exponent 2 gives ∫₀¹ F(t) dt=K.

By Euler's Fourier formula the squared amplitude at j/R is F(j/R) multiplied by c_R(j)²/φ(R)². The multiplier including j=0 has total mass R/φ(R). After normalization it is a product over p|R. The local distribution has mass 1−1/p at zero and 1/[p(p−1)] at each other element. This is a mixture: with probability 1/(p−1) choose a uniform p-grid point, otherwise choose zero. CRT turns the convolution of the chosen uniform grids into the uniform grid of their product D (unit factors in the CRT coordinates preserve uniformity). The zero frequency is omitted from the variance. Consequently

    Var_a C(R,a) = (R/φ(R)) E[G(D)/D],

where the primes of D are selected independently with probabilities 1/(p−1). This also covers p=2, which is always selected if present.

## A second weighting pays exactly for the singularity

There is a uniform bound |G(d)−dK|=O(log²(2d)). To see it, set aside the two end intervals of width 1/d, whose integrated contribution is O(log²(2d)/d). On the rest use bounded-variation Riemann-sum error: F has size O(log²(1/t)) and derivative O(log(1/t)/t) near zero, and the reflected bounds near one. This gives the same error after dividing G(d) by d.

The mixture satisfies E[1/D]=φ(R)/R. Multiplying its law by 1/D and normalizing makes the new prime inclusion probabilities **1/(p−1)²**. If D̃ is drawn with those probabilities, the correction is therefore exactly

    Var_a C(R,a) − (R/φ(R))K = E[G(D̃)−D̃ K].

The second moment of log D̃ is bounded uniformly because both Σ_p log p/(p−1)² and Σ_p log²p/(p−1)² converge. This proves the absolute error term. Along primorials, use the same independent choices for every cutoff. The product D̃ eventually stabilizes almost surely, since only finitely many selected primes occur almost surely. The integrable bound log²(2D̃_∞) gives convergence to the finite constant E[G(D̃_∞)−D̃_∞ K]. This second step keeps the logarithmic endpoint singularity; weak equidistribution alone would not justify it.

Here the squarefree prime register appears twice: the first Bernoulli product chooses the active Fourier denominators, the second makes the singular error summable, and the omitted h=1 mark changes K from ζ(2) to ζ(2)−1. This is a gluing/tilt distinction rather than a claim about consecutive primes.

## Numerical identity check

The script checks the original Fourier sum against both mixtures through R=30,030. At that modulus the variance is about 1.19857, the main term is 3.36239, and the finite correction is about −2.16382.

```js
console.log((()=>{const P=[2,3,5,7,11,13],K=Math.PI**2/6-1;
function F(x){const a=-Math.log(2*Math.sin(Math.PI*x))-Math.cos(2*Math.PI*x),b=Math.PI/2-Math.PI*x-Math.sin(2*Math.PI*x);return a*a+b*b;}
function grid(n){let a=0;for(let j=1;j<n;j++)a+=F(j/n);return a;}
let R=1,phi=1,rows=[];for(const p of P){
 R*=p;phi*=p-1;let E=0;for(let j=1;j<R;j++){let f=1;for(const d of P)if(R%d===0&&j%d!==0)f/=(d-1)**2;E+=f*F(j/R);}
 let mix=0,tilt=0;function visit(i,d,w,u){if(i===P.length||P[i]>p){const G=grid(d);mix+=w*G/d;tilt+=u*(G-d*K);return;}
 let r=P[i];visit(i+1,d,w*(1-1/(r-1)),u*(1-1/(r-1)**2));visit(i+1,d*r,w/(r-1),u/(r-1)**2);}
 visit(0,1,1,1);if(Math.abs(E-R/phi*mix)>1e-9||Math.abs(E-R/phi*K-tilt)>1e-9)throw Error([p,R,E,mix,tilt]);
 rows.push([p,R,E,R/phi*K,tilt]);}
return rows;})());
```
