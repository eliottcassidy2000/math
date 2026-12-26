# A quantitative Haar gap at every finite marked inverse depth

This isolates a new obstruction in the weighted inverse-bank method. The all-depth negative-fixed-point loop and the continuous spectral-radius limit have also been independently recognized by collaborators; the new result here is a quantitative strictly positive Haar excess at **every finite depth for every 0<z<1**, including z≥2/3. The gap proof is entirely arithmetic/operator theoretic, not a numerical optimization claim.

## Exact operator and Haar normalization

Work on G=Z₃^× with normalized multiplicative Haar probability m. Define

    (T_z f)(w) = Σ_(e≥1: u=(2^e w−1)/3∈G) z^e f(u),     0<z<1.

The sum is uniformly convergent for bounded f, and each branch is continuous on its clopen domain. Let ρ_k(z) be the infimum of the uniform max-lift supersolution ratio over positive f constant on residue classes mod3^k. This is precisely the all-unit bank with all compatible lifts, not a height-truncated physical tree.

For each e, the map F_e(u)=2^(-e)(3u+1) scales normalized Haar measure by 1/3 on its image. Thus ∫T_z f dm = [z/(3(1−z))] ∫f dm. Put ρ_H=z/[3(1−z)] and P=T_z/ρ_H. On densities P is a Markov pushforward, namely an independent exponent e with p_e=(1−z)z^(e−1) followed by F_e. At z=1/2 this is the geometric Syracuse stationary measure of [Terence Tao's paper, §1.4/Lemma 1.12](https://arxiv.org/abs/1909.03562), where the random affine map contracts 3-adically and the limiting distribution is not the uniform distribution. The present parameter z changes the geometric law; none of Tao's fine-scale estimates at z=1/2 are assumed for other z.

We have the independent lower bounds ρ_k≥ρ_H by integration and ρ_k≥z from the lift w=u=−1, e=1. The latter also has positive integer shadows to arbitrary length: the familiar ascending n_i=2^(K+1−i)3^i m−1. It cannot be removed by the actual integrality condition at finite residue depth. This is the [old negative-fixed-point shadow obstruction](https://github.com/eliottcassidy2000/math/blob/32df2c8f9ebe55bdfad20948d4c41dcc6529845f/05-knowledge/results/collatz_pascal_boundary_leaf_section_20261005.md#5-positivity-everywhere-what-any-certificate-must-be) in a weighted transfer setting. For the depth-ratio expression log(2z)/(log ρ−log₂3 log z), these two lower bounds alone cap the value at log(4/3)/[(log₂3−1)log(3/2)]≈1.2129, the upper envelope at z=2/3. For z≤2/3 the z lower bound gives an increasing ratio; above 2/3 the Haar bound gives a decreasing secant-slope reciprocal (differentiate against log z). This is a ceiling of that particular architecture, not an orbit obstruction.

## Theorem: explicit finite pressure gap

For C=(1+z)/(1−z), for every k≥1,

    ρ_k(z)/ρ_H ≥ 1 + 1/[6 Σ_(j=1)^k C^j].                     (1)

In particular no positive finite-depth supersolution can attain Haar, even at z≥2/3 where the negative fixed-point bound alone no longer improves it. At z=2/3, C=5, and the lower excess is 2/[15(5^k−1)].

**Proof.** Write probability measures instead of their m-densities. Define I(u)=1+3u, and R the pushforward under multiplication by 2^(-1). The Markov operator factors as

    P = B I_*,
    B=(1−z) Σ_(j≥1) z^(j−1) R^j = (1−z) R(Id−zR)^(-1).

In particular geometric convolution B has a bounded inverse on finite signed measures:

    B^(-1)=(R^(-1)−z Id)/(1−z),  ||B^(-1)||_TV≤C.            (2)

This is a literal operator identity from the uniformly summable series, not a Fourier approximation. All norms below are half the total variation norm on signed measures; for two probability measures this is the supremum of differences over events.

Let E_j average within residue classes mod3^j, equivalently convolve with Haar on the corresponding principal-unit subgroup. It commutes with R and hence B and B^(-1). For j≥2 we have

    E_j I_* f = I_* E_(j−1) f,                               (3)

as I maps each depth-(j−1) unit cylinder bijectively onto a depth-j cylinder in 1+3G and preserves its normalized conditional Haar law. Thus ||I_* f−E_j I_* f||=||f−E_(j−1) f||. At j=1, in contrast, I_* f is supported on 1+3G, which is just two of the three lifts of 1 mod3: 1 mod9 is omitted. Its average E₁ I_* f has mass 1/3 on that omitted class, so

    ||I_* f−E₁ I_* f||≥1/3.                                (4)

Now normalize a depth-k supersolution f to a probability density, and suppose P f≤(1+ε)f. Since both are probability measures, the positive excess has mass at most ε, giving ||P f−f||≤ε. Let D_j=||f−E_j f||; D_k=0. For j≥2, (2), (3), and contraction of E_j imply

    D_(j−1) ≤ C ||P f−E_j P f|| ≤ C(D_j+2ε).

Descending gives D₁≤2ε Σ_(j=1)^(k−1) C^j. Finally (2) and (4) at j=1 imply

    1/3 ≤ C ||P f−E₁ P f|| ≤ C(D₁+2ε) ≤ 2ε Σ_(j=1)^k C^j.

This proves (1). The same proof uses no positivity away from zero except normalization, so no attainment assumption on the infimum is needed. The gap is an exact residue digit lost by applying I_* and then trying to average at the old depth; geometric convolution cannot hide it because its inverse has a known TV norm. ∎

As a corollary, the tilted Syracuse stationary law cannot be locally constant as a Haar density at any finite residue depth, for any 0<z<1. This does not rule out an arbitrary bounded Haar density or full min-entropy dimension.

## Exact infinite-depth pressure and stationary cylinder dimension

For completeness, the two equivalent spectral-limit formulations clarify what gap (1) does **not** establish. Let r(T_z) be the spectral radius on C(G). The ρ_k decrease, and their limit equals r(T_z). Indeed any positive supersolution bounds the iterates by comparison with its minimum and maximum. Conversely for λ>r(T_z), choose N with ||T_z^N 1||_∞ ≤ λ^N, and f=Σ_(j=0)^(N−1) λ^(-j) T_z^j 1. This positive f depends only on residues mod3^N, and T_z f−λ f=λ[λ^(-N)T_z^N 1−1]≤0. The finite horizon expression therefore gives a literal upper certificate at sufficient marked depth, without needing a continuous eigenfunction.

Let ν_z be the unique stationary law of F_e with geometric p_e; uniqueness and existence follow by the common 3-adic contraction 1/3. Let M_n=max_a ν_z(a+3^n Z₃) (over units). A length-n composition forgets all initial digits except mod3 when observed at depth n+1. Since the mod3 marginal of ν_z has masses z/(1+z),1/(1+z), its initial distribution on these two classes is boundedly comparable with Haar units there. Hence the depth-(n+1) probabilities of P^n m and ν_z are comparable by the same constants 2z/(1+z),2/(1+z), independent of n. Also T_z^n1 is a density relative to Haar, constant at depth n+1; there are 2·3^n such cells. Thus

    ||T_z^n1||_∞ = ρ_H^n · 2·3^n · max_cell (P^n m)(cell),

and consequently

    r(T_z) = [z/(1−z)] lim_(n→∞) M_n^(1/n)
           = ρ_H · 3^(1−D∞),

where D∞=lim −log₃ M_n/n exists by positivity (||T_z^n||=||T_z^n1||) and the spectral-radius limit. Replacing n+1 by n does not change the rate since M_(n+1)≤M_n≤3M_(n+1). This is the min-entropy dimension (heaviest cylinder), not Shannon entropy or average fine-scale mixing. The negative shadow gives M_n≥(1−z)^n, recovering r≥z. Equation (1) still permits D∞=1 at z≥2/3. In particular the problem at the balance z=2/3 is to bound the maximal cylinder by 3^(-n+o(n)); bounded density would suffice but is much stronger and may fail.

## Efficient exploratory cylinder calculation, not an infinite bound

The stationary marginals admit a linear-in-3^n recursion based on B. Index units at depth n by powers 2^j, j mod L=2·3^(n−1). First put the depth-(n−1) masses into q on 1+3G at level n. Then the recursion p_j=(1−z)q_(j+1)+z p_(j+1) has exact cyclic solution by the geometric sum, then a single backward scan. This avoids any enumeration of exponent strings. Float64 checks through n=12 give the following illustrative values of 3^n M_n:

| z | n=2 | n=6 | n=10 | n=12 |
|---|---:|---:|---:|---:|
|1/2|3.142857|16.526983|84.176937|189.593568|
|2/3|2.233083|3.860472|5.334327|6.073659|
|.69|2.157986|3.349931|4.104779|4.406572|
|.70|2.142005|3.164335|3.719743|3.919289|

At z=2/3 the -1 cell's scaled mass at n=12 is 5.6489 approximately (compute directly from the code; the maximum is at 1/8 modulo 3^12). Apparent slow growth is not a proof of D∞=1 or of unbounded density. The strict finite gap proof above does not depend on these numerics.

```js
function distribution(z,N){
 let prev=[1],out=[];
 for(let n=1;n<=N;n++){
  let m=3**n,L=2*m/3,pow=new Int32Array(L);pow[0]=1;for(let j=1;j<L;j++)pow[j]=2*pow[j-1]%m;
  const q=new Float64Array(L);
  for(let j=0;j<L;j++){let w=pow[j];if(w%3===1)q[j]=prev[(w-1)/3]}
  let v=0,r=z**L;for(let j=L;j>=1;j--)v=q[j%L]+z*v;
  const d=new Float64Array(m);d[1]=(1-z)*v/(1-r);
  let s=d[1],mx=s,arg=1;
  for(let j=L-1;j>=1;j--){let x=pow[j],y=pow[(j+1)%L];d[x]=(1-z)*q[(j+1)%L]+z*d[y];s+=d[x];if(d[x]>mx){mx=d[x];arg=x}}
  if(Math.abs(s-1)>1e-8)throw Error("normalization");
  out.push({n,max:mx,arg,minus1:d[m-1],scaled:mx*3**n,rhoEst:(z/(1-z))*mx**(1/n)});
  prev=d;
 }return out;
}
for(let z of [.5,2/3,.69,.7])console.log(z,distribution(z,12));
```

## Reusable links and next test

The infinite pressure/cylinder comparison is also independently treated in [the preceding finite-horizon pressure proof](https://github.com/eliottcassidy2000/each-problem/commit/ac28521c840745ced1439fcd962decc605f65ad6). The [valuation-refill obstruction](https://github.com/eliottcassidy2000/each-problem/commit/6fe06717b089ab08413429f5eeecad05e7647872) independently warns that one valuation coordinate cannot evade the −1 shadow. Equation (1) is the independent *finite depth* obstruction even when the constant-loop obstruction has ceased to dominate: an invertible geometric convolution cannot erase the missing third lift at the first nontrivial ternary digit. A natural next test is uniform control of maximal stationary cylinders at z=2/3, not ever more precise finite LP normalization. This is a restriction on a reverse-tree counting proof architecture; no ordinary Collatz or Gilbreath proof follows.
