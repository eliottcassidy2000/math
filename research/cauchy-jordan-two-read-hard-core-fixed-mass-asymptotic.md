# Exact two-read Jordan bank asymptotics with interacting unit gaps

December 22. Completes the b=2 hard-core rung left outside [Hadamard's c>=4 fixed-mass theorem](https://github.com/eliottcassidy2000/math/blob/48cba85bc63cf8d90fcced54af1c94e92d76e809/research/hadamard-jordan-robust-bank-fixed-mass-coefficient-asymptotic.md), using the [colored bank bijection](https://github.com/eliottcassidy2000/math/blob/8eb098afc4e9b376503362e8522b8503ec0d3707/research/hadamard-jordan-optimal-robust-bank-colored-partition-bijection.md). Two physical reads per primitive interval may fix one announced erasure; it does not correct one silent lie.

Define q=exp(-epsilon), T_d=d(d+1)/2 and path recurrence P_{-1}=P_0=1, P_j=P_{j-1}+a(epsilon j)P_{j-2}, where

    a(x)=exp(2x)(1-exp(-x))^3.
    lambda(x)=(1+sqrt(1+4a(x)))/2.
    Phi(x)=-3x^2/2 - 3 integral_0^x log(1-exp(-s)) ds
                     + integral_0^x log(lambda(s)) ds.

The exact fixed-length series is (1+q^(d+1)) q^(3T_d) P_{d-1}/(q;q)_d^3. Let Z(q) be its sum over d, and a_2(n) its coefficient.

**Theorem.** Let y>0 be the unique positive solution of y^4+y^3-y-2=0, x*=log(1+y), A=Phi(x*), kappa=-Phi''(x*)>0. Define

    C=(1+exp(-x*)) / (2 pi sqrt(kappa) sqrt(2lambda(x*)-1)).

Then

    Z(exp(-epsilon)) ~ C epsilon exp(A/epsilon),
    a_2(n) ~ C A^(3/4)/(2 sqrt(pi)) n^(-5/4) exp(2 sqrt(A n)).

Numerically x*=0.7591821438, A=2.5370474479, kappa=4.517996637, C=0.0789994501. So the fixed-mass coefficient is approximately 0.0447987172 n^(-5/4) exp(3.1856223555 sqrt(n)). The fictitious independent three-color pressure would be pi^2/4=2.4674; the hard-core correction alters even the leading exponential. Under the Boltzmann law, sqrt(epsilon)(d-x*/epsilon) converges to N(0,1/kappa), and the optional leading-one mark has limiting probability exp(-x*)/(1+exp(-x*))=1/(2+y), independent of that fluctuation.

## 1. Adiabatic continuant with its boundary factor

For x in a fixed compact interval, write R_j=P_j/P_{j-1}, R_0=1. It satisfies R_j=1+a(epsilon j)/R_{j-1}. Its slowly varying fixed point is lambda(x); at the next order write

    R_j=lambda(epsilon j)+epsilon c(epsilon j)+O(epsilon^2),
    c(x)=((lambda-1)/(2lambda-1)) lambda'(x).

Substitute R_{j-1}=lambda(x)+epsilon(c-lambda')+O(epsilon^2). The derivative of the recurrence in R_{j-1} at lambda has absolute value (lambda-1)/lambda<1 uniformly on every compact interval. The proposed approximation has a residual O(epsilon^2), and at x=0 lambda=1,c=0. By induction the error is uniformly O(epsilon^2), since a fixed neighborhood of the positive compact fixed-point curve has contraction constant less than 1. This justifies summing the logarithms, including j near zero.

For x=epsilon d in any compact subset of (0,infinity), Euler-Maclaurin gives

    log P_{d-1}=epsilon^(-1) integral_0^x log(lambda)
      - 1/2 log(lambda(x)) + integral_0^x c/lambda + O(epsilon).

Now (c/lambda) dx = (lambda-1)/(lambda(2lambda-1)) d lambda, whose integral from lambda=1 is log(lambda)-1/2 log(2lambda-1). Thus

    P_{d-1} ~ sqrt(lambda(x)/(2lambda(x)-1))
                exp(epsilon^(-1) integral_0^x log(lambda)).

The endpoint normalization is essential; multiplying only the local eigenvalues gets the correct pressure but wrong amplitude.

Split log(1-exp(-s)) into log(s)+log((1-exp(-s))/s), apply Stirling to d! and Euler-Maclaurin to the smooth remainder. Uniformly on the same compact sets,

    (q;q)_d ~ sqrt(2 pi/epsilon) sqrt(1-exp(-x))
              exp(epsilon^(-1) integral_0^x log(1-exp(-s))).

Consequently the fixed-d summand is asymptotic to
epsilon^(3/2)/(2pi)^(3/2) g(x) exp(Phi(x)/epsilon), where

    g(x)=(1+exp(-x))*exp(-3x/2)/(1-exp(-x))^(3/2)
            *sqrt(lambda(x)/(2lambda(x)-1)).

## 2. Unique saddle and radial Gaussian

Phi'(x)=log(lambda(x)/(exp(x)-1)^3). Put z=lambda/y^3, y=exp(x)-1. Since a=y^3/(1+y), z solves z^2 y^3-z=1/(1+y). Its positive root has strictly negative derivative: implicit differentiation gives
(2zy^3-1) z'=-3 z^2 y^2 -1/(1+y)^2, with denominator positive.
It goes from infinity to zero. Hence there is a unique nondegenerate saddle at z=1, giving the stated quartic. At the saddle lambda=y^3, so g(x*)=(1+exp(-x*))/sqrt(2lambda(x*)-1).

All tails are exponentially smaller than the saddle. For bounded x, the same ratio estimate gives uniform log P=epsilon^(-1) integral log lambda+O(1), including x near zero. The singular product estimate from the factorial splitting has only O(log(1/epsilon)) error there (including d=0 separately); Phi(0)=0<A. For arbitrarily large x, bound P_{d-1}<=prod_{j<d}(1+a(epsilon j))<=exp(epsilon d(d-1)+d log 2), since a(s)<=exp(2s). Also -(log(q;q)_d)<=pi^2/(6epsilon) by comparison to the integral of the decreasing positive function -log(1-exp(-s)). The full logarithm is therefore <=(-x^2/2+x log 2+pi^2/2)/epsilon+O(1), which decays quadratically for large x. The sums outside a fixed large compact are bounded by the corresponding Gaussian tail, and on the compact interval outside any neighborhood of the saddle strict maximality gives an exponential gap.

Discrete Laplace summation on spacing epsilon gives an extra sqrt(2pi/(epsilon kappa)), proving Z~C epsilon exp(A/epsilon). The same Gaussian expansion proves the canonical length limit and optional-bit frequency.

## 3. Coefficient local limit, not just radial inference

Let S be the actual mass with Boltzmann weight a_2(n) exp(-epsilon n)/Z. Its centered exponential moments at the natural scale satisfy

    E exp(v epsilon^(3/2)(S-A/epsilon^2))
      = exp(-v A/sqrt(epsilon)) Z(exp(-(epsilon-v epsilon^(3/2)))) / Z(exp(-epsilon))
      -> exp(A v^2)

for each fixed real v, directly by the radial theorem. Hence the normalized mass converges in law to N(0,2A), and its centered characteristic function converges on each fixed rescaled frequency.

To upgrade to the lattice local limit, condition on d and on the set of isolated unit gaps I along the path of indices 1,...,d-1. Under the exact gap bijection, each LONG gap j carries three independent geometric separators of parameter e^(-epsilon j) and weight j. The unit choice removes them. Given d, I has hard-core weights prod_{j in I} a(epsilon j). The optional bit is independent of I at fixed d. Each geometric factor has characteristic modulus at most exp(-c sin^2(j phi/2)) for j<=floor(c0/epsilon), uniformly: its exact squared modulus is (1-q^j)^2/((1-q^j)^2+4q^j sin^2(j phi/2)), and q^j is bounded below on that range.

Choose c0 in (0,x*/2). The radial saddle bounds the probability d<=floor(c0/epsilon) by exp(-c1/epsilon). Conditional on any d above this threshold, let N=floor(c0/epsilon); all j<=N are available interior sites. The chance a site j is short conditional on every other occupancy is either 0 (a neighbor short) or a_j/(1+a_j), uniformly <=rho<1 on this band. The same upper bound holds after conditioning on only some previous occupancies by averaging. Consequently, for arbitrary 0<=b_j<=1,

    E_I prod_{j<=N} b_j^(1[j not in I]) <= prod_{j<=N} (rho+(1-rho)b_j),

by iterated conditional expectation (each conditional expected factor is bounded by the displayed scalar). Set b_j=exp(-c sin^2(j phi/2)). Triangle inequality over I gives

    |E exp(i phi S)| <= exp(-c1/epsilon) +
                       exp(-c2 sum_{j<=N} sin^2(j phi/2)).

Long-gap separator randomness therefore controls the Fourier minor arcs even though occupied sites interact; no assumption that the hard-core state itself factorizes is needed.

For |phi|<=1/N, sum sin²>=c3 N^3 phi² directly. For 1/N<=|phi|<=pi, the geometric-sum identity as in Hadamard's independent-color proof gives sum sin²>=c4 N: the absolute value of the normalized geometric sum stays strictly below 1, by its sinc limit for 1<=N|phi|<=10 and by 1/(N sin(|phi|/2)) for larger argument. This supplies an integrable Gaussian majorant after phi=epsilon^(3/2) z, plus exponentially small minor arcs. In particular it rules out hidden secondary lattice peaks despite unit gaps.

Set epsilon=sqrt(A/n). Fourier inversion with the mass CLT and this bound now gives

    Pr(S=n) ~ epsilon^(3/2)/sqrt(4 pi A).

Multiplying by Z exp(epsilon n) and substituting epsilon proves the coefficient theorem. This closes the actual fixed-mass asymptotic, including the amplitude.

## 4. Numerical checks (not used in the proof)

Compute A with the removable endpoint singularity split log(s) and midpoint integration on 200,000 pieces, and kappa by symmetric derivative. Radial normalized Z exp(-A/epsilon)/epsilon for epsilon=.04,.02,.01,.005,.0025,.00125:
.08029957,.07964652,.07932223,.07916066,.07908001,.07903972.
The limit is .07899945; scaled variances epsilon Var(d) converge to 1/kappa=.221337....

Independently compute exact positive integer coefficients through n=4000 without Laurent activities: initialize G_0=1,U_0=0, and set G_j=q^(3j)(G_{j-1}+U_{j-1})/(1-q^j)^3, U_j=q^j G_{j-1}. Each last gap is forced long, so add (1+q^(j+1))G_j to the total. This is the positive coefficient replay:

```js
const N=4000;let G=Array(N+1).fill(0n),U=G.slice(),out=G.slice();G[0]=1n;out[0]=out[1]=1n;
for(let j=1;j*(j+1)<=N+2;j++){
 let newG=Array(N+1).fill(0n),newU=newG.slice();
 for(let n=j;n<=N;n++)newU[n]=G[n-j];
 for(let n=3*j;n<=N;n++)newG[n]=G[n-3*j]+U[n-3*j];
 for(let c=0;c<3;c++)for(let n=j;n<=N;n++)newG[n]+=newG[n-j];
 for(let n=0;n<=N;n++){out[n]+=newG[n];if(n+j+1<=N)out[n+j+1]+=newG[n]}
 G=newG;U=newU;
}
```

Ratio exact coefficient / proved asymptotic at n=100,500,1000,2000,4000: 1.000466,1.001567,1.001347,1.001071,1.000817. The loop includes every possible d since even ignoring the alternation each gap costs at least its index, but the sharper universal mass bound is d^2+ceil(3d/2), so j*(j+1)<=N+2 already covers all admissible d. No coefficient fit is used.

## Three archive transfers

* [March S67k tournament odd-cycle conflict graph hard-core gas](https://github.com/eliottcassidy2000/math/commit/234eb67ba37d5fbcbfc183cf2f89798e79bd2a17) was the original physical interpretation of weighted compatible marks. Here only path independence is at issue, but the fugacity varies with the Ferrers weight and changes the actual saddle.
* [August THM3186 exterior continuant monomer-dimer path convolution](https://github.com/eliottcassidy2000/math/commit/6f182d0c9d776e4f7df444331f9269f1703e2cb2) preserves the exact boundary and signed path data. In our positive recurrence the slowly varying ratio carries a nontrivial endpoint amplitude even after the extensive pressure is read off from a local eigenvalue.
* [Marked permutation-tower labeled partition saddle](https://github.com/eliottcassidy2000/math/commit/f08adf9271d0cdd8524051ed2906e8ae70703373) distinguishes a labeled Boltzmann saddle from a naive fixed-mass inference. Here the actual geometric separators yield the uniform minor-arc bound necessary for transferring to fixed dimension.

This is the exact enumeration of marked optimal two-read fixed banks for a given Jordan partition, not unmarked A000568 or unrestricted adaptive complexity.
