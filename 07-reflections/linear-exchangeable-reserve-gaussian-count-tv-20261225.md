# Linear exchangeable reserve: necessary and sufficient Gaussian count register

Extends [conditional exchangeable reserve-count law](https://github.com/eliottcassidy2000/each-problem/commit/51d4f9a559d6585f69758919ae2a890624a91eda), and separates reading inside a reserve from [mixing after announced count slices](https://github.com/eliottcassidy2000/each-problem/commit/3e2ecb29e64cdd1dea9ebe7a06f04bd3e428da46). All laws may be conditional on a fixed first transcript. Exchangeability is assumed, not deduced from the physical Collatz profile.

Let M_N be the count of ones in N exchangeable labels, and k_N/N→alpha in (0,1). Let D_N be worst-case total variation error from fair bits over adaptive distinct-label reads of at most k_N bits. Then

**Theorem.** If Z_N=(2M_N-N)/sqrt(N) converges in distribution to Z, then
```
lim D_N = TV(Law(sqrt(alpha) Z+sqrt(1-alpha) G), Law(G)),
```
where G is a standard normal independent of Z. In particular D_N→0 if and only if Z_N converges to the standard normal (the necessity does not require a prior tightness assumption). This identifies the exact missing *linear budget* register. Full local binomial accuracy of M_N is unnecessarily strong when alpha<1; mere exact balance or correct variance is insufficient.

## Proof

As in the cited reserve law, exchangeability yields a hypergeometric conditional count S_N for any full fixed k reads, and adaptivity cannot increase TV. The fixed count-fibers are uniform on both sides. Hence D_N=TV(S_N,Bin(k,1/2)).

Use z=(2m-N)/sqrt(N), y=(2s-k)/sqrt(k), a=k/N. At bounded |z|,|y| uniformly,
```
(sqrt(k)/2) P(S_N=s | M_N=m)
 = (1/sqrt(1-a)) phi((y-sqrt(a)z)/sqrt(1-a)) + o(1).
```
Indeed insert factorial Stirling approximations into binom(m,s)binom(N-m,k-s)/binom(N,k). The four cells are centered at k/2,(N-k)/2 etc.; each deviation is O(sqrt(N)) and each expected cell is bounded below by a positive multiple of N. The entropy Taylor expansion to second order leaves uniform O(N^-1/2) error on compact z,y and its prefactor gives exactly the expression above: the scaled conditional mean is sqrt(a) z and the scaled variance tends uniformly to 1-a. The binomial local CLT gives the analogous phi(y). Equivalently use count-grid histograms of width 2/sqrt(k), i.e. uniform filling of each count cell, which preserves TV exactly.

If Z_N⇒Z, mix the uniform local estimate on |z|<=R. The excluded law has mass tending to at most P(|Z|>=R), chosen arbitrarily small by tightness; conditional Chebyshev bounds tails of y on bounded z, since Var(y|m)=4(m/N)(1-m/N)(N-k)/(N-1)<=N/(N-1). On a compact y-interval convolution with the bounded continuous Gaussian kernel converges uniformly, using weak convergence and equicontinuity. Compact convergence plus the tail bounds gives L1 convergence of the histogram densities. This proves the formula.

Conversely, if D_N→0, then Y_N=(2S_N-k)/sqrt(k) is tight by TV and the binomial CLT. The exact mean/variance show Z_N is tight as well: if |Z_N|>R, then |E[Y_N|M_N]|>=sqrt(a)R and the probability conditionally of |Y_N|<=sqrt(a)R/2 is at most 4N/((N-1)aR²). Tightness follows by conditioning. Every weakly-convergent subsequence must have limiting law Z for which sqrt(alpha)Z+sqrt(1-alpha)G is standard normal. Divide characteristic functions by the everywhere nonzero Gaussian characteristic function to obtain phi_Z(t)=exp(-t²/2). Thus all subsequences have the same normal limit, proving necessity.

## Exact-balanced obstruction: explicit curve

If M_N=N/2, then Z=0. Write sigma=sqrt(1-alpha) and
```
c=sqrt((1-alpha)*log(1/(1-alpha))/alpha).
```
The centered N(0,sigma²) and N(0,1) densities cross at ±c, so the limiting distance is 2(Phi(c/sigma)-Phi(c)). At alpha=1/10,1/4,1/2,3/4,9/10 this is about .025488,.069491,.166064,.322674,.503283. It tends to zero as alpha→0 and one as alpha→1. The limits concern alpha fixed first. A correct variance without a Gaussian count distribution also fails: for example Z equally likely ±1 has variance one but non-Gaussian convolution, hence positive limiting TV.

Numerical replay of exact recurrence for the finite hypergeometric and binomial probabilities, with final normalization in floating point (not an exact rational certificate):
```js
function balanced(N,k){
 const m=N/2,lo=Math.max(0,k-m),hi=Math.min(k,m),mode=Math.floor(k/2);
 let h=new Float64Array(k+1),b=new Float64Array(k+1);h[mode]=b[mode]=1;
 for(let j=mode;j<hi;j++)h[j+1]=h[j]*(m-j)*(k-j)/((j+1)*(m-k+j+1));
 for(let j=mode;j>lo;j--)h[j-1]=h[j]*j*(m-k+j)/((m-j+1)*(k-j+1));
 for(let j=mode;j<k;j++)b[j+1]=b[j]*(k-j)/(j+1);
 for(let j=mode;j>0;j--)b[j-1]=b[j]*j/(k-j+1);
 let H=h.reduce((u,v)=>u+v),B=b.reduce((u,v)=>u+v);
 return h.reduce((s,v,j)=>s+Math.abs(v/H-b[j]/B),0)/2;
}
function Phi(x){let t=1/(1+.2316419*Math.abs(x));let v=1-Math.exp(-x*x/2)/Math.sqrt(2*Math.PI)*t*(.319381530+t*(-.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429)))); return x>=0?v:1-v}
function lim(a){let sig=Math.sqrt(1-a),x=Math.sqrt((1-a)*-Math.log(1-a)/a);return 2*(Phi(x/sig)-Phi(x));}
for(let a of [.1,.25,.5,.75,.9])console.log(a,balanced(200,Math.round(200*a)),balanced(2000,Math.round(2000*a)),balanced(20000,Math.round(20000*a)),lim(a));
```
At alpha=1/2 these finite TV values are .1652200,.1659785,.1660645; the Gaussian CDF approximation error is <1e-6, and no numerical estimate is needed for the theorem.

## Conditional-history version

For varying first histories, the relevant target is the *average conditional* D_N. If the conditional standardized count distributions converge weakly in probability to the normal (equivalently every subsequence has a further almost-sure weakly convergent subsequence), the deterministic theorem on those further subsequences and boundedness yields average D_N→0. Conversely average D_N→0 yields D_N→0 in probability, then an almost-sure subsequence and the deterministic necessity theorem give count-law convergence in probability. This assumes exchangeability for the same fixed linear budget fraction in every history. A small exceptional set is charged by its actual probability. No new random source is generated by conditioning.

[July coupled two-band transport](https://github.com/eliottcassidy2000/math/commit/5ab0e00944a230c2142ddd091810c37e403539a0) and [measure recursion failure](https://github.com/eliottcassidy2000/math/commit/eb64387aa1909aa8202bced79bbaa075a1d3a4a1) distinguish coupled marks from a new independent clock. The primary finite parity coordinate is [Lagarias 1985, Theorem B](https://doi.org/10.1080/00029890.1985.11971528); uniform raw parity blocks alone do not certify conditional profile exchangeability. The theorem supplies an exact test for the *inside* reserve model. The post-reserve tilt theorem addresses a different register. No pointwise Collatz descent follows.
