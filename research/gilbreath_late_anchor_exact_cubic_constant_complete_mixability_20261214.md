# Exact cubic-scale constant for the all-factor late anchor bank

This closes the [late-bank cubic bracket](https://github.com/eliottcassidy2000/abstract-structures/blob/4215136c6d086e2ae33f456c2755465621c95a26/cards/marked-ray-escape/gilbreath-late-anchor-weighted-cubic-bracket.md). Let P be the anchor cap, x=P^(1/3), and m the eligible primes up to the square-root threshold for a late corridor of width o(log P), excluding a fixed small wheel. An anchor lies strictly below P and has to cover factors, not distinguish incidence words. As P→∞ the optimum is

    m/2 − (γ+o(1)) π(x),
    γ = (t+2t^(-2))/6 = 0.4207171862…,

where t=e^a and a is the unique positive root of (1−a)e^(3a)=1+2a. This **does not** apply to the universal distinct-incidence bank when an anchor can coincide with a target.

## The clipped dual

Put s=t^(-2) and L=t+2s. For a normalized prime v=p/x give weight w(v)=1/3+clip(log v,−2a,a)/(6a). Its range is [0,1/2]. Any feasible triple has sum of its normalized logs <0. If one is clipped at −2a, the two other clipped logs are each at most a; if none is clipped there, clipping high values only lowers their sum. Thus the total triple weight is at most 1, and likewise pair or singleton weight. Bins with at least four factors contribute a negligible correction: each contains a distinct prime ≤P^(1/4), and each has at most O(log P) factors; even the crude O(P^(1/4) log P) weight is o(π(x)).

By the prime number theorem, the total prime weight is m/2−π(x) times the integral of 1/2−w on [0,t], up to o(π(x)). The integral is (t−s)/(6a)=L/6, using the root equation. This gives the lower bound on the number of anchors.

## A coupling that attains the same dual

First work in continuous normalized prime size v. We will group every size in [0,L] into triples with product at most one, in the sense of a coupling with uniform marginals on each piece.

**Outer sizes.** Combine the lowest interval [0,s] with the highest [t,L]. Take a small size s−u and two high sizes t+2u, for u∈[0,s]. Each coordinate supplies the required population: there are twice as many high sizes as low. The product (s−u)(t+2u)^2 is at most its value 1 at u=0, since its derivative has the sign of 4s−t−6u and t³>4. Equal high coordinates in this continuous description mean two distinct consecutive ranks in the prime discretization.

**Middle sizes.** Uniform v in [s,t] gives U=log v with increasing density e^u/(t−s) on [−2a,a]. Its mean is zero by the root equation. The upper admissible mean for three-fold complete mixability on this interval is a−(3a)/3=0, so the distribution is exactly at the boundary. [Wang and Wang, Corollary 2.9](https://sas.uwaterloo.ca/~wang/papers/2011Wang-Wang-JMVA.pdf#page=13) yields a coupling of three copies of U with sum zero. Their factors therefore have product one.

**Real distinct primes and a strict cap.** Scale the whole normalized size construction by 1−ε. The prime number theorem gives uniform size density at this fixed scale; the outer ranks can be paired directly with the fixed product slack. For the middle, partition its log interval into finitely many bins of width η<−log(1−ε). Use the probabilities of the finite triple-bin types furnished by the coupling. After dropping an arbitrarily small fraction and rounding each type count down, every bin has enough distinct primes by the prime number theorem. Every chosen triple has product less than P: the 3η rounding error is smaller than the 3log(1−ε) savings in the exponent. Remaining primes pair below P (reserve at most one singleton for a prime above √P). Finally let the dropped fraction and ε tend to zero after P→∞. There are (L/3−o(1))π(x) triples; each saves half an anchor against pairing. This matches the clipped dual exactly.

For uniqueness of a>0, write f(a)=(1−a)e^(3a)−1−2a. Its second derivative has the sign of 1−3a, and f(0)=f'(0)=0; f first rises then falls through zero once. Also f(log(4)/3)=3−2log(4)>0, so t³>4 as needed.

This settles only the second-order constant for the all-factor pre-corridor bank. It neither determines the optimal distinct-incidence bank nor locates a hot address in the actual Gilbreath fold.

```js
const f=a=>(1-a)*Math.exp(3*a)-(1+2*a);
let l=0.5,r=0.99;for(let i=0;i<60;i++){let m=(l+r)/2;if(f(m)>0)l=m;else r=m;}
const a=(l+r)/2,t=Math.exp(a),s=t**-2,L=t+2*s;
if(!(t**3>4&&Math.abs((a-1)*t+(2*a+1)*s)<1e-12))throw Error("root");
for(let j=0;j<=10000;j++){let u=s*j/10000;if((s-u)*(t+2*u)**2>1+1e-12)throw Error("tail");}
console.log({a,t,s,L,saving:L/6});
```
