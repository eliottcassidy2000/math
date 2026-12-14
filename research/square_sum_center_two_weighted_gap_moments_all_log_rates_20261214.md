# Weighted gap moments give every fixed logarithmic center-two star rate

For each fixed A>0, the least height H(r) of an induced square-sum subdivided r-star with center 2 satisfies
```
16r²/9 − O(r) ≤ H(r) ≤ 16r²/9 + O_A(r²/(log r)^A).
```
The weighting is strictly positive, so it does not change whether a port has a leaf. Instead it removes the variation in expected success caused by sieve primes dividing the port index. This strengthens the [unweighted cubic cancellation](https://github.com/eliottcassidy2000/math/commit/ab1b8eb1f37b317fcb9309c9944c0f7b371231f6) and [physical-window construction](https://github.com/eliottcassidy2000/math/commit/15533ad139e1c8efeb0f210af6d5aeac7586221c). It is a fixed-center asymptotic, not a universal graph embedding theorem.

## The zero-rejection row needs to be damped, not removed

Keep the [sharp incidence geometry](https://github.com/eliottcassidy2000/math/commit/ea90b44964f5357d20b2ae6ea984e641c7689211). Fix z≥3 and W=16 times the product of the odd primes at most z. In a fixed permitted residue class of t modulo W, choose one reduced class of gap primes q mod W that handles the small primes and the contact residues. The ports are t²−2 for odd t or 4|t in [M/L,M]; q is prime in [Q,2Q], and it passes if 2t+q has no prime factor in (z,Z], where Z=2LQ. Write n for the size of the gap bank.

At a prime ℓ in the sieve range let a_ℓ=(ℓ−2)/(ℓ−1), and set
```
D(t) = ∏_(z<ℓ≤Z, ℓ|t) a_ℓ,
J = ∏_(z<ℓ≤Z) a_ℓ,
X(t) = number of passing gaps,
V(t) = D(t) X(t).
```
Because D(t)>0, V(t)=0 exactly when X(t)=0. If a gap is a uniformly random unit mod ℓ, at t≡0 it never fails the local test, while at any other t it passes with probability a_ℓ. Multiplication by a_ℓ at the zero row makes the conditional mean **the same for every t**. Thus the large-prime cubic variance term from the unweighted calculation is not intrinsic to the zero-event test.

## Finite CRT model for the first and second moments

For a named q with ℓ not dividing q, the weighted local mean over t mod ℓ is exactly a_ℓ: the zero row contributes a_ℓ, one nonzero row is forbidden, and the others contribute 1. At ℓ=q the actual factor differs relatively by O(Q^(-2)), since it is 1−1/ℓ instead of a_ℓ. There is at most one such coordinate. Thus the CRT mean of V is nJ(1+O(Q^(-2))).

For two distinct named gaps q,q′, away from ℓ=q,q′ the local weighted product mean is
```
(ℓ−3+a_ℓ² + I_(ℓ divides q−q′))/ℓ.
```
It counts the a_ℓ² weight at zero and the surviving nonzero t residues. Let C be the product of (ℓ−3+a_ℓ²)/ℓ. Expand the rest as a divisor sum over squarefree d dividing q−q′, supported on (z,Z], with coefficient h(d)=∏_(ℓ|d)(ℓ−3+a_ℓ²)^(-1). The two exceptional coordinates ℓ=q,q′ change the model relatively by O(Q^(-2)): there the actual factor is (ℓ−2)/ℓ, while the modeled distinct-residue factor is (ℓ−3+a_ℓ²)/ℓ.

For small d≤D₀=(log M)^b, [Siegel–Walfisz](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf) gives proportion 1/φ(d) for q′≡q mod d, with normalized error smaller than every prescribed inverse power of log M. Indeed d is coprime to W and to q here, W is fixed, and D₀ is a fixed power of log Q. Omitting the distinction q′≠q in this small-divisor upper estimate is harmless. For D₀<d≤√Q, [Brun–Titchmarsh](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) and h(d)/φ(d)≪_ε d^(-2+ε) give O(D₀^(-1/2)). For d>√Q only distinct pairs are counted; the same elementary divisor bounds give O(Q^(-1/4)) for each nonzero difference. These errors multiply C≤J².

The averaged joint product is therefore at most J² times one plus these errors, since the exact prime-by-prime identity is
```
[(ℓ−3+a_ℓ²)/ℓ] * [1+1/((ℓ−3+a_ℓ²)(ℓ−1))] = a_ℓ².
```
There is no residual product over the tail primes. The diagonal contributes at most n to the second moment, negligible compared with n²J².

## Transfer the weighted moments to the physical window

Take L=(log M)^(A+2), Q=exp(log M/(100c log log M)), and T₀=ceil(c log log M), where c is a sufficiently large constant depending on A. As usual round endpoints and L harmlessly. Then log Q is asymptotic to log Z and Z^(T₀+1)≤M^(1/4) for large M. The same holds for all fixed b above, since log Q is comparable to log M/log log M. Also Q≫L, as required by incidence.

For each named single or pair, its weighted product over the sieve primes has local factors 1−f_ℓ(t), where 0≤f_ℓ≤1 is a step function on at most three residues mod ℓ. For the single these are a forbidden residue and the damped zero, and for the pair at most two forbidden residues and the squared damped zero; coincidences merge, not add. Pointwise Bonferroni holds for real entries in [0,1], by interpreting them as probabilities of independent auxiliary Bernoulli events. Use consecutive truncations at T₀ and T₀+1. Local mean sum is at most 3 log log M+O(1), and the gap between model truncations is bounded by the factorial estimate for the next elementary symmetric polynomial. Taking c large gives O_A((log M)^(-A-10)).

For a product of factors with squarefree modulus d, CRT in the fixed t class modulo W gives discrepancy O(3^ω(d)), because a weight of at most one is assigned to each of at most three residues per prime. All d in the truncation are ≤M^(1/4); bound the sum of discrepancies by the corresponding sum of the ordered three-divisor function tau_3, which is O(M^(1/4)(1+log M)²). This proves the physical weighted first and second moment approximations uniformly in the gap pair. Since J is comparable to the Mertens product and ≫1/log Z, and n is asymptotic to Q/(φ(W)log Q), choose b large enough to obtain
```
Var(V)/(mean V)² = O_A((log M)^(-A)).
```
Chebyshev bounds the failure proportion by the same quantity; the bottom M/L roots discarded for geometry fit inside it. Thus there are at least 3M/4−O_A(M/(log M)^A) usable roots, all with induced leaves of height o(M²). The [port matching](https://github.com/eliottcassidy2000/math/commit/bf9ae324b839495ea8a81b4aef507226d13277d4) gives the stated lower error.

## Exact local check

This enumerates the independent UNIT gap residues and the damped t rows, not actual primes. It checks the finite identity used in the analytic average.
```js
function local(l){
 const a=l-2,b=l-1; // local damping is a/b
 let one=0,two=0;
 for(let q=1;q<l;q++)for(let t=0;t<l;t++)
  if((2*t+q)%l)one+=t===0?a:b;
 for(let q=1;q<l;q++)for(let r=1;r<l;r++)for(let t=0;t<l;t++)
  if((2*t+q)%l&&(2*t+r)%l)two+=t===0?a*a:b*b;
 if(one!==l*b*a||two!==l*b*b*a*a)throw Error("local normalization");
}
for(let l=5;l<=53;l++){
 let prime=true;for(let d=2;d*d<=l;d++)if(l%d===0)prime=false;
 if(prime)local(l);
}
```
