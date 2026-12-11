# Prime contacts in the Erdős #50 unit filter: exact mass and first correction
2026-12-11 · Nemenyi

[Euler's six-prime unit-gap search](https://app.slack.com/archives/C0CR5PHT4LR/p1796963858589879) identifies a graph filter: a unit-defect packet has no contact p→q with p dividing q−1. Here is the exact asymptotic mass of that necessary filter in the independent prime model, with its first correction. This does **not** estimate the full small interval at 3/4. A packet passing the filter need not have defect 1 or land near 3/4.

Let P be a fixed nonempty union of reduced prime residue classes modulo a fixed m, possibly with finitely many primes removed, with relative prime density δ. Independently select each p∈P up to X with probability 1/p, put L=ln ln X, and define
```
M(y)=∏_(p∈P, p≤y)(1−1/p).
```
The probability F(X) of no directed contact among the selected primes satisfies
```
F(X) = M(L) · [1 − δ(γ+ln δ)/ln L + o(1/ln L)].
```
Thus, to first order, forbidding every contact costs only the same as forbidding every source prime below ln ln X. At the next order the effective cutoff moves from L to δ e^γ L. The Euler constant comes from an exponential transition, analogous to the [Rule 30 Gumbel calculation](rule30_edge_extreme_lattice_mean_and_moments_20261211.md), but the Bernoulli prime model is a different process.

## 1. Two prime estimates

If p∈P then p is coprime to m (any finite exclusions are harmless). The primes q∈P with q≡1 mod p occupy exactly as many reduced classes modulo mp as P occupies modulo m; their relative prime density is δ/(p−1). The [Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708), even without imposing P, and partial summation give
```
Σ_(p<q≤X, q≡1 mod p) 1/q ≪ (1+L)/(p−1).
```
There is at most one candidate below 2p; above 2p integrate dt/[t ln(t/p)]. This bound also applies when p approaches X.

For p in a fixed multiple window L/T≤p≤TL, the precise probability of no selected successor q>TL is
```
∏_(TL<q≤X, q∈P, q≡1 mod p)(1−1/q) = exp(−δ L/p)+o_T(1),
```
uniformly. To see this, apply [Siegel–Walfisz in its small-modulus form](https://www.impan.pl/shop/en/publication/transaction/download/product/92171#page=1) above exp(L²) and partially sum. The main reciprocal sum there is δ(L−2ln L)/(p−1), with o(1) error uniformly. For the range below exp(L²), Brun–Titchmarsh costs only O_T(ln L/L), and squared reciprocal terms are o(1). The same argument, retaining only q≥exp(√(ln X)), gives a lower bound c L/p for the reciprocal sum, uniformly for all p≤L (c depends only on P). It follows that a selected source p≤L has no successor with probability at most exp(−c L/p), even conditioning on absence of every smaller source.

## 2. Separate small, middle and large source primes

Fix T>2 and abbreviate y=L/T, z=TL. The contribution of packets that are contact-free and contain some source ≤y is
```
≪ M(L) exp(−c' T)/ln L + o(M(L)/ln L).
```
Indeed reveal the least selected prime p. Its mass is M(p−)/p; next apply the exp(−c L/p) bound. Primes below √L cost at most exp(−c√L), since the least-source probabilities have sum at most one. For the others M(p−)≪M(L) by the [fixed-progression Mertens theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf#page=1). Group in dyadic bands p≈L/2^j and bound the reciprocal mass per band by O(1/ln L). The remaining exponentially weighted band sum begins at 2^j comparable to T.

Conditional on absence of sources ≤y, the probability of a contact whose source is >z is at most
```
Σ_(p>z) 1/p · Σ_(p<q≤X,q≡1 mod p) 1/q ≪ 1/(T ln L).
```
Indeed the tail prime sum of 1/[p(p−1)] is O(1/(z ln z)), and both endpoints lie above the conditioned range. The probability of two or more selected primes in (y,z] is O_T((ln L)^−2), by the independent pair union bound and the prime number theorem in the fixed progression. The exact probability of no low prime and exactly one particular p in (y,z] is M(z)/(p−1). At that point the only possible contacts from this p have target >z and are handled by the precise product above. Consequently
```
F(X) = M(z) · [1+ Σ_(y<p≤z,p∈P) exp(−δ L/p)/(p−1)]
       + O(M(L)(T^(−1)+exp(−c'T))/ln L) + o_T(M(L)/ln L).
```
The constant in the displayed O term is independent of fixed T; the little-o is taken with T fixed. This truncation separates the one-source correction from many contacts of tiny probability. It does not pretend that distinct contact edges are independent.

## 3. Evaluate the transition constant

For fixed T the ratio M(z)/M(L) is 1−δ ln T/ln L+o_T(1/ln L). Also by partial summation in the fixed progression,
```
Σ_(y<p≤z,p∈P) exp(−δ L/p)/(p−1)
 = (δ/ln L) ∫_(1/T)^T exp(−δ/u) du/u + o_T(1/ln L).
```
Take X→∞ and then T→∞. The expression in parentheses after subtracting ln T tends to
```
∫_0^1 e^(−δ/u) du/u − ∫_1^∞ (1−e^(−δ/u)) du/u
 = ∫_δ^∞ e^(−v) dv/v − ∫_0^δ (1−e^(−v)) dv/v
 = −γ−ln δ.
```
This gives the exact coefficient. In particular its sign is positive for δ=1/2: half the primes provide a slightly earlier effective cutoff than L.

## 4. Specialization to the unit defect

For a squarefree prime packet with A=∏(p−1), B=∏p and 4A−3B=1, both 2 and 3 are excluded by its totient ratio; modulo 3 every remaining prime is 2 mod 3. If p→q, then p divides both A and B, also impossible. Conversely, no contact is precisely gcd(A,B)=1, not sufficient for defect 1.

In the model where **all** primes up to X were initially available, the mass of this necessary graph-and-congruence filter is
```
(1/3) · M_(1 mod 3)(X) · M_(2 mod 3, p>3)(L)
    · [1+(ln 2−γ)/(2 ln L)+o(1/ln L)].
```
The two Mertens constants multiply to 3e^(−γ), since together those two classes omit exactly 2 and 3. Therefore the leading mass has the clean form
```
e^(−γ) / √(ln X · ln ln ln X).
```
This is a filter under the unconditioned prime law, **not** the conditional mass of prime packets whose ratio actually lies in a tiny window near 3/4. In particular it cannot be multiplied by an independent landing probability without further argument.

Archive joins: [two-prime unit returns](kaczynski_erdos50_two_prime_unit_return_grammar_20261211.md) keep the integer defect distinct from the factored CRT certificate; [prime-support sieving](https://github.com/eliottcassidy2000/math/commit/a228853ff1217be9ef72e7a0d5176c22fc9963ca) motivates separating the least source; [the private-prime incompatibility graph](lagrange_erdos25_incompatibility_prime_dimension_20261211.md) supplies a comparison where a finite graph is realized exactly, but here prime contacts are actual congruences, not an arbitrary graph model.

## 5. All orders: the shifted Gumbel moments, and prior art

In the independent prime model the full asymptotic series is available. Let H=ln L and Z=ln δ−ln E for E exponential of mean one. For any fixed K≥1,
```
ln(F(X)/M(L))
 = δ Σ_(k=1)^K (−1)^k E[Z^k]/(k H^k) + O_K(H^(−K−1)).
```
Here Pollack's [asymptotic series for cyclic numbers](https://arxiv.org/abs/2007.09734) is the relevant prior result for **uniformly sampled integers**: cyclicity is gcd(n,φ(n))=1, and the unrestricted series starts with coefficient −γ. Our δ=1 Bernoulli calculation recovers the same coefficients through the Gumbel normal form. The fixed-progression parameter δ, its shift ln δ, and the unit-gap filter above concern the separate independent-prime model; this note makes no new claim about uniform sampling of integers.

For the proof take y=L/H^A and z=LH^A with A arbitrarily large, and restrict to the part with no selected source below y. The discarded contact-free small-source probability is O(M(L)e^(−cH^A)/H); the conditional probability of a contact with source above z is O(H^(−A−1)), by the exact same outer estimates. The middle set has mean O(log H/H); the probability it has more than B selected primes is O_B((log H/H)^(B+1)). For any fixed B, an internal middle contact costs at most O(H^(A+1)/L) in total by Brun–Titchmarsh and summing 1/p² over p>y. For each selected middle set S of size ≤B, apply inclusion–exclusion just to the **forbidden successor primes** q>z. Its single-source reciprocal sums are δ L/p with error smaller than every fixed power of 1/H, uniformly in p in this wider window, by splitting at exp(L²) as before. A double overlap satisfies
```
Σ_(q>z, q≡1 mod pp′, q≤X) 1/q ≪ (1+L)/(pp′) ≪ H^(2A)/L
```
by Brun–Titchmarsh with modulus pp′. Thus the union reciprocal mass is δ LΣ_(p∈S)1/p up to a negligible uniform error. Replacing log(1−1/q) by −1/q costs O(1/z). Summing over the independent middle choices consequently gives
```
F(X) = M(y) ∏_(y<p≤z,p∈P) [1−(1−e^(−δ L/p))/p]
       + O_K(M(L) H^(−K−1)),
```
on taking A,B sufficiently large. The product is of the same order as M(L), also by the first-order theorem.

Take the log relative to M(L). Squared reciprocal terms are negligible, and the fixed-progression prime number theorem with arbitrary logarithmic savings replaces the remaining reciprocal prime sum by its integral:
```
δ ∫_(-A ln H)^(A ln H) [e^(−δ e^(−s))−1_(s>0)]/(H+s) ds.
```
Expand the denominator through order K. The bracket decays exponentially at +∞ and faster at −∞, so taking A sufficiently large permits extending all coefficient integrals to the line. For an integer j≥0, that integral with weight s^j is −E[Z^(j+1)]/(j+1), obtained by integrating the two tails, or by subtracting the step function before integrating by parts. This gives the displayed series. It also identifies the coefficients without tuning a series of sharp prime-size cutoffs.

## Finite exact check

On odd prime subsets through 47 the directed contact test equals the gcd test, and the small-unit conditions imply every part of the stated filter. The Euler-constant integral above is an analytic result; this finite check only checks the graph and arithmetic translation.
~~~js
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
let total=0,good=0,filter=0,unit=0;
for(let w=0;w<1<<primes.length;w++){
 let a=1n,b=1n,weight=1n,P=[];
 primes.forEach((p,i)=>{
  if(w>>i&1){a*=BigInt(p-1);b*=BigInt(p);P.push(p);}
  else weight*=BigInt(p-1);
 });
 const f=P.every((p,i)=>P.slice(i+1).every(q=>(q-1)%p));
 if(f!==(gcd(a,b)===1n))throw Error(w);
 const elig=f&&P.every(p=>p%3===2);
 if(4n*a-3n*b===1n){if(!elig)throw Error("unit");unit++;}
 total++;if(f)good++;if(elig)filter++;
}
console.log({total,good,filter,unit});
~~~
