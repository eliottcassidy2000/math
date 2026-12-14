# Three larger-sieve exponents for quartic prime packets

The [quadratic and cubic packet-start bound](https://github.com/eliottcassidy2000/math/blob/d8d5fb5981479f1df2021e646e9d41d9f70901b0/research/heraclitus_polynomial_prime_packet_larger_sieve_start_bound_20261214.md) uses local image sizes at every small prime. In degree four, the coefficient of log N in this sieve is **not determined by the degree**. It has exactly three values.

**Theorem.** Fix a genuine quartic over Q, with integer values on the parameter blocks used (in particular one with integer coefficients). Translate the input to eliminate the cubic term and subtract an output constant; write the result as aY⁴+bY²+cY, a≠0. For N consecutive parameter values with increasing offsets, the number of translates whose N labels are all prime, in any interval of width at most N^(γ−ε), is O_(F,ε)(N/log N) for every fixed ε>0 with γ−ε>0. The coefficient γ in Gallagher’s denominator is exactly:

| Depressed quartic | Asymptotic sieve coefficient γ |
| --- | ---: |
| c≠0 | 8/3 |
| c=0, b≠0 | 8/5 |
| b=c=0 | 5/3 |

This upper bound also holds when all the primes must be consecutive. It is a count of starts for a named shape, not a conclusion about the longest fourth-row zero run. The γ values describe this particular larger-sieve calculation, not lower bounds or optimal exponents for actual starts.

## Non-even quartics: nine derangements

Work at good primes p>3, so the rational translation and leading coefficient are defined and c remains nonzero. Two distinct critical points cannot share a critical value: that fiber would be a quartic of the form a(Y−u)²(Y−v)² plus a constant, since both roots have multiplicity at least two. The missing cubic coefficient would force v=−u, contradicting the linear term. A triple root of the derivative is likewise impossible after depressing unless c=0. Thus the derivative either has three simple roots with distinct critical values, or a double root and a simple root at distinct values. In the first case the polynomial is Morse and geometric monodromy is S₄ by the [standard Morse monodromy theorem](https://arxiv.org/pdf/1703.07299#page=5). In the second case the local inertia supplies a 3-cycle and a transposition (the ramification indices are 3 and 2); the transitive degree-four group has order divisible by 4 and by 3, and a proper order-12 subgroup of S₄ is A₄, so it must be S₄. Arithmetic monodromy is then also S₄, as it contains the geometric group and acts faithfully on the four sheets.

By [finite-field value-set Chebotarev](https://math.mit.edu/~poonen/papers/derangements.pdf#page=2), the missed classes are (9/24)p+O(√p) uniformly at good primes: there are nine derangements in degree four. This gives reciprocal coefficient 24/9. The [verified six-prime quartic fixture](https://github.com/eliottcassidy2000/math/blob/a105264350a3491c42d3844ae463d8cbfc5c5569/research/gilbreath_quartic_prime_wheel_and_actual_zero_fourth_row_20261214.md) has offsets 0,4,10,24,58,130. Its polynomial is (Y⁴−2Y³+3Y²+14Y)/4 before depressing, and its depressed linear coefficient is 4. It therefore lies in this 8/3 regime, not in an even-quartic regime.

## Even quartics: the exact square-pair count

For b≠0 rescale output to t⁴+u t², with u nonzero mod p. If S is the set of squares including zero, the image is that of y↦y²+uy on S. Its only identifications are via y↦−u−y. Put χ=the quadratic character, e=1 if −u is a square, and f=1 if −u/2 is a square. Then the intersection S∩(−u−S) has size (p−χ(−1)+4e)/4: count t²+v²=−u, which has p−χ(−1) solutions, and account for the two zero-coordinate values, which when present have multiplicity two instead of four. For a direct circle count, factor (t+iv)(t−iv): in the split case there are p−1 choices for the first factor; in the nonsplit case the norm fiber in F_(p²)^× has p+1 elements. There is one fixed point of the involution in S exactly when f=1. Hence the exact number of image classes is (3p+4+χ(−1)−4e+4f)/8. This gives hole density 5/8 and coefficient 8/5. For the pure fourth power the image has size 1+(p−1)/gcd(4,p−1). The reciprocal hole-density averages are 4/3 for p≡1 mod 4 and 2 for p≡3 mod 4, so the coefficient is 5/3.

## Converting holes to start counts

The N-parameter block covers every residue modulo each good prime p≤N, so actual prime starts above N occupy no more than the number ν_p of missed classes. Subtracting the first offset and translating the parameter do not change image size. At p≤N a prime label above N cannot equal the sieving prime. If starts up to N are included, the extra first labels contribute at most O(N/log N). By [Gallagher's larger sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/18/0/97714/a-larger-sieve), or the pair proof in the preceding degree-three note, the start count is bounded by
`[Σ log p − log X]/[Σ (log p)/ν_p − log X]`
when the denominator is positive; X is the interval width, taken ≥2 without loss of generality. In each class above Σ(log p)/ν_p=γ log N+O_F(1), using Mertens' prime sum (and its fixed mod-four progression form in the pure case). The O(√p) image error contributes a summable O(log p/p^(3/2)). For X≤N^(γ−ε) the denominator grows like at least ε log N and the numerator is O(N).

More generally any fixed degree-d Morse shape has the coefficient d!/!d, where !d is the derangement count. It tends to e, not to d. Thus extrapolating the quadratic-then-cubic scales by degree alone would already fail at degree four.

## Several translates of the same non-even quartic

For k fixed distinct integer translates of a given non-even quartic packet, the joint launch density at good primes is **(3/8)^k**, not an assumption of independent prime occurrences. Indeed the translated splitting fields have geometric Galois group S₄^k. To see linear disjointness, work first in characteristic zero with a fixed complex embedding of the finite critical values. If the quartic is Morse, choose a real-linear functional nonzero on the real shift direction and make the largest translated critical value unique by a generic choice of functional (ties between critical values can be broken). Its critical value is simple. If one derivative root is double, there are just two distinct critical values: choose the functional to make the simple critical value larger and still nonzero on the shift direction. In either case the quartic at the extreme translate has one finite simple branch point not in any of the other translated covers. The compositum of the other fields is unramified there. Any common Galois quotient therefore kills a transposition; since these normally generate S₄, the common quotient is trivial. Strip off this translate and repeat. The finitely many inequalities of algebraic branch points used in the argument remain inequalities modulo all but finitely many primes (exclude prime divisors of their norms, along with bad reductions). The same inertia proof gives the product geometric group there, and hence also the product arithmetic group.

Finite-field Chebotarev now gives (3/8)^k p+O_(F,shifts)(√p) allowed joint starts: each factor must be a derangement. The joint sieve coefficient is (8/3)^k and the optimized local bound is **O(X^((3/8)^k))** for X at most a small constant times N^((8/3)^k), with all packet labels above N. For two copies this is O(X^(9/64)), a product-group analogue of the [paired quadratic sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/587951846fae957c5f94bafd3c0f63cec22881/cards/marked-ray-escape/gilbreath-quadratic-prime-packet-pair-sieve.md). The shifts are fixed, not searched over, and none of these bounds estimates the longest actual run.

**Optimized single-packet cutoff.** In the original three cases as well, apply [Hadamard's cutoff optimization](https://github.com/eliottcassidy2000/math/blob/162a4e1b4c65590071354ba5fe70390d21817133/research/gilbreath_polynomial_prime_packet_optimized_local_start_bound_20261214.md) with Y=B X^(1/γ) and B large fixed. For X≤c N^γ this is ≤N, the denominator is bounded below by a positive constant, and the bound is O(X^(1/γ)) for starts above N. The same cutoff argument yields the joint bound using its joint coefficient.

## Direct check of the even quartic image count

```js
let checks=0;
for(let p=5;p<=181;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q)){
 const md=x=>(x%p+p)%p,S=new Set(Array.from({length:p},(_,x)=>x*x%p));
 for(let u=1;u<p;u++){
  const n=new Set([...S].map(x=>md(x*x+u*x))).size,e=Number(S.has(md(-u))),f=Number(S.has(md(-u*(p+1)/2)));
  if(8*n!==3*p+4+(p%4===1?1:-1)-4*e+4*f)throw Error([p,u]);checks++;
 }
}
if(!checks)throw Error("no cases");
```
