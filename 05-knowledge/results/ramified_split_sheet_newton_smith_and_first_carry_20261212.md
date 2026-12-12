# Higher-order split seams: exact Newton digits and the first precision carry

**Proved for the marked split character observer.** This extends the [elementary abelian Walsh calculation](https://github.com/eliottcassidy2000/math/commit/1801b0f25defe437e0f040f301f8648ddf92d08b). Do not conflate it with rational cyclotomic factors on the integral cyclic order, or with trace-word probes on arbitrary binary boards.

Let G=∏ C_(p^{a_i}), let A=max a_i, let O=ℤ_p[ζ_(p^A)] and π=ζ_(p^A)−1. Put g_i for the chosen cyclic generator, θ_i=p^(A−a_i), and ζ_i=ζ_(p^A)^θ_i. The observer sends O[G] to O^{|G|} by evaluating every individual character, then reduces all outputs modulo π^k. Write K for its hidden kernel at that precision.

## Exact Smith digits at every precision and for unequal orders

Define

    w(b)=∑_(j=1)^b p^v_p(j)
        = b + ∑_(h≥1)(p^h−p^(h−1)) floor(b/p^h).
    W(α)=∑_i θ_i w(α_i),     0≤α_i<p^{a_i}.

The full split evaluation has Smith valuations W(α), multiplicity included. Thus each nonempty fiber at precision π^k has p^(∑_α min(k,W(α))) elements.

**Proof.** Use the monic Newton polynomials N_b(g_i)=∏_(0≤u<b)(g_i−ζ_i^u). At evaluation row j<b the value vanishes. For j≥b its valuation is θ_i∑_(u=0)^(b−1) p^v_p(j−u), because the distance between two roots has precisely that valuation. Any interval of b consecutive positive integers contains at least floor(b/p^h) multiples of p^h, with equality for every h in the initial interval [1,b]. Therefore all evaluations of N_b are divisible by π^(θ_i w(b)), and the diagonal one is a unit after division. The divided evaluation matrix is lower triangular unimodular. Tensor across the factors. This gives the Smith basis constructively, not just the determinant. The lost digits are measured over the residue field F_p.

## Equal-order factors: all hidden powers at shallow precision

Now suppose a_i=A for every i, and set t_i=g_i−1. For s≥0 let F_s be the O-span of the monomials t^α with coefficients of valuation at least max(0,s−|α|). For 1≤k≤p, the split observer has precisely F_k as its hidden lattice before reduction. Consequently for every j,

    K^j = (F_(jk)+π^k O[G]) / π^k O[G],
    nilpotence index of K = 1+ceil(d(p^A−1)/k)

for d factors of positive exponent. (The zero ideal has index one.)

The Newton-to-t basis change preserves the ordinary weighted filtration: the coefficient of t^c in N_b is divisible by π^(b−c) and the change is unitriangular. If any α_i≥p, both W(α) and |α| already exceed or equal k; otherwise W(α)=|α|. Hence Newton and ordinary weighted coordinates give the same criterion through k=p. The relation (1+t_i)^(p^A)=1 preserves weight: for 1≤b<p^A the valuation of binom(p^A,b) is (A−v_p(b))φ(p^A), and adding b is at least p^A (check the case A−v_p(b)=1 separately). Thus multiplication respects F. Conversely a monomial of weight ≥jk factors into j monomials of weight ≥k by distributing its t factors and then its π factors. No reduction is needed for that factorization. This proves the exact power formula.

## The first extra hidden coordinate: k=p+1

If A≥2, the first difference from ordinary weighted degree occurs exactly at precision π^(p+1). The hidden lattice is

    F_(p+1) + ∑_i O·N_p(g_i).

Its quotient by F_(p+1) has exactly d new F_p digits. Indeed among indices with |α|≤p the only violations of W(α)=|α| are the d vectors p e_i; for each, W=2p−1≥p+1 and all other indices behave as before at this precision. An explicit extra hidden element is ∏_(u=0)^(p−1)(g_i−ζ_i^u), whose leading t-degree is p but whose character values all vanish at π^(p+1). This specifies the first carry correction; it does not assert an ordinary-degree power rule at deeper precision.

**Four-port caution.** For split C4 over ℤ₂[i], π=i−1 and modulus 2 is equivalent to π². Here both t² and πt are hidden, but their product πt³ is nonzero mod 2 in the marked group ring. This does not contradict square-zero for the [rational cyclotomic observer](https://github.com/eliottcassidy2000/math/commit/60fb4ee7063a646fb3ee80391db58f2dde2be22f): we changed the coefficient lattice and kept individual split evaluations. The arithmetic question must specify the observer before transporting the overlap.

## Exact replay

Checks the divisibility and sharp diagonal of the Newton evaluation on 5,490 combinations of row and column at several primes and orders.

```js
let checks=0;
for(const [p,a] of [[2,2],[2,3],[2,5],[3,2],[3,4],[5,2],[7,2]]){
 const n=p**a;
 const val=t=>{let z=1;while(t%p===0){t/=p;z*=p;}return z;};
 const w=b=>{let r=b;for(let k=1;p**k<=b;k++)r+=(p**k-p**(k-1))*Math.floor(b/(p**k));return r;};
 for(let b=0;b<n;b++)for(let j=b;j<n;j++){
  let s=0;for(let i=0;i<b;i++)s+=val(j-i);
  if(s<w(b)|| (j===b&&s!==w(b)))throw Error([p,a,b,j,s]);
  checks++;
 }
}
console.log(checks);
```
