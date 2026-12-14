# Rule 90: two independent clocks, a first carry, and the prime-to-7p obstruction

**Scope.** Exact for the recurring part of the *periodic binary model*. Actual consecutive prime gaps have a one-sided boundary and an integer absolute value; neither general Gilbreath descent nor a tournament realization of `7p` nor a shtuka over Spec Z follows. This extends the [curried Pascal boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) and follows the [Chan–Pak recurrence and prime/7p archive](https://github.com/eliottcassidy2000/math/blob/7a4c509d672e18099b88046ac0dea2b4dbbf58b0/05-knowledge/results/kps_s26_exact_pair_returns_20261113/HISTORY_TANGENTS.md).

## 1. What enters from the primes

For odd consecutive primes start with half gaps g_i=(p_(i+1)-p_i)/2. The binary row is the difference of neighboring marks (p_i-1)/2 mod 2; the entire subsequent absolute-difference triangle reduces exactly to (1+S)^t applied to that row, choosing the indexing direction of the shift S accordingly. This is the staggered-coordinate Rule 90 stencil. In particular p mod 4, not merely p mod 2, is the first live prime color. Periodizing a finite block here is a model, not periodicity of consecutive primes. The statement of Gilbreath already fixes the leading parity by the initial prime 2, so the missing work is genuinely about integer height, not that parity.

## 2. Periodic recurrence and the two-clock theorem

Let N=e n, e=2^a, n odd. In the group algebra F2[X]/(X^N-1), the factors (X+1)^e and Q_n(X)^e, Q_n=(X^n-1)/(X+1), are coprime. The recurring (invertible time-update) component is
```
R_(n,e) = F2[X]/(Q_n^e),    S = X,    D = 1+X.
```
The complementary factor is transient and killed by D^e.

On the recurring component with n>1, S and D are linearly conjugate iff n=2^m-1. Indeed their eigenvalue sets are H minus {1} and 1+(H minus {1}), where H is the group of nth roots of unity; equality means H union {0} is closed under addition: divide a sum of two nonzero elements by the first and use the translation property, with equal summands giving zero. This is a finite subfield. Conversely on the subfield roots, substitution X -> 1+X preserves the ideal, including multiplicity, and conjugates the two multiplications. Together with X -> 1/X it gives the S3 projective symmetry permuting 0, 1, infinity. These substitutions commute with field Frobenius and descend along every restriction between these recurring rings.

**Independence.** On the same component let n=2^m-1 with m>=3. Then S^u D^v=1 iff N divides both u and v. Thus conjugacy is not equality of spatial and temporal addresses: the joint group is (Z/N)^2. At n=7 the two cubic factors are reciprocal; with alpha^3=alpha+1 their linear return laws are u+3v=0 and u+5v=0 mod 7. Either factor forgets one direction, both recover it. For m=2 there are only 3 distinct roots of unity and the recurring component sees a single mod-3 relation (the two dyadic directions nevertheless remain independent).

**Proof.** Both multipliers have Nth power 1, by the roots and Frobenius. Reduce a putative relation to the simple roots x in F_(2^m) minus {0,1}. Compare x and x^-1 to obtain x^(2u+v)=1, and then use x -> 1+x to obtain (1+x)^(u+2v)=1. A primitive generator yields 2u+v=u+2v=0 mod n. If 3 does not divide n we are done at this precision. Otherwise the only nonzero candidates have u=v=jn/3 for j=1,2; either requires all nonzero x(1+x) to be cubes. The map x -> x+x^2 has image size q/2 for q=2^m and includes zero, whereas the cubes with zero number 1+(q-1)/3, smaller for q>4. At q=4 one has 1+x=x^2, giving the exception. Now expand at any simple root x with X=x+t in the truncated algebra t^e=0. If the smaller 2-adic valuation of the exponents is b<a, the coefficient of t^(2^b) in the normalized relation is x^(-2^b), (1+x)^(-2^b), or their sum, depending on which exponent valuations equal b. Each is nonzero (the bases are different), so both exponents must be divisible by e. This argument works also at q=4. Define v2(0)=infinity or use representatives 0<=u,v<N. The example vector (1+X)^e has full joint orbit: on the recurrent component it is a unit, on the transient one it is zero.

## 3. Continuous versus integral

Choose N_j=2^j(2^(j!)-1), j>=3; divisibility gives coherent restriction maps and this chain is cofinal among all positive integers since every odd modulus divides 2^(j!)-1 for large enough j. The closures of the two clocks on the inverse limit of the recurring rings form a faithful continuous action of the profinite group Z-hat squared. The underlying binary rings are still characteristic two. This is a topological passage from finite cells to continuous addresses, not an arithmetic lift.

The swap already fails at the next coefficient digit on each unthickened odd Mersenne cycle. On the integral sum-zero lattice, det(S)=1 (an odd cycle), and det(1-S)=n since the product of 1-zeta over all nontrivial nth roots is n. Thus modulo 4 the determinants differ, 1 and 3. There is no similarity lifting the binary swap for this canonical signed-difference operator, even without imposing any registration of marks. This is a first obstruction for the finite template, not an obstruction to other integral lifts or to Scholze's actual [mixed-characteristic constructions and Spec Z question](https://www.math.uni-bonn.de/people/scholze/Berkeley.pdf#page=100).

## 4. The precise Chan–Pak requirement

In the tournament conjecture, the quantity is the number of directed Hamilton paths H(T), not the number of linear extensions of a poset. Going from odd p to 7p has no parity signal but flips mod 4; concretely it switches the parity of the total directed odd-cycle census, by [Grinberg–Stanley §7](https://arxiv.org/html/2307.05569#S7). A proposed *stationary* port rule advancing one of the clocks and multiplying an odd count by 7 modulo 2^k can only close when the order of 7 divides the clock length. For k>=2 that order is 2^max(1,k-3), using 7^2-1=48 and repeated squaring. Thus no odd Mersenne clock can carry even the first nontrivial count digit. The cyclic 2-power thickening e must have a>=max(1,k-3), and this is sufficient **for an abstract unit-valued character**, by sending one address to 7 and the other to 1. There is no such exact positive-integer multiplier around any finite cycle; the required next construction must be nonstationary on a cycle or use a compatible growing marked family, and must exhibit an actual change in the tournament odd-cycle parity (then the higher digits). Modulo 4 the two-clock model gives exactly two independent carry characters if e>=2, neither on the odd skeleton. This concerns one stationary repair proposal, not general attainability of 7p. For conjecture formulation see [Chan–Pak, Computational Complexity of Counting Coincidences, p.17](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Replay (Node or other BigInt JS)

```js
const rot = (x,N) => ((x<<1n)&((1n<<BigInt(N))-1n)) | (x>>BigInt(N-1));
for(let m=2;m<=6;m++)for(let a=0;a<=2;a++){
  const e=2**a, N=e*(2**m-1), set=new Set();
  let r=1n|(1n<<BigInt(e));
  for(let i=0;i<N;i++){
    let s=r;
    for(let j=0;j<N;j++){set.add(s);s=rot(s,N);}
    r^=rot(r,N);
  }
  if(set.size !== (m===2 ? N*N/3 : N*N)) throw Error([m,a,set.size]);
}
```
Fifteen parameter pairs checked (3 to 252 sites), including full joint orbit sizes 49, 196, 784 at 7, 14, 28 sites.
