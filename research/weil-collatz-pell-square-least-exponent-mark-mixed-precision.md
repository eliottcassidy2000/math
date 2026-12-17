# Least exponent mark for one mixed-precision Pell fiber

The [mixed-prime-power component law](https://github.com/eliottcassidy2000/math/blob/97bb92de552d1afa6179960a71bc9fe82013b2d8/research/ramanujan-collatz-mixed-prime-power-reflection-components-and-hidden-lifts.md) counts the ambiguity left by a joint square report. Here is the exact least modulus of one additional congruence that resolves a *particular report*. A modulus chosen before the report can cost considerably more.

## Exact repair price

Fix a nonempty numeric fiber, a base exponent e, and any already retained congruence. Let L be the full clock, K the least common multiple of the coarsened row moduli and existing mark. Each row fiber is one or two cosets of a common modulus. In the compatible CRT component construction, a free component C has increment Δ_C modulo K, defined by switching C alone from e. Every subset of free components gives a distinct class modulo K. All lifts of those classes modulo L remain in the fiber.

Put D0 equal to the product of the full prime-power factors q^a of L with v_q(K)<a. Discard a component if Δ_C is nonzero modulo gcd(K,D0). For each remaining C define
```
c(C) = min { q^(v_q(Δ_C)+1) : q^b || K, Δ_C != 0 mod q^b }.
Dmin = D0 * product of c(C) over the remaining components.
```
The valuation in the minimum is less than b, so it is well defined for any representative of Δ_C. The mark e mod Dmin resolves the full exponent modulo L. This is the least positive modulus among divisors of L that does so; the formula works relative to the numeric transcript and does not need advance knowledge of which label in its fiber is correct. Changing base exponent just reverses the increments on some components and translates the reference classes.

**Proof.** If lcm(K,D)<L, the true coarsened class alone contains L/lcm(K,D)>1 candidates after the mark modulo D. Thus D0 is compulsory. For divisors D of L containing D0, each compatible coarse class then has precisely one surviving full lift. Its compatibility is tested only modulo gcd(K,D).

A prime coordinate q^b of K sees *at most one* free component. Choose a row (including the old fixed congruence) whose modulus has q-valuation b. The increment modulo q^b is zero unless that row switches. Only the row's own component can switch it; even that change can be zero modulo q^b. This rules out cancellations between components in every prime coordinate and gives disjoint sets of available primes for distinct components. The q-digit that first sees C is exactly q^(v_q(Δ_C)+1). If the compulsory mark has already seen it, charge nothing further; otherwise one such digit is necessary and sufficient. Since the available primes are disjoint across components, minimizing the factors separately minimizes their product. A surviving component always has a visible prime because its increment modulo K is nonzero. In using a compulsory q^a with a>v_q(K), compare Δ_C only modulo q^v_q(K); the arbitrary representative of a coarse increment carries no extra digits.

For a *uniform* modulus, instead take the union of all compulsory factors and enforce each unresolved component's disjunction of prime-power thresholds from every fiber. Disjointness is a within-fiber fact, not an assertion about this joint optimization.

## Pell examples and finite replay

Use y_e as the sqrt(6) coefficient of (1+sqrt(6))(5+2sqrt(6))^e. The two rows of each bank read y_e^2 modulo the indicated moduli.

| Read bank | Full clock | Fiber size at e=1 | Least mark at that report | Least mark for all reports |
|---|---:|---:|---:|---:|
| 343 and 41 | 84 | 2 | 3 | 21 |
| 343 and 13121 | 183708 | 14 | 21 | 45927 |

The first fiber is {1,77}. In the second K=26244 and the two classes have representatives 1 and 7581. Seven is compulsory, and their difference 7580 is a unit mod 3 while 4 divides it; the cheapest remaining digit is 3. The larger uniform mark must not be mistaken for a requirement in the existing restricted width-84 verifier lane.

The following JavaScript enumerates the *numeric* reports directly (these calls fit exactly in integer-valued JavaScript numbers); it does not use the local coset classification to certify the examples.

```js
function check(q, period) {
  function values(m, n) {
    let x=1, y=1, a=[];
    for(let i=0;i<n;++i) {
      a.push(y*y%m);
      [x,y]=[(5*x+12*y)%m,(2*x+5*y)%m];
    }
    return a;
  }
  const gcd=(a,b)=>b?gcd(b,a%b):a;
  const A=values(343,28), B=values(q,period);
  const L=28*period/gcd(28,period), groups=new Map(), pairs=new Set();
  for(let e=0;e<L;++e) {
    const key=A[e%28]*q+B[e%period];
    if(!groups.has(key)) groups.set(key,[]);
    const f=groups.get(key);
    for(const j of f) pairs.add(gcd(L,e-j));
    f.push(e);
  }
  const F=groups.get(A[1]*q+B[1]);
  const tail=F.filter(e=>e!==1).map(e=>gcd(L,e-1));
  function cheapest(diffs){
    for(let d=1;d<=L;++d)
      if(L%d===0 && [...diffs].every(z=>z%d!==0)) return d;
  }
  return [L, F.length, cheapest(tail), cheapest(pairs)];
}
console.log(check(41,21), check(13121,6561));
// [84,2,3,21] [183708,14,21,45927]
```

The new step is the one-owner property of each prime coordinate; this is stronger than charging a general [prime-mask cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/bridge-set-cover-single-charge-compression.md), and more restrictive than the [Erdős #25 one-owner implication model](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/congruence-single-owner-implication-certificate.md). Like a [low-incidence parity syndrome](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/noisy-parity-column-defect-syndrome.md), it distinguishes free components from the coordinates that expose them, but here each coordinate can expose only one and the optimum factors. This concerns exponent recovery from already produced reports, not a new join, longer inverse exclusion, or descent proof.
