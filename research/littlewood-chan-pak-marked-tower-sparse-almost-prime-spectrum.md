# The three-register Chan–Pak tower misses almost all primes

**Result.** Starting from a singleton, use the previously verified marked operations B, C and D (arbitrary positive words). For every fixed `j ≥ 1`, the number of distinct output counts `h ≤ X` having at most `j` prime factors, with multiplicity, is `O_j(X^(99/100))`. In particular the tower produces a relative density zero subset of the primes, although the very same tower realizes every admissible residue class modulo every fixed modulus. This is an obstruction to a proof using only these three moves, **not** an obstruction to other tournament constructions.

## The content carried by the third register

Use the three marked counts and operations from [the asymmetric middle gluing](https://github.com/eliottcassidy2000/math/blob/3e37afd7104f2c48052e97b1bc971afae4e8dd0b/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md):
```
B(h,k,e)=(h+2k,h+2k,h)
C(h,k,e)=(h+2k,2h+2k-e,k)
D(h,k,e)=(h,2k,0).
```
Here h is the full Hamilton-path count on a tournament, k is a marked two-path-cover count, and e is a marked endpoint count. Compare [all-moduli steering](./chan-pak-asymmetric-middle-all-moduli-congruence-surjectivity.md), [marked component transfers](./littlewood-chan-pak-odd-mirror-ordered-component-prime-sieve.md), and [center-to-abelianization carry](./littlewood-perfect-rotation-e2-first-complete-rung-exact.md). The conjectural target is [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

Let g be the gcd of the three integer registers before a particular B. All subsequent states remain divisible by g. If this B is immediately followed by B or D, that pair makes **all three** new registers multiples of h+2k. Since k≥h>0, (h+2k)/g≥3. Thus the pair forces at least one new prime factor, counted with multiplicity, into the persistent content. A C immediately after B can bypass this lock by using the old h via e. This is the point where the marked register matters: B alone resets k to h, but does not reset e to a multiple of the new h.

Delete terminal D's, which do not change h. Call a nonterminal B not followed immediately by C bad. Its two-letter witness is BB or BD. From b such positions greedily choose at least ceil(b/2) disjoint witnesses. The gcd argument applies successively to these witnesses, regardless of intervening letters, since every step is integral linear. If Omega(h)≤j there are at most 2j bad positions. In particular a prime output has **no** bad position: after the very first witness all three registers have a common divisor h+2k>1; an ensuing productive B or C would make h exceed that divisor while keeping it. The only case where no ensuing productive step changes h after the first B is terminal BD followed by further D's, which were deleted. In the BB witness the second B already increases h.

## Weighted counting of surviving histories

Parse a word after deleting terminal D's into regular blocks D^d C and D^d BC, and exceptions D^d B. Here d≥0, and each B followed immediately by C is paired first. The exceptions are exactly the bad B's and a possible terminal B. Thus at most 2j+1 exceptions suffice.

At a block boundary put r=k/h and z=e/h. Except at the initial singleton, 1≤r≤4/3 and 0≤z≤1/2. These inequalities follow directly from the updates: a B has r'=1, z'≤1/3; a C has r'=1+(1-z)/(1+2r_in), z'=r_in/(1+2r_in), where r_in≥1 and 0≤z≤1. Intermediate D's only increase r and reset z. Label a block boundary high when r≥25/22 and low otherwise. A plain C (d=0) ends high since its input at a block boundary has r≤4/3 and z≤1/2. A D^d BC also ends high: the B has r'=1 and z'≤1/3, so the C gives at least 1+2/9. The D^d C with d≥1 may safely be charged as low.

The multiplication of h is precisely G_d(r)=1+2^(d+1)r for D^d C or D^d B and 3 G_d(r) for D^d BC. With s=99/100, charge a step by that multiplier to the power −s. For a row with minimum allowed r (1 or 25/22), the low-child weight has upper bound L=sum_(d≥1) G_d^(−s); the high-child bound is R=G_0^(−s)+3^(−s) sum_(d≥0) G_d^(−s). Monotonicity allows the stated row minima. With the certificate below the rational upper matrix (rows and columns low, high) is
```
[ .442  .600 ]
[ .396  .548 ].
```
Even if a child notionally charged as low is actually high, the following norm is still valid. Give low and high terminal potentials 1 and .92 respectively. Both row dot products are strictly below their row potentials (.994<1 and .90016<.92). Therefore regular-block transfer is a strict contraction in the corresponding weighted supremum norm. An exceptional block has uniformly bounded weighted norm, since its r resets to 1 and its weights sum to at most sum_d G_d(1)^(−s). The singleton is handled by the first block separately (plain C at the singleton need not end high), with finite total weight by the same scalar series.

Sum over arbitrary runs of regular blocks between the bounded number of exceptions. Each run is dominated by a geometric series in the contraction norm, each exception by a fixed operator bound, and the first block by a finite constant. The weights telescope to h^(−s). Hence `sum h^(−s)<infinity` over these words with at most 2j+1 exceptions. Every word with h≤X contributes at least X^(−s), proving the asserted bound even on the number of histories after terminal D's are removed. Chebyshev's lower bound on the prime count gives the relative density-zero conclusion.

## Exact certificate for the two-row envelope

The first 32 terms are bounded upward on a grid of denominator 10^8 by exact integer comparisons. From d=32 onward use s>1/2 and 2^(−1/2)<3/4, so the tail is strictly less than 4(3/4)^33 in either row.

```js
const M=100000000n;
function upper(num,den){let lo=0n,hi=M;
  const goal=M**100n*den**99n, scale=num**99n;
  while(hi-lo>1n){const m=(hi+lo)/2n;
    if(m**100n*scale>=goal)hi=m;else lo=m;
  }return hi;
}
const [U,V]=[[1n,1n],[25n,22n]].map(([a,b])=>{
  const s=Array.from({length:32},(_,d)=>upper(b+(1n<<BigInt(d+1))*a,b));
  const tail=(4n*3n**33n*M+4n**33n-1n)/4n**33n;
  const l=s.slice(1).reduce((p,x)=>p+x,tail);
  const q=upper(3n,1n);
  const h=s[0]+((l+s[0])*q+M-1n)/M;
  return [l,h].map(Number);
});
if(U[0]>=44200000||U[1]>=60000000||V[0]>=39600000||V[1]>=54800000)
  throw Error(JSON.stringify({U,V}));
console.log({U,V});
```

## Next decisive test

A successful extension of this lane needs a physical tournament move that changes the exact count while bypassing the content lock without paying the existing block-growth factors. Testing candidate moves on marked covers (including e), rather than on scalar h modulo a finite bank, avoids confusing modular reachability with reachability of prime-sized targets. The same distinction applies to the Gilbreath certificate program: a finite modular quotient can have no forbidden residue even when positive-lift constraints rule out almost all target integers in a proposed construction; it does not supply a new bound on actual prime gaps.
